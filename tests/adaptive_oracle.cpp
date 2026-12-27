// Black-box checks for local search, including spare trees that are deliberately
// not NNI optima. No product source or data structures are linked into this test.
#include "../tools/audit.hpp"
#include <csignal>
#include <filesystem>
#include <random>
#include <set>
#include <sys/resource.h>
#include <sys/wait.h>
#include <unistd.h>

namespace fs = std::filesystem;
namespace {
using std::string;
using std::to_string;
using Args = std::vector<string>;
using Row = std::map<string,string>;
using Bits = std::uint64_t;
using Splits = std::set<Bits>;
fs::path exe, root;
int invocations;

string read(const fs::path& p) {
    std::ifstream f(p);
    if(!f) throw std::runtime_error("cannot read "+p.string());
    return {std::istreambuf_iterator<char>(f),{}};
}
void save(const fs::path& p,const string& text) {
    std::ofstream out(p);
    out.exceptions(std::ios::failbit|std::ios::badbit);
    out<<text;
    out.close();
}
std::vector<Row> rows(const fs::path& p,Args keys) {
    std::ifstream f(p);
    string s;
    require(bool(std::getline(f,s)), "missing diagnostic table");
    auto head=split(s);
    std::set<string> names(head.begin(),head.end());
    require(names.size()==head.size(),"repeated table column");
    for(auto& k:keys) if(!names.count(k)) throw std::runtime_error("missing "+k+" column in "+p.string());
    std::vector<Row> out;
    while(std::getline(f,s)) {
        auto fields=split(s);
        require(fields.size()==head.size(),"diagnostic row width");
        auto& row=out.emplace_back();
        for(std::size_t i=0;i<head.size();++i) row.emplace(head[i],fields[i]);
    }
    return out;
}
void invoke(Args args,int expected=0,rlim_t limit=0) {
    args.insert(args.begin(),exe.string());
    std::vector<char*> cmd;
    for(auto& arg:args) cmd.push_back(arg.data());
    cmd.push_back(nullptr);
    pid_t child=fork();
    require(child>=0,"fork");
    if(!child) {
        if(chdir(root.c_str()) || !freopen("product.log","a",stderr) || dup2(2,1)<0) _exit(126);
        if(limit) {
            struct rlimit rule{limit,limit};
            if(setrlimit(RLIMIT_FSIZE,&rule) || signal(SIGXFSZ,SIG_IGN)==SIG_ERR) _exit(125);
        }
        execv(cmd.front(),cmd.data());
        _exit(127);
    }
    ++invocations;
    int status;
    require(waitpid(child,&status,0)==child,"waitpid");
    if(!WIFEXITED(status) || WEXITSTATUS(status)!=expected) {
        for(auto& arg:args) std::cerr<<arg<<" ";
        throw std::runtime_error("expected exit "+to_string(expected)+", status "+to_string(status));
    }
}

// All synthetic data sets use fewer than 64 tips. Restricting a bipartition
// to known old leaves gives its exact old split, up to complement.
Bits side(const Graph& g,int n,int u,int parent) {
    if(u<n) return Bits(1)<<u;
    Bits result=0;
    for(int v:g[u]) if(v!=parent) result|=side(g,n,v,u);
    return result;
}
Bits split_on(Bits s,Bits mask) {
    s&=mask;
    if(std::popcount(s)<2 || std::popcount(mask^s)<2) return 0;
    return std::min(s,mask^s);
}
Splits splits(const Graph& g,int n,Bits mask) {
    Splits out;
    for(int u=n;u<int(g.size());++u) for(int v:g[u]) if(u<v)
        if(auto s=split_on(side(g,n,v,u),mask)) out.insert(s);
    return out;
}
bool includes_all(const Splits& a,const Splits& b) {
    return std::includes(a.begin(),a.end(),b.begin(),b.end());
}
struct Rule {
    Bits old{};
    Splits required;
    bool exact{};
    bool allows(const Graph& g,int n) const {
        if(!old) return true;
        auto s=splits(g,n,old);
        return exact ? s==required : includes_all(s,required);
    }
};

// Scalar four-state recurrence on the original calls. Handles hard polytomies
// directly, without refining them, filtering columns or consulting edges.tsv.
Score cost(const Graph& g,const Alignment& data) {
    Score result=0;
    for(std::size_t j=0;j<data.sites;++j) {
        auto visit=[&](auto&& self,int u,int p)->std::array<int,4> {
            std::array<int,4> v{};
            if(u<int(data.names.size())) {
                const auto& col=data.tips[u][j/64];
                for(int k=0;k<4;++k) v[k]=(col[k]>>(j%64))&1 ? 0 : 10000;
            }
            for(int w:g[u]) if(w!=p) {
                auto child=self(self,w,u);
                int change=*std::min_element(child.begin(),child.end())+1;
                for(int k=0;k<4;++k) v[k]+=std::min(child[k],change);
            }
            return v;
        };
        auto values=visit(visit,g[0][0],-1);
        result+=*std::min_element(values.begin(),values.end());
    }
    return result;
}
struct Checked {Splits primary; Score score; int negative;};
Checked check_pair(const fs::path& primary,const fs::path& collapsed,const Alignment& data,const Rule& rule) {
    int n=int(data.names.size());
    require(n>=3 && n<64,"oracle leaf bound");
    Bits all=(Bits(1)<<n)-1;
    auto g=Newick(primary.c_str()).parse(data,false);
    auto h=Newick(collapsed.c_str()).parse(data,false);
    auto full=splits(g,n,all),small=splits(h,n,all);
    const int target=rule.exact ? n-std::popcount(rule.old)+int(rule.required.size()) : n-3;
    require(int(full.size())==target && includes_all(full,small),"invalid resolution or collapsed subset");
    require(rule.allows(g,n) && rule.allows(h,n),"old topology changed");
    Checked r{full,cost(g,data),0};
    std::map<Bits,Score> gaps;
    for(int u=n;u<int(g.size());++u) for(int v:g[u]) if(v>u) {
        auto center=split_on(side(g,n,u,v),all);
        Score gap=INT64_MAX;
        Splits distinct;
        for(int x:g[u]) if(x!=v) for(int y:g[v]) if(y!=u) {
            Graph alt=g;
            for(auto [a,b,c]:{std::array{u,x,y},std::array{v,y,x},std::array{x,u,v},std::array{y,v,u}})
                std::replace(alt[a].begin(),alt[a].end(),b,c);
            if(!distinct.insert(split_on(side(alt,n,u,v),all)).second) continue;
            auto delta=cost(alt,data)-r.score;
            gap=std::min(gap,delta);
            if(delta<0 && rule.allows(alt,n)) ++r.negative;
        }
        require(gap!=INT64_MAX && gaps.emplace(center,gap).second,"missing or repeated internal split");
    }
    // Each nonpositive retained edge must only protect a required split
    // that has no positive representative.
    for(auto [s,gap]:gaps) {
        if(gap>0) require(small.contains(s),"dropped positive split");
        else if(small.contains(s)) {
            auto old=split_on(s,rule.old);
            require(rule.required.contains(old),"retained unsupported split");
            for(auto [t,other]:gaps) if(s!=t && split_on(t,rule.old)==old)
                require(!small.contains(t) && other<=gap,"wrong protected representative");
        }
    }
    return r;
}

struct Run {
    fs::path dir;
    Score score{};
    std::vector<Row> regions,signals,alternatives;
};
Run run(const string& tag,const fs::path& input,const Alignment& data,const string& mode,
        int threads=1,bool diag=true,const Rule& rule={}) {
    Run out;
    out.dir=root/tag;
    Args args{"-q","-i",input,"-o",out.dir,"--search",mode,"--seed","20261226","-t",to_string(threads)};
    if(diag) args.push_back("--diagnostics");
    if(rule.old) args.insert(args.end(),{"-g","backbone.nwk","--backbone-mode",rule.exact?"exact":"refine"});
    invoke(args);
    auto meta=Json::parse(read(out.dir/"run.json"));
    auto search=meta.at("search");
    const auto base=search.at("baseline").get<Score>();
    out.score=meta.at("score").at("final").get<Score>();
    require(meta.at("status")=="ok" && search.at("mode")==mode && out.score<=base &&
            (mode!="fast" || base==out.score),"search metadata");
    require(meta.at("workers_peak")<=threads,"thread budget exceeded");
    auto bound=search.at("lower_bound").get<Score>();
    require(bound==meta.at("data").at("site_lower_bound").get<Score>()+
                search.at("incompatible_pairs").get<Score>()+search.at("disjoint_paths").get<Score>() &&
            bound<=out.score && search.at("bound_reached")==(out.score==bound),"inconsistent score bound");
    auto branch=search.at("branch_and_bound");
    auto starts=search.at("stepwise_addition");
    if (starts.at("gain").get<Score>()>0 && out.score>bound)
        require(search.at("stop_reason")=="heuristic_limit","stale stop reason after late improvement");
    if (mode=="fast") require(search.at("regional_stop_reason").is_null(),"fast reported regional search");
    require(branch.at("complete_windows")<=branch.at("windows") &&
            starts.at("seeds").size()==starts.at("scores").size() && starts.at("seeds").size()<=64 &&
            (mode=="thorough" || (branch.at("windows")==0 && starts.at("scores").empty())),
            "inconsistent deep-search counters");
    auto primary=check_pair(out.dir/"primary.nwk",out.dir/"collapsed.nwk",data,rule);
    require(primary.score==out.score && primary.negative==0 &&
            meta.at("nni").at("legal_negative_final")==0,"primary MP or remaining legal NNI");
    if(!rule.exact) {
        auto topology=orient(data,Newick((out.dir/"primary.nwk").c_str()).parse(data));
        require(evaluate(data,topology)==out.score && !compare(topology,(out.dir/"edges.tsv").c_str()).differences,
                "binary NNI deltas disagree with independent score audit");
    }
    if(!diag) {
        require(std::distance(fs::directory_iterator(out.dir),fs::directory_iterator{})==6,"unexpected extra outputs");
        return out;
    }
    out.regions=rows(out.dir/"regions.tsv",{"region","n","starts","before","after","accepted"});
    out.signals=rows(out.dir/"sensitivity.tsv",{"region","kind","position","sample"});
    out.alternatives=rows(out.dir/"alternatives.tsv",{"id","source","score","delta","negative","primary",
                          "collapsed","lost","added","common","changed_samples"});
    require(search.at("regions")==out.regions.size(),"region count differs");
    int region_id=0;
    for(auto& row:out.regions) {
        const auto& item=search.at("history").at(region_id++);
        for (auto name:{"paired_branches","shared_carriers","group_gain","group_trials"})
            require(item.at(name)==std::stoll(row.at(name)),"mismatched regional signal");
        int k=std::stoi(row.at("n"));
        require(k>=4 && k<=int(data.names.size()),"invalid region size");
        auto before=std::stoll(row.at("before")),after=std::stoll(row.at("after"));
        require(after<=before && (row.at("accepted")=="1")== (after<before),"non-improving commit");
    }
    require(out.alternatives.size()<=3,"too many alternative trees");
    auto folder=out.dir/"alternatives";
    require(fs::is_directory(folder) && !fs::is_symlink(folder),"missing alternatives directory");
    std::set<Splits> topologies{primary.primary};
    std::set<string> ids;
    Score previous=out.score;
    int i=0;
    for(auto& row:out.alternatives) {
        auto stem=string("alternatives/alternative_0")+to_string(++i);
        require(row.at("primary")==stem+".primary.nwk" && row.at("collapsed")==stem+".collapsed.nwk",
                "noncanonical alternative pair paths");
        auto a=check_pair(out.dir/row.at("primary"),out.dir/row.at("collapsed"),data,rule);
        require(!row.at("source").empty() && !row.at("id").empty() && ids.insert(row.at("id")).second,
                "duplicate or missing alternative metadata");
        require(topologies.insert(a.primary).second,"duplicate unrooted alternative topology");
        std::size_t common=0;
        for(Bits split:a.primary) common+=primary.primary.contains(split);
        require(std::stoull(row.at("common"))==common && std::stoull(row.at("lost"))==primary.primary.size()-common &&
                std::stoull(row.at("added"))==a.primary.size()-common &&
                std::stoull(row.at("changed_samples"))<=data.names.size(),"incorrect alternative differences");
        require(a.score==std::stoll(row.at("score")) && a.score>=previous &&
                a.score-out.score==std::stoll(row.at("delta")) &&
                a.negative==std::stoi(row.at("negative")),"alternative full-data score, order, delta or negative count");
        previous=a.score;
        Score difference=0;
        for (auto& event:out.signals) if (event.at("source")==row.at("id") &&
                                         event.at("kind")=="site_delta") {
            auto change=std::stoll(event.at("delta"));
            require(change!=0 && std::stoll(event.at("count"))-std::stoll(event.at("total"))==change,
                    "inconsistent site score change");
            difference+=change;
        }
        require(difference==a.score-out.score,"per-site changes do not explain full score difference");
    }
    require(std::distance(fs::directory_iterator(folder),fs::directory_iterator{})==2*i,"unindexed alternative");
    return out;
}
void same(const Run& a,const Run& b,bool diagnostic=false) {
    for(const string file:{"primary.nwk","collapsed.nwk","edges.tsv","constraints.tsv","samples.tsv"})
        if(read(a.dir/file)!=read(b.dir/file))
            throw std::runtime_error(a.dir.string()+" vs "+b.dir.string()+" mismatch in "+file);
    if(diagnostic) {
        for(const string file:{"regions.tsv","sensitivity.tsv","alternatives.tsv"})
            require(read(a.dir/file)==read(b.dir/file),"unstable diagnostic output");
        for(auto& alt:a.alternatives) for(auto field:{"primary","collapsed"})
            require(read(a.dir/alt.at(field))==read(b.dir/alt.at(field)),"unstable alternative tree");
    }
}
void ordered_scores(const Run& fast,const Run& adaptive,const Run& thorough) {
    require(fast.score>=adaptive.score && adaptive.score>=thorough.score,"search regression");
    for(auto* trial:{&adaptive,&thorough})
        require(Json::parse(read(trial->dir/"run.json")).at("search").at("baseline")==fast.score,"wrong fast baseline");
}

// Pinned, conflicting biallelic observations. With the reference search seed
// all three fast trees are local NNI optima, yet a cheaper tree exists.
void traps() {
    int improved=0;
    struct Reference {int seed,score; const char *primary,*collapsed;};
    constexpr Reference old[]{
        {2,27,"(A,(B,(C,(E,H))),((D,G),F));\n","(A,(B,(C,(E,H))),(D,F,G));\n"},
        {9,23,"(A,(((B,(C,E)),H),F),(D,G));\n","(A,((B,(C,E),H),F),D,G);\n"},
        {20,28,"(A,((B,(D,(E,H))),C),(F,G));\n","(A,B,C,(D,(E,H)),(F,G));\n"}
    };
    for(auto [seed,baseline,primary,collapsed]:old) {
        std::mt19937 rng(seed);
        std::array<string,8> matrix;
        for(int j=0;j<12;++j) {
            unsigned m;
            do {m=rng()%256;} while(std::popcount(m)<2 || std::popcount(m)>6);
            for(int i=0;i<8;++i) matrix[i]+="AG"[(m>>i)&1];
        }
        auto name="trap-"+to_string(seed);
        string text;
        for(int i=0;i<8;++i) text+=">"+string(1,'A'+i)+"\n"+matrix[i]+"\n";
        auto path=root/(name+".fa");
        save(path,text);
        auto data=read_alignment(path.c_str());
        auto fast=run(name+"-fast",path,data,"fast");
        auto adaptive=run(name+"-adaptive",path,data,"adaptive");
        auto thorough=run(name+"-thorough",path,data,"thorough");
        require(fast.score==baseline && read(fast.dir/"primary.nwk")==primary &&
                read(fast.dir/"collapsed.nwk")==collapsed,"frozen v0.1.0 topology or score changed");
        ordered_scores(fast,adaptive,thorough);
        improved+=adaptive.score<fast.score;
        if(seed==2) {
            save(root/"witness.nwk","(A,(B,(C,(E,(F,H)))),(D,G));\n");
            auto witness=Newick((root/"witness.nwk").c_str()).parse(data);
            require(cost(witness,data)==25 && fast.score>25,"not a local trap");
            require(std::any_of(adaptive.regions.begin(),adaptive.regions.end(),[](const Row& r) {
                return std::stoi(r.at("starts"))>1;
            }),"no multiple starts");
        }
    }
    require(improved>0,"adaptive failed to escape any known NNI trap");
    std::cout<<"PASS T13 T14 T19 improved "<<improved<<"/3 NNI optima with non-increasing scores\n";
}

// Eight nearby, partially missing markers favor E+FGHI. Five dispersed
// complete markers favor E+ABCD. The remaining groups have strong anchors.
Alignment conflict() {
    std::vector<string> dna(14);
    std::ostringstream vcf;
    vcf<<"##fileformat=VCFv4.4\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";
    for(int i=0;i<14;++i) vcf<<'\t'<<char('A'+i);
    vcf<<"\n";
    int pos=10;
    auto columns=[&](std::string_view carriers,int count,int stride=9,std::string_view missing=""){
        for(int k=0;k<count;++k) {
            vcf<<"Y\t"<<pos<<"\t.\tA\tG\t.\tPASS\t.\tGT";
            for(int i=0;i<14;++i) {
                char sample='A'+i;
                int z=missing.find(sample)!=missing.npos ? 2 : carriers.find(sample)!=carriers.npos;
                dna[i]+="AGN"[z];
                vcf<<'\t'<<"01."[z];
            }
            vcf<<'\n';
            pos+=stride;
        }
    };
    for(auto clade:{"ABCDEFGHIJK","ABCD","FGHI","JK","LM"}) columns(clade,16);
    for(auto pair:{"AB","CD","FG","HI"}) columns(pair,2);
    pos=1000;columns("EFGHI",8,5,"BG");
    pos=2500;columns("ABCDE",5,90);
    save(root/"mixed.vcf",vcf.str());
    string fa;
    for(int i=0;i<14;++i) fa+=">"+string(1,'A'+i)+"\n"+dna[i]+"\n";
    save(root/"mixed.fa",fa);
    return read_alignment((root/"mixed.fa").c_str());
}
void sensitivity(const Alignment& data) {
    auto path=root/"mixed.vcf";
    auto input=read(path);
    auto fast=run("fast-no-diag",path,data,"fast",1,false);
    auto with=run("adaptive",path,data,"adaptive");
    auto without=run("adaptive-no-diag",path,data,"adaptive",1,false);
    auto deep=run("thorough",path,data,"thorough");
    ordered_scores(fast,with,deep);
    same(with,without);
    auto fa=run("from-fasta",root/"mixed.fa",data,"adaptive");
    same(with,fa);
    require(read(path)==input,"input changed");
    require(with.score==106,"raw MP for synthetic linked sites");
    require(!with.alternatives.empty(),"expected a sensitivity alternative");
    require(std::any_of(with.regions.begin(),with.regions.end(),[](const Row& r){
        return std::stoi(r.at("n"))<14;
    }),"no proper subregion visited");
    std::set<int> missing;
    std::set<string> kinds;
    for(auto& r:with.signals) {
        auto k=r.at("kind");
        kinds.insert(k);
        if(k=="high_missing") missing.insert(std::stoi(r.at("position")));
        if(k=="placement") require(data.ids.contains(r.at("sample")),"unknown affected sample");
    }
    require(missing==std::set<int>{1000,1005,1010,1015,1020,1025,1030,1035},"wrong VCF coordinates or missing rate");
    require(kinds.contains("cluster_50") && kinds.contains("cluster_100"),"missing dense site diagnostics");
    std::set<int> columns;
    for(auto& r:fa.signals) if(r.at("kind")=="high_missing") columns.insert(std::stoi(r.at("position")));
    require(columns==std::set<int>{89,90,91,92,93,94,95,96},"wrong FASTA columns");
    // A perfect tree can skip refinement but still needs full-data QC.
    // The first column is exactly 10% missing. The third is invariant.
    auto boundary=root/"boundary.fa";
    save(boundary,">A\nGGAA\n>B\nGGAA\n>C\nAAAA\n>D\nAAAA\n>E\nAAAA\n"
                  ">F\nAAAA\n>G\nAANA\n>H\nAANA\n>I\nANAA\n>J\nNNAA\n");
    auto perfect=run("boundary",boundary,read_alignment(boundary.c_str()),"adaptive");
    columns.clear();
    for(auto& r:perfect.signals) if(r.at("kind")=="high_missing") columns.insert(std::stoi(r.at("position")));
    require(perfect.score==2 && columns==std::set<int>{2},"missingness threshold or invariant-site QC");
    std::cout<<"PASS T15 T16 T20 sensitivity in FASTA/VCF, raw MP, alternate pair scores and collapses\n";
}

void constrained(const Alignment& data) {
    save(root/"backbone.nwk","((A,F),B,J,L,N);\n");
    const Bits af=(Bits(1)<<0)|(Bits(1)<<5);
    const Bits old=af|(Bits(1)<<1)|(Bits(1)<<9)|(Bits(1)<<11)|(Bits(1)<<13);
    for(bool exact:{false,true}) {
        Rule rule{old,{split_on(af,old)},exact};
        string prefix=exact?"exact-":"refine-";
        auto fast=run(prefix+"base",root/"mixed.vcf",data,"fast",1,true,rule);
        auto a=run(prefix+"a",root/"mixed.vcf",data,"adaptive",1,true,rule);
        auto b=run(prefix+"b",root/"mixed.vcf",data,"adaptive",4,false,rule);
        auto deep=run(prefix+"deep",root/"mixed.vcf",data,"thorough",4,true,rule);
        same(a,b);
        ordered_scores(fast,a,deep);
    }
    std::cout<<"PASS T17 projected mixed backbone, exact and refine\n";
}
void threaded() {
    // >23 complete 64-bit blocks to exercise the full worker count.
    auto path=root/"repeated.fa";
    auto source=read(root/"trap-2.fa");
    std::istringstream in(source);
    string name,seq,fa;
    while(std::getline(in,name) && std::getline(in,seq)) {
        fa+=name+"\n";
        for(int i=0;i<124;++i) fa+=seq;
        fa+="\n";
    }
    save(path,fa);
    auto data=read_alignment(path.c_str());
    auto ref=run("serial",path,data,"adaptive",1);
    for(int threads:{1,4,8,24}) {
        auto next=run("thread-"+to_string(threads),path,data,"adaptive",threads);
        same(ref,next,true);
        require(Json::parse(read(next.dir/"run.json")).at("workers_peak")==threads,
                "worker count did not reach requested parallelism");
    }
    std::cout<<"PASS T18 repeated seed, 1/4/8/24 threads\n";
}

void certificates() {
    // All four combinations are observed. Even if each column alone is
    // compatible with a tree, they cannot both cost a single change.
    auto pair=root/"lower-bound.fa";
    string text;
    for (int i=0;i<32;++i) text+=">x"+to_string(i)+"\n"+string(1,"AG"[i%2])+"AG"[i/2%2]+"\n";
    save(pair,text);
    auto result=run("lower-bound",pair,read_alignment(pair.c_str()),"adaptive");
    auto bound=Json::parse(read(result.dir/"run.json")).at("search");
    require(result.score==3 && bound.at("incompatible_pairs")==1 && bound.at("bound_reached")==true &&
            bound.at("stop_reason")=="conflict_lower_bound","missed certified conflict optimum");

    auto path=root/"deep.fa";
    std::mt19937 random(95001);
    text.clear();
    for (int i=0;i<16;++i) {
        text+=">"+string(1,'A'+i)+"\n";
        for (int j=0;j<26;++j) text+="GAACNT"[random()%6];
        text+="\n";
    }
    save(path,text);
    auto d=read_alignment(path.c_str());
    auto serial=run("deep-serial",path,d,"thorough",1);
    auto parallel=run("deep-parallel",path,d,"thorough",6);
    auto minimal=run("deep-minimal",path,d,"thorough",4,false);
    same(serial,parallel,true);
    same(serial,minimal);
    auto a=Json::parse(read(serial.dir/"run.json")).at("search");
    auto b=Json::parse(read(parallel.dir/"run.json")).at("search");
    auto schedule=a.at("stepwise_addition");
    require(a==b && !schedule.at("scores").empty() && a.at("branch_and_bound").at("windows")>0 &&
            a.at("tbr").at("cuts")>0 && a.at("plateau").at("sweeps")>0,"missing or nondeterministic deep search");
    for (auto& score:schedule.at("scores")) require(score>=serial.score,"better stepwise proposal ignored");
    // A regional plateau does not describe a later stepwise improvement.
    std::mt19937 noise(6*278);
    int n=14+noise()%8;
    std::vector<string> calls(n);
    for (int j=0;j<3*n/2;++j) for (auto& row:calls) {
        (void)noise(); // fixed draw for the missingness channel (zero here)
        row+=j%13?"AC"[noise()%2]:"AGTC"[noise()%4];
    }
    text.clear();
    for (int i=0;i<n;++i) text+=">"+string(1,'A'+i)+"\n"+calls[i]+"\n";
    auto late=root/"late.fa";
    save(late,text);
    auto improved=run("late",late,read_alignment(late.c_str()),"thorough");
    auto last=Json::parse(read(improved.dir/"run.json")).at("search");
    require(last.at("regional_stop_reason")=="no_gain" && last.at("stop_reason")=="heuristic_limit" &&
            last.at("stepwise_addition").at("gain")>0,"late improvement hidden by regional stop");
    std::cout<<"PASS conflict certificate and deep search, 1/4/6 workers and diagnostics on/off\n";
}

void publication(const fs::path& tiny) {
    auto constant=tiny/"constant.fa";
    auto flat=read_alignment(constant.c_str());
    auto zero=run("constant",constant,flat,"adaptive");
    require(zero.score==0 && zero.alternatives.empty(),"constant alignment produced alternatives");
    for(Args bad:std::vector<Args>{{"--search","bad"},{"--search","fast","--search","adaptive"},
                                   {"--search","--diagnostics"},{"--diagnostics=1"},{"--diagnostics","--diagnostics"}}) {
        bad.insert(bad.end(),{"-i","mixed.vcf","-o","invalid"});
        invoke(bad,2);
        require(!fs::exists(root/"invalid"),"invalid CLI published output");
    }
    Args args{"-q","-i","mixed.vcf","--search=adaptive","--diagnostics","-o","denied"};
    fs::create_directory(root/"denied");
    save(root/"denied/keep","original");
    invoke(args,5);
    require(read(root/"denied/keep")=="original" && !fs::exists(root/"denied/run.json"),
            "preexisting destination changed");
    args.back()="short-write";
    invoke(args,5,96);
    require(!fs::exists(root/"short-write"),"published a short write");
    for(auto& file:fs::directory_iterator(root))
        require(!file.path().filename().string().starts_with(".my-lineage.incomplete."),"leaked staging directory");
    std::cout<<"PASS T21 no-signal, invalid options and publication failures\n";
}
} // namespace

int main(int argc,char** argv) try {
    require(argc==4,"usage: adaptive_oracle PROGRAM FIXTURES SCRATCH");
    exe=fs::absolute(argv[1]);
    root=fs::absolute(argv[3])/to_string(getpid());
    require(fs::create_directories(root),"fresh scratch dir required");
    traps();
    auto data=conflict();
    sensitivity(data);
    constrained(data);
    threaded();
    certificates();
    publication(fs::absolute(argv[2])/"tiny");
    std::cout<<"PASS "<<invocations<<" process-level adaptive checks\n";
    fs::remove_all(root);
    return 0;
} catch(const std::exception& e) {
    std::cerr<<"FAIL adaptive oracle at "<<root<<": "<<e.what()<<'\n';
    return 1;
}
