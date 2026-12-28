// Stream a clean GT-only SNP VCF through the independent audit.hpp scorer.
// No product parsing, filtering, site compression or library is used. This
// verifier rejects records outside its supported subset instead of skipping.
#include "audit.hpp"
#include <filesystem>
#include <future>
#include <set>

namespace fs=std::filesystem;
namespace {
using View=std::string_view;
constexpr std::size_t chunk=16;
struct Test {
    fs::path dir;
    std::string label;
    Topology tree;
    Graph collapsed;
    Score expected{},negative{},observed{};
};
int verify_collapse(const Test& check,int n) {
    const auto& t=check.tree;
    auto& g=check.collapsed;
    std::vector<int> rank(n);
    rank[t.anchor]=1;
    std::set<std::pair<int,int>> keep;
    for (const auto& f:t.post) {
        if (f.left<n) rank[f.left]=f.lo;
        if (f.right<n) rank[f.right]=f.hi;
        if (f.node!=t.root && std::min(f.delta1,f.delta2)>0) keep.emplace(f.lo,f.hi);
    }
    int expected=int(keep.size());
    std::vector<int> parent(g.size(),-1),order{t.anchor},lo(g.size(),n+1),hi(g.size()),count(g.size());
    for (std::size_t j=0;j<order.size();++j) {
        int u=order[j];
        for (int v:g[u]) if (v!=parent[u]) { parent[v]=u; order.push_back(v); }
    }
    for (auto i=order.rbegin();i!=order.rend() && *i!=t.anchor;++i) {
        int u=*i,p=parent[u];
        if (u<n) { count[u]=1; lo[u]=hi[u]=rank[u]; }
        else if (p!=t.anchor) {
            require(count[u]==hi[u]-lo[u]+1 && keep.erase({lo[u],hi[u]})==1,
                    "unexpected collapsed split");
        }
        count[p]+=count[u]; lo[p]=std::min(lo[p],lo[u]); hi[p]=std::max(hi[p],hi[u]);
    }
    require(keep.empty() && count[t.anchor]==n-1,"missing collapsed split or sample");
    return expected;
}
void load(const fs::path& dir,Alignment& data,std::vector<Test>& checks,std::vector<Score>& missing,
          std::size_t& sites) {
    std::ifstream meta(dir/"run.json");
    Json run;
    require(bool(meta>>run) && run.at("status")=="ok" && run.at("input_format")=="VCF" &&
            run.at("backbone_mode").is_null(),"requires successful unconstrained VCF output");
    const bool fixed=run.contains("search") && run["search"].value("mode","")=="audit";
    // 0.2.2 audit outputs still used de_novo in the role column.
    const bool legacy=fixed && run.value("version","")=="0.2.2";
    auto& info=run.at("data");
    std::size_t next=info.at("sites_used");
    if (checks.empty()) sites=next;
    require(next==sites && sites>0,"site counts differ");
    std::ifstream f(dir/"samples.tsv");
    std::string text;
    require(bool(std::getline(f,text)),"missing sample list");
    int k=0;
    while (std::getline(f,text)) {
        auto row=split(text);
        require(row.size()>=5 && std::stoi(row[1])==k+1 && row[2]==(fixed && !legacy?"audit":"de_novo"),"sample table order");
        if (checks.empty()) {
            require(data.ids.emplace(row[0],k).second,"duplicate sample");
            data.names.push_back(row[0]);
            missing.push_back(std::stoll(row[4]));
        }
        require(data.names.at(k)==row[0] && missing.at(k)==std::stoll(row[4]) &&
                std::stoll(row[3])+missing[k]==Score(sites),"sample tables differ");
        ++k;
    }
    require(k>=3 && std::size_t(k)==data.names.size() && info.at("n")==k,"wrong number of samples");
    auto add=[&](std::string name,fs::path primary,fs::path small,Score score,Score negative) {
        checks.push_back({dir,std::move(name),orient(data,Newick((dir/primary).c_str()).parse(data)),
            Newick((dir/small).c_str()).parse(data,false),score,negative});
    };
    Score primary=run.at("score").at("final");
    Score negative=fixed?run.at("nni").at("legal_negative_final").get<Score>():0;
    add("primary","primary.nwk","collapsed.nwk",primary,negative);
    if (!run.contains("search") || !run["search"].at("diagnostics").get<bool>()) return;
    std::ifstream table(dir/"alternatives.tsv");
    require(bool(std::getline(table,text)),"missing alternatives.tsv");
    auto fields=split(text);
    std::map<std::string,std::size_t> col;
    for (std::size_t i=0;i<fields.size();++i) col[fields[i]]=i;
    int index=0;
    while (std::getline(table,text)) {
        auto row=split(text);
        auto field=[&](const std::string& k){return row.at(col.at(k));};
        std::string name="alternative_0"+std::to_string(++index),base="alternatives/"+name;
        Score raw=std::stoll(field("score"));
        require(index<=3 && field("id")==name && field("primary")==base+".primary.nwk" &&
                field("collapsed")==base+".collapsed.nwk" && std::stoll(field("delta"))==raw-primary,
                "invalid alternate index or score");
        add(name,field("primary"),field("collapsed"),raw,std::stoll(field("negative")));
    }
    require(index==run.at("search").at("alternatives"),"alternate count mismatch");
}

int genotype(View s,int states) {
    require(!s.empty(),"empty GT");
    if (s.front()=='/' || s.front()=='|') s.remove_prefix(1);
    int result=-1;
    for (;;) {
        auto end=s.find_first_of("|/");
        View a=s.substr(0,end);
        int allele=4;
        if (a!=".") {
            auto p=std::from_chars(a.data(),a.data()+a.size(),allele);
            require(p.ec==std::errc{} && p.ptr==a.data()+a.size() && allele>=0 && allele<states,"invalid GT");
        }
        if (result<0) result=allele;
        else if (result!=allele) result=4;
        if (end==View::npos) return result;
        s.remove_prefix(end+1);
    }
}
struct Stream {
    Alignment& data;
    std::vector<Test>& checks;
    std::vector<Score>& missing;
    std::vector<Set> buffer;
    std::string chrom;
    bool header{};
    explicit Stream(Alignment& a,std::vector<Test>& tests,std::vector<Score>& m)
        :data(a),checks(tests),missing(m),buffer(a.names.size()) {
        data.tips.resize(a.names.size(),std::vector<Set>(chunk));
    }
    void flush(std::size_t words) {
        for (auto& row:data.tips) row.resize(words);
        for (std::size_t a=0;a<checks.size();a+=6) {
            auto end=std::min(checks.size(),a+6);
            auto run=[&](std::size_t i) { checks[i].observed+=evaluate(data,checks[i].tree); };
            std::vector<std::future<void>> workers;
            if (data.names.size()>256) {
                for (auto i=a+1;i<end;++i) workers.push_back(std::async(std::launch::async,run,i));
                run(a);
                for (auto& job:workers) job.get();
            } else for (auto i=a;i<end;++i) run(i);
        }
    }
    void store(std::size_t word) {
        for (std::size_t i=0;i<buffer.size();++i) {
            data.tips[i][word]=buffer[i]; buffer[i]={};
        }
    }
    void consume(View line) {
        if (line.ends_with('\r')) line.remove_suffix(1);
        if (line.starts_with("##") && !header) return;
        if (!header) {
            require(line.starts_with("#CHROM\t"),"missing VCF header");
            auto names=split(std::string(line));
            require(names.size()==data.names.size()+9 &&
                    std::equal(data.names.begin(),data.names.end(),names.begin()+9),"VCF ID order differs");
            header=true;
            return;
        }
        std::array<View,9> fixed;
        for (auto& f:fixed) {
            auto end=line.find('\t');
            require(end!=View::npos && end,"short VCF row");
            f=line.substr(0,end);
            line.remove_prefix(end+1);
        }
        if (chrom.empty()) chrom=fixed[0];
        require(chrom==fixed[0] && fixed[8]=="GT" && (fixed[6]=="." || fixed[6]=="PASS"),
                "audit_vcf requires a single contig of passing GT-only SNPs");
        int states=0;
        std::array<bool,4> seen{};
        auto allele=[&](View a) {
            require(a.size()==1,"requires SNP alleles");
            auto state=View("ACGT").find(char(std::toupper(static_cast<unsigned char>(a.front()))));
            require(state<4 && !seen[state],"invalid SNP bases");
            seen[state]=true;
            ++states;
        };
        allele(fixed[3]);
        View alt=fixed[4];
        for (;;) {
            auto end=alt.find(',');
            allele(alt.substr(0,end));
            if (end==View::npos) break;
            alt.remove_prefix(end+1);
        }
        // For unit substitution costs, permuting base names separately
        // within each column preserves the MP score and both NNI deltas.
        auto bit=Word{1}<<(data.sites%64);
        auto call=[&](std::size_t i,int b) {
            if (b<4) buffer[i][b]|=bit;
            else {
                --missing[i]; ++data.unknown;
                for (auto& plane:buffer[i]) plane|=bit;
            }
        };
        if (line.size()==2*buffer.size()-1) {
            for (std::size_t i=0;i<buffer.size();++i) {
                char c=line[2*i];
                if (i && line[2*i-1]!='\t') throw std::runtime_error("bad field delimiter");
                if (c>='0' && c<'0'+states) call(i,c-'0');
                else if (c=='.') call(i,4);
                else throw std::runtime_error("unexpected haploid GT");
            }
        } else for (std::size_t i=0;i<buffer.size();++i) {
            auto end=line.find('\t');
            require((end==View::npos)==(i+1==buffer.size()),"wrong GT field count");
            call(i,genotype(line.substr(0,end),states));
            if (end!=View::npos) line.remove_prefix(end+1);
        }
        ++data.sites;
        if (data.sites%64==0) store((data.sites/64-1)%chunk);
        if (data.sites%(chunk*64)==0) flush(chunk);
    }
    void read(const char* file) {
        std::unique_ptr<gzFile_s,decltype(&gzclose)> f(gzopen(file,"rb"),&gzclose);
        require(f!=nullptr,"cannot open VCF");
        std::vector<char> bytes(1<<20);
        std::string pending;
        for (;;) {
            int n=gzread(f.get(),bytes.data(),unsigned(bytes.size()));
            require(n>=0,"VCF read error");
            if (!n) break;
            View block(bytes.data(),n);
            while (!block.empty()) {
                auto end=block.find('\n');
                if (end==View::npos) {pending+=block; break;}
                if (pending.empty()) consume(block.substr(0,end));
                else {pending+=block.substr(0,end); consume(pending); pending.clear();}
                block.remove_prefix(end+1);
            }
        }
        require(gzclose(f.release())==Z_OK,"incomplete VCF stream");
        if (!pending.empty()) consume(pending);
        if (data.sites%64) {
            for (auto& row:buffer) for (auto& plane:row) plane|=~Word{}<<(data.sites%64);
            store((data.sites/64)%chunk);
        }
        auto tail=data.sites%(chunk*64);
        if (tail) flush((tail+63)/64);
        require(std::all_of(missing.begin(),missing.end(),[](Score n){return n==0;}),"missing counts differ");
    }
};
} // namespace
int main(int argc,char** argv) try {
    require(argc>=3,"usage: audit_vcf SNP.vcf[.gz] OUTPUT_DIR [OUTPUT_DIR ...]");
    Alignment data;
    std::vector<Test> tests;
    std::vector<Score> missing;
    std::size_t sites=0;
    for (int i=2;i<argc;++i) load(argv[i],data,tests,missing,sites);
    Stream(data,tests,missing).read(argv[1]);
    require(data.sites==sites,"VCF site count differs");
    Json table=Json::array();
    for (auto& test:tests) {
        int negative=0;
        for (auto& f:test.tree.post) negative+=(f.delta1<0)+(f.delta2<0);
        require(negative==test.negative && test.expected==test.observed,"score or negative NNI mismatch");
        if (test.label=="primary")
            require(!compare(test.tree,(test.dir/"edges.tsv").c_str()).differences,"primary NNI deltas differ");
        int kept=verify_collapse(test,int(data.names.size()));
        table.push_back({{"dir",test.dir.filename().string()},{"name",test.label},{"mp",test.observed},
            {"nni_checked",2*(test.tree.post.size()-1)},{"negative",negative},{"retained",kept}});
    }
    std::cout<<Json{{"trees",table},{"n",data.names.size()},{"sites",data.sites},
                   {"unknown_calls",data.unknown},{"status","ok"}}.dump(2)<<'\n';
} catch (const std::exception& e) {
    std::cerr<<"audit_vcf: "<<e.what()<<'\n';
    return 1;
}
