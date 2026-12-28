// Serial, resumable same-host benchmark. CPU time and peak resident set are
// collected from the child process, separately from the in-process timers.
#include "audit.hpp"
#include <sys/resource.h>
#include <sys/wait.h>
#include <unistd.h>
#include <fcntl.h>
#include <sys/mman.h>
#include <chrono>
#include <filesystem>
#include <set>
#include <openssl/evp.h>

namespace fs=std::filesystem;
using Time=std::chrono::steady_clock;
namespace {
constexpr auto dataset="8bc4344b0a1129e0e6c000fcdb2bac2a402e7f54b77bb4bf07250691f5bad5d7";
constexpr auto fast_hash="f892c5448cba63113530be198ad2bb31abf79d2312df6d2dfc41d35ee7e9c435";
constexpr int main_seed=20261226;
std::string hash_file(const fs::path& file) {
    std::ifstream in(file,std::ios::binary);
    require(bool(in),"cannot open benchmark input");
    std::unique_ptr<EVP_MD_CTX,decltype(&EVP_MD_CTX_free)> h(EVP_MD_CTX_new(),EVP_MD_CTX_free);
    require(h && EVP_DigestInit_ex(h.get(),EVP_sha256(),nullptr)==1,"digest unavailable");
    std::vector<char> buffer(1<<20);
    while (in.read(buffer.data(),buffer.size()) || in.gcount())
        require(EVP_DigestUpdate(h.get(),buffer.data(),in.gcount())==1,"digest error");
    std::array<unsigned char,EVP_MAX_MD_SIZE> out{};
    unsigned n{};
    require(!in.bad() && in.eof() && EVP_DigestFinal_ex(h.get(),out.data(),&n)==1,"read/digest error");
    std::ostringstream text;
    for (unsigned i=0;i<n;++i) text<<std::hex<<std::setw(2)<<std::setfill('0')<<int(out[i]);
    return text.str();
}
Json read_json(const fs::path& p) {
    std::ifstream in(p);
    require(bool(in),"missing metadata");
    return Json::parse(in);
}
void store_json(const fs::path& p,const Json& v) {
    auto tmp=p.string()+".tmp";
    std::ofstream out(tmp);
    out.exceptions(std::ios::badbit|std::ios::failbit);
    out<<v.dump(2)<<'\n'; out.close();
    fs::rename(tmp,p);
}
using Args=std::vector<std::string>;
Json execute(Args args,const fs::path& path) {
    std::vector<char*> cmd;
    for (auto& arg:args) cmd.push_back(arg.data());
    cmd.push_back(nullptr);
    auto start=Time::now();
    pid_t pid=fork();
    require(pid>=0,"fork failed");
    if (!pid) {
        if (!freopen((path/"stdout").c_str(),"w",stdout) ||
            !freopen((path/"stderr").c_str(),"w",stderr)) _exit(126);
        execv(cmd[0],cmd.data()); _exit(127);
    }
    rusage usage{}; int status{};
    pid_t p;
    do {p=wait4(pid,&status,0,&usage);} while (p<0 && errno==EINTR);
    require(p==pid,"wait4 failed");
    double wall=std::chrono::duration<double>(Time::now()-start).count();
    auto secs=[](timeval t){return double(t.tv_sec)+t.tv_usec*1e-6;};
    Json j={{"wall_s",wall},{"cpu_s",secs(usage.ru_utime)+secs(usage.ru_stime)},
            {"rss_mib",usage.ru_maxrss/1024.0},{"exit",WIFEXITED(status)?WEXITSTATUS(status):-1}};
    store_json(path/"time.json",j);
    if (j["exit"]!=0) throw std::runtime_error("child failed, see "+(path/"stderr").string());
    return j;
}
struct Job {
    std::string name;
    fs::path exe;
    int threads,round,seed;
    bool base() const { return name=="upstream"; }
    std::string label() const {return name+"-"+std::to_string(round);}
};
struct Record {
    Job job;
    Json run, timing;
    fs::path path;
    fs::path tree() const {return job.base()?path/"original.nwk":path/"out/primary.nwk";}
};
Record trial(Job job,const fs::path& input,const fs::path& output) {
    fs::path path=output/job.label();
    const auto hash=hash_file(job.exe);
    Json config={{"binary",hash},{"data",dataset},{"seed",job.seed},{"threads",job.threads}};
    if (fs::is_regular_file(path/"ok.json")) {
        auto saved=read_json(path/"ok.json");
        require(saved.at("config")==config,"mismatched cached run, use fresh output");
        return {job,saved.at("run"),saved.at("timing"),path};
    }
    if (fs::exists(path)) {
        int n=0;
        while (fs::exists(path.string()+".incomplete-"+std::to_string(++n))) {}
        fs::rename(path,path.string()+".incomplete-"+std::to_string(n));
    }
    fs::create_directories(path);
    std::cerr<<"Running "<<job.label()<<", seed="<<job.seed<<" ... "<<std::flush;
    Args args{job.exe,"--seed",std::to_string(job.seed)};
    if (job.base()) args.insert(args.end(),{"--msa",input,"--out",path/"original.nwk"});
    else args.insert(args.end(),{"-i",input,"-o",path/"out","-t",std::to_string(job.threads),"--search","fast"});
    // Request eviction of clean pages for this read-only input only. Verify
    // residency because the kernel may ignore the advisory request.
    int fd=open(input.c_str(),O_RDONLY|O_CLOEXEC);
    require(fd>=0,"input descriptor");
    auto size=fs::file_size(input);
    if (!job.round)
        require(posix_fadvise(fd,0,0,POSIX_FADV_DONTNEED)==0,"could not request a cold read");
    auto pagesize=sysconf(_SC_PAGESIZE);
    std::vector<unsigned char> pages((size+pagesize-1)/pagesize);
    void* addr=mmap(nullptr,size,PROT_READ,MAP_SHARED,fd,0);
    require(addr!=MAP_FAILED && mincore(addr,size,pages.data())==0,"page residency check");
    munmap(addr,size); close(fd);
    auto resident=std::count_if(pages.begin(),pages.end(),[](auto v){return v&1;});
    auto timing=execute(args,path);
    timing["resident_fraction"]=double(resident)/pages.size();
    auto run=read_json(job.base()?path/"stdout":path/"out/run.json");
    if (job.base()) {
        require(run.at("n")==5000 && run.at("sites")==158903,"original dimensions");
    } else {
        require(run.at("input_sha256")==dataset && run.at("data").at("n")==5000 &&
            run.at("data").at("sites_used")==158903 && run.at("nni").at("legal_negative_final")==0 &&
            run.at("status")=="ok","product acceptance");
    }
    std::cerr<<timing["wall_s"]<<" s, "<<timing["rss_mib"]<<" MiB\n";
    store_json(path/"ok.json",{{"config",config},{"timing",timing},{"run",run}});
    return {job,run,timing,path};
}
void report(const std::vector<Record>& records,const fs::path& dir) {
    std::ofstream runs(dir/"performance.tsv");
    runs.exceptions(std::ios::failbit|std::ios::badbit);
    runs<<"run\tvariant\tseed\tthreads\tcache\tresident_fraction\twall_s\tcpu_s\tpeak_rss_mib\tthrough_spr_s"
          "\tread_encode_s\tinitial_s\treorder_s\tspr_s\tnni_s\tcollapse_s\tverify_s\twrite_s"
          "\tinitial_mp\tpre_spr_mp\tpost_spr_mp\tfinal_mp\tpositive\ttie\tlegal_negative\toriginal_arc_deltas\n";
    using Stats=std::map<std::string,std::map<std::string,std::vector<double>>>;
    Stats summary;
    for (const auto& entry:records) {
        auto& [job,j,t,p]=entry;
        runs<<job.label()<<'\t'<<job.name<<'\t'<<job.seed<<'\t'<<job.threads<<'\t'
            <<(job.round==0?"cold_requested":"warm")<<'\t'<<t.at("resident_fraction")
            <<'\t'<<std::fixed<<std::setprecision(6);
        auto measure=[&](std::string field,double value) {
            runs<<value<<'\t';
            if (job.seed==main_seed && job.round>0) summary[job.name][field].push_back(value);
        };
        measure("wall_s",t.at("wall_s")); measure("cpu_s",t.at("cpu_s"));
        measure("peak_rss_mib",t.at("rss_mib"));
        if (job.base()) {
            measure("through_spr_s",j.at("prepare_s").get<double>()+j.at("guide_s").get<double>()+
                    j.at("reorder_s").get<double>()+j.at("spr_s").get<double>());
            measure("read_encode_s",j.at("prepare_s")); measure("initial_s",j.at("guide_s"));
            measure("reorder_s",j.at("reorder_s")); measure("spr_s",j.at("spr_s"));
            for (int i=0;i<11;++i) runs<<"NA\t";
            runs<<j.at("final_deltas")<<'\n';
        } else {
            auto& perf=j.at("performance");
            measure("through_spr_s",perf.at("through_spr_s"));
            measure("read_encode_s",perf.at("read_s").get<double>()+perf.at("encode_s").get<double>());
            for (auto* field:{"initial_s","reorder_s","spr_s","nni_s","collapse_s","verify_s","write_s"})
                measure(field,perf.at(field));
            for (auto* field:{"initial","pre_spr","post_spr","final"}) runs<<j.at("score").at(field)<<'\t';
            for (auto* field:{"positive","tie","legal_negative_final"}) runs<<j.at("nni").at(field)<<'\t';
            runs<<"NA\n";
        }
    }
    std::ofstream medians(dir/"summary.tsv");
    medians<<"variant\tmetric\tN\tmedian\tmin\tmax\n"<<std::fixed<<std::setprecision(6);
    for (auto& [variant,metrics]:summary) for (auto& [metric,values]:metrics) {
        std::sort(values.begin(),values.end());
        auto n=values.size();
        medians<<variant<<'\t'<<metric<<'\t'<<n<<'\t'<<(values[(n-1)/2]+values[n/2])/2
               <<'\t'<<values.front()<<'\t'<<values.back()<<'\n';
    }
}
using Bits=std::vector<Word>;
using Splits=std::set<Bits>;
Splits collect(const Alignment& d,const fs::path& file) {
    auto graph=Newick(file.c_str()).parse(d,false);
    int n=int(d.names.size());
    std::vector<int> parent(graph.size(),-1), nodes{0};
    for (std::size_t j=0;j<nodes.size();++j) {
        int u=nodes[j];
        for (int v:graph[u]) if (v!=parent[u]) {
            parent[v]=u; nodes.push_back(v);
        }
    }
    Splits splits;
    std::vector<Bits> bits(graph.size(),Bits((n+63)/64));
    for (auto it=nodes.rbegin();it!=nodes.rend();++it) {
        int v=*it, u=parent[v];
        if (u<0) break;
        if (v<n) bits[v][v/64]|=Word(1)<<(v%64);
        else if (u!=0) splits.insert(bits[v]);
        for (std::size_t k=0;k<bits[v].size();++k) bits[u][k]|=bits[v][k];
    }
    return splits;
}
void validate(const std::vector<Record>& records,const fs::path& input,const fs::path& fast,
              const fs::path& out) {
    std::cerr<<"Independent all-site audit and full bit-vector comparisons\n";
    auto d=read_alignment(input.c_str());
    auto ref=collect(d,fast);
    require(d.names.size()==5000 && ref.size()==4997,"reference or input mismatch");
    std::ofstream rf(out/"comparisons.tsv"), checks(out/"audit.tsv");
    rf<<"test\treference\tn\tsplits\tref_splits\tshared\tresolution\tmatch\tcoverage\tnRF\n"
      <<std::fixed<<std::setprecision(9);
    checks<<"run\tscore\tnegative\tzero\tpositive\tedges_checked\tmismatches\tscore_audit_s\n";
    auto compare_sets=[&](const Splits& a,const Splits& b,std::string name,std::string ref_name) {
        int common=0;
        for (auto& s:a) common+=b.contains(s);
        rf<<name<<'\t'<<ref_name<<'\t'<<d.names.size()<<'\t'<<a.size()<<'\t'<<b.size()<<'\t'<<common
          <<'\t'<<double(a.size())/(d.names.size()-3)<<'\t';
        auto ratio=[&](double p,std::size_t q) {if(q)rf<<p/q;else rf<<"NA";};
        ratio(common,a.size()); rf<<'\t'; ratio(common,b.size()); rf<<'\t';
        ratio(a.size()+b.size()-2*common,a.size()+b.size()); rf<<'\n';
    };
    std::map<std::string,std::vector<std::pair<std::string,Splits>>> by_seed;
    std::map<std::string,std::string> reference_hash;
    std::set<std::string> seen;
    for (const auto& e:records) {
        auto& job=e.job;
        auto id=job.label();
        auto group=job.base()?"baseline":std::to_string(job.seed);
        auto identical=[&](std::string key,fs::path file) {
            std::string sha=hash_file(file);
            auto [it,ok]=reference_hash.emplace(group+key,sha);
            if (!ok && it->second!=sha) throw std::runtime_error("nondeterministic "+key+" at "+id);
        };
        identical("primary",e.tree());
        if (!job.base()) for (auto name:{"collapsed.nwk","edges.tsv","constraints.tsv","samples.tsv"})
            identical(name,e.path/"out"/name);
        if (!seen.insert(job.name).second) continue;
        auto start=Time::now();
        auto tree=orient(d,Newick(e.tree().c_str()).parse(d));
        auto value=evaluate(d,tree);
        Audit audit;
        if (!job.base()) audit=compare(tree,(e.path/"out/edges.tsv").c_str());
        double wall=std::chrono::duration<double>(Time::now()-start).count();
        int pos=0,tie=0,neg=0;
        for (std::size_t i=0;i+1<tree.post.size();++i) {
            auto& f=tree.post[i];
            auto gap=std::min(f.delta1,f.delta2);
            pos+=gap>0; tie+=gap==0; neg+=gap<0;
        }
        checks<<id<<'\t'<<value<<'\t'<<neg<<'\t'<<tie<<'\t'<<pos<<'\t'<<audit.checked<<'\t'
              <<audit.differences<<'\t'<<wall<<'\n';
        if (job.base()) require(pos==3411 && tie==1578 && neg==8,"original NNI history");
        else require(value==e.run.at("score").at("final") && !neg && !audit.differences &&
                     audit.checked==4997 && pos==e.run.at("nni").at("positive"),"product audit");
        auto tree_splits=collect(d,e.tree());
        compare_sets(tree_splits,ref,id+"-primary","fast");
        if (job.base()) continue;
        auto small=collect(d,e.path/"out/collapsed.nwk");
        require(std::includes(tree_splits.begin(),tree_splits.end(),small.begin(),small.end()) &&
               int(small.size())==pos,"collapsed subset");
        compare_sets(small,ref,id+"-collapsed","fast");
        if (job.name=="before" || job.threads>1) continue;
        for (std::string kind:{"primary","collapsed"}) {
            auto& list=by_seed[kind];
            auto& now=kind=="primary"?tree_splits:small;
            for (auto& [name,other]:list) compare_sets(now,other,id+"-"+kind,name);
            list.emplace_back(id+"-"+kind,std::move(now));
        }
    }
    std::cerr<<"PASS repeated outputs, seeds, scores, deltas, reference leaf sets and collapsed subset\n";
}
} // namespace
int main(int argc,char** argv) try {
    require(argc==6 || argc==7,"usage: benchmark INPUT.fa fast.bestTree DELPHY MY-LINEAGE OUT [PRE_OPT_BINARY]");
    fs::path input=argv[1], fast=argv[2], baseline=argv[3], product=argv[4], out=argv[5];
    require(hash_file(input)==dataset && hash_file(fast)==fast_hash,"unexpected benchmark input or reference hash");
    fs::create_directories(out);
    std::vector<Record> records;
    for (int i=0;i<=3;++i) {
        std::vector<Job> jobs={{"upstream",baseline,1,i,main_seed},{"release",product,1,i,main_seed},
                              {"parallel4",product,4,i,main_seed}};
        if (argc==7) jobs.insert(jobs.begin()+1,Job{"before",argv[6],1,i,main_seed});
        if (i%2==0) std::reverse(jobs.begin(),jobs.end());
        for (auto& j:jobs) {records.push_back(trial(j,input,out)); report(records,out);}
    }
    for (int alt:{21261226,22261226})
        records.push_back(trial({"seed"+std::to_string(alt),product,1,1,alt},input,out));
    report(records,out);
    validate(records,input,fast,out);
    return 0;
} catch (const std::exception& e) {std::cerr<<"FAIL benchmark: "<<e.what()<<'\n';return 1;}
