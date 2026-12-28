#include "oracle.hpp"
#include "../src/evidence.hpp"
#include "mylineage/run.hpp"
using namespace oracle;
namespace {
void verify(const Tree& tree,const Matrix& matrix) {
    auto data=encode(matrix);
    auto scan=examine(tree,data,nullptr);
    std::map<Edge,Edge> votes;
    std::set<Edge> calls;
    auto result=detail::trace_columns(tree,data,scan,[&](int k,int s,int x,int y){
        require(votes.emplace(Edge{k,s},Edge{x,y}).second && (x||y),"duplicate or neutral event");
    },[&](int x,int s){require(calls.emplace(x,s).second,"duplicate terminal event");});
    std::vector<int> totals(tree.n);
    for (int s=0;s<int(matrix[0].size());++s) {
        Matrix col;
        std::set<char> alleles;
        for (auto& seq:matrix) {
            col.push_back(seq.substr(s,1));
            if (seq[s]!='N') alleles.insert(seq[s]);
        }
        auto mp=sankoff(tree,col);
        require(result.steps.at(s)==mp,"absolute site MP");
        for (int x=0;x<tree.n;++x) {
            Matrix masked=col;
            masked[x]="N";
            bool hit=mp>std::max(0,int(alleles.size())-1) && sankoff(tree,masked)<mp;
            require(hit==calls.contains({x,s}),"masking one tip");
            totals[x]+=hit;
        }
        for (int k=0;k<int(scan.edges.size());++k) {
            auto& e=scan.edges[k];
            if (tree.adj[e.u].size()!=3 || tree.adj[e.v].size()!=3) continue;
            auto delta=[&](int which) {
                Tree alt=tree;
                auto a=e.alternatives.at(which);
                alt.swap_branches(e.u,e.v,a.x,a.y);
                return int(sankoff(alt,col)-mp);
            };
            require(votes[{k,s}]==Edge{delta(0),delta(1)},"NNI vote");
        }
    }
    require(totals==result.terminal_repeats,"sample totals");
}
std::string load(const fs::path& path) {
    std::ifstream f(path);
    require(bool(f),"missing "+path.string());
    return {std::istreambuf_iterator<char>(f),{}};
}
void integration(fs::path dir) {
    fs::create_directories(dir);
    dir/=std::to_string(Clock::now().time_since_epoch().count());
    require(fs::create_directory(dir),"test workspace");
    Options o;
    o.input=dir/"trial.fa"; o.output=dir/"baseline"; o.quiet=true;
    std::ofstream(o.input)<<">A\nAAAAN\n>B\nAAACN\n>C\nCCCAN\n>D\nCCCCN\n";
    run(o);
    o.groups=dir/"labels.tsv";
    std::ofstream(o.groups)<<"group\tsample\trole\nleft\tA\tmember\nleft\tB\tmember\nother\tA\tmember\nother\tC\tmember\n";
    o.output=dir/"output"; o.diagnostics=true; // groups alone requests evidence
    run(o);
    for (auto name:{"primary.nwk","collapsed.nwk","edges.tsv","samples.tsv"})
        require(load(o.output/name)==load(dir/"baseline"/name),"diagnosis affects tree or baseline");
    auto dir2=o.output/"evidence";
    auto fit=load(dir2/"groups.tsv");
    require(fit.find("left\t2\t2\t0\tmatch")!=fit.npos && fit.find("other\t2\t2\t0\tconflict")!=fit.npos,"group state");
    require(load(dir2/"group_sites.tsv").find("other\t4\t4\tmatch")!=fit.npos,"group SNP");
    require(load(dir2/"sites.tsv").find("no_calls")!=fit.npos,"missing column");
    require(load(dir2/"branches.tsv").find("stable_single_deletion")!=fit.npos,"robustness");
    require(load(dir2/"samples.tsv").find("group_mismatch\n")==fit.npos,"ambiguous placement flagged");
    for (auto row:{"left\tA\tmember","left\tZ\tmember","left\tC\tinvalid","left\tD\tignore"}) {
        o.output=dir/"invalid";
        std::ofstream(o.groups)<<"group\tsample\trole\nleft\tA\tmember\nleft\tB\tmember\n"<<row<<"\n";
        bool failed=false;
        try { run(o); } catch(const Error& e) { failed=e.code==2; }
        require(failed && !fs::exists(o.output),"invalid group publication");
    }
    o.audit_tree=dir/"fixed.nwk"; o.diagnostics=false;
    std::ofstream(o.audit_tree)<<"((A,C),B,D);\n";
    o.output=dir/"fixed";
    o.groups.clear();
    run(o);
    require(load(o.output/"evidence/branches.tsv").find("\tconflict\t")!=fit.npos,"audit must preserve negative NNI");
    require(load(o.output/"edges.tsv").find("\t-2\t")!=fit.npos,"audit optimized supplied split");
    require(!fs::exists(o.output/"evidence/groups.tsv"),"unrequested groups");
    o.input=dir/"scaffold.vcf"; o.output=dir/"vcf"; o.threads=3;
    std::ofstream(o.input)<<"##fileformat=VCFv4.3\n##contig=<ID=scaffold9>\n"
          "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
          "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\tD\tE\n"
          "scaffold9\t141\t.\tC\tA\t.\tPASS\t.\tGT\t1\t1\t0\t0\t.\n"
          "scaffold9\t150\t.\tC\tA,G,T\t.\tPASS\t.\tGT\t1\t0\t2\t3\t.\n"
          "scaffold9\t788\t.\tC\tA\t.\tPASS\t.\tGT\t0\t0\t1\t1\t0\n";
    std::ofstream(o.audit_tree)<<"((A,B),(C,D),E);\n";
    o.groups=dir/"groups.tsv";
    std::ofstream(o.groups)<<"group\tsample\trole\ntrial\tA\tmember\ntrial\tC\tmember\ntrial\tE\tignore\n";
    run(o);
    auto reports=o.output/"evidence";
    require(load(reports/"sites.tsv").find("2\t150\tC,A,G,T\t1,1,1,1\t1")!=fit.npos,"multiallelic counts");
    require(load(reports/"group_sites.tsv").find("trial\t1\t141\tcrossing\t1,1,0,0\t1,1,0,0\t0\t0")!=fit.npos,"VCF group counts");
    require(load(reports/"samples.tsv").find("A\t1\t3\t0\t0.000000\t1\t")!=fit.npos,"private consensus");
    require(load(reports/"samples.tsv").find("high_missing")!=fit.npos,"sample QC");
    std::ofstream(o.audit_tree)<<"(A,B,C,D,E);\n";
    o.output=dir/"star";
    run(o);
    require(load(o.output/"evidence/groups.tsv").find("unresolved")!=fit.npos,"star tree");
    // Ignoring E turns DE into a terminal side. It must not beat the
    // two tied orientations of the only remaining internal split.
    o.input=dir/"projection.fa";
    std::ofstream(o.input)<<">A\nCA\n>B\nCA\n>C\nAA\n>D\nAC\n>E\nAC\n";
    std::ofstream(o.audit_tree)<<"((A,B),C,(D,E));\n";
    o.output=dir/"projected";
    run(o);
    require(load(o.output/"evidence/groups.tsv").find("\t2\t2\tconflict\t0\t1\n")!=fit.npos,
            "projected pendant edge counted as internal");
    require(load(o.output/"evidence/samples.tsv").find("group_mismatch\n")==fit.npos,
            "spurious mismatch at tied sides");

    // Two edges projecting to the same AB side identify the same missing C.
    std::ofstream(o.input)<<">A\nCAA\n>B\nCAA\n>C\nACC\n>D\nACC\n>E\nAAA\n>F\nACC\n>G\nACA\n>H\nACA\n";
    std::ofstream(o.audit_tree)<<"((A,B),E,((C,D,F),(G,H)));\n";
    std::ofstream(o.groups)<<"group\tsample\trole\ng\tA\tmember\ng\tB\tmember\ng\tC\tmember\ng\tE\tignore\n";
    o.output=dir/"same";
    run(o);
    require(load(o.output/"evidence/groups.tsv").find("\t2\t1\tconflict\t0\t1\n")!=fit.npos,
            "equivalent sides treated as ambiguous");
    require(load(o.output/"evidence/samples.tsv").find("C\t3\t3\t0\t0.000000\t0\t0\t0\t1\tgroup_mismatch")!=fit.npos,
            "unique projected mismatch lost");

    o.output=dir/"badname";
    for (std::string name:{"   ","\xff","x\x1b"}) {
        std::ofstream(o.groups)<<"group\tsample\trole\n"<<name<<"\tA\tmember\n"<<name<<"\tB\tmember\n";
        bool failed=false;
        try { run(o); } catch(const Error& e) { failed=e.code==2; }
        require(failed && !fs::exists(o.output),"invalid group name accepted");
    }
    o.groups.clear();
    o.backbone=o.audit_tree;
    bool rejected=false;
    try { run(o); } catch(const Error& e) { rejected=e.code==2; }
    require(rejected && !fs::exists(o.output),"conflicting API options accepted");
    o.backbone.clear();

    // Masking I lowers MP but also removes the only T, leaving excess intact.
    std::ofstream(o.input)<<">A\nAAAA\n>B\nAAAA\n>C\nGGGA\n>D\nGGGA\n>E\nAAAA\n>F\nAAAA\n>G\nGGGA\n>H\nGGGA\n>I\nTTTA\n";
    std::ofstream(o.audit_tree)<<"(((A,B),(C,D)),((E,F),(G,H)),I);\n";
    o.output=dir/"private";
    run(o);
    require(load(o.output/"evidence/samples.tsv").find("I\t9\t4\t0\t0.000000\t3\t3\t0\t0\tprivate_outlier\n")!=fit.npos,
            "private call incorrectly attributed to excess");
    require(load(o.output/"evidence/sample_sites.tsv").find("9\t1\t1\tT\t0\n")!=fit.npos,"private site trace");
    require(load(dir2/"sample_sites.tsv").find("1\t4\t4\tA\t1\n")!=fit.npos,"non-private excess trace");
    fs::remove_all(dir);
}
}
int main(int argc,char** argv) try {
    require(argc==3,"fixture paths");
    Matrix all(4);
    for (int j=0;j<625;++j) {
        int i=j;
        for (auto& seq:all) { seq+="ACGTN"[i%5]; i/=5; }
    }
    verify(parse_newick("((A,B),C,D);",encode(all)),all);
    for (int i=0;i<120;++i) {
        Random task(i);
        verify(task.start,task.matrix);
    }
    integration(argv[2]);
    std::cout<<"PASS exhaustive quartet, randomized Sankoff, terminal masking and group reports\n";
} catch (const std::exception& e) { std::cerr<<e.what()<<'\n'; return 1; }
