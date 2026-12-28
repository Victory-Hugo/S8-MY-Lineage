#include "../tools/audit.hpp"
#include <random>
#include <filesystem>
#include <numeric>
using Cost = std::array<int,4>;
Cost dp(const Graph& g, int v, int parent, const std::vector<std::string>& rows, int j) {
    Cost out{};
    if (v < int(rows.size())) {
        for (int a=0;a<4;a++) out[a] = (rows[v][j]=='N' || rows[v][j]=="ACGT"[a]) ? 0 : 10000;
        return out;
    }
    for(auto c:g[v]) if(c!=parent){
        Cost child = dp(g,c,v,rows,j);
        for (int a=0;a<4;a++) {
            int add=10000;
            for (int b=0;b<4;b++) add=std::min(add,child[b]+(a!=b));
            out[a]+=add;
        }
    }
    return out;
}
Score dp_total(const Graph& g, const std::vector<std::string>& rows) {
    Score z=0;
    for(int j=0;j<int(rows[0].size());j++) {
        auto cost=dp(g,int(rows.size()),-1,rows,j);
        z+=*std::min_element(cost.begin(),cost.end());
    }
    return z;
}
int main(int argc, char **argv) try {
    namespace fs=std::filesystem;
    require(argc==3,"expected fixtures and scratch path");
    auto dir=fs::path(argv[2]);
    fs::create_directories(dir);
    std::ifstream input(fs::path(argv[1])/"tiny/quartets-625.tsv");
    std::string word;
    std::getline(input,word);
    int x,y,z,h,n=0;
    while(input>>word>>x>>y>>z>>h) {
        Alignment data;
        for (int i=0;i<4;i++) data.add(std::string(1,'A'+i), word.substr(i,1));
        auto tree=orient(data, {{4},{4},{5},{5},{0,1,5},{2,3,4}});
        int score=evaluate(data,tree);
        auto f=tree.post[0];
        require(score==x && score+f.delta1==y && score+f.delta2==z &&
                std::min(f.delta1,f.delta2)==h && f.lo==3 && f.hi==4,"quartet mismatch");
        n++;
    }
    require(n==625,"625 quartets expected");
    std::mt19937 rng(20261226);
    int tests=0, candidates=0;
    for(int k=0;k<200;k++){
        const int m=3+rng()%10;
        const int lengths[]={1,63,64,65,130,191,192,193};
        const int cols=lengths[k%8];
        std::vector<std::string> rows(m,std::string(cols,'N'));
        Alignment data;
        Graph g(m+1);
        auto link=[&](int u,int v){g[u].push_back(v);g[v].push_back(u);};
        auto cut=[&](int u,int v){std::erase(g[u],v);std::erase(g[v],u);};
        for(int i=0;i<m;i++) {
            for(auto& b:rows[i]) b="ACGTN"[rng()%5];
            data.add("leaf"+std::to_string(m-i),rows[i]);
            if(i<3) link(i,m);
            else {
                int v;
                do {v=rng()%g.size();} while(g[v].empty());
                int w=g[v][rng()%g[v].size()];
                cut(v,w);
                int t=g.size();g.emplace_back();
                link(v,t);link(w,t);link(i,t);
            }
        }
        auto tree=orient(data,g);
        auto actual=evaluate(data,tree);
        require(actual==dp_total(g,rows),"full score discrepancy");
        for(int j=0;j<m-3;j++) {
            auto f=tree.post[j];
            auto p=f.parent, b=f.sibling, q=f.node;
            for(int target:{f.left,f.right}) {
                auto trial=g;
                cut(p,b);cut(q,target);link(q,b);link(p,target);
                auto truth=dp_total(g,rows);
                require(truth-actual==(target==f.left?f.delta1:f.delta2),"NNI discrepancy");
                ++candidates;g.swap(trial);
            }
        }
        ++tests;
    }
    std::ofstream(dir/"check.nwk")<<"('C X'[one],(D:1,('B''2','A,1')n:0.2):4);\n";
    {
        gzFile gz=gzopen((dir/"check.fa.gz").c_str(),"wb");
        for (auto [name, s] : std::vector<std::pair<std::string,std::string>>{
                       {"C X","GA"},{"A,1","AA"},{"D","GG"},{"B'2","AG"}}) {
            std::string rep;for(int j=0;j<100000;j++)rep+=s;
            std::string seq=">"+name+"\r\n"+rep+"\r\n";
            gzwrite(gz,seq.data(),seq.size());
        }
        gzclose(gz);
    }
    auto d=read_alignment((dir/"check.fa.gz").c_str());
    auto t=orient(d,Newick((dir/"check.nwk").c_str()).parse(d));
    require(evaluate(d,t)==300000,"long rows mismatch");
    const auto header="edge_id\tlo\thi\tside_size\tdelta1\tdelta2\tgap_raw\n";
    std::ofstream(dir/"ok.tsv")<<header<<"E000001\t3\t4\t2\t0\t100000\t0\n";
    std::ofstream(dir/"wrong.tsv")<<header<<"E000001\t3\t4\t2\t100000\t0\t0\n";
    require(compare(t,(dir/"ok.tsv").c_str()).differences==0 &&
            compare(t,(dir/"wrong.tsv").c_str()).differences==2,"TSV check");
    std::cout<<"PASS quartets="<<n<<" trees="<<tests<<" full_Sankoff_NNI="<<candidates
             <<" long_rows=4x200000 quoted_labels=ok TSV=ok\n";
    return 0;
} catch(std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
