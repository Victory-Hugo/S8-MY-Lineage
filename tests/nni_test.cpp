#include "oracle.hpp"
#include <bit>
#include <sstream>
using namespace oracle;
namespace {
void quartets(const fs::path& path) {
    std::ifstream f(path/"quartets-625.tsv");
    std::string line;
    std::getline(f,line);
    int n=0;
    while (std::getline(f,line)) {
        std::istringstream in(line);
        std::string calls;
        int s0,s1,s2,gap;
        require(bool(in>>calls>>s0>>s1>>s2>>gap),"quartet table");
        Matrix m;
        for (char c:calls) m.emplace_back(1,c);
        auto d=encode(m);
        auto t=parse_newick("((A,B),C,D);",d);
        auto scan=examine(t,d,nullptr);
        auto& edge=scan.edges.at(0);
        require(scan.total==s0 && scan.total+edge.alternatives[0].delta==s1 &&
            scan.total+edge.alternatives[1].delta==s2 && edge.gap()==gap,"quartet "+calls);
        ++n;
    }
    require(n==625,"wrong quartet count");
    std::cout<<"PASS T01 individual quartets=625 scores=1875 gaps=625\n";
}
void tiny(const fs::path& dir) {
    for (auto [name,raw]:std::vector<std::pair<std::string,int>>{{"positive",1},{"tie",0},{"conflict",-1}}) {
        auto d=read_data(dir/(name+".fa"));
        auto t=read_tree(dir/"quartet.nwk",d);
        Constraint b(t,d,true);
        auto locked=optimize(t,d,&b);
        auto& e=locked.final.edges.at(0);
        require(e.gap()==raw && !e.gap(true),"quartet locked "+name);
        auto c=collapse(t,d,&b,locked.final);
        require(c.decisions[0].retained && c.decisions[0].protect==(raw<=0),"protection");
        auto free=optimize(t,d,nullptr);
        require(int(free.changes.size())==(raw<0) && free.final.total==sankoff(t,decode(d)),"quartet unlocked");
        require(collapse(t,d,nullptr,free.final).tree.inner_count()==(raw!=0),"quartet collapse");
    }
    auto d=read_data(dir/"constant.fa");
    auto t=read_tree(dir/"chain.nwk",d);
    Constraint b(read_tree(dir/"quartet.nwk",d),d,true);
    auto s=examine(t,d,&b);
    auto c=collapse(t,d,&b,s);
    require(project(t,b).counts.at(0)==3 && c.tree.inner_count()==1 && c.decisions[0].protect &&
            b.legal(t) && project(c.tree,b).lost==0 && project(read_tree(dir/"drop-all.nwk",d),b).lost==1,"chain");
    require(collapse(t,d,nullptr,examine(t,d,nullptr)).tree.inner_count()==0,"constant collapse");
    std::cout<<"PASS T02/T03/T06 AB +1/0/-1, blocked vs legal, repeated projection 3 -> 1, free constant -> 0\n";
}
void random_cases() {
    int n_binary=0,n_high=0,pruned=0,neg=0,commits=0;
    for (int seed=0;seed<320;++seed) try {
        Random test(seed);
        auto& d=test.data;
        auto& t=test.start;
        Constraint constraint(test.old,d,test.exact);
        require(score(test.old,d)==sankoff(test.old,test.matrix),"partial score");
        projection(t,constraint);
        require(constraint.legal(t),"initial state");
        for (const Constraint* b:std::array<const Constraint*,2>{nullptr,&constraint}) {
            Tree state=t;
            Score before=sankoff(state,test.matrix);
            auto scan=examine(state,d,b);
            require(scan.total==before && scan.total==score(state,d),"initial MP");
            for (auto& e:scan.edges) {
                std::set<Splits> distinct;
                const bool binary=t.adj[e.u].size()==3 && t.adj[e.v].size()==3;
                auto count=binary?2:(t.adj[e.u].size()-1)*(t.adj[e.v].size()-1);
                require(e.alternatives.size()==count,"NNI neighbourhood");
                for (auto a:e.alternatives) {
                    Tree trial=t;
                    trial.swap_branches(e.u,e.v,a.x,a.y);
                    require(distinct.insert(splits(trial)).second,"duplicate NNI");
                    auto value=sankoff(trial,test.matrix);
                    require(value==before+a.delta,"NNI score");
                    require(a.legal==(!b || legal(trial,*b)),"NNI legality");
                    if (b) { projection(trial,*b); ++pruned; }
                    if (binary) ++n_binary; else ++n_high;
                    if (a.legal && a.delta<0) ++neg;
                    auto previous=trial.version;
                    trial.swap_branches(e.u,e.v,a.y,a.x);
                    require(trial.adj==t.adj && trial.version>previous && score(trial,d)==before,"rollback");
                }
            }
            auto done=optimize(state,d,b);
            require(done.final.total==sankoff(state,test.matrix) && !done.final.negative(true),"final MP");
            for (auto& m:done.changes) {
                require(m.before==before && m.after<m.before,"step sequence");
                before=m.after;
                ++commits;
            }
            auto compressed=collapse(state,d,b,done.final);
            if (b) {
                auto small=prune(compressed.tree,b->old), required=splits(b->old);
                require(std::includes(small.begin(),small.end(),required.begin(),required.end()) &&
                     (!b->exact || small==required),"contraction");
            }
            auto round=parse_newick(newick(state,d,seed%state.n),d);
            require(splits(round)==splits(state) && score(round,d)==done.final.total,"outgroup");
            require(newick(round,d)==newick(state,d),"canonical order");
        }
    } catch (const std::exception& e) {
        throw std::runtime_error("seed "+std::to_string(91823+seed)+" "+e.what());
    }
    require(n_high>0 && neg>0 && commits>0,"insufficient coverage");
    std::cout<<"PASS T07/T08 seeds=320 binary_candidates="<<n_binary<<" high_degree_candidates="<<n_high
             <<" direct_projections="<<pruned<<" legal_negative="<<neg<<" commits="<<commits<<'\n';
}
void fixed_polytomies() {
    Matrix m{"A","A","A","C","C","C","C","A"};
    auto d=encode(m);
    auto t=parse_newick("((A,B,C,D),(E,F,G,H));",d);
    Constraint b(t,d,true);
    auto s=examine(t,d,&b);
    const auto& e=s.edges.at(0);
    require(s.edges.size()==1 && e.alternatives.size()==16 && e.n_legal()==0 &&
            !e.gap(true) && e.gap()==-2 && s.negative(false)>0,"fixed polytomy evidence");
    for (const auto& swap:e.alternatives) {
        Tree trial=t;
        trial.swap_branches(e.u,e.v,swap.x,swap.y);
        require(!b.legal(trial) && s.total+swap.delta==sankoff(trial,m),"fixed swap score or legality");
    }
    std::cout<<"PASS adjacent locked polytomies, 16 forbidden but fully scored alternatives\n";
}
void blocks() {
    std::mt19937 rng(41);
    Matrix m(9);
    for (auto& row:m) for (int j=0;j<15470;++j) row+="ACGTN"[rng()%5];
    auto d=encode(m);
    auto t=parse_newick("(A,(B,(G,H)),(C,(D,(E,I)),F));",d);
    auto s=examine(t,d,nullptr,1),p=examine(t,d,nullptr,4);
    require(s.total==p.total && s.total==sankoff(t,m),"block total");
    for (int i=0;i<int(s.edges.size());++i) {
        auto& e=s.edges[i];
        for (int j=0;j<int(e.alternatives.size());++j) {
            auto a=e.alternatives[j];
            Tree trial=t;
            trial.swap_branches(e.u,e.v,a.x,a.y);
            require(p.edges[i].alternatives[j].delta==a.delta && s.total+a.delta==sankoff(trial,m),"blocked NNI");
        }
    }
    std::cout<<"PASS multiblock real degrees 15470 columns, threads=1,4\n";
}
} // namespace
int main(int argc,char** argv) try {
    require(argc==3,"expected fixtures and scratch path");
    auto dir=fs::path(argv[1])/"tiny";
    quartets(dir); tiny(dir); random_cases(); fixed_polytomies(); blocks();
    return 0;
} catch (const std::exception& e) { std::cerr<<e.what()<<'\n'; return 1; }
