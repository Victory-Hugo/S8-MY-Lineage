#include "../src/regions.hpp"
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
void compare_batches(const Tree& t,const Data& d,const Constraint* b,const Scan& explicit_scan) {
    // Tiny batches split a single neighborhood and can also contain
    // representatives from two consecutive polytomies.
    auto scan=examine(t,d,b,1,nullptr,0,3);
    require(scan.total==explicit_scan.total && scan.edges.size()==explicit_scan.edges.size() &&
            scan.negative(false)==explicit_scan.negative(false) &&
            scan.negative(true)==explicit_scan.negative(true),"batched neighborhood totals");
    for (std::size_t i=0;i<scan.edges.size();++i) {
        const auto& e=scan.edges[i];
        const auto& ref=explicit_scan.edges[i];
        require(e.n_alt()==Score(ref.alternatives.size()) && e.n_legal()==ref.n_legal() &&
                e.gap()==ref.gap() && e.gap(true)==ref.gap(true),"batched polytomy evidence");
        auto best=e.best_legal();
        int first=-1;
        for (int j=0;j<int(ref.alternatives.size());++j)
            if (ref.alternatives[j].legal && (first<0 || ref.alternatives[j].delta<ref.alternatives[first].delta))
                first=j;
        require(bool(best)==(first>=0),"batched legal move missing");
        if (best) {
            const auto& a=ref.alternatives[first];
            require(best->first==first && best->second.x==a.x && best->second.y==a.y &&
                    best->second.delta==a.delta,"batched canonical tie break");
        }
    }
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
            if (!state.binary()) compare_batches(state,d,b,scan);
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
    compare_batches(t,d,&b,s);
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
void wide_polytomies() {
    // The score on the two-star tree is 2q+1 for q minority calls
    // per side. Exactly q*q swaps remove two changes. With all tips
    // old, every swap is forbidden but still contributes raw evidence.
    constexpr int n=10000,q=n/8;
    Tree t(n);
    int u=t.node(),v=t.node();
    t.link(u,v);
    Matrix matrix(n,"A");
    for (int i=0;i<n;++i) {
        t.link(i,i<n/2?u:v);
        if ((i<n/2)!=(i%4==0)) matrix[i]="G";
    }
    auto d=encode(matrix);
    Constraint locked(t,d,true);
    auto scan=examine(t,d,&locked,4);
    const auto& e=scan.edges.at(0);
    require(scan.edges.size()==1 && scan.total==2*q+1 && e.summary && e.alternatives.empty() &&
            e.n_alt()==Score(n/2)*(n/2) && e.n_legal()==0 && e.gap()==-2 && !e.gap(true) &&
            scan.negative(false)==Score(q)*q && !scan.negative(true),"wide exact multiplicity");
    auto unlocked=examine(t,d,nullptr);
    auto best=unlocked.edges.at(0).best_legal();
    require(best && best->second.delta==-2 && unlocked.negative(true)==Score(q)*q &&
            unlocked.edges[0].n_legal()==e.n_alt(),"wide legal swap counts");
    // Leave only one improving exchange and check the original ordinal.
    for (int i=1;i<n;++i) if (i!=n/2) matrix[i]=i<n/2?"G":"A";
    d=encode(matrix);
    auto only=examine(t,d,nullptr).edges[0].best_legal();
    auto done=optimize(t,d,nullptr);
    require(only && done.changes.size()==1 && done.changes.front().alternative==only->first &&
            done.final.total==1 && !done.final.negative(true),"wide optimal swap sequence");
    std::cout<<"PASS 25,000,000 swaps, multiplicities and exact raw/legal evidence\n";
}
void mixed_polytomies() {
    constexpr int n=18;
    Matrix m(n);
    std::mt19937 rng(882);
    for (int i=0;i<131;++i) for (auto& row:m) row+="ACGTN"[rng()%5];
    auto d=encode(m);
    Tree old(n);
    int u=old.node(),v=old.node();
    old.link(u,v);
    // The canonical display anchor is new. Both central endpoints have
    // several old arms and the old central split has repeated projections.
    for (int x=3;x<n;++x) old.link(x,x<=9?u:v);
    Constraint b(old,d,true);
    for (int k=0;k<2;++k) {
        Tree t=old;
        t.insert(0,3,u);
        t.insert(1,k?u:10,v);
        t.insert(2,k?4:7,u);
        auto scan=examine(t,d,&b);
        compare_batches(t,d,&b,scan);
        int allowed=0,blocked=0;
        for (auto& e:scan.edges) for (auto& a:e.alternatives) {
            Tree trial=t;
            trial.swap_branches(e.u,e.v,a.x,a.y);
            require(legal(trial,b)==a.legal && sankoff(trial,m)==scan.total+a.delta,
                    "mixed adjacent polytomy vote or projection");
            a.legal?++allowed:++blocked;
        }
        require(allowed>0 && blocked>0,"mixed polytomy coverage");
    }
    std::cout<<"PASS mixed high-degree arms, new anchor and repeated old split\n";
}
void mixed_alphabets() {
    std::mt19937 rng(946);
    Matrix m(10);
    for (int j=0;j<2207;++j) for (int i=0;i<10;++i) {
        char base=j%7?"AG"[rng()%2]:"ACGT"[rng()%4];
        if (j%3==1 && j%7) base=base=='A'?'T':'C';
        m[i]+=rng()%8 ? base:'N';
    }
    auto d=encode(m);
    auto t=parse_newick("((A,B,C,D),(E,(F,G),H,(I,J)));",d);
    auto one=examine(t,d,nullptr,1),many=examine(t,d,nullptr,4);
    require(one.total==sankoff(t,m) && one.total==many.total,"mixed alphabet total");
    for (int i=0;i<int(one.edges.size());++i) {
        auto& e=one.edges[i];
        for (int j=0;j<int(e.alternatives.size());++j) {
            auto& a=e.alternatives[j];
            auto candidate=t;
            candidate.swap_branches(e.u,e.v,a.x,a.y);
            require(a.delta==many.edges[i].alternatives[j].delta &&
                    one.total+a.delta==sankoff(candidate,m),"binary and four-state partitioning");
        }
    }
    std::cout<<"PASS mixed binary and full-alphabet slabs, missing calls and polytomies\n";
}
void private_guides() {
    std::mt19937 random(7916);
    int multiple=0;
    for (int i=0;i<80;++i) {
        int n=8+int(random()%20);
        Matrix m(n);
        for (auto& row:m) for (int col=0;col<32;++col) row+="ACGTN"[random()%5];
        auto d=encode(m);
        Tree t(n);
        int center=t.node();
        for (int v=0;v<3;++v) t.link(center,v);
        for (int v=3;v<n;++v) {
            auto list=edges(t);
            auto [a,b]=list[random()%list.size()];
            t.insert(v,a,b);
        }
        auto before=examine(t,d,nullptr);
        multiple+=before.negative(true)>1;
        auto expected=before.total;
        for (auto& e:before.edges)
            for (auto& a:e.alternatives) expected=std::min(expected,before.total+a.delta);
        auto ready=detail::polish(t,d);
        require(ready.total<=expected && !ready.negative(true) && ready.version==t.version &&
                sankoff(t,m)==ready.total,"multi-exchange guide result");
    }
    require(multiple>=60,"insufficient simultaneous NNI coverage");
    std::cout<<"PASS 80 private guides with disjoint exchanges and complete rescoring\n";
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
    quartets(dir); tiny(dir); random_cases(); fixed_polytomies(); wide_polytomies();
    mixed_polytomies(); mixed_alphabets(); blocks(); private_guides();
    return 0;
} catch (const std::exception& e) { std::cerr<<e.what()<<'\n'; return 1; }
