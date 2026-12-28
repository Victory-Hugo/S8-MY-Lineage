// Stepwise insertion and split-preserving sparse SPR against brute force.
// Every candidate edge is realized in a private copy and rescored by the
// independent Sankoff oracle.
#include "oracle.hpp"
using namespace oracle;
namespace {
struct Tally {
    std::int64_t steps{},edges{},missed{},excess{},worst{},bounded_missed{},ties{},cutoffs{};
    void print(const std::string& name) const {
        std::cout<<"PASS "<<name<<" insertions="<<steps<<" edges="<<edges<<" nonoptimal="<<missed
                 <<" excess="<<excess<<" worst="<<worst<<" improved_by_full_scan="<<bounded_missed
                 <<" cutoffs="<<cutoffs<<" tied="<<ties<<'\n';
    }
};
std::vector<int> missing(const Tree& t) {
    std::vector<int> ids;
    for (int i=0;i<t.n;++i) if (!t.active(i)) ids.push_back(i);
    return ids;
}
void number_groups(Data& d) {
    std::vector<int> first;
    for (int i=0;i<d.n();++i) {
        int j=0;
        while (j<int(first.size()) && !(d.tips[first[j]]==d.tips[i])) ++j;
        if (j==int(first.size())) first.push_back(i);
        d.samples[i].group=j+1;
    }
    d.n_haplotypes=int(first.size());
}
// Follow one build. All edges of each intermediate tree are inserted for real.
Tree follow(const Tree& start,const Data& d,const Matrix& m,int anchor,detail::InsertPlan plan,
            std::uint32_t seed,Tally& tally) {
    std::size_t step=0;
    // Mutations carried by the evolving tree. It never undercounts MP.
    Score carried=sankoff(start,m);
    plan.observer=[&](const Tree& t,const detail::Insertion& x) {
        require(x.tip==plan.order.at(step++) && !t.active(x.tip),"insertion order");
        const auto before=sankoff(t,m);
        std::vector<Score> costs;
        auto all=edges(t);
        auto quick=detail::attachment_scores(t,d,x.tip,anchor,all,1);
        int chosen=-1;
        for (std::size_t i=0;i<all.size();++i) {
            Tree trial=t;
            trial.insert(x.tip,all[i].first,all[i].second);
            costs.push_back(sankoff(trial,m));
            require(costs.back()==quick[i],"attachment score differs from a real insertion");
            if (all[i]==ordered(x.u,x.v)) chosen=int(i);
        }
        require(chosen>=0,"chosen edge absent");
        const auto best=*std::min_element(costs.begin(),costs.end());
        carried+=x.cost;
        require(costs[chosen]<=carried && x.cost<=x.bounded_cost,"carried mutations undercount MP");
        ++tally.steps;
        tally.edges+=std::ssize(all);
        tally.missed+=costs[chosen]>best;
        tally.excess+=costs[chosen]-best;
        tally.worst=std::max(tally.worst,costs[chosen]-best);
        tally.bounded_missed+=x.cost<x.bounded_cost;
        tally.cutoffs+=x.cutoff;
        tally.ties+=std::count(costs.begin(),costs.end(),best)>1;
        // An identical active tip offers a free pendant edge.
        for (int i=0;i<t.n;++i) if (t.active(i) && d.samples[i].group &&
                                     d.samples[i].group==d.samples[x.tip].group) {
            require(costs[chosen]==best && best==before && x.cost==0,"duplicate was not placed at zero cost");
            break;
        }
    };
    auto result=detail::insert_tips(start,d,anchor,plan,seed);
    require(step==plan.order.size(),"observer missed an insertion");
    return result;
}
void insertions() {
    Tally narrow,full;
    int refined=0,strict=0;
    for (int seed=0;seed<400;++seed) try {
        Random task(seed);
        number_groups(task.data);
        const auto& d=task.data;
        auto base=refine_tree(task.old,d);
        Constraint b(task.old,d,false);
        auto order=missing(base);
        std::mt19937 rng(seed);
        std::shuffle(order.begin(),order.end(),rng);
        for (bool exhaustive:{false,true}) {
            detail::InsertPlan plan;
            plan.order=order;
            plan.exhaustive=exhaustive;
            auto t=follow(base,d,task.matrix,b.anchor,plan,seed,exhaustive?full:narrow);
            require(legal(t,b),"insertion lost an old split");
            if (task.old.binary()) {
                require(legal(t,Constraint(task.old,d,true)),"binary exact insertion added an old split");
                ++strict;
            } else ++refined;
        }
        // Exact all-edge insertion on the same starter always takes a minimum.
        auto t=base;
        auto order_scores=detail::insert_exact(t,d,b.anchor,order,seed,1);
        require(legal(t,b) && sankoff(t,task.matrix)==(order.empty()?sankoff(base,task.matrix):order_scores.back()),
                "exact insertion score");
    } catch (const std::exception& e) { throw std::runtime_error("seed="+std::to_string(seed)+" "+e.what()); }
    narrow.print("bounded search");
    full.print("full scan");
    require(refined && strict && full.ties && full.steps==narrow.steps,"insertion coverage");
}
// Named observations: duplicates, gap-only differences, no data at all,
// repeated and reverse mutations, and a best edge far from the start.
void special() {
    const std::string blank(24,'A');
    auto with=[&](std::initializer_list<std::pair<int,char>> changes) {
        auto s=blank;
        for (auto [i,c]:changes) s[i]=c;
        return s;
    };
    Matrix m={
        with({}),with({{0,'G'}}),with({{0,'G'},{1,'C'}}),with({{0,'G'},{1,'C'},{2,'T'}}),
        with({{3,'G'},{4,'G'},{5,'G'}}),with({{3,'G'},{4,'G'},{5,'G'},{6,'C'}}),
        with({{0,'G'},{1,'C'},{2,'T'}}),                       // same as 3
        with({{0,'G'},{1,'C'},{2,'T'},{9,'N'},{10,'N'}}),       // only gaps differ
        std::string(24,'N'),                                   // never called
        with({{3,'G'},{4,'G'},{5,'G'},{6,'C'},{0,'G'}}),        // site 0 changes again
        with({{1,'C'},{2,'T'}}),                               // site 0 reverted
        with({{3,'G'},{4,'G'},{5,'G'},{6,'C'},{7,'C'},{8,'C'}}) // far side of the tree
    };
    auto d=encode(m);
    number_groups(d);
    require(d.samples[6].group==d.samples[3].group && d.samples[7].group!=d.samples[3].group,"group setup");
    Tree old(d.n());
    int previous=old.node();
    old.link(previous,0); old.link(previous,1);
    for (int x:{2,3,4}) {
        int joint=old.node();
        old.link(previous,joint); old.link(joint,x);
        previous=joint;
    }
    int last=old.node();
    old.link(previous,last); old.link(last,5); old.link(last,9);
    old.validate(false);
    Constraint fixed(old,d,true);
    Tally tally;
    auto order=missing(old);
    do {
        detail::InsertPlan plan;
        plan.order=order;
        auto t=follow(old,d,m,fixed.anchor,plan,7,tally);
        require(legal(t,fixed),"special case projection");
        require(t.validate()==d.n(),"every ID stays a separate leaf");
    } while (std::next_permutation(order.begin(),order.end()));
    tally.print("special sequences");
}
// Smallest known case of the stopping rule missing the best edge. Five sites
// change and change back between the start (A, B) and the relatives of the new
// tip (F, G), so every path to them first gets worse by more than two.
void valley() {
    Matrix m(8,std::string(2000,'A'));
    for (int i:{2,3,4}) for (int s=0;s<5;++s) m[i][s]='G';
    for (int i:{5,6,7}) m[i][10]='C';
    m[7][11]='T';
    auto d=encode(m);
    auto old=parse_newick("(A,B,(C,(D,(E,(F,G)))));",d);
    Constraint b(old,d,true);
    std::map<double,int> costs;
    for (double scale:{1.0,6.0,0.0}) {
        detail::InsertPlan plan;
        plan.order={7};
        plan.exhaustive=scale==0;
        plan.scale=scale==0?1:scale;
        plan.trace=[&](const detail::Insertion& x) { costs[scale]=x.cost; };
        auto t=detail::insert_tips(old,d,b.anchor,plan,1);
        require(legal(t,b) && sankoff(t,m)==sankoff(old,m)+costs[scale],"valley score");
    }
    require(costs[1]==2 && costs[6]==1 && costs[0]==1,"stopping rule regression case");
    auto before=constrained(d,b,1,1),after=constrained(d,b,1,1,nullptr,Placement::wide);
    require(before.initial==after.pre_spr+1,"wide mode did not repair the missed placement");
    std::cout<<"PASS stopping rule: cost 2 at threshold 1, cost 1 at threshold 6 and on all edges\n";
}
void rearrangements() {
    std::int64_t moved=0,with_old=0,attempts=0,gained=0,left=0,trees=0;
    for (int seed=0;seed<1200;++seed) try {
        Random task(seed);
        if (task.data.n()<5) continue;
        const bool exact=task.old.binary() && seed%2;
        Constraint b(task.old,task.data,exact);
        // Random attachment gives poor starting trees with many legal moves.
        auto t=task.start.binary()?task.start:refine_tree(task.old,task.data);
        if (!task.start.binary()) for (int x:missing(t)) {
            auto all=edges(t);
            auto [u,v]=all[std::size_t(x*7+seed)%all.size()];
            t.insert(x,u,v);
        }
        const auto before=sankoff(t,task.matrix);
        auto r=detail::sparse_spr(t,task.data,b,seed,100000,1,nullptr,100);
        const auto after=sankoff(t,task.matrix);
        require(legal(t,b),"sparse SPR changed a required split");
        require(r.before==before && r.after==after && after<=before && r.converged,"sparse SPR score");
        moved+=r.accepted; with_old+=r.accepted_with_old; attempts+=r.attempts;
        gained+=before-after; ++trees;
        for (int p=t.n;p<t.size();++p) for (int x:t.adj[p]) {
            auto row=regrafts(t,task.data,b,x,p);
            if (row.best>=0 && *row.choices[row.best].value<after) { ++left; p=t.size(); break; }
        }
    } catch (const std::exception& e) { throw std::runtime_error("seed="+std::to_string(seed)+" "+e.what()); }
    require(moved && with_old,"sparse SPR coverage");
    std::cout<<"PASS sparse SPR trees="<<trees<<" attempts="<<attempts<<" moved="<<moved
             <<" moved_with_old="<<with_old<<" gain="<<gained
             <<" trees_with_a_remaining_exact_SPR_gain="<<left<<'\n';
}
// Larger mixed trees with polytomies, long chains that repeat one old split and
// many illegal moves. Debug builds also compare the split flags after each move.
void large_trees() {
#ifdef NDEBUG
    constexpr int count=20000;
#else
    constexpr int count=400;
#endif
    std::int64_t with_old=0;
    // These four once lost a split through wrong flags behind a sibling edge.
    std::vector<int> seeds{2623,15591,18431,55786};
    for (int i=0;i<count;++i) seeds.push_back(i);
    for (int seed:seeds) try {
        std::mt19937 rng(seed);
        const int n=6+int(rng()%30),m=4+int(rng()%(n-4)),length=4+int(rng()%40);
        Matrix x(n);
        for (auto& row:x) for (int i=0;i<length;++i) row+="AAAAAGCTN"[rng()%9];
        auto d=encode(x);
        std::vector<int> ids(n);
        std::iota(ids.begin(),ids.end(),0);
        std::shuffle(ids.begin(),ids.end(),rng);
        auto place=[&](Tree& t,int leaf) {
            auto all=edges(t);
            auto [u,v]=all[rng()%all.size()];
            t.insert(leaf,u,v);
        };
        Tree old(n);
        int hub=old.node();
        for (int i=0;i<3;++i) old.link(ids[i],hub);
        for (int i=3;i<m;++i) {
            if (rng()%3==0) old.link(ids[i],n+int(rng()%(old.size()-n)));
            else place(old,ids[i]);
        }
        auto t=refine_tree(old,d);
        for (int i=m;i<n;++i) place(t,ids[i]);
        Constraint b(old,d,false);
        for (int k=0;k<3;++k) {
            auto r=detail::sparse_spr(t,d,b,seed+k,100000,1,nullptr,k?1:50); // checks the projection
            require(r.after<=r.before && r.after==score(t,d),"large tree score");
            with_old+=r.accepted_with_old;
        }
    } catch (const std::exception& e) { throw std::runtime_error("large seed="+std::to_string(seed)+" "+e.what()); }
    std::cout<<"PASS large mixed trees="<<seeds.size()<<" moved_with_old="<<with_old<<'\n';
}
} // namespace
int main() try {
    insertions(); special(); valley(); rearrangements(); large_trees();
    return 0;
} catch (const std::exception& e) { std::cerr<<"FAIL "<<e.what()<<'\n'; return 1; }
