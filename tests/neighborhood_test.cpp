#include "../src/neighborhood.hpp"
#include "../src/regions.hpp"
#include "oracle.hpp"

namespace {
using namespace oracle;
Tree start(int n) {
    Tree t(n);
    int hub=t.node();
    for (int v=0;v<3;++v) t.link(hub,v);
    return t;
}
// Independent enumeration by inserting the next labelled leaf on every
// existing edge. Scalar four-state Sankoff and explicit old-leaf pruning
// check both the optimum and the number of legal labeled topologies.
void enumerate() {
    int examined=0,accepted=0;
    for (int n=4;n<=8;++n) {
        std::mt19937 rng(61902+n);
        Matrix m(n);
        for (int s=0;s<14;++s) for (auto& row:m)
            row+=s%2?"ACNGT"[rng()%5]:"AGGANA"[rng()%6];
        auto d=encode(m);
        Tree old=start(n);
        if (n>=5) old.insert(3,1,n);
        if (n>=6) old.insert(4,0,n);
        Tree initial=old;
        for (int i=old.validate(false);i<n;++i) initial.insert(i,2,initial.adj[2][0]);
        Constraint exact(old,d,true);
        auto poly=start(n);
        if (n>=6) {
            poly.link(3,n);
            poly.insert(4,1,n);
        }
        Constraint flexible(poly,d,false);
        Tree refined=refine_tree(poly,d);
        for (int i=poly.validate(false);i<n;++i) refined.insert(i,2,refined.adj[2][0]);
        std::array<const Constraint*,3> rules{nullptr,&exact,&flexible};
        std::array<Score,3> expected{INT64_MAX,INT64_MAX,INT64_MAX};
        std::array<int,3> count{};
        auto visit=[&](auto&& self,const Tree& t,int next)->void {
            if (next<n) {
                for (auto [u,v]:edges(t)) {
                    Tree trial=t;
                    trial.insert(next,u,v);
                    self(self,trial,next+1);
                }
                return;
            }
            auto cost=sankoff(t,m);
            ++examined;
            for (int i=0;i<3;++i) if (!rules[i] || legal(t,*rules[i])) {
                expected[i]=std::min(expected[i],cost);
                ++count[i];
            }
        };
        visit(visit,start(n),3);
        for (int i=0;i<3;++i) {
            Tree t=i==2?refined:initial;
            auto scan=examine(t,d,rules[i]);
            NeighborhoodStats info;
            auto r=detail::reconnect(t,d,rules[i],scan,1,true,info);
            require(r.complete && info.topologies==count[0] && info.legal==count[i],
                    "exhaustive neighborhood count or old projection");
            require(r.value==expected[i] && r.candidate.has_value()==(expected[i]<scan.total),
                    "wrong exhaustive optimum or tie acceptance");
            if (r.candidate) {
                ++accepted;
                require(sankoff(*r.candidate,m)==r.value && (!rules[i] || legal(*r.candidate,*rules[i])),
                        "rebuilt neighborhood has different score or projection");
            }
        }
    }
    require(examined==11463 && accepted>0,"enumeration coverage");
    std::cout<<"PASS "<<examined<<" labeled tree topologies, exact and refine constraints\n";
}
void paths() {
    int checked=0;
    for (bool multi:{false,true}) {
        Matrix m{"GGA","AGA","GAG","AAG","GAA","AAA","AAA","AAA"};
        if (multi) m[2][0]=m[5][0]='C';
        auto d=encode(m);
        auto bound=detail::conflicts(d,{multi?4:3,1,1});
        require(bound.pairs.empty() && bound.paths.size()==2,"missed independent paths");
        auto visit=[&](auto&& self,const Tree& t,int next)->void {
            if (next<8) {
                for (auto [a,b]:edges(t)) {
                    Tree trial=t;
                    trial.insert(next,a,b);
                    self(self,trial,next+1);
                }
                return;
            }
            ++checked;
            require(sankoff(t,m)>=lower_bound(d)+bound.extra(),"disjoint path overestimate");
        };
        visit(visit,start(8),3);
        m[2][1]='N'; // cannot certify the second path outside the first pin
        auto partial=detail::conflicts(encode(m),{multi?4:3,1,1});
        require(partial.extra()<=1,"path bound imputed a missing call");
    }
    std::cout<<"PASS path certificates on "<<checked<<" trees including multi-state markers\n";
}
void boundaries() {
    int checked=0,moved=0,nonbinary=0;
    for (int trial=0;trial<96;++trial) {
        Random a(9+10*trial);
        Constraint b(a.old,a.data,a.exact);
        const auto& t=a.start;
        if (!t.binary()) ++nonbinary;
        auto scan=examine(t,a.data,&b);
        NeighborhoodStats stats;
        auto r=detail::reconnect(t,a.data,&b,scan,1,trial%4==0,stats);
        require(r.value<=scan.total && bool(r.candidate)==(r.value<scan.total),"non-improving move");
        checked+=stats.inspected;
        if (r.candidate) {
            ++moved;
            require(legal(*r.candidate,b) && sankoff(*r.candidate,a.matrix)==r.value,
                    "fixed boundary MP or old-leaf constraint");
        }
        if (trial==0) {
            auto copy=t;
            ++copy.version;
            bool rejected=false;
            try { detail::reconnect(copy,a.data,&b,scan,1,false,stats); }
            catch (const Error& e) { rejected=e.code==4; }
            require(rejected,"accepted stale neighborhood scores");
        }
    }
    require(checked>80 && moved>20 && nonbinary>0,"insufficient neighborhood stress");
    std::cout<<"PASS "<<checked<<" boundary neighborhoods with "<<moved<<" improved trees\n";
}

void bounded() {
    int cases=0,complete=0,improved=0;
    Score blocked=0,pruned=0;
    for (int seed=0;seed<140;++seed) {
        Random a(seed);
        const auto& t=a.start;
        int n=t.n;
        if (n<4 || !t.binary()) continue;
        Constraint b(a.old,a.data,a.exact);
        auto scan=examine(t,a.data,&b);
        if (n>8) {
            BranchStats stats;
            auto trial=detail::broaden(t,a.data,&b,scan,1,stats);
            require(stats.windows==1 && stats.whole==trial.complete &&
                    trial.value<=scan.total,"bounded whole-tree accounting");
            if (trial.candidate) {
                require(legal(*trial.candidate,b) && sankoff(*trial.candidate,a.matrix)==trial.value,
                        "bounded shape assembly or projection");
                ++improved;
            }
            complete+=trial.complete;
            ++cases;
            continue;
        }

        // Derive terminal masks and projected edge sets without the
        // production selection code. Compare every optimum to the
        // independent subset catalog already checked by enumeration.
        unsigned old=0;
        for (int i=0;i<n;++i) if (a.old.active(i)) old|=1u<<i;
        std::vector<unsigned> current,required;
        for (unsigned s:splits(t)) current.push_back((s&1)?s^((1u<<n)-1):s);
        for (unsigned s:splits(a.old)) required.push_back(s);
        detail::Patterns masks;
        for (int j=0;j<int(a.matrix[0].size());++j) {
            std::uint64_t pattern=0;
            for (int i=0;i<n;++i) {
                auto state=std::string_view("ACGTN").find(a.matrix[i][j]);
                pattern|=std::uint64_t(state==4?15:1u<<state)<<(4*i);
            }
            masks.push_back(pattern);
        }
        NeighborhoodStats counts;
        auto exhaustive=detail::reconnect(t,a.data,&b,scan,1,true,counts);
        BranchStats stats;
        auto answer=detail::resolve(n,current,old,required,masks,10000000,stats);
        require(answer.complete && exhaustive.complete && scan.total-answer.gain==exhaustive.value,
                "branch bound excludes optimum");
        pruned+=stats.pruned;
        blocked+=stats.blocked;
        auto truncated=detail::resolve(n,current,old,required,masks,0,stats);
        require(!truncated.complete && !truncated.gain,"budget exhaustion certified optimum");
    }
    require(complete && improved && blocked && pruned,"branch bound coverage");
    std::cout<<"PASS branch and bound, "<<cases<<" wide cases, "<<complete<<" certified, "
             <<improved<<" better, "<<blocked<<" illegal and "<<pruned<<" bounded prefixes\n";
}

// Give each component four tips. For an allowed state, one tip calls
// that base, and for an excluded state the corresponding tip is unknown.
// The cost of this star is constant plus one for an excluded parent state.
// This lets the independent scalar oracle check arbitrary boundary masks,
// including partial words and prefixes in which every port is unknown.
void ambiguous_boundaries() {
    constexpr int n=6;
    std::mt19937 rng(9101);
    int examined=0,improved=0;
    for (int length:{1,13,63,64,65,127}) {
        Matrix m(4*n);
        detail::Patterns patterns(length);
        for (int j=0;j<length;++j) for (int i=0;i<n;++i) {
            unsigned mask=(j%7==0 && i<4)?15u:1u+rng()%15;
            patterns[j]|=std::uint64_t(mask)<<(4*i);
            for (int b=0;b<4;++b) m[4*i+b]+=mask&(1u<<b)?"ACGT"[b]:'N';
        }
        auto evaluate=[&](const Tree& t) {
            Tree expanded(4*n);
            for (int i=0;i<t.size();++i) expanded.node();
            for (auto [x,y]:edges(t)) expanded.link(4*n+x,4*n+y);
            for (int i=0;i<4*n;++i) expanded.link(i,4*n+i/4);
            return sankoff(expanded,m);
        };
        Score best=INT64_MAX;
        auto visit=[&](auto&& self,const Tree& t,int next)->void {
            if (next==n) {
                ++examined;
                best=std::min(best,evaluate(t));
                return;
            }
            for (auto [x,y]:edges(t)) {
                Tree trial=t;
                trial.insert(next,x,y);
                self(self,trial,next+1);
            }
        };
        visit(visit,start(n),3);
        Tree t=start(n);
        for (int i=3;i<n;++i) t.insert(i,0,t.adj[0].front());
        std::vector<unsigned> current;
        for (unsigned s:splits(t)) current.push_back((s&1)?s^((1u<<n)-1):s);
        BranchStats stats;
        auto answer=detail::resolve(n,current,0,{},patterns,1000000,stats);
        require(answer.complete && answer.gain==evaluate(t)-best,
                "partial bound excluded the optimum with ambiguous boundary state sets");
        improved+=answer.gain>0;
    }
    require(examined==630 && improved>0,"ambiguous boundary coverage");
    std::cout<<"PASS "<<examined<<" four-state boundary trees with ambiguous ports\n";
}
void parallel() {
    std::mt19937 rng(16342);
    constexpr int n=24;
    Matrix m(n);
    for (int k=0;k<577;++k) for (auto& row:m) row+="ACTGN"[rng()%5];
    auto d=encode(m);
    auto t=start(n);
    for (int i=3;i<n;++i) t.insert(i,1,t.adj[1][0]);
    auto scan=examine(t,d,nullptr);
    auto sig=detail::characterize(t,d,0,1,scan.total,{.events=true});
    NeighborhoodStats stats;
    auto a=detail::reconnect(t,d,nullptr,scan,1,false,stats,&sig);
    require(a.candidate && a.value==sankoff(*a.candidate,m),"combined move incorrect");
    for (auto& list:t.adj) std::reverse(list.begin(),list.end());
    auto b=detail::reconnect(t,d,nullptr,scan,4,false,stats,&sig);
    require(b.candidate && a.value==b.value && newick(*a.candidate,d)==newick(*b.candidate,d),
            "worker or neighbor order changed exhaustive reconnect");
    std::cout<<"PASS disjoint updates, reversed adjacency and 1 vs 4 workers\n";
}
} // namespace
int main() try {
    enumerate(); paths(); boundaries(); parallel(); bounded(); ambiguous_boundaries();
} catch (const std::exception& e) {
    std::cerr<<"FAIL "<<e.what()<<'\n';
    return 1;
}
