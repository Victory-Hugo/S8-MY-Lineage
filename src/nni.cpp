#include "mylineage/search.hpp"

namespace ml {
namespace detail {
Score score_alternatives(const Tree&,const Data&,int,std::vector<Evidence>&,int,Progress*,int);
}
std::optional<Score> Evidence::gap(bool only_legal) const {
    std::optional<Score> best;
    for (const auto& a:alternatives)
        if ((!only_legal || a.legal) && (!best || a.delta<*best)) best=a.delta;
    return best;
}
int Evidence::n_legal() const {
    return int(std::count_if(alternatives.begin(),alternatives.end(),
                             [](auto& a){return a.legal;}));
}
std::string Evidence::classification() const {
    auto raw=gap();
    if (!raw) return "untested";
    return *raw>0 ? "positive" : *raw==0 ? "tie" : "conflict";
}
int Scan::negative(bool legal) const {
    int count=0;
    for (const auto& e:edges) for (const auto& a:e.alternatives)
        count+=a.legal==legal && a.delta<0;
    return count;
}
Scan examine(const Tree& t,const Data& d,const Constraint* b,int threads,Progress* progress,int pass) {
    if (progress) progress->begin(Phase::neighbors,0,pass);
    std::uint64_t checked=0;
    t.validate();
    Canonical c(t,d);
    Scan scan;
    scan.version=t.version;
    std::vector<int> old(t.size());
    Projection p;
    if (b) {
        p=project(t,*b);
        if (p.lost || (b->exact && p.added) || t.inner_count()!=b->target())
            throw Error(3,"invalid constrained NNI starting tree");
        for (int x=0;x<t.n;++x) old[x]=b->rank[x]!=0;
        for (int v:c.inner) for (int x:c.children[v]) old[v]+=old[x];
        old[c.root]=b->m;
    }
    scan.edges.reserve(c.inner.size());
    // With no new leaves the exact projection is the whole tree. Every
    // distinct central exchange destroys its required split, even at a
    // polytomy. Keep every alternative for the unconstrained MP evidence.
    const bool locked=b && b->exact && b->m==t.n;
    for (int v:c.inner) {
        int u=c.parent[v];
        Evidence e{u,v,-1,{}};
        auto [start,end]=ordered(u,v);
        auto hit=p.groups.find(key(start,end));
        if (hit!=p.groups.end()) e.group=hit->second;
        // The side containing the global anchor is A. Other neighbours
        // are already sorted by the minimum ID in each component.
        std::vector<int> left;
        if (u!=c.root) left.push_back(c.parent[u]);
        for (int x:c.children[u]) if (x!=v) left.push_back(x);
        auto& right=c.children[v];
        if (left.size()==2 && right.size()==2) {
            int x=left[1], y=right[0], z=right[1];
            bool legal=e.group<0 || !old[x] || !old[y] || !old[z] ||
                       b->m==old[x]+old[v];
            e.alternatives={{x,y,legal},{x,z,legal}};
            checked+=2;
        } else {
            // The complementary exchange duplicates a split only if both
            // sides have exactly two neighbours. All larger cases are unique.
            e.alternatives.reserve(left.size()*right.size());
            for (int x:left) for (int y:right) {
                bool legal=!locked;
                if (b && !locked) {
                    Tree test=t;
                    test.swap_branches(u,v,x,y);
                    legal=b->legal(test);
                }
                e.alternatives.push_back({x,y,legal});
                if (progress && (++checked%64)==0) progress->update(checked);
            }
        }
        scan.edges.push_back(std::move(e));
    }
    scan.total=detail::score_alternatives(t,d,c.anchor,scan.edges,threads,progress,pass);
    return scan;
}
Nni optimize(Tree& t,const Data& d,const Constraint* b,int threads,Progress* progress) {
    Nni result;
    // Every commit invalidates all blocks. Rebuild before any next decision.
    for (;;) {
        auto scan=examine(t,d,b,threads,progress,result.passes+1);
        ++result.passes;
        if (!result.changes.empty() && result.changes.back().after!=scan.total)
            throw Error(4,"NNI recomputation disagrees with the selected delta");
        int ei=-1, ai=-1;
        Score delta=0;
        for (int i=0;i<int(scan.edges.size());++i) {
            auto& alts=scan.edges[i].alternatives;
            for (int j=0;j<int(alts.size());++j)
                if (alts[j].legal && alts[j].delta<delta) {
                    ei=i; ai=j; delta=alts[j].delta;
                }
        }
        if (ei<0) {
            result.final=std::move(scan);
            return result;
        }
        auto& e=scan.edges[ei];
        auto& a=e.alternatives[ai];
        t.swap_branches(e.u,e.v,a.x,a.y);
        result.changes.push_back({ei,ai,scan.total,scan.total+delta,t.version});
    }
}
} // namespace ml
