#include "mylineage/tree.hpp"

namespace ml {
Constraint::Constraint(const Tree& t, const Data& d, bool e)
 : old(t), exact(e), m(t.validate(false)) {
    Canonical c(t,d);
    anchor=c.anchor; rank=std::move(c.rank);
    for (int u : c.inner) {
        index.emplace(key(c.lo[u],c.hi[u]),int(bounds.size()));
        bounds.emplace_back(c.lo[u],c.hi[u]);
    }
    if (index.size()!=bounds.size()) throw Error(4,"duplicate backbone interval");
}

Projection project(const Tree& t,const Constraint& b) {
    if (t.n!=b.old.n || !t.active(b.anchor)) throw Error(3,"missing backbone anchor");
    Orientation o(t,b.anchor);
    Projection p;
    p.counts.resize(b.bounds.size());
    std::vector<int> count(t.size()), lo(t.size(),b.m+1), hi(t.size()), forks(t.size());
    for (auto i=o.order.rbegin(); i!=o.order.rend(); ++i) {
        int u=*i;
        if (u==b.anchor) {
            if (count[u]!=b.m-1) throw Error(3,"missing backbone leaves");
            break;
        }
        if (t.leaf(u) && b.rank[u]>0) {
            count[u]=1; lo[u]=hi[u]=b.rank[u];
        }
        if (count[u]==0) continue;
        int v=o.parent[u];
        count[v]+=count[u]; ++forks[v];
        lo[v]=std::min(lo[v],lo[u]);
        hi[v]=std::max(hi[v],hi[u]);
        if (count[u]<2 || count[u]>b.m-2) continue;
        if (hi[u]-lo[u]+1==count[u]) {
            auto found=b.index.find(key(lo[u],hi[u]));
            if (found!=b.index.end()) {
                ++p.counts[found->second];
                auto [a,c]=ordered(u,v);
                p.groups.emplace(key(a,c),found->second);
                continue;
            }
        }
        // Count only the bottom of a chain of identical extra projections.
        p.added+=forks[u]>=2;
    }
    for (int i=0; i<int(p.counts.size()); ++i) if (!p.counts[i]) {
        if (!p.lost) p.first_missing=i;
        ++p.lost;
    }
    return p;
}
bool Constraint::legal(const Tree& t) const {
    if (t.inner_count()!=target()) return false;
    auto p=project(t,*this);
    return !p.lost && (!exact || !p.added);
}
void Constraint::check(const Tree& t,const std::string& stage,bool primary) const {
    t.validate();
    auto p=project(t,*this);
    if (p.lost) throw Error(3,stage+" lost "+label('B',p.first_missing));
    if (exact && p.added) throw Error(3,stage+" adds "+std::to_string(p.added)+" old splits in exact mode");
    if (primary && t.inner_count()!=target()) throw Error(4,stage+" violates required resolution");
}

std::vector<int> match_subset(const Tree& larger,const Tree& smaller,const Data& d) {
    larger.validate(); smaller.validate();
    Constraint full(larger,d,false);
    if (smaller.n!=larger.n) throw Error(4,"different leaf sets");
    Projection projection=project(smaller,full);
    if (projection.added) throw Error(4,"collapsed tree contains a new split");
    Canonical c(smaller,d);
    std::vector<int> index;
    for (int x : c.inner) {
        auto [u,v]=ordered(x,c.parent[x]);
        index.push_back(projection.groups.at(key(u,v)));
    }
    return index;
}
} // namespace ml
