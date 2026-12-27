#include "regions.hpp"

#include <numeric>
#include <unordered_set>

namespace ml::detail {
namespace {
// A commutative key permits constant-time lookup after deleting one
// carrier. Every hit is verified against the complete sorted tip set.
std::uint64_t token(int tip) {
    std::uint64_t x=std::uint64_t(tip)+0x9e3779b97f4a7c15ULL;
    x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
    x=(x^(x>>27))*0x94d049bb133111ebULL;
    return x^(x>>31);
}
bool present(const Canonical& c,const std::unordered_set<std::uint64_t>& splits,
             const std::vector<int>& ids) {
    std::vector<int> ranks;
    for (int v:ids) ranks.push_back(c.rank[v]);
    std::sort(ranks.begin(),ranks.end());
    int n=int(c.rank.size()),k=int(ranks.size());
    int a=ranks.front(),z=ranks.back();
    if (std::binary_search(ids.begin(),ids.end(),c.anchor)) {
        // The canonical inner edges exclude the anchor, so look for
        // the single complementary interval instead.
        a=1; z=n;
        while (a<=k && ranks[a-1]==a) ++a;
        while (n-z<k && ranks[k-1-(n-z)]==z) --z;
        k=n-k;
    }
    return z-a+1==k && splits.contains(key(a,z));
}
} // namespace

std::vector<CarrierSet> shared_carriers(const Data& d,const Canonical& c,const Signals* signals) {
    std::vector<int> index(d.sites.size(),-1);
    bool restricted=signals && !signals->truncated && !signals->events.empty();
    if (restricted) for (auto [v,j]:signals->events) --index[j];
    std::vector<std::vector<int>> sets;
    std::size_t entries=0;
    for (int j=0;j<int(index.size());++j) {
        // Only repeated changes can give a gain on a biallelic column.
        if (restricted && index[j]>-3) continue;
        const auto& site=d.sites[j];
        if (site.ref>3 || site.counts[site.ref]<2 ||
            std::count_if(site.counts.begin(),site.counts.end(),[](int x){return x>0;})!=2) continue;
        int k=std::accumulate(site.counts.begin(),site.counts.end(),0)-site.counts[site.ref];
        if (k<3 || k>128 || entries+k>(1u<<21) || sets.size()>=(1u<<18)) continue;
        entries+=k;
        index[j]=int(sets.size());
        sets.emplace_back().reserve(k);
    }
    if (sets.size()<2) return {};
    for (int v=0;v<d.n();++v) for (auto [j,b]:d.tips[v].mutations)
        if (index[j]>=0) sets[index[j]].push_back(v);

    std::unordered_multimap<std::uint64_t,int> keyed;
    std::vector<CarrierSet> groups;
    for (auto& ids:sets) {
        std::uint64_t h=0;
        for (int v:ids) h^=token(v);
        auto [it,end]=keyed.equal_range(h);
        for (;it!=end;++it) if (groups[it->second].ids==ids) break;
        if (it!=end) { ++groups[it->second].markers; continue; }
        keyed.emplace(h,int(groups.size()));
        groups.push_back({std::move(ids),1,false});
    }
    // One extra observed carrier elsewhere must not mask a repeated
    // cluster. An approximate match contributes at most one nomination.
    for (auto [hash,id]:keyed) {
        auto& full=groups[id].ids;
        if (full.size()<4) continue;
        for (int v:full) {
            auto [it,end]=keyed.equal_range(hash^token(v));
            for (;it!=end;++it) {
                auto& a=groups[it->second];
                if (a.ids.size()+1==full.size() &&
                    !std::binary_search(a.ids.begin(),a.ids.end(),v) &&
                    std::includes(full.begin(),full.end(),a.ids.begin(),a.ids.end())) a.near=true;
            }
        }
    }
    std::erase_if(groups,[](const auto& g){return g.markers<2 && !g.near;});
    if (groups.empty()) return {};
    std::unordered_set<std::uint64_t> splits;
    for (int u:c.inner) splits.insert(key(c.lo[u],c.hi[u]));
    std::erase_if(groups,[&](const auto& g){return present(c,splits,g.ids);});
    std::sort(groups.begin(),groups.end(),[](const auto& a,const auto& b) {
        if (a.markers!=b.markers) return a.markers>b.markers;
        if (a.near!=b.near) return a.near;
        if (a.ids.size()!=b.ids.size()) return a.ids.size()>b.ids.size();
        return a.ids<b.ids;
    });
    return groups;
}

// Preserve the topology induced on each half. Keep a single opposing
// terminal while pruning to define each root, then replace both terminals
// by one edge. This is a proposal only, never a permanent clade constraint.
Tree group_carriers(const Tree& t,const std::vector<int>& ids,int pivot) {
    if (!t.binary() || ids.size()<2 || ids.size()>std::size_t(t.n-2) ||
        !std::binary_search(ids.begin(),ids.end(),pivot))
        throw Error(4,"invalid carrier proposal");
    std::vector<bool> member(t.n);
    for (int v:ids) member.at(v)=true;
    int other=0;
    while (member[other]) ++other;
    Tree out(t.n);
    auto copy=[&](bool keep,int anchor) {
        Tree small=t;
        for (int i=0;i<t.n;++i) if (member[i]!=keep && i!=anchor) {
            int p=small.adj[i].front();
            small.cut(i,p);
            int a=small.adj[p][0],b=small.adj[p][1];
            small.cut(a,p); small.cut(b,p); small.link(a,b);
        }
        auto root=small.adj[anchor].front();
        small.cut(root,anchor);
        std::vector<int> map(small.size());
        for (int i=0;i<small.size();++i) if (small.active(i)) map[i]=small.leaf(i)?i:out.node();
        for (int u=0;u<small.size();++u) for (int v:small.adj[u])
            if (u<v) out.link(map[u],map[v]);
        return map[root];
    };
    int left=copy(true,other),right=copy(false,pivot);
    out.link(left,right);
    out.validate();
    return out;
}
} // namespace ml::detail
