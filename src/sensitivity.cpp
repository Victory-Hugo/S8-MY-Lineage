#include "mylineage/refinement.hpp"

namespace ml::detail {
// Map via exact leaf intervals. A placement change means that the incident
// partition at the sample's neighbour differs between the two trees. This
// detects changes on either side even at genuine multifurcations.
Differences differences(const Tree& reference,const Tree& other,const Data& d) {
    Constraint all(reference,d,false);
    auto projected=project(other,all);
    Differences result;
    result.lost=projected.lost;
    result.added=projected.added;
    result.common=int(all.bounds.size())-result.lost;
    if (!result.lost && !result.added) return result;
    std::vector<bool> changed(d.n());
    auto mark=[&](const Tree& t,int u) {
        for (int v:t.adj[u]) if (t.leaf(v)) changed[v]=true;
    };
    Canonical a(reference,d),b(other,d);
    for (int i=0;i<int(a.inner.size());++i) if (!projected.counts[i]) {
        int v=a.inner[i];
        mark(reference,v); mark(reference,a.parent[v]);
        result.missing_edges.push_back(i);
    }
    for (int i=0;i<int(b.inner.size());++i) {
        int v=b.inner[i],p=b.parent[v];
        auto [x,y]=ordered(v,p);
        if (!projected.groups.contains(key(x,y))) {
            mark(other,v); mark(other,p);
            result.extra_edges.push_back(i);
        }
    }
    for (int i=0;i<d.n();++i) if (changed[i]) result.tips.push_back(i);
    return result;
}
void report(Refinement& r,Diagnostic row) {
    // Output detail is bounded separately from the complete scoring data.
    if (r.diagnostics.size()<(1u<<18)) r.diagnostics.push_back(std::move(row));
    else ++r.dropped;
}
void clusters(Refinement& r,const Tree& t,const Data& d,const Scan& scan,int threads) {
    if (scan.edges.empty() || constant_offset(d)==scan.total) return;
    Canonical c(t,d);
    auto s=characterize(t,d,c.anchor,threads,scan.total,{.events=true});
    if (s.truncated) r.dropped+=scan.total-constant_offset(d)-Score(s.events.size());
    std::vector<std::vector<std::int64_t>> pos(t.size());
    for (auto [v,i]:s.events) if (!t.leaf(v) && v!=c.root) pos[v].push_back(d.sites[i].pos);
    for (int j=0;j<int(scan.edges.size());++j) {
        auto& a=pos[scan.edges[j].v];
        if (a.size()<2) continue;
        std::sort(a.begin(),a.end());
        // Maximal half-open windows on the same edge. Report observed
        // endpoints. A window of length 50 includes 1000..1049.
        for (int w:{50,100}) {
            int end=0,last=0;
            for (int i=0;i<int(a.size());++i) {
                while (end<int(a.size()) && a[end]-a[i]<w) ++end;
                if (end>last && end-i>=2)
                    report(r,{0,"cluster_"+std::to_string(w),a[i],a[end-1],-1,
                              end-i,int(a.size()),label('E',j),0,"primary"});
                last=end;
            }
        }
    }
}
} // namespace ml::detail
