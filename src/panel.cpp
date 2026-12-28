#include "mylineage/refinement.hpp"
#include <numeric>

namespace ml::detail {
// Recompute the consensus on this set of leaves only. A genotype equal to
// the former (global) consensus may become an explicit local mutation.
// Missing intervals are remapped with a prefix sum, never materialized.
Panel subset(const Data& d,const std::vector<int>& ids,bool filter) {
    const int k=int(ids.size()), m=int(d.sites.size());
    if (k<3 || ids.front()<0 || ids.back()>=d.n() ||
        std::adjacent_find(ids.begin(),ids.end(),std::greater_equal<>())!=ids.end())
        throw Error(4,"invalid panel sample indices");
    std::vector<std::array<int,4>> counts(m);
    std::vector<int> diff(m+1);
    for (int v:ids) {
        for (auto [s,b]:d.tips[v].mutations) ++counts[s][b];
        for (auto [a,b]:d.tips[v].missing) { ++diff[a]; --diff[b]; }
    }
    Panel view;
    Data& out=view.data;
    out.format=d.format;
    std::vector<int> moved,index(m+1);
    int unknown=0;
    for (int s=0;s<m;++s) {
        unknown+=diff[s];
        index[s+1]=index[s];
        if (unknown==k || (filter && Score(10)*unknown>k)) continue;
        auto& c=counts[s];
        const auto& orig=d.sites[s];
        int same=k-unknown-std::accumulate(c.begin(),c.end(),0);
        if (same<0 || orig.ref>3) throw Error(4,"invalid regional consensus");
        c[orig.ref]=same;
        if (std::count_if(c.begin(),c.end(),[](int n){return n>0;})<2) continue;
        Base ref=Base(std::max_element(c.begin(),c.end())-c.begin());
        if (orig.ref!=ref) moved.push_back(s);
        ++index[s+1];
        view.sites.push_back(s);
        out.sites.push_back({orig.pos,orig.alleles,ref,c});
    }
    out.sites_read=out.sites.size();
    out.tips.resize(k);
    out.samples.reserve(k);
    for (int v:ids) {
        const auto& tip=d.tips[v];
        auto& row=out.tips[out.n()];
        out.by_id.emplace(d.samples[v].id,out.n());
        auto& sample=out.samples.emplace_back(Sample{d.samples[v].id});
        for (auto [a,b]:tip.missing) if (index[b]>index[a]) {
            if (!row.missing.empty() && row.missing.back().second==index[a])
                row.missing.back().second=index[b];
            else row.missing.emplace_back(index[a],index[b]);
            sample.unknown+=index[b]-index[a];
        }
        out.unknown_calls+=sample.unknown;
        sample.called=out.sites_read-sample.unknown;
        auto mut=tip.mutations.begin();
        auto missing=tip.missing.begin();
        auto copy_until=[&](int end) {
            while (mut!=tip.mutations.end() && mut->first<end) {
                auto [s,b]=*mut++;
                if (index[s]<index[s+1]) row.mutations.emplace_back(index[s],b);
            }
        };
        for (int s:moved) {
            copy_until(s);
            while (missing!=tip.missing.end() && missing->second<=s) ++missing;
            if (missing!=tip.missing.end() && missing->first<=s) continue;
            Base b=d.sites[s].ref;
            if (mut!=tip.mutations.end() && mut->first==s) b=(mut++)->second;
            if (b!=out.sites[index[s]].ref) row.mutations.emplace_back(index[s],b);
        }
        copy_until(m);
    }
    return view;
}
} // namespace ml::detail
