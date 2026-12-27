#include "regions.hpp"

#include <bit>
#include <numeric>

namespace ml::detail {
namespace {
struct Column {
    int site, missing;
    std::vector<int> tips;
};

bool known_ref(const Data& d,const Column& col,int v) {
    if (std::binary_search(col.tips.begin(),col.tips.end(),v)) return false;
    const auto& row=d.tips[v].missing;
    auto it=std::lower_bound(row.begin(),row.end(),col.site,[](Edge e,int j){return e.second<=j;});
    return it==row.end() || it->first>col.site;
}

// Both columns are biallelic and the inverted index has already witnessed
// (1,1). Only *called* observations count. Do not impute an ambiguous cell.
bool incompatible(const Data& d,const Column& a,const Column& b) {
    auto only=[&](const Column& x,const Column& y) {
        for (int v:x.tips) if (known_ref(d,y,v)) return true;
        return false;
    };
    if (!only(a,b) || !only(b,a)) return false;
    // Pigeonhole proof of (0,0), or find a concrete witness. Failing
    // the bounded search merely gives a weaker lower bound.
    if (Score(a.tips.size()+b.tips.size())+a.missing+b.missing<d.n()) return true;
    for (int v=0;v<std::min(256,d.n());++v)
        if (known_ref(d,a,v) && known_ref(d,b,v)) return true;
    return false;
}

// For target column T, a path x--y between different calls forces one
// change. Pin each such path inside the minority side of a separate
// one-step binary column. All *other* path endpoints and an observation
// of each T state must be known majority calls for that column. Therefore
// the pinned paths are mutually edge-disjoint and outside the subtree
// connecting those observations (which itself requires k-1 changes).
// On any other topology, a pin that no longer costs one step pays for
// itself instead. Neither a pin nor its target is used in another group.
struct Pin { int column,x,y; };
void certify_paths(const Data& d,const std::vector<Column>& cols,const std::vector<int>& hard,
                   const std::vector<std::vector<int>>& partners,const std::vector<int>& steps,
                   std::vector<int>& match,ConflictBound& result) {
    std::size_t budget=std::min<std::size_t>(1u<<20,64*hard.size()+1024);
    std::vector<Pin> pins;
    for (int i:hard) {
        if (!budget) break;
        const auto& t=cols[i];
        const auto& site=d.sites[t.site];
        unsigned states=0;
        for (int a=0;a<4;++a) if (site.counts[a]) states|=1u<<a;
        const auto max_pins=std::min(steps[t.site]-std::popcount(states)+1,8);
        pins.clear();
        auto outside=[&](int v) {
            for (auto pin:pins) if (!known_ref(d,cols[pin.column],v)) return false;
            return true;
        };
        auto residual=[&] {
            unsigned found=0;
            for (int v:t.tips) if (outside(v)) {
                const auto& calls=d.tips[v].mutations;
                auto it=std::lower_bound(calls.begin(),calls.end(),t.site,
                       [](const auto& a,int j){return a.first<j;});
                found|=1u<<it->second;
            }
            if ((found|(1u<<site.ref))!=states) return false;
            Score unavailable=Score(t.tips.size())+t.missing;
            for (auto pin:pins) {
                const auto& p=cols[pin.column];
                unavailable+=Score(p.tips.size())+p.missing;
            }
            if (unavailable<d.n()) return true;
            for (int v=0;v<std::min(256,d.n());++v)
                if (known_ref(d,t,v) && outside(v)) return true;
            return false;
        };
        int attempts=0;
        for (int x:t.tips) {
            if (!budget || attempts>=128 || int(pins.size())==max_pins) break;
            if (!outside(x)) continue;
            for (int j:partners[x]) {
                if (!budget || attempts>=128) break;
                ++attempts; --budget;
                if (match[j]>=0) continue;
                const auto& p=cols[j];
                if (std::any_of(pins.begin(),pins.end(),[&](Pin a) {
                    return !known_ref(d,p,a.x) || !known_ref(d,p,a.y);
                })) continue;
                auto y=std::find_if(p.tips.begin(),p.tips.end(),
                                    [&](int v){return known_ref(d,t,v) && outside(v);});
                if (y==p.tips.end()) continue;
                pins.push_back({j,x,*y});
                if (residual()) {
                    match[j]=i;
                    result.paths.emplace_back(t.site,p.site);
                    break;
                }
                pins.pop_back();
            }
        }
    }
}
} // namespace

// A one-step binary column requires one split compatible with every other
// one-step column. Four observed combinations forbid two such splits on
// the same tree. Each disjoint pair thus proves one *additional* step,
// independent of the starting topology, rooting or backbone. Current
// scores guide the matching only. No site is removed from scoring.
ConflictBound conflicts(const Data& d,const std::vector<int>& steps,
                        const std::vector<Base>* exterior) {
    if (steps.size()!=d.sites.size() || (exterior && exterior->size()!=steps.size()))
        throw Error(4,"invalid conflict panel");
    std::vector<int> index(steps.size(),-1),targets,hard;
    std::vector<Column> cols;
    std::size_t entries=0;
    for (int j=0;j<int(steps.size());++j) {
        const auto& site=d.sites[j];
        if (site.ref>3 || site.counts[site.ref]<2) continue;
        unsigned mask=0;
        for (int i=0;i<4;++i) if (site.counts[i]) mask|=1u<<i;
        int states=std::popcount(mask);
        if (states<2 || (exterior && !(mask&(*exterior)[j]))) continue;
        if (steps[j]!=1 && steps[j]<states) continue;
        int calls=std::accumulate(site.counts.begin(),site.counts.end(),0);
        int k=calls-site.counts[site.ref];
        if (k<2 || k>256) continue;
        if (entries+k>(1u<<22) || cols.size()>=(1u<<19)) break;
        entries+=k;
        int col=index[j]=int(cols.size());
        if (states==2 && steps[j]==2) targets.push_back(col);
        else if (steps[j]>1) hard.push_back(col);
        cols.push_back({j,d.n()-calls,{}});
        cols.back().tips.reserve(k);
    }
    if ((targets.empty() && hard.empty()) || targets.size()+hard.size()==cols.size()) return {};
    std::vector<std::vector<int>> partners(d.n());
    for (int v=0;v<d.n();++v) for (auto [j,b]:d.tips[v].mutations) {
        int i=index[j];
        if (i<0) continue;
        cols[i].tips.push_back(v);
        if (steps[j]==1) partners[v].push_back(i);
    }
    for (auto& row:partners) if (row.size()>1) {
        std::sort(row.begin(),row.end(),[&](int a,int b) {
            auto x=cols[a].tips.size(),y=cols[b].tips.size();
            return x!=y?x<y:a<b;
        });
    }

    // Find augmenting paths without recursion. Limit work even on dense
    // incompatible matrices. The only returned certificates are disjoint
    // pairs that passed all four observation checks.
    std::vector<int> match(cols.size(),-1),parent(cols.size()),seen(cols.size(),-1);
    std::vector<int> queue;
    std::size_t budget=std::min<std::size_t>(1u<<22,128*targets.size()+1024);
    for (int root:targets) {
        if (!budget) break;
        queue.assign(1,root);
        int free=-1,remaining=512;
        for (std::size_t k=0;k<queue.size() && remaining && budget && free<0;++k) {
            int i=queue[k];
            for (int v:cols[i].tips) {
                for (int j:partners[v]) {
                    --budget; --remaining;
                    // Mark only after checking the current pair. A donor
                    // rejected at one target may work at a later target.
                    if (seen[j]!=root && incompatible(d,cols[i],cols[j])) {
                        parent[j]=i; seen[j]=root;
                        if (match[j]<0) { free=j; break; }
                        queue.push_back(match[j]);
                    }
                    if (!remaining || !budget) break;
                }
                if (free>=0 || !remaining || !budget) break;
            }
        }
        while (free>=0) {
            int i=parent[free],previous=match[i];
            match[free]=i;
            match[i]=free;
            free=previous;
        }
    }
    ConflictBound result;
    for (int i:targets) if (match[i]>=0) result.pairs.emplace_back(cols[i].site,cols[match[i]].site);
    certify_paths(d,cols,hard,partners,steps,match,result);
    return result;
}
} // namespace ml::detail
