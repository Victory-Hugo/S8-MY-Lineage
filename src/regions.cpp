#include "regions.hpp"
#include <numeric>

namespace ml::detail {
namespace {
int scale(int n) {
    return (n>32)+(n>128)+(n>512)+(n>2048);
}
struct Stats {
    int weak{}, inner{}, old{}, streak{}, longest{};
    Score repeats{};
    void merge(const Stats& s) {
        weak+=s.weak; inner+=s.inner; old+=s.old; repeats+=s.repeats;
        streak=std::max(streak,s.streak);
        longest=std::max(longest,s.longest);
    }
};
struct Side {
    int lo{},hi{},size{},missing{};
    bool complement{};
    Stats stats;
    int size_inside(const Side& b,int n) const {
        int common=std::max(0,std::min(hi,b.hi)-std::max(lo,b.lo)+1);
        if (complement && b.complement) return n-(hi-lo+1)-(b.hi-b.lo+1)+common;
        if (complement) return b.size-common;
        if (b.complement) return size-common;
        return common;
    }
};

// Compute the number of columns missing in >10% of each side of each
// split. In a DFS keep the heaviest child's histogram and replay the other
// subtrees. Each missing entry moves at most O(log n) times. above[j] counts
// columns missing in at least j leaves, so either direction is a single lookup.
std::vector<Edge> missing_sites(const Tree& t,const Data& d,const Canonical& c,
                                const std::vector<int>& leaf) {
    std::vector<Edge> result(t.size());
    if (!d.unknown_calls) return result;
    std::vector<int> in(d.sites.size()),out(d.sites.size());
    std::vector<int> above(t.n+1),other(t.n+1);
    for (int j=0;j<int(out.size());++j) {
        const auto& a=d.sites[j].counts;
        out[j]=t.n-std::accumulate(a.begin(),a.end(),0);
        ++other.at(out[j]);
    }
    for (int i=t.n;i>0;--i) other[i-1]+=other[i];
    auto replay=[&](int v,bool add) {
        for (int k=c.lo[v];k<=c.hi[v];++k)
            for (auto [a,b]:d.tips[leaf[k]].missing)
                for (int j=a;j<b;++j) {
                    if (add) { ++above[++in[j]]; --other[out[j]--]; }
                    else { --above[in[j]--]; ++other[++out[j]]; }
                }
    };
    struct Visit { int v,keep,heavy; };
    std::vector<Visit> stack{{c.root,1,-1}};
    auto size=[&](int v){return c.hi[v]-c.lo[v]+1;};
    while (!stack.empty()) {
        auto [v,keep,h]=stack.back(); stack.pop_back();
        if (t.leaf(v)) { replay(v,true); }
        else if (h<0) {
            h=c.children[v].front();
            for (int x:c.children[v]) if (size(x)>size(h)) h=x;
            stack.push_back({v,keep,h});
            stack.push_back({h,1,-1});
            for (int x:c.children[v]) if (x!=h) stack.push_back({x,0,-1});
            continue;
        } else for (int x:c.children[v]) if (x!=h) replay(x,true);
        result[v]={above[size(v)/10+1],other[(t.n-size(v))/10+1]};
        if (!keep) replay(v,false);
    }
    return result;
}

const char* signal_name[]={"repeated","repeat_rate","weak_edges","high_missing"};
bool higher(const Side& a,const Side& b,int metric) {
    auto value=[&](const Side& s)->long double {
        if (metric==1) return static_cast<long double>(s.stats.repeats)/s.size;
        if (metric==2) return static_cast<long double>(s.stats.weak)/std::max(1,s.stats.inner);
        if (metric==3) return s.missing; // common denominator, all input columns
        return s.stats.repeats;
    };
    if (value(a)!=value(b)) return value(a)>value(b);
    if (a.stats.longest!=b.stats.longest) return a.stats.longest>b.stats.longest;
    if (a.stats.repeats!=b.stats.repeats) return a.stats.repeats>b.stats.repeats;
    if (a.size!=b.size) return a.size>b.size;
    return std::tie(a.lo,a.hi,a.complement)<std::tie(b.lo,b.hi,b.complement);
}
// Several independent columns changing on the same two branches can
// single out a small disputed placement inside a highly resolved clade.
// Shortlist both the smallest covering region and its next larger scale.
// This only nominates candidates. All columns retain their original costs.
std::vector<int> cooccurrences(const std::vector<Side>& sides,const Canonical& c,
                               const Signals& signals,const Data& d) {
    if (signals.events.empty() || signals.truncated) return {};
    auto events=signals.events;
    std::sort(events.begin(),events.end(),[](Edge a,Edge b){return a.second<b.second;});
    std::vector<Edge> pairs;
    for (std::size_t i=0,j;i<events.size();i=j) {
        j=i+1;
        while (j<events.size() && events[j].second==events[i].second) ++j;
        if (j-i<2 || j-i>4) continue;
        auto& obs=d.sites[events[i].second].counts;
        int floor=int(std::count_if(obs.begin(),obs.end(),[](int k){return k!=0;}))-1;
        if (int(j-i)<=floor) continue;
        for (auto a=i;a<j;++a) for (auto b=a+1;b<j;++b)
            pairs.push_back(ordered(events[a].first,events[b].first));
    }
    std::sort(pairs.begin(),pairs.end());
    std::vector<std::pair<int,Edge>> ranked;
    auto vertex=[&](int v){return v==c.root?c.anchor:v;};
    auto rank=[&](int v){return Edge{c.lo[vertex(v)],c.hi[vertex(v)]};};
    for (std::size_t i=0,j;i<pairs.size();i=j) {
        j=i+1;
        while (j<pairs.size() && pairs[j]==pairs[i]) ++j;
        if (j-i<2) continue;
        auto [x,y]=pairs[i];
        if (rank(y)<rank(x)) std::swap(x,y);
        ranked.push_back({int(j-i),{vertex(x),vertex(y)}});
    }
    std::sort(ranked.begin(),ranked.end(),[&](const auto& a,const auto& b) {
        if (a.first!=b.first) return a.first>b.first;
        return std::pair{rank(a.second.first),rank(a.second.second)}<
               std::pair{rank(b.second.first),rank(b.second.second)};
    });
    std::vector<int> out;
    if (ranked.size()>24) ranked.resize(24);
    for (auto [count,edge]:ranked) {
        auto [x,y]=edge;
        std::array<int,5> best{-1,-1,-1,-1,-1};
        for (int i=0;i<int(sides.size());++i) {
            const auto& s=sides[i];
            auto interior=[&](int v) {
                bool below=c.lo[v]>=s.lo && c.hi[v]<=s.hi;
                return s.complement?!below:below && (c.lo[v]!=s.lo || c.hi[v]!=s.hi);
            };
            if (!interior(x) || !interior(y)) continue;
            int& k=best[scale(s.size)];
            if (k<0 || s.size<sides[k].size ||
                (s.size==sides[k].size && higher(s,sides[k],0))) k=i;
        }
        int added=0;
        for (int k:best) if (k>=0 && added<2) {
            if (std::find(out.begin(),out.end(),k)==out.end()) out.push_back(k);
            ++added;
        }
    }
    return out;
}
} // namespace

std::vector<Region> select_regions(const Tree& t,const Data& d,const Constraint* b,const Canonical& c,
                                   const Scan& scan,const Signals& signals,int budget,const LeafSets& seen) {
    if (t.n<4 || budget<=0) return {};
    if (scan.version!=t.version) throw Error(4,"stale regional selection");
    std::vector<Stats> sub(t.size());
    std::vector<int> leaf(t.n+1);
    for (int i=0;i<t.n;++i) {
        leaf[c.rank[i]]=i;
        sub[i].old=b && b->rank[i];
        sub[i].repeats=signals.repeats[i==c.anchor ? c.root:i];
    }
    const auto missing=missing_sites(t,d,c,leaf);
    std::vector<bool> weak(t.size());
    for (const auto& e:scan.edges) weak[e.v]=e.gap().value_or(0)<=1;
    for (int v:c.inner) {
        auto& s=sub[v];
        for (int x:c.children[v]) s.merge(sub[x]);
        s.repeats+=signals.repeats[v];
        ++s.inner; s.weak+=weak[v];
        s.streak=weak[v]?s.streak+1:0;
        s.longest=std::max(s.longest,s.streak);
    }
    auto& all=sub[c.root];
    for (int x:c.children[c.root]) all.merge(sub[x]);
    // Track the longest path of consecutive weak edges towards the
    // complement as well. At a high-degree vertex retain two best lengths.
    std::vector<int> up(t.size());
    std::vector<Side> sides;
    std::vector<int> order{c.root};
    for (std::size_t i=0;i<order.size();++i) {
        int p=order[i],first=up[p],second=0;
        for (int v:c.children[p]) {
            int length=sub[v].streak;
            if (length>=first) { second=first; first=length; }
            else second=std::max(second,length);
        }
        for (int v:c.children[p]) {
            if (!t.leaf(v)) order.push_back(v);
            up[v]=weak[v]?1+(sub[v].streak==first ? second:first):0;
            int k=c.hi[v]-c.lo[v]+1;
            if (k>=4 && k<=4096)
                sides.push_back({c.lo[v],c.hi[v],k,missing[v].first,false,sub[v]});
            if (t.n-k>=4 && t.n-k<=4096) {
                Stats a;
                a.repeats=all.repeats-sub[v].repeats+signals.repeats[v==c.anchor?c.root:v];
                a.weak=all.weak-sub[v].weak+weak[v];
                a.inner=all.inner-sub[v].inner+!t.leaf(v);
                a.old=all.old-sub[v].old;
                a.longest=up[v];
                sides.push_back({c.lo[v],c.hi[v],t.n-k,missing[v].second,true,a});
            }
        }
    }
    // Re-express earlier choices in the current DFS ranks after topology
    // changes. These sorted rank lists also avoid repeated nested restarts
    // in subsequent rounds at essentially the same scale.
    std::array<std::vector<std::vector<int>>,5> earlier;
    for (const auto& ids:seen) if (ids.size()!=std::size_t(t.n)) {
        auto& ranks=earlier[scale(int(ids.size()))].emplace_back();
        for (int x:ids) ranks.push_back(c.rank[x]);
        std::sort(ranks.begin(),ranks.end());
    }
    auto reused=[&](const Side& s) {
        for (const auto& ranks:earlier[scale(s.size)]) {
            int count=int(std::upper_bound(ranks.begin(),ranks.end(),s.hi)-
                          std::lower_bound(ranks.begin(),ranks.end(),s.lo));
            if (s.complement) count=int(ranks.size())-count;
            if (count*5>=4*std::min(int(ranks.size()),s.size)) return true;
        }
        return false;
    };
    std::vector<Region> out;
    auto append=[&](const Side& s,const char* source) {
        std::vector<int> ids;
        ids.reserve(s.size);
        auto add=[&](int lo,int hi) { ids.insert(ids.end(),leaf.begin()+lo,leaf.begin()+hi+1); };
        if (s.complement) { add(1,s.lo-1); add(s.hi+1,t.n); }
        else add(s.lo,s.hi);
        std::sort(ids.begin(),ids.end());
        if (seen.contains(ids)) return false;
        const auto& a=s.stats;
        out.push_back({std::move(ids),a.old,a.weak,a.inner,s.missing,a.longest,a.repeats,source});
        return true;
    };
    // A whole-alignment restart is independent of the nontrivial edge sides.
    if (t.n<=4096) append({1,t.n,t.n,missing[c.root].first,false,all},"whole");
    std::array<std::array<std::vector<int>,5>,4> queue;
    for (int j=0;j<4;++j) {
        for (int i=0;i<int(sides.size());++i) queue[j][scale(sides[i].size)].push_back(i);
        for (auto& q:queue[j])
            std::sort(q.begin(),q.end(),[&](int a,int b){return higher(sides[b],sides[a],j);});
    }
    // Cycle through four signals and five sizes (coprime) before reusing
    // the same queue. Deduplicate only within a size class, including when
    // draining another metric's list.
    std::vector<Side> chosen;
    auto unique=[&](const Side& s) {
        if (reused(s)) return false;
        for (const auto& a:chosen)
            if (scale(a.size)==scale(s.size) &&
                5*a.size_inside(s,t.n)>=4*std::min(a.size,s.size)) return false;
        return true;
    };
    for (int k:cooccurrences(sides,c,signals,d)) {
        if (int(out.size())>=budget || chosen.size()==3) break;
        if (unique(sides[k]) && append(sides[k],"paired_changes")) chosen.push_back(sides[k]);
    }
    for (int i=0,misses=0;int(out.size())<budget && misses<20;++i) {
        int j=i%4,bin=4-(i%5);
        auto& q=queue[j][bin];
        ++misses;
        while (!q.empty()) {
            auto& s=sides[q.back()]; q.pop_back();
            if (!unique(s)) continue;
            if (append(s,signal_name[j])) {
                chosen.push_back(s);
                misses=0;
                break;
            }
        }
    }
    return out;
}

// Re-find the split after each earlier commit. The original endpoints or
// interval may have been replaced even if the same leaf set is still a side.
std::optional<Edge> boundary_edge(const Tree& t,const std::vector<int>& ids) {
    int anchor=0;
    for (int v:ids) if (v==anchor) ++anchor; else break;
    if (anchor>=t.n) return {};
    Orientation o(t,anchor);
    std::vector<int> count(t.size()),total(t.size());
    for (int v:ids) count[v]=1;
    for (auto it=o.order.rbegin();it!=o.order.rend();++it) {
        int v=*it;
        if (v==anchor) break;
        if (t.leaf(v)) total[v]=1;
        if (count[v]==int(ids.size()) && count[v]==total[v]) return Edge{v,o.parent[v]};
        count[o.parent[v]]+=count[v];
        total[o.parent[v]]+=total[v];
    }
    return {};
}

// FNV-1a with unambiguous separators, then SplitMix64 for independent
// 32-bit seeds. No dependence on traversal order or std::hash.
std::uint64_t region_key(const Data& d,const std::vector<int>& ids) {
    auto ordered=ids;
    std::sort(ordered.begin(),ordered.end(),[&](int a,int b){return d.samples[a].id<d.samples[b].id;});
    std::uint64_t h=14695981039346656037ULL;
    for (int v:ordered) {
        for (unsigned char x:d.samples[v].id) h=(h^x)*1099511628211ULL;
        h*=1099511628211ULL;
    }
    return h;
}
std::uint32_t start_seed(std::uint32_t seed,std::uint64_t region,int i) {
    if (!i) return seed;
    auto a=(region^seed)+0x9e3779b97f4a7c15ULL*std::uint64_t(i);
    a=(a^(a>>30))*0xbf58476d1ce4e5b9ULL;
    a=(a^(a>>27))*0x94d049bb133111ebULL;
    return std::uint32_t(a^(a>>31));
}

// Repeated changes on the cut itself, weak adjacent edges, and changes
// of placement between starts all nominate directed SPR moves. Test the
// smaller side first but retain the opposite cut as a separate operation.
std::vector<Edge> priority_cuts(const Tree& t,const Data& d,const Signals& s,const std::vector<int>* restrict,
                                const std::vector<int>& instability) {
    Canonical c(t,d);
    struct Cut { Edge edge; Score repeat; int size,unstable,rank,direction; };
    std::vector<Cut> cuts;
    std::vector<int> inside(t.size()),sensitive(t.size());
    for (int i=0;i<t.n;++i) if (i<int(instability.size())) sensitive[i]=instability[i];
    if (restrict) for (int i:*restrict) inside[i]=1;
    for (int u:c.inner) for (int x:c.children[u]) {
        inside[u]+=inside[x]; sensitive[u]+=sensitive[x];
    }
    for (int x:c.children[c.root]) sensitive[c.root]+=sensitive[x];
    for (int v=0;v<t.size();++v) if (v!=c.root && t.active(v)) {
        int p=c.parent[v], k=c.hi[v]-c.lo[v]+1;
        int child=v==c.anchor?c.root:v;
        Score repeat=s.repeats[child];
        if (!s.potential.empty()) {
            if (!s.potential[child]) continue;
            repeat+=s.potential[child];
        }
        auto add=[&](int x,int y,int size,int in,int unstable,int direction) {
            if (size>t.n-3 || t.leaf(y) || t.adj[y].size()!=3 || (restrict && in!=size)) return;
            cuts.push_back({{x,y},repeat,size,unstable,c.lo[v],direction});
        };
        add(v,p,k,inside[v],sensitive[v],0);
        add(p,v,t.n-k,restrict?int(restrict->size())-inside[v]:0,sensitive[c.root]-sensitive[v],1);
    }
    auto value=[&](const Cut& e) {
        // The same recurrent central edge can nominate two very different
        // movements. Penalize moving almost the entire tree.
        return (double(e.repeat)+double(e.unstable)/e.size)/(1.+double(e.size)/t.n);
    };
    std::sort(cuts.begin(),cuts.end(),[&](const Cut& a,const Cut& b) {
        if (t.n<=8 && (a.size==1)!=(b.size==1)) return a.size==1;
        if (value(a)!=value(b)) return value(a)>value(b);
        return std::tie(a.size,a.rank,a.direction)<std::tie(b.size,b.rank,b.direction);
    });
    std::vector<Edge> result;
    for (auto& item:cuts) result.push_back(item.edge);
    return result;
}
} // namespace ml::detail
