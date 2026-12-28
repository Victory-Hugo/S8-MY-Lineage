#include "neighborhood.hpp"

#include <bit>
#include <tuple>

namespace ml::detail {
namespace {
// A topology has a distinguished terminal 0. Removing it leaves one rooted
// binary tree on terminals 1..k-1. Partition each nonempty subset at its
// root once, fixing the lowest bit on the left to avoid mirrored duplicates.
// Subtrees are shared between topologies and evaluated once per pattern.
struct Catalog {
    struct Node { int a,b; unsigned subset; };
    struct Shape { int root; std::array<unsigned,5> splits{}; };
    int count;
    std::vector<Node> nodes;
    std::vector<Shape> shapes;

    explicit Catalog(int k):count(k) {
        std::array<std::vector<int>,256> trees;
        for (int i=0;i<k;++i) {
            nodes.push_back({-1,-1,1u<<i});
            trees[1u<<i].push_back(i);
        }
        unsigned all=(1u<<k)-2;
        for (unsigned set=2;set<=all;set+=2) {
            unsigned first=set&-set;
            for (unsigned a=(set-1)&set;a;a=(a-1)&set) if (first&a)
                for (int l:trees[a]) for (int r:trees[set^a]) {
                    trees[set].push_back(int(nodes.size()));
                    nodes.push_back({l,r,set});
                }
        }
        for (int root:trees[all]) {
            Shape s{root};
            int pos=0;
            auto visit=[&](auto&& self,int i)->void {
                if (i<k) return;
                if (i!=root) s.splits.at(pos++)=nodes[i].subset;
                self(self,nodes[i].a); self(self,nodes[i].b);
            };
            visit(visit,root);
            shapes.push_back(s);
        }
    }
    std::vector<Score> costs(const Patterns& patterns) const {
        struct State { unsigned mask,steps; };
        std::vector<State> tmp(nodes.size());
        std::vector<Score> result(shapes.size());
        for (std::size_t i=0,j;i<patterns.size();i=j) {
            j=i+1;
            while (j<patterns.size() && patterns[i]==patterns[j]) ++j;
            for (int u=0;u<count;++u) tmp[u]={unsigned(patterns[i]>>(4*u))&15,0};
            for (std::size_t u=count;u<nodes.size();++u) {
                auto l=tmp[nodes[u].a], r=tmp[nodes[u].b];
                auto common=l.mask&r.mask;
                tmp[u]={common?common:(l.mask|r.mask),l.steps+r.steps+!common};
            }
            for (std::size_t s=0;s<shapes.size();++s) {
                auto root=tmp[shapes[s].root];
                result[s]+=Score(j-i)*(root.steps+!(root.mask&tmp[0].mask));
            }
        }
        return result;
    }
};
struct Window {
    std::vector<int> nodes;
    Ports ports;
    std::vector<unsigned> current;
    unsigned old{};
    std::vector<unsigned> required;
    int winner{-1};
    Score gain{};

    // A fixed component containing old leaves acts as one old terminal.
    // A projected edge with just one such terminal on either side is
    // already represented by that terminal's stem, whatever we reconnect.
    unsigned projection(unsigned subset) const {
        unsigned a=subset&old,b=old^a;
        if (std::popcount(a)<2 || std::popcount(b)<2) return 0;
        return std::min(a,b);
    }
    bool contains(int u) const { return std::find(nodes.begin(),nodes.end(),u)!=nodes.end(); }
    bool allowed(const Catalog::Shape& s) const {
        for (unsigned need:required) {
            bool found=false;
            for (unsigned mask:s.splits) if (mask && projection(mask)==need) { found=true; break; }
            if (!found) return false;
        }
        return true;
    }
    void choose(const Catalog& catalog,const Patterns& patterns,NeighborhoodStats& stats) {
        auto costs=catalog.costs(patterns);
        Score original=-1, best=INT64_MAX;
        for (int i=0;i<int(catalog.shapes.size());++i) {
            const auto& shape=catalog.shapes[i];
            if (!allowed(shape)) continue;
            ++stats.legal;
            if (std::all_of(shape.splits.begin(),shape.splits.end(),
                            [&](unsigned x){return !x || std::find(current.begin(),current.end(),x)!=current.end();})) original=costs[i];
            if (costs[i]<best) { best=costs[i]; winner=i; }
        }
        if (original<0 || best>original) throw Error(4,"neighborhood input topology not recovered");
        gain=original-best;
        ++stats.inspected;
        stats.largest=std::max(stats.largest,catalog.count);
        stats.topologies+=Score(catalog.shapes.size());
        stats.patterns+=Score(patterns.size());
    }
    void apply(Tree& t,const Catalog& catalog) const {
        for (int u:nodes) while (!t.adj[u].empty()) t.cut(u,t.adj[u].back());
        int next=0;
        auto connect=[&](auto&& self,int i)->int {
            if (i<catalog.count) return ports[i].second;
            int u=nodes.at(next++);
            t.link(u,self(self,catalog.nodes[i].a));
            t.link(u,self(self,catalog.nodes[i].b));
            return u;
        };
        t.link(ports[0].second,connect(connect,catalog.shapes.at(winner).root));
    }
};

std::vector<Window> select(const Tree& t,const Data& d,const Constraint* b,const Canonical& c,
                           const Scan& scan,int width,int quota,const Signals* signals) {
    // Dense scratch is capped even for large alignments. Every window
    // shares a single pair of postorder/preorder traversals per slab.
    int limit=int(std::min<std::size_t>(quota,(1u<<23)/std::max<std::size_t>(1,d.sites.size())));
    std::vector<int> old(t.size()),edge(t.size(),-1),seeds;
    if (b) {
        for (int i=0;i<t.n;++i) old[i]=b->rank[i]!=0;
        for (int v:c.inner) for (int x:c.children[v]) old[v]+=old[x];
        old[c.root]=b->m;
    }
    auto binary=[&](int u){return !t.leaf(u) && t.adj[u].size()==3;};
    auto edge_id=[&](int u,int v){return edge[c.parent[v]==u?v:u];};
    std::vector<Score> pressure(scan.edges.size()),gap(scan.edges.size());
    for (int i=0;i<int(scan.edges.size());++i) {
        const auto& e=scan.edges[i];
        edge[e.v]=i;
        if (!binary(e.u) || !binary(e.v)) continue;
        seeds.push_back(i);
        gap[i]=e.gap().value_or(0);
        if (signals) for (int u:{e.u,e.v}) for (int v:t.adj[u]) {
            int child=c.parent[v]==u?v:u;
            pressure[i]+=signals->repeats[child==c.anchor?c.root:child];
        }
    }
    auto weaker=[&](int a,int b) {
        if (gap[a]!=gap[b]) return gap[a]<gap[b];
        if (pressure[a]!=pressure[b]) return pressure[a]>pressure[b];
        return a<b;
    };
    std::sort(seeds.begin(),seeds.end(),weaker);
    if (signals && int(seeds.size())>limit) {
        auto concentrated=seeds;
        std::sort(concentrated.begin(),concentrated.end(),[&](int a,int b){
            if (pressure[a]!=pressure[b]) return pressure[a]>pressure[b];
            return weaker(a,b);
        });
        // Alternate unresolved edges and local concentrations of changes.
        std::vector<int> mixed;
        std::vector<bool> used(scan.edges.size());
        for (int i=0;i<int(seeds.size());++i) for (int j:{seeds[i],concentrated[i]})
            if (!used[j]) { used[j]=true; mixed.push_back(j); }
        seeds=std::move(mixed);
    }
    std::vector<Window> result;
    std::vector<bool> covered(t.size());
    for (int id:seeds) {
        if (int(result.size())>=limit) break;
        const auto& start=scan.edges[id];
        if (covered[start.u] && covered[start.v]) continue;
        Window w;
        w.nodes={start.u,start.v};
        while (int(w.nodes.size())+2<width) {
            int next=-1,best=-1;
            for (int u:w.nodes) for (int v:t.adj[u]) if (binary(v) && !w.contains(v)) {
                int j=edge_id(u,v);
                if (best<0 || weaker(j,best)) { next=v; best=j; }
            }
            if (next<0) break;
            w.nodes.push_back(next);
        }
        for (int u:w.nodes) for (int v:t.adj[u]) if (!w.contains(v)) w.ports.emplace_back(u,v);
        auto key=[&](Edge e) {
            auto [u,v]=e;
            auto child=c.parent[v]==u?v:u;
            return std::tuple{c.lo[child],c.hi[child],child==u};
        };
        std::sort(w.ports.begin(),w.ports.end(),[&](Edge x,Edge y){return key(x)<key(y);});
        if (b) for (int i=0;i<int(w.ports.size());++i) {
            auto [u,v]=w.ports[i];
            if (c.parent[v]==u?old[v]:b->m-old[u]) w.old|=1u<<i;
        }
        auto walk=[&](auto&& self,int u,int from)->unsigned {
            unsigned mask=0;
            for (int v:t.adj[u]) if (v!=from) {
                if (!w.contains(v)) {
                    auto it=std::find(w.ports.begin(),w.ports.end(),Edge{u,v});
                    mask|=1u<<(it-w.ports.begin());
                } else {
                    auto part=self(self,v,u);
                    w.current.push_back(part);
                    if (b && (b->exact || scan.edges[edge_id(u,v)].group>=0)) {
                        auto need=w.projection(part);
                        if (need) w.required.push_back(need);
                    }
                    mask|=part;
                }
            }
            return mask;
        };
        auto [u,v]=w.ports.front();
        if (walk(walk,u,v)!=(1u<<w.ports.size())-2) throw Error(4,"invalid component partition");
        for (int node:w.nodes) covered[node]=true;
        result.push_back(std::move(w));
    }
    return result;
}
} // namespace

NeighborhoodResult reconnect(const Tree& t,const Data& d,const Constraint* b,const Scan& scan,int threads,
                             bool thorough,NeighborhoodStats& stats,const Signals* signals) {
    if (scan.version!=t.version) throw Error(4,"stale neighborhood scan");
    NeighborhoodResult result{{},scan.total,false};
    Canonical c(t,d);
    auto windows=select(t,d,b,c,scan,thorough?8:7,thorough?48:16,signals);
    if (windows.empty()) return result;
    std::vector<Ports> ports;
    for (auto& w:windows) ports.push_back(w.ports);
    auto patterns=boundary_patterns(t,d,c.anchor,threads,scan.total,ports);
    std::map<int,Catalog> catalogs;
    std::vector<int> improvements;
    Score budget=thorough?150000000:30000000;
    for (int i=0;i<int(windows.size());++i) {
        auto& w=windows[i];
        int size=int(w.ports.size());
        auto& catalog=catalogs.try_emplace(size,size).first->second;
        auto& row=patterns[i];
        Score unique=0;
        for (std::size_t j=0;j<row.size();++j) unique+=!j || row[j]!=row[j-1];
        Score work=unique*Score(catalog.nodes.size()+catalog.shapes.size());
        if (work>budget) { ++stats.skipped; continue; }
        budget-=work;
        w.choose(catalog,row,stats);
        if (w.gain>0) improvements.push_back(i);
        if (size==t.n) result.complete=stats.complete=true;
    }
    if (improvements.empty()) return result;
    std::stable_sort(improvements.begin(),improvements.end(),[&](int a,int b) {
        return windows[a].gain>windows[b].gain;
    });

    // Non-adjacent windows can be rewired together, but their score
    // changes need not add. Compare the full recomputation to the best
    // single move and fall back to that move if the updates interfere.
    std::vector<bool> reserved(t.size());
    auto apply=[&](Tree& tree,int i) {
        auto& w=windows[i];
        w.apply(tree,catalogs.at(int(w.ports.size())));
    };
    Tree trial=t;
    int used=0;
    for (int i:improvements) {
        auto& w=windows[i];
        if (std::any_of(w.nodes.begin(),w.nodes.end(),[&](int u){return reserved[u];})) continue;
        apply(trial,i);
        ++used;
        for (int u:w.nodes) {
            reserved[u]=true;
            for (int v:t.adj[u]) reserved[v]=true;
        }
    }
    const auto single=scan.total-windows[improvements.front()].gain;
    result.value=used==1?single:score(trial,d,threads);
    if (result.value>single) {
        trial=t;
        apply(trial,improvements.front());
        result.value=single;
        used=1;
    }
    stats.changed+=used;
    stats.gain+=scan.total-result.value;
    result.candidate.emplace(std::move(trial));
    return result;
}

NeighborhoodResult broaden(const Tree& t,const Data& d,const Constraint* b,const Scan& scan,
                            int threads,BranchStats& stats,const Signals* signals) {
    if (scan.version!=t.version) throw Error(4,"stale branch and bound snapshot");
    NeighborhoodResult result{{},scan.total,false};
    if (t.n<=8) return result;
    Canonical c(t,d);
    // Give small trees the opportunity to certify the entire topology.
    // Otherwise prefer completing more independent ten-component searches.
    auto windows=select(t,d,b,c,scan,t.n<=max_ports?max_ports:10,8,signals);
    std::erase_if(windows,[](const Window& w){return w.ports.size()<=8;});
    if (windows.empty()) return result;
    std::vector<Ports> ports;
    for (auto& w:windows) ports.push_back(w.ports);
    auto patterns=boundary_patterns(t,d,c.anchor,threads,scan.total,ports);
    // The budget is deterministic. Exhausting it preserves improvements
    // already found, but never certifies the incumbent as optimal.
    Score budget=(t.n<=max_ports?24000000:6000000)/Score(windows.size());
    for (std::size_t i=0;i<windows.size();++i) {
        auto& w=windows[i];
        auto candidate=resolve(int(w.ports.size()),w.current,w.old,w.required,patterns[i],budget,stats);
        if (candidate.complete && int(w.ports.size())==t.n) stats.whole=result.complete=true;
        if (scan.total-candidate.gain>=result.value) continue;
        Tree trial=t;
        for (int u:w.nodes) while (!trial.adj[u].empty()) trial.cut(u,trial.adj[u].back());
        std::vector<int> stack;
        int next=0;
        for (int item:candidate.expression) {
            if (item>=0) stack.push_back(w.ports.at(item).second);
            else {
                int u=w.nodes.at(next++);
                trial.link(u,stack.back());
                stack.pop_back();
                trial.link(u,stack.back());
                stack.back()=u;
            }
        }
        trial.link(stack.back(),w.ports[0].second);
        result.candidate=std::move(trial);
        result.value=scan.total-candidate.gain;
    }
    stats.gain+=scan.total-result.value;
    return result;
}
} // namespace ml::detail
