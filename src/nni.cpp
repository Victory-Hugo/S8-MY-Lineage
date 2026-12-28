#include "regions.hpp"

namespace ml {
namespace detail {
Score score_alternatives(const Tree&,const Data&,int,std::vector<Evidence>&,int,Progress*,int);
}
struct Evidence::Summary {
    Score count{},allowed{},negative[2]{},raw{INT64_MAX};
    std::optional<std::pair<Score,Alternative>> best;
    void add(const Alternative& a,Score weight,Score index) {
        count+=weight;
        raw=std::min(raw,a.delta);
        if (a.delta<0) negative[a.legal]+=weight;
        if (!a.legal) return;
        allowed+=weight;
        if (!best || a.delta<best->second.delta) best.emplace(index,a);
    }
};
std::optional<Score> Evidence::gap(bool only_legal) const {
    if (summary) {
        if (!only_legal) return summary->raw;
        if (summary->best) return summary->best->second.delta;
        return {};
    }
    std::optional<Score> best;
    for (const auto& a:alternatives)
        if ((!only_legal || a.legal) && (!best || a.delta<*best)) best=a.delta;
    return best;
}
Score Evidence::n_alt() const {
    return summary?summary->count:Score(alternatives.size());
}
Score Evidence::n_legal() const {
    if (summary) return summary->allowed;
    return std::count_if(alternatives.begin(),alternatives.end(),[](auto& a){return a.legal;});
}
std::optional<std::pair<Score,Alternative>> Evidence::best_legal() const {
    if (summary) return summary->best;
    std::optional<std::pair<Score,Alternative>> best;
    for (std::size_t i=0;i<alternatives.size();++i) {
        const auto& a=alternatives[i];
        if (a.legal && (!best || a.delta<best->second.delta)) best.emplace(Score(i),a);
    }
    return best;
}
std::string Evidence::classification() const {
    auto raw=gap();
    if (!raw) return "untested";
    return *raw>0 ? "positive" : *raw==0 ? "tie" : "conflict";
}
Score Scan::negative(bool legal) const {
    Score count=0;
    for (const auto& e:edges) {
        if (e.summary) count+=e.summary->negative[legal];
        else for (const auto& a:e.alternatives) count+=a.legal==legal && a.delta<0;
    }
    return count;
}
namespace {
// For a fixed central edge, equal terminal observations on the same
// side give identical messages. Require equal old membership as well.
// Internal components remain separate even if some calls happen to tie.
struct Arm { int node,first; Score count; };
struct Classes {
    std::vector<int> id,slot;
    Classes(const Tree& t,const Data& d,const std::vector<int>& old)
            :id(t.size()),slot(t.size(),-1) {
        auto less=[&](int i,int j) {
            const auto& a=d.tips[i]; const auto& b=d.tips[j];
            return std::tie(old[i],a.mutations,a.missing)<std::tie(old[j],b.mutations,b.missing);
        };
        std::map<int,int,decltype(less)> groups(less);
        for (int v=0;v<t.n;++v) id[v]=groups.emplace(v,v).first->second;
        for (int v=t.n;v<t.size();++v) id[v]=v;
    }
    std::vector<Arm> collect(const std::vector<int>& nodes) {
        std::vector<Arm> result;
        for (int i=0;i<int(nodes.size());++i) {
            int v=nodes[i];
            int& pos=slot[id[v]];
            if (pos<0) {
                pos=int(result.size());
                result.push_back({v,i,0});
            }
            ++result[pos].count;
        }
        for (auto& arm:result) slot[id[arm.node]]=-1;
        return result;
    }
};
} // namespace
Scan examine(const Tree& t,const Data& d,const Constraint* b,int threads,Progress* progress,int pass,
             std::size_t polytomy_batch) {
    if (!polytomy_batch) throw Error(4,"empty polytomy batch");
    if (t.n!=d.n() || d.tips.size()!=d.samples.size()) throw Error(4,"score dimension mismatch");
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
    std::size_t raw=0;
    if (int(c.inner.size())!=t.n-3) for (int v:c.inner) {
        auto x=t.adj[c.parent[v]].size()-1,y=t.adj[v].size()-1;
        if (x!=2 || y!=2) raw+=x*y;
    }
    std::optional<Classes> classes;
    if (raw>polytomy_batch) classes.emplace(t,d,old);
    // Stream the product in canonical order. Multiplicities account for
    // every distinct swap. First occurrences preserve the original tie
    // break and candidate number. A batch can contain several edges.
    struct Weight { Evidence::Summary* result; Score count,index; };
    std::vector<Weight> weights;
    std::vector<Evidence> batch;
    std::optional<Score> subtotal;
    auto flush=[&] {
        if (batch.empty()) return;
        auto value=detail::score_alternatives(t,d,c.anchor,batch,threads,nullptr,pass);
        if (subtotal && *subtotal!=value) throw Error(4,"inconsistent polytomy batch score");
        subtotal=value;
        std::size_t pos=0;
        for (const auto& edge:batch) for (const auto& alt:edge.alternatives) {
            auto& w=weights.at(pos++);
            w.result->add(alt,w.count,w.index);
        }
        batch.clear();
        weights.clear();
        if (progress) progress->update(checked);
    };
    // With no new leaves the exact projection is the whole tree. Every
    // distinct central exchange destroys its required split, even at a
    // polytomy. All forbidden exchanges still count toward raw evidence.
    const bool locked=b && b->exact && b->m==t.n;
    for (int v:c.inner) {
        int u=c.parent[v];
        Evidence e{u,v,-1,{},{}};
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
            // Only the central split changes. Every other split isolates
            // part of a single incident arm. A central split is therefore
            // represented elsewhere (or trivial) iff one of its sides has
            // at most one arm carrying old tips. This also handles swaps
            // against the parent and partially occupied polytomies.
            auto occupied=[&](int x) {
                return c.parent[u]==x?old[u]<b->m:old[x]>0;
            };
            int a=0,z=0;
            if (b && !locked) {
                for (int x:left) a+=occupied(x);
                for (int y:right) z+=old[y]>0;
            }
            bool required=e.group>=0 && p.counts[e.group]==1;
            auto legal=[&](int x,int y) {
                if (!b || locked) return !locked;
                int i=occupied(x),j=old[y]>0;
                bool identical=(!i && !j) || (a==i && z==j);
                bool adds=a-i+j>=2 && z-j+i>=2;
                return identical || (!required && (!b->exact || !adds));
            };
            if (classes) {
                auto totals=std::make_shared<Evidence::Summary>();
                e.summary=totals;
                auto l=classes->collect(left),r=classes->collect(right);
                for (auto x:l) for (auto y:r) {
                    if (batch.empty() || batch.back().v!=v) batch.push_back({u,v,-1,{},{}});
                    batch.back().alternatives.push_back({x.node,y.node,legal(x.node,y.node)});
                    weights.push_back({totals.get(),x.count*y.count,Score(x.first)*Score(right.size())+y.first});
                    checked+=x.count*y.count;
                    if (weights.size()==polytomy_batch) flush();
                }
            } else {
                e.alternatives.reserve(left.size()*right.size());
                for (int x:left) for (int y:right) {
                    e.alternatives.push_back({x,y,legal(x,y)});
                    if (progress && (++checked%64)==0) progress->update(checked);
                }
            }
        }
        scan.edges.push_back(std::move(e));
    }
    flush();
    if (classes) for (const auto& e:scan.edges) if (e.summary) {
        auto expected=Score(t.adj[e.u].size()-1)*Score(t.adj[e.v].size()-1);
        if (e.n_alt()!=expected) throw Error(4,"incomplete polytomy neighborhood");
    }
    scan.total=detail::score_alternatives(t,d,c.anchor,scan.edges,threads,progress,pass);
    if (subtotal && *subtotal!=scan.total) throw Error(4,"inconsistent polytomy score");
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
        int ei=-1;
        Score ai=-1;
        Alternative chosen{};
        Score delta=0;
        for (int i=0;i<int(scan.edges.size());++i) {
            auto best=scan.edges[i].best_legal();
            if (best && best->second.delta<delta) {
                ei=i; ai=best->first; chosen=best->second; delta=chosen.delta;
            }
        }
        if (ei<0) {
            result.final=std::move(scan);
            return result;
        }
        auto& e=scan.edges[ei];
        t.swap_branches(e.u,e.v,chosen.x,chosen.y);
        result.changes.push_back({ei,ai,scan.total,scan.total+delta,t.version});
    }
}

// Private guide trees often contain several independent local errors.
// Try vertex-disjoint exchanges together. Their gains need not add, so
// compare the exact result with the best individual move before advancing.
// Formal scans still commit one best legal exchange at a time.
Scan detail::polish(Tree& t,const Data& d) {
    if (!t.binary()) throw Error(4,"guide polishing requires a binary tree");
    auto current=examine(t,d,nullptr,1);
    while (current.negative(true)) {
        struct Exchange { int u,v,x,y; Score delta; };
        std::vector<Exchange> moves;
        for (auto& e:current.edges) for (auto& a:e.alternatives)
            if (a.delta<0) moves.push_back({e.u,e.v,a.x,a.y,a.delta});
        std::stable_sort(moves.begin(),moves.end(),[](auto& a,auto& b){return a.delta<b.delta;});
        auto apply=[](Tree& tree,Exchange a){tree.swap_branches(a.u,a.v,a.x,a.y);};
        std::vector<bool> taken(t.size());
        Tree trial=t;
        int count=0;
        for (auto a:moves) {
            if (taken[a.u] || taken[a.v] || taken[a.x] || taken[a.y]) continue;
            apply(trial,a);
            taken[a.u]=taken[a.v]=taken[a.x]=taken[a.y]=true;
            ++count;
        }
        auto next=examine(trial,d,nullptr,1);
        auto single=current.total+moves.front().delta;
        if (count>1 && next.total>single) {
            trial=t;
            apply(trial,moves.front());
            next=examine(trial,d,nullptr,1);
            count=1;
        }
        if (count==1 && next.total!=single) throw Error(4,"private NNI delta mismatch");
        current=std::move(next);
        t=std::move(trial);
    }
    return current;
}
} // namespace ml
