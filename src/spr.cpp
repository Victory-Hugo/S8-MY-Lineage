#include "regions.hpp"
#include <numeric>
#include <random>

namespace ml {
namespace {
struct Summary {
    int k{},lo{INT32_MAX},hi{};
    Summary operator+(const Summary& b) const {
        return {k+b.k,std::min(lo,b.lo),std::max(hi,b.hi)};
    }
};
// For a move from one residual edge to its child only two sides change:
// lose the subtree below the incoming edge, gain the residual complement of
// the outgoing subtree. The opposite side always includes X. Track the
// multiplicity change even when several full edges represent one old split.
struct PathCounts {
    const Constraint& b;
    std::vector<int> counts;
    int missing{}, extra{};
    PathCounts(const Tree& t,const Constraint& b) : b(b),counts(project(t,b).counts) {}
    void change(Summary side,Summary other,int delta) {
        if (side.k<2 || other.k<2) return;
        if (side.lo==1) side=other;
        if (side.hi-side.lo+1==side.k) {
            auto hit=b.index.find(key(side.lo,side.hi));
            if (hit!=b.index.end()) {
                int& n=counts[hit->second];
                missing-=n==0;
                n+=delta;
                if (n<0) throw Error(4,"SPR projection counter underflow");
                missing+=n==0;
                return;
            }
        }
        extra+=delta; // exact starts with zero, refine ignores this count
    }
};
Tree detach(const Tree& t,int x,int p) {
    Tree f=t;
    f.cut(x,p);
    if (f.adj[p].size()==2) {
        int a=f.adj[p][0], b=f.adj[p][1];
        f.cut(p,a); f.cut(p,b); f.link(a,b);
    }
    return f;
}
Tree attach(const Tree& t,int x,int p,Edge e) {
    Tree f=detach(t,x,p);
    auto [a,b]=e;
    int joint=f.active(p) ? f.node() : p;
    f.cut(a,b); f.link(joint,a); f.link(joint,b); f.link(joint,x);
    return f;
}
Regraft evaluate_cut(const Tree& t,const Data& d,const Constraint& b,int x,int p,
                     int threads,const std::vector<Edge>* only,bool all_scores,Score current,
                     bool optimum,const std::vector<int>* omit=nullptr) {
    Regraft out;
    out.before=current;
    if (t.leaf(p) || std::find(t.adj[p].begin(),t.adj[p].end(),x)==t.adj[p].end())
        throw Error(4,"invalid directed SPR cut");
    Orientation o(t,p);
    std::vector<Summary> sub(t.size()), outside(t.size());
    std::vector<std::vector<int>> children(t.size());
    for (int u:o.order) if (u!=p) children[o.parent[u]].push_back(u);
    for (auto it=o.order.rbegin();it!=o.order.rend();++it) {
        int u=*it;
        if (t.leaf(u) && b.rank[u]) sub[u]={1,b.rank[u],b.rank[u]};
        if (u!=p) sub[o.parent[u]]=sub[o.parent[u]]+sub[u];
    }
    auto cut=sub[x];
    out.old=cut.k;
    // outside[u] excludes both u's subtree and the entire pruned component.
    std::vector<bool> detached(t.size());
    detached[x]=true;
    int anchor=-1;
    for (int u:o.order) {
        if (detached[u]) {
            for (int v:children[u]) detached[v]=true;
            continue;
        }
        if (t.leaf(u)) anchor=u;
        auto sum=outside[u];
        for (int v:children[u]) if (v!=x) {
            outside[v]=sum; sum=sum+sub[v];
        }
        sum={};
        for (auto it=children[u].rbegin();it!=children[u].rend();++it) if (*it!=x) {
            outside[*it]=outside[*it]+sum;
            sum=sum+sub[*it];
        }
    }
    auto record=[&](int a,int c,bool legal) {
        auto edge=ordered(a,c);
        if (!only || std::any_of(only->begin(),only->end(),[&](Edge e){
                return ordered(e.first,e.second)==edge;
            })) out.choices.push_back({edge,legal,std::nullopt});
    };
    if (t.adj[p].size()!=3) {
        // A true polytomy would keep the cut vertex and add one more joint.
        // Every edge regraft would exceed the strict resolution bound.
        for (int u:o.order) if (u!=p && !detached[u]) record(o.parent[u],u,false);
    } else {
        PathCounts track(t,b);
        std::vector<int> stack;
        for (int v:children[p]) if (v!=x)
            for (int w:children[v]) stack.push_back(w);
        while (!stack.empty()) {
            int event=stack.back(); stack.pop_back();
            int v=event<0 ? ~event : event;
            int u=o.parent[v];
            if (event<0) {
                track.change(outside[v],sub[v]+cut,-1);
                track.change(sub[u],outside[u]+cut,1);
            } else {
                track.change(sub[u],outside[u]+cut,-1);
                track.change(outside[v],sub[v]+cut,1);
                record(u,v,track.missing==0 && (!b.exact || !track.extra));
                stack.push_back(~v);
                for (int w:children[v]) stack.push_back(w);
            }
        }
        if (track.missing || track.extra) throw Error(4,"SPR path rollback failed");
    }
    std::sort(out.choices.begin(),out.choices.end(),
              [](const auto& a,const auto& c){return a.edge<c.edge;});
    if (optimum) return out;
    std::vector<Edge> edges;
    for (auto& dest:out.choices) if (dest.legal || all_scores) edges.push_back(dest.edge);
    if (!edges.empty()) {
        auto components=detach(t,x,p);
        auto values=detail::attachment_scores(components,d,x,anchor,edges,threads);
        // For a filtered proposal the ranking changes, but keep each
        // destination's score on the original columns for acceptance.
        std::vector<Score> removed;
        if (omit) removed=detail::attachment_scores(components,d,x,anchor,edges,threads,omit);
        int j=0;
        Score minimum=INT64_MAX;
        for (int i=0;i<int(out.choices.size());++i) {
            auto& dest=out.choices[i];
            if (!dest.legal && !all_scores) continue;
            dest.value=values[j];
            auto rank=values[j]-(omit?removed[j]:0);
            ++j;
            if (dest.legal && rank<minimum) { minimum=rank; out.best=i; }
        }
    }
    return out;
}

bool apply(Tree& t,const Data& d,const Constraint& b,int x,int p,SprStats& stats,
           int threads,const std::vector<Edge>* only,Score& current,bool optimum) {
    auto result=evaluate_cut(t,d,b,x,p,threads,only,false,current,optimum);
    ++stats.prunes;
    stats.prunes_with_old+=result.old>0;
    for (auto& dest:result.choices) {
        ++stats.attempted;
        stats.legal+=dest.legal;
        stats.rejected_constraints+=!dest.legal;
        stats.scored+=dest.value.has_value();
        stats.bounded+=optimum && dest.legal;
#ifndef NDEBUG
        stats.witnesses.push_back("try cut="+std::to_string(x)+"->"+std::to_string(p)+
            " old="+std::to_string(result.old)+" edge="+std::to_string(dest.edge.first)+
            ","+std::to_string(dest.edge.second)+" projection="+
            (dest.legal?"legal":"rejected")+" mp="+std::to_string(current)+"->"+
            (dest.value?std::to_string(*dest.value):optimum && dest.legal?"bounded":"NA"));
#endif
        if (result.old) {
            ++stats.attempted_with_old;
            stats.legal_with_old+=dest.legal;
        }
    }
    if (result.best<0) return false;
    auto& best=result.choices[result.best];
    if (*best.value>=current) return false;
    // Transactional commit. The caller's tree is untouched on any rejection.
    auto candidate=attach(t,x,p,best.edge);
    b.check(candidate,"SPR");
    if (score(candidate,d,threads)!=*best.value)
        throw Error(4,"SPR local score differs from full recomputation");
#ifdef NDEBUG
    if (stats.witnesses.size()<32 || d.n()<=32)
#endif
        stats.witnesses.push_back("cut="+std::to_string(x)+"->"+std::to_string(p)+
            " old="+std::to_string(result.old)+" edge="+std::to_string(best.edge.first)+
            ","+std::to_string(best.edge.second)+" projection=path+full mp="+
            std::to_string(current)+"->"+std::to_string(*best.value));
    t=std::move(candidate);
    current=*best.value;
    ++stats.accepted;
    stats.accepted_with_old+=result.old>0;
    return true;
}

// Stratify the two orientations of each edge. On a bounded search even a
// very small class (e.g. an old cherry) can be reached in the first round.
std::vector<Edge> cuts(const Tree& t,const Constraint& b,std::mt19937& rng) {
    Orientation r(t,b.anchor);
    std::vector<int> old(t.size()),leaves(t.size());
    std::array<std::vector<Edge>,4> pool;
    for (auto i=r.order.rbegin();i!=r.order.rend();++i) {
        int v=*i;
        if (v==b.anchor) break;
        if (t.leaf(v)) { leaves[v]=1; old[v]=b.rank[v]>0; }
        int u=r.parent[v];
        old[u]+=old[v]; leaves[u]+=leaves[v];
        auto add=[&](int x,int p,int m,int n) {
            if (t.leaf(p) || n>t.n-3) return;
            int kind=m==0 ? 3 : m<n ? 1 : m>1 ? 0 : 2;
            pool[kind].emplace_back(x,p);
        };
        add(v,u,old[v],leaves[v]);
        add(u,v,b.m-old[v],t.n-leaves[v]);
    }
    for (auto& group:pool) std::shuffle(group.begin(),group.end(),rng);
    std::vector<Edge> result;
    for (bool more=true;more;) {
        more=false;
        for (auto& group:pool) if (!group.empty()) {
            result.push_back(group.back()); group.pop_back(); more=true;
        }
    }
    return result;
}
} // namespace

Regraft regrafts(const Tree& t,const Data& d,const Constraint& b,int x,int p,int threads,
                 const std::vector<Edge>* only,bool all_scores) {
    b.check(t,"before directed SPR");
    return evaluate_cut(t,d,b,x,p,threads,only,all_scores,score(t,d,threads),false);
}
bool spr_step(Tree& t,const Data& d,const Constraint& b,int x,int p,SprStats& stats,
              int threads,const std::vector<Edge>* only) {
    b.check(t,"before directed SPR");
    auto value=score(t,d,threads);
    return apply(t,d,b,x,p,stats,threads,only,value,false);
}
std::optional<detail::ConstrainedTrial> detail::guided_spr(const Tree& t,const Data& d,const Constraint& b,
                  Edge cut,SprStats& stats,int threads,Score current,const std::vector<int>* omit) {
    auto [x,p]=cut;
    auto r=evaluate_cut(t,d,b,x,p,threads,nullptr,false,current,false,omit);
    ++stats.prunes;
    stats.prunes_with_old+=r.old>0;
    for (auto& dest:r.choices) {
        ++stats.attempted;
        stats.legal+=dest.legal;
        stats.rejected_constraints+=!dest.legal;
        stats.scored+=dest.value.has_value();
        if (r.old) {
            ++stats.attempted_with_old;
            stats.legal_with_old+=dest.legal;
        }
    }
    if (r.best<0) return std::nullopt;
    auto& best=r.choices[r.best];
    auto candidate=attach(t,x,p,best.edge);
    b.check(candidate,"constrained regional restart");
    return ConstrainedTrial{std::move(candidate),*best.value,r.old>0};
}

bool detail::scored_spr(Tree& t,const Data& d,const Constraint& b,int x,int p,SprStats& stats,
                        int threads,Score& current) {
    return apply(t,d,b,x,p,stats,threads,nullptr,current,false);
}
Search constrained(const Data& d,const Constraint& b,std::uint32_t seed,int threads,Progress* progress) {
    Search out;
    auto start=Clock::now();
    Tree base=b.exact ? b.old : refine_tree(b.old,d);
    base=parse_newick(newick(base,d),d);
    auto check=project(base,b);
    if (check.lost || (b.exact && check.added)) throw Error(3,"invalid initial old projection");
    out.tree=extend(std::move(base),d,b,seed,threads,&out,progress);
    b.check(out.tree,"insertion");
    out.pre_spr=out.post_spr=score(out.tree,d,threads);
    if (!out.reorder_rounds) out.initial=out.pre_spr;
    out.initial_s=elapsed(start)-out.reorder_s;
    start=Clock::now();
    if (progress) progress->begin(Phase::prune);
    auto floor=lower_bound(d);
    std::mt19937 rng(seed);
    auto order=cuts(out.tree,b,rng);
    int cursor=0;
    int budget=d.n()<=32 ? 30*d.n() : std::clamp(50000/d.n(),12,192);
    out.spr.stop_reason="prune_limit";
    for (int i=0;i<budget;++i) {
        bool optimum=out.post_spr==floor;
        if (optimum && i>=4) { out.spr.stop_reason="site_lower_bound"; break; }
        if (cursor>=int(order.size())) { out.spr.stop_reason="all_cuts_exhausted"; break; }
        auto [x,p]=order[cursor++];
        if (apply(out.tree,d,b,x,p,out.spr,threads,nullptr,out.post_spr,optimum)) {
            order=cuts(out.tree,b,rng); cursor=0;
        }
        if (progress) progress->update(out.spr.prunes);
    }
    b.check(out.tree,"post SPR");
    if (out.post_spr!=score(out.tree,d,threads)) throw Error(4,"SPR snapshot mismatch");
    out.spr_s=elapsed(start);
    if (progress) progress->finish(Phase::prune,out.spr.prunes);
    return out;
}
} // namespace ml
