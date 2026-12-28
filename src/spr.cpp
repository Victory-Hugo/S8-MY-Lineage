#include "tbr.hpp"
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
std::vector<Edge> detail::legal_stems(const Tree& t,const Data& d,const Constraint& b,int x,int p) {
    auto row=evaluate_cut(t,d,b,x,p,1,nullptr,false,0,true);
    std::vector<Edge> stems;
    for (auto& choice:row.choices) if (choice.legal) stems.push_back(choice.edge);
    return stems;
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


// Bounded search on small, conflicting trees. One pass scores *every*
// legal destination of every oriented binary prune. If trapped, visit
// distinct tied trees and try a one-step excursion in private scratch
// space. Only a strict improvement can be returned to the caller.
std::optional<detail::ConstrainedTrial> detail::plateau_search(
        const Tree& input,const Data& d,const Constraint& b,Score initial,Score floor,
        std::uint32_t seed,bool deep,PlateauStats& stats,Progress* progress) {
    if (input.n>256 || input.n<5 || initial==floor) return {};
    const auto work=Score(input.n)*input.n*((d.sites.size()+63)/64+1);
    // Small panels can afford more distinct visits. Cap both visits
    // and the estimated n^2 times column-word work before any traversal.
    int visits=deep?24:12;
    auto passes=std::max<std::size_t>(deep?16:5,(deep?49152:16384)/work);
    int limit=int(std::min({std::size_t(visits),passes,(deep?12000000:3000000)/work}));
    if (!limit) return {};
    std::mt19937 random(seed);
    std::set<std::string> seen;
    std::vector<Tree> frontier,excursions;
    auto canonical=[&](const Tree& t){return parse_newick(newick(t,d),d);};
    frontier.push_back(canonical(input));
    seen.insert(newick(input,d));
    Tree best=input;
    Score value=initial;
    int cursor=0,next=0;
    for (int round=0;round<limit && value>floor;++round) {
        // NNI can immediately undo an uphill move. Once all neutral
        // branches have run out, try a second SPR on the unpolished
        // topology. A search state never costs more than best + 1.
        bool uphill=cursor==int(frontier.size());
        if (uphill && next==int(excursions.size())) break;
        Score current=value+uphill;
        Tree state=uphill?std::move(excursions[next++]):std::move(frontier[cursor++]);
        ++stats.sweeps;
        struct Choice {
            Edge prune,where;
            Score value;
            std::uint32_t order;
        };
        std::vector<Choice> moves;
        std::vector<Edge> cuts;
        for (int p=state.n;p<state.size();++p) if (state.adj[p].size()==3)
            for (int x:state.adj[p]) cuts.emplace_back(x,p);
        auto record=[&](Edge cut,Edge where,Score score) {
            ++stats.destinations;
            if (score<=value+1) moves.push_back({cut,where,score,std::uint32_t(random())});
        };
        stats.cuts+=int(cuts.size());
        if (b.bounds.empty() && b.target()==state.n-3 && state.binary()) {
            auto rows=batch_deltas(state,d,cuts,1,current);
            for (int i=0;i<int(cuts.size());++i)
                for (auto [e,delta]:rows[i]) record(cuts[i],e,current+delta);
        } else for (auto [x,p]:cuts) {
            auto r=evaluate_cut(state,d,b,x,p,1,nullptr,false,current,false);
            for (auto& a:r.choices) if (a.legal) record({x,p},a.edge,*a.value);
        }
        if (progress) progress->update(round+1);
        std::sort(moves.begin(),moves.end(),[](const auto& a,const auto& b) {
            return std::tie(a.value,a.order,a.prune,a.where)<std::tie(b.value,b.order,b.prune,b.where);
        });
        int attempts=0,checked=0;
        for (const auto& a:moves) {
            if (attempts>=(deep?20:8) || ++checked>128) break;
            Tree trial=attach(state,a.prune.first,a.prune.second,a.where);
            auto key=newick(trial,d);
            if (!seen.insert(key).second) continue;
            ++attempts;
            stats.ties+=a.value==value;
            stats.uphill+=a.value>value;
            b.check(trial,"plateau candidate");
            if (a.value>value && !uphill && int(excursions.size())<limit)
                excursions.push_back(parse_newick(key,d));
            auto nni=optimize(trial,d,&b,1);
            if ((nni.changes.empty()?nni.final.total:nni.changes.front().before)!=a.value)
                throw Error(4,"plateau attachment score mismatch");
            if (nni.final.total<value) {
                ++stats.improvements;
                value=nni.final.total;
                best=std::move(trial);
                frontier.clear(); cursor=0;
                excursions.clear(); next=0;
                frontier.push_back(canonical(best));
                seen.insert(newick(best,d));
                break;
            }
            if (nni.final.total!=value || int(frontier.size())>=limit) continue;
            if (!nni.changes.empty() && !seen.insert(newick(trial,d)).second) continue;
            frontier.push_back(canonical(trial));
        }
    }
    if (value>=initial) return {};

    return ConstrainedTrial{std::move(best),value,false};
}

bool detail::batch_step(Tree& t,const Data& d,const std::vector<Edge>& cuts,
                        SprStats& stats,int threads,Score& value) {
    auto rows=batch_deltas(t,d,cuts,threads,value);
    Score best=0;
    Edge prune{},destination{};
    stats.prunes+=Score(cuts.size());
    for (int i=0;i<int(cuts.size());++i) {
        stats.attempted+=Score(rows[i].size());
        stats.legal+=Score(rows[i].size());
        stats.scored+=Score(rows[i].size());
        for (auto [edge,delta]:rows[i]) if (delta<best) {
            best=delta; prune=cuts[i]; destination=edge;
        }
    }
    if (best>=0) return false;
    auto trial=attach(t,prune.first,prune.second,destination);
    if (score(trial,d,threads)!=value+best) throw Error(4,"batch SPR full score mismatch");
    trial.validate();
    t=std::move(trial);
    ++stats.accepted;
    value+=best;
    return true;
}

bool detail::scored_spr(Tree& t,const Data& d,const Constraint& b,int x,int p,SprStats& stats,
                        int threads,Score& current) {
    return apply(t,d,b,x,p,stats,threads,nullptr,current,false);
}
namespace {
// The upstream stopping threshold misses the best edge of many new tips once
// the backbone holds a wide range of sequences. Six times that threshold gave
// the same tree as sixteen times on 73,206 tips (see docs/insertion.md).
constexpr double insertion_scale=6;
constexpr double spr_scale=2;
// Exact all-edge insertion, in word operations, for small inputs only.
constexpr double exact_work=2e8;

// Attempts of consecutive rounds share one open-ended meter.
struct Offset final:Progress {
    Progress* ui{};
    Count base{},last{};
    void update(Count n) noexcept override { last=base+n; ui->update(last); }
    void begin(Phase,Count,int) noexcept override {}
    void finish(Phase,Count) noexcept override {}
    void skip(Phase) noexcept override {}
};

// Build several complete trees on the same backbone and keep the lowest score.
// The earlier heuristic stays a candidate, so this never raises its MP.
void insert_wide(Search& out,const Tree& base,const Data& d,const Constraint& b,std::uint32_t seed,
                 int threads,Progress* progress) {
    auto start=Clock::now();
    auto& stats=out.insertion;
    detail::InsertPlan plan;
    for (int i=0;i<d.n();++i) if (!base.active(i)) plan.order.push_back(i);
    // Names, not input positions, so a permuted alignment adds the same tips
    // in the same order.
    std::sort(plan.order.begin(),plan.order.end(),[&](int x,int y){return d.samples[x].id<d.samples[y].id;});
    plan.exhaustive=false;
    plan.scale=stats.scale=insertion_scale;
    plan.trace=[&](const detail::Insertion& x) {
        ++stats.placed;
        stats.tied+=x.ties>1;
        stats.cutoffs+=x.cutoff;
        stats.visited+=x.visited;
    };
    const auto count=plan.order.size();
    auto consider=[&](const std::string& name,Tree tree) {
        b.check(tree,name+" insertion");
        auto value=score(tree,d,threads);
        if (stats.candidates.empty() || value<out.pre_spr) {
            out.tree=std::move(tree);
            out.pre_spr=value;
            stats.chosen=name;
        }
        stats.candidates.emplace_back(name,value);
    };
    if (progress) progress->begin(Phase::insert,count);
    consider("wide",detail::insert_tips(base,d,b.anchor,plan,seed,progress));
    out.initial=out.pre_spr;
    if (progress) progress->finish(Phase::insert,count);
    out.initial_s=elapsed(start);
    start=Clock::now();
    if (progress) progress->begin(Phase::reorder_pass,count,1);
    consider("bounded",extend(base,d,b,seed,threads));
    if (8.0*count*d.n()*(d.sites.size()/64+1)<=exact_work) {
        auto tree=base;
        detail::insert_exact(tree,d,b.anchor,plan.order,seed,threads);
        consider("exact",std::move(tree));
    }
    if (progress) progress->finish(Phase::reorder,1);
    out.reorder_rounds=stats.chosen!="wide";
    out.reorder_s=elapsed(start);
}
} // namespace

void detail::exact_cuts(Tree& t,const Data& d,const Constraint& b,std::uint32_t seed,int budget,int threads,
                        SprStats& stats,Score& current,Progress* progress,std::uint64_t counted) {
    auto floor=lower_bound(d);
    std::mt19937 rng(seed);
    auto order=cuts(t,b,rng);
    int cursor=0;
    stats.stop_reason="prune_limit";
    for (int i=0;i<budget;++i) {
        bool optimum=current==floor;
        if (optimum && i>=4) { stats.stop_reason="site_lower_bound"; break; }
        if (cursor>=int(order.size())) { stats.stop_reason="all_cuts_exhausted"; break; }
        auto [x,p]=order[cursor++];
        if (apply(t,d,b,x,p,stats,threads,nullptr,current,optimum)) {
            order=cuts(t,b,rng); cursor=0;
        }
        if (progress) progress->update(counted+stats.prunes);
    }
}

Search constrained(const Data& d,const Constraint& b,std::uint32_t seed,int threads,Progress* progress,
                   Placement mode) {
    Search out;
    auto start=Clock::now();
    Tree base=b.exact ? b.old : refine_tree(b.old,d);
    base=parse_newick(newick(base,d),d);
    auto check=project(base,b);
    if (check.lost || (b.exact && check.added)) throw Error(3,"invalid initial old projection");
    const bool wide=mode!=Placement::legacy && base.binary();
    if (wide && b.m<d.n()) {
        insert_wide(out,base,d,b,seed,threads,progress);
    } else {
        out.tree=extend(std::move(base),d,b,seed,threads,&out,progress);
        b.check(out.tree,"insertion");
        out.pre_spr=score(out.tree,d,threads);
        if (!out.reorder_rounds) out.initial=out.pre_spr;
        out.initial_s=elapsed(start)-out.reorder_s;
    }
    out.post_spr=out.pre_spr;
    start=Clock::now();
    if (progress) progress->begin(Phase::prune);
    Offset meter;
    meter.ui=progress;
    if (wide) for (int round=0;round<3 && out.post_spr>lower_bound(d);++round) {
        // A round usually ends after a pass over every directed edge without
        // improvement. Another one, starting from fresh ancestral states, is
        // worthwhile only while it still pays.
        auto r=detail::sparse_spr(out.tree,d,b,seed+round,Score(30)*d.n(),threads,progress?&meter:nullptr,
                                  spr_scale);
        meter.base=meter.last;
        out.post_spr=r.after;
        out.sparse.push_back(r);
        if ((r.before-r.after)*10000<=r.before) break;
    }
    detail::exact_cuts(out.tree,d,b,seed,d.n()<=32 ? 30*d.n() : std::clamp(50000/d.n(),12,192),
                       threads,out.spr,out.post_spr,progress,meter.base);
    b.check(out.tree,"post SPR");
    if (out.post_spr!=score(out.tree,d,threads)) throw Error(4,"SPR snapshot mismatch");
    out.spr_s=elapsed(start);
    if (progress) progress->finish(Phase::prune,meter.base+out.spr.prunes);
    return out;
}
} // namespace ml
