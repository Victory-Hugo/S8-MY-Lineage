#include "regions.hpp"
#include "neighborhood.hpp"
#include "tbr.hpp"
#include "mylineage/regional_graft.hpp"

#include <future>
#include <memory>
#include <numeric>
#include <random>
#include <tuple>

namespace ml {
namespace {
struct Limits { int regions,starts,cuts,rounds; };
constexpr Limits adaptive{16,5,8,2}, thorough{48,10,32,5};
struct Proposal {
    Tree tree;
    std::string folded;
    bool repeat{},reused{};
};
// Local starts use a single worker apiece. Only the caller's own start is
// allowed to refresh the region meter while that worker is inside Delphy.
struct Pulse final:Progress {
    Progress* ui{};
    int completed{};
    void update(Count) noexcept override { ui->update(completed); }
    void begin(Phase,Count,int) noexcept override { update(0); }
    void finish(Phase,Count) noexcept override { update(0); }
    void skip(Phase) noexcept override {}
};

Tree restart_old(const Data& d,const Constraint& b,std::uint32_t seed,Progress* pulse) {
    Tree base=parse_newick(newick(b.old,d),d);
    if (!b.exact) {
        // Resolve only the free nodes of the given backbone. Starting from
        // the canonical order makes a permuted Newick equally reproducible.
        std::mt19937 rng(seed);
        for (int u=base.n;u<base.size();++u) if (base.adj[u].size()>3) {
            auto pool=base.adj[u];
            std::shuffle(pool.begin(),pool.end(),rng);
            while (pool.size()>3) {
                int x=pool.back(); pool.pop_back();
                int y=pool.back(); pool.pop_back();
                int node=base.node();
                base.cut(u,x); base.cut(u,y);
                base.link(u,node); base.link(node,x); base.link(node,y);
                pool.insert(pool.begin(),node);
            }
        }
    }
    // Constrained exact cuts are budgeted once per region after proposal
    // selection, never multiplied by the number of independent starts.
    return extend(std::move(base),d,b,seed,1,nullptr,pulse);
}
Proposal restart(const Data& data,const Constraint* b,std::uint32_t seed,Progress* pulse=nullptr,
                 const std::string* reference=nullptr) {
    bool repeated=false;
    Tree candidate=b?restart_old(data,*b,seed,pulse):
                   reference?detail::restart_free(data,seed,pulse,*reference,repeated):
                   de_novo(data,seed,1,pulse).tree;
    if (repeated) return {std::move(candidate),{},true};
    auto scan=reference && data.n()>=detail::large_guide ? detail::polish(candidate,data)
                                                       : optimize(candidate,data,b,1,pulse).final;
    auto folded=collapse(candidate,data,b,scan);
    return {std::move(candidate),newick(folded.tree,data)};
}
Constraint free_backbone(const Data& d) {
    // Three leaves have no required non-trivial split. Use the exact same
    // all-destinations SPR implementation as in constrained tree extension.
    Tree star(d.n());
    int center=star.node();
    for (int i=0;i<3;++i) star.link(i,center);
    return Constraint(star,d,false);
}
bool high_missing(const Site& col,int k) {
    int called=std::accumulate(col.counts.begin(),col.counts.end(),0);
    return Score(k-called)*10>k;
}
int quality(Refinement& r,const Data& data,int region,bool diagnostics) {
    int dropped=0;
    for (const auto& col:data.sites) {
        if (!high_missing(col,data.n()) ||
            std::count_if(col.counts.begin(),col.counts.end(),[](int n){return n>0;})<2) continue;
        ++dropped;
        if (diagnostics) detail::report(r,{region,"high_missing",col.pos,col.pos,-1,
            data.n()-std::accumulate(col.counts.begin(),col.counts.end(),0),data.n(),"variable",0,"unfiltered"});
    }
    return dropped;
}
using detail::Region;

struct Engine {
    Tree& tree;
    Nni& nni;
    const Data& data;
    const Constraint* backbone;
    std::uint32_t seed;
    int threads;
    bool diagnostics;
    Progress* progress;
    Pulse pulse;
    Refinement result;
    Score floor;
    std::optional<Constraint> unconstrained;
    detail::LeafSets seen;
    std::vector<Base> settled;
    std::uint64_t proof_version{};
    std::optional<detail::Signals> cached;
    std::uint64_t cache_version{};

    // Initial lower-bound witnesses remain valid globally, but the set
    // that attains them, and all edge messages, depend on the topology.
    const detail::Signals& signals(bool bounds) {
        if (!cached || tree.version!=cache_version || (bounds && cached->potential.empty())) {
            Canonical c(tree,data);
            cached.reset();
            cached.emplace(detail::characterize(tree,data,c.anchor,threads,result.best,
                {.events=true,.bounds=bounds,.recurrent_only=true,
                 .settled=tree.version==proof_version && !settled.empty()?&settled:nullptr}));
            cache_version=tree.version;
        }
        return *cached;
    }

    // Unfiltered starts depend only on the panel and seed. Store only
    // fully explored local proposals. Never cache an exterior score or
    // a graft location across stages. Keys include all leaf indices.
    struct Saved { std::string topology,folded; };
    using StartKey=std::tuple<std::vector<int>,bool,int>;
    std::map<StartKey,Saved> starts;
    std::size_t space=8u<<20;

    std::map<std::pair<Score,std::string>,Tree> reservoir;
    void offer(const Tree& t,Score value,const std::string& signature) {
        if (t.n>256 || t.n!=data.n()) return;
        reservoir.try_emplace(std::pair{value,signature},t);
        if (reservoir.size()>5) reservoir.erase(std::prev(reservoir.end()));
    }

    Engine(Tree& t,Nni& n,const Data& d,const Constraint* b,std::uint32_t k,int jobs,
           bool diag,Progress* p) :tree(t),nni(n),data(d),backbone(b),seed(k),threads(jobs),
           diagnostics(diag),progress(p),floor(lower_bound(d)) {
        result.baseline=result.best=n.final.total;
        pulse.ui=progress;
    }
    const Constraint& rules() {
        if (backbone) return *backbone;
        if (!unconstrained) unconstrained.emplace(free_backbone(data));
        return *unconstrained;
    }
    // At most four different proposals can be needed to report three
    // alternatives once the final primary is excluded.
    void remember(const Tree& t,Score value,int region,const std::string& source) {
        auto& a=result.alternatives;
        if (!diagnostics || (a.size()==4 && value>a.back().value)) return;
        auto sig=newick(t,data);
        for (const auto& x:a) if (x.signature==sig) {
            if (x.value!=value) throw Error(4,"inconsistent alternate score");
            return;
        }
        a.push_back({t,value,region,source,std::move(sig)});
        std::sort(a.begin(),a.end(),[](auto& x,auto& y){
            return std::tie(x.value,x.signature)<std::tie(y.value,y.signature);
        });
        if (a.size()>4) a.pop_back();
    }
    void commit(Tree candidate,Score value,RegionLog* log=nullptr) {
        if (value>=result.best) throw Error(4,"non-improving region");
        candidate.validate();
        if (backbone) backbone->check(candidate,"regional candidate");
        if (score(candidate,data,threads)!=value) throw Error(4,"regional increment differs from full score");
        candidate.version=tree.version+1;
        tree=std::move(candidate);
        result.best=value;
        if (log) {
            log->accepted=true;
            log->after=value;
            ++result.accepted;
        }
    }
    void refresh() {
        if (tree.version==nni.final.version) return;
        auto next=optimize(tree,data,backbone,threads,progress);
        if (next.final.total>result.best || next.final.negative(true) ||
            (!next.changes.empty() && next.changes.front().before!=result.best))
            throw Error(4,"NNI after regional search disagrees with committed score");
        if (backbone) backbone->check(tree,"regional NNI");
        result.rescans+=next.passes;
        result.best=next.final.total;
        nni.passes+=next.passes;
        nni.changes.insert(nni.changes.end(),next.changes.begin(),next.changes.end());
        nni.final=std::move(next.final);
    }
    // Evaluate each selected cut against all legal residual edges. A
    // successful movement invalidates both scores and directed node IDs.
    void exact(Tree& work,const Data& d,const RegionalGraft* graft,Edge& attachment,Score& value,
               int limit,const std::vector<int>& instability,const std::vector<int>* restrict) {
        auto& stats=result.spr;
        int cursor=0;
        std::vector<Edge> cuts;
        bool rebuild=true;
        for (int i=0;i<limit;++i) {
            if (value==(graft?std::max(floor,graft->bound()):floor)) { result.bounded+=limit-i; break; }
            if (rebuild) {
                if (&work==&tree) {
                    cuts=detail::priority_cuts(work,d,signals(true),restrict,instability);
                } else {
                    Canonical canon(work,d);
                    auto local=graft?score(work,d,threads):value;
                    auto evidence=detail::characterize(work,d,canon.anchor,threads,local,
                                      {.events=true,.bounds=!graft,.recurrent_only=true});
                    cuts=detail::priority_cuts(work,d,evidence,restrict,instability);
                }
                rebuild=false; cursor=0;
            }
            if (cursor>=int(cuts.size())) break;
            if (!graft && !backbone && work.size()<=(1<<18)) {
                // On small panels immediately revisit priorities after a
                // better placement. Large trees amortize the two traversals.
                int width=work.n<=256?1:8;
                int count=std::min({limit-i,int(cuts.size())-cursor,width,(1<<18)/work.size()});
                std::vector<Edge> batch(cuts.begin()+cursor,cuts.begin()+cursor+count);
                rebuild=detail::batch_step(work,d,batch,stats,threads,value);
                cursor+=count;
                i+=count-1;
                if (progress && &work==&tree) progress->update(i+1);
                continue;
            }
            auto [x,p]=cuts[cursor++];
            if (graft) {
                rebuild=graft->spr(work,attachment,x,p,value,stats);
                ++result.cache_hits;
            } else rebuild=detail::scored_spr(work,d,rules(),x,p,stats,threads,value);
            if (progress && &work==&tree) progress->update(i+1);
        }
    }

    void mixed(const Region&,const detail::Panel&,RegionLog&,const Limits&);
    void rebuild(const Region&,const detail::Panel&,RegionLog&,const Limits&,std::uint64_t);
    void visit(const Region&,int round,const Limits&);
    void plateau(bool deep);
    void stage(const Limits&,int first);
    Refinement run(SearchMode);
};

// A partial region containing old tips cannot be independently rebuilt.
// Keep the original backbone present and test directed moves of the chosen
// components, including those containing old leaves, against the entire tree.
void Engine::mixed(const Region& region,const detail::Panel& panel,RegionLog& log,const Limits& limit) {
    log.strategy="constrained_spr";
    auto cuts=detail::priority_cuts(tree,data,signals(true),&region.ids,{});
    std::vector<int> omit;
    for (int j=0;j<log.sites;++j)
        if (high_missing(panel.data.sites[j],log.n)) omit.push_back(panel.sites[j]);
    // Non-improving cuts can still be informative on the masked panel.
    if (!omit.empty() && cuts.empty()) {
        auto unbounded=signals(true);
        unbounded.potential.clear();
        cuts=detail::priority_cuts(tree,data,unbounded,&region.ids,{});
    }
    auto key=detail::region_key(data,region.ids);
    int attempts=std::min(limit.starts,int(cuts.size())+int(!omit.empty() && !cuts.empty()));
    Tree trial=tree;
    Score best=result.best,low=INT64_MAX;
    std::string signature=newick(tree,data);
    bool with_old=false;
    log.splits=tree.inner_count();
    for (int i=0;i<attempts;++i) {
        bool mask=i==attempts-1 && !omit.empty();
        auto start=detail::start_seed(seed,key,i);
        // The leading cut is deterministic. Perturb the order of other
        // high-priority cuts to explore alternative legal starting points.
        if (i && !mask) {
            int pool=std::min(int(cuts.size())-i,limit.starts);
            std::swap(cuts[i],cuts[i+int(start%pool)]);
        }
        auto t=detail::guided_spr(tree,data,*backbone,cuts[mask?0:i],result.spr,threads,
                                  result.best,mask?&omit:nullptr);
        if (!t) continue;
        auto source=std::string(mask?"filtered_spr_":"constrained_spr_")+std::to_string(i+1);
        auto diff=detail::differences(tree,t->tree,data);
        ++result.starts;
        ++log.starts;
        log.sources.push_back(source); log.seeds.push_back(start);
        log.scores.push_back(t->value); log.overlaps.push_back(diff.common);
        log.changes.push_back(int(diff.tips.size()));
        if (t->value<low) { low=t->value; log.ties=1; log.common=diff.common; }
        else if (t->value==low) ++log.ties;
        if (diagnostics) {
            for (int v:diff.tips)
                detail::report(result,{log.id,"placement",0,0,v,1,1,"start_vs_input",t->value-log.before,source});
            remember(t->tree,t->value,log.id,source);
        }
        if (t->value<best || (t->value==best && newick(t->tree,data)<signature)) {
            trial=std::move(t->tree);
            best=t->value;
            with_old=t->old;
            signature=newick(trial,data);
        }
    }
    if (best<result.best) {
        ++result.spr.accepted;
        result.spr.accepted_with_old+=with_old;
    }
    Edge unused{};
    exact(trial,data,nullptr,unused,best,limit.cuts-attempts,{},&region.ids);
    if (best<result.best) {
        remember(trial,best,log.id,log.strategy);
        commit(std::move(trial),best,&log);
    }
    log.stop=log.accepted?"improved":cuts.empty()?"no_eligible_cut":"no_gain";
}

void Engine::rebuild(const Region& region,const detail::Panel& panel,RegionLog& log,
                     const Limits& limit,std::uint64_t key) {
    const auto& local=panel.data;
    const auto* b=region.old?backbone:nullptr;
    std::unique_ptr<RegionalGraft> graft;
    if (log.n!=data.n()) {
        auto edge=detail::boundary_edge(tree,region.ids);
        if (!edge) { log.stop="boundary_changed"; return; }
        graft=std::make_unique<RegionalGraft>(tree,data,edge->first,edge->second,region.ids,
                                              local,panel.sites,result.best,threads);
        log.patterns=graft->patterns();
        result.patterns+=log.patterns;
        log.strategy="regional";
        if (result.best==graft->bound() && !log.removed) {
            log.stop="region_lower_bound";
            ++result.bounded;
            return;
        }
    } else log.strategy=b?"constrained_restart":"restart";
    const Tree& orig=graft?graft->original():tree;
    Tree work=orig;
    Edge attachment=graft?graft->original_edge():Edge{};
    Score best=result.best;
    struct Scored {
        Tree tree;
        Edge edge;
        Score value;
        detail::Differences diff;
    };
    std::map<std::string,Scored> cache;
    const auto original_signature=newick(work,local);
    auto best_signature=original_signature;
    auto assemble=[&](const Tree& t,Edge edge){ return graft?graft->assemble(t,edge):t; };
    if (graft) {
        // The exterior may be better placed on another edge of the original
        // unrooted regional topology even before changing internal splits.
        Edge e;
        auto value=graft->evaluate(orig,e);
        auto diff=detail::Differences{};
        diff.common=orig.inner_count();
        cache.emplace(best_signature,Scored{orig,e,value,std::move(diff)});
        if (value>best) throw Error(4,"original placement not recovered");
        if (value<best) {
            best=value; attachment=e;
            if (diagnostics) remember(assemble(work,e),value,log.id,"reattach");
        }
        ++result.cache_hits;
        result.evaluations+=2*log.n-3;
    } else {
        detail::Differences diff;
        diff.common=orig.inner_count();
        cache.emplace(best_signature,Scored{orig,{},best,std::move(diff)});
    }
    std::vector<int> instability(log.n);
    std::optional<detail::Panel> filtered;
    if (log.removed && log.removed<log.sites) {
        std::vector<int> ids(log.n);
        std::iota(ids.begin(),ids.end(),0);
        filtered=detail::subset(local,ids,true);
    }
    const auto bound=graft?std::max(floor,graft->bound()):floor;
    // Avoid repeating stochastic optimization on highly resolved
    // panels. Keep the original observation matrix for every comparison.
    const bool probe=!b && log.n>=32 && 20LL*log.weak<=log.inner;
    const bool compact=probe && graft && log.n>=detail::large_guide;
    const int raw_count=compact ? (limit.starts==adaptive.starts?3:4)
                                : limit.starts-int(filtered.has_value());
    bool unchanged=true;
    int repeated=0;
    Score low=INT64_MAX;
    int stale=0;
    std::string folded;
    const bool reusable=result.mode==SearchMode::thorough && log.n>=128 && !b;
    auto evaluate=[&](Proposal trial,int index,bool masked) {
        auto signature=newick(trial.tree,local);
        if (reusable && limit.starts==adaptive.starts && !masked && !trial.repeat) {
            auto bytes=region.ids.size()*sizeof(int)+signature.size()+trial.folded.size();
            if (bytes<=space) {
                starts.emplace(StartKey{region.ids,probe,index},Saved{signature,trial.folded});
                space-=bytes;
            }
        }
        result.reused_starts+=trial.reused;
        unchanged&=signature==original_signature;
        repeated+=trial.repeat;
        auto hit=cache.find(signature);
        if (hit==cache.end()) {
            Edge dest{};
            auto cost=graft?graft->evaluate(trial.tree,dest):score(trial.tree,local,threads);
            auto changed=detail::differences(orig,trial.tree,local);
            hit=cache.emplace(signature,Scored{std::move(trial.tree),dest,cost,std::move(changed)}).first;
            result.evaluations+=graft?2*log.n-3:1;
            result.cache_hits+=graft!=nullptr;
        } else ++result.duplicates;
        const auto& [candidate,edge,value,diff]=hit->second;
        if (!graft) offer(candidate,value,signature);
        std::string source=trial.reused?"reused_start_":
                           masked?(trial.repeat?"filtered_repeat_":"filtered_"):
                                  (trial.repeat?"guide_repeat_":"start_");
        source+=std::to_string(index+1);
        ++log.starts;
        ++result.starts;
        log.seeds.push_back(detail::start_seed(seed,key,index));
        log.sources.push_back(source);
        log.scores.push_back(value);
        log.overlaps.push_back(diff.common);
        log.changes.push_back(int(diff.tips.size()));
        log.splits=orig.inner_count();
        if (value<low) { low=value; log.ties=1; log.common=diff.common; }
        else if (value==low) ++log.ties;
        for (int v:diff.tips) {
            ++instability[v];
            if (diagnostics)
                detail::report(result,{log.id,"placement",0,0,region.ids[v],1,1,"start_vs_input",
                                       value-log.before,source});
        }
        if (diagnostics && (result.alternatives.size()<4 || value<=result.alternatives.back().value))
            remember(assemble(candidate,edge),value,log.id,source);
        if (!masked) {
            if (value<best || folded!=trial.folded) stale=0;
            else ++stale;
            if (value<=best || folded.empty()) folded=trial.folded;
        }
        if (value<best || (value==best && signature<best_signature)) {
            best=value;
            best_signature=signature;
            work=candidate;
            attachment=edge;
        }
    };
    const bool saturated=best==bound;
    const bool together=filtered && raw_count<=4 && !saturated;
    auto wave=[&](int begin,int end) {
        // Bound concurrent Delphy scratch storage independently of -t.
        int jobs=std::min({threads,5,end-begin});
        if (local.unknown_calls>2000000 || local.sites.size()>100000) jobs=std::min(jobs,2);
        for (int a=begin;a<end;a+=jobs) {
            int stop=std::min(end,a+jobs);
            result.peak_workers=std::max(result.peak_workers,stop-a);
            auto start=[&](int i) {
                if (reusable && limit.starts==thorough.starts && i<raw_count) {
                    auto hit=starts.find(StartKey{region.ids,probe,i});
                    if (hit!=starts.end()) {
                        const auto& saved=hit->second;
                        return Proposal{parse_newick(saved.topology,local),saved.folded,false,true};
                    }
                }
                return restart(together && i==raw_count?filtered->data:local,b,
                               detail::start_seed(seed,key,i),i==a && progress?&pulse:nullptr,
                               probe?&original_signature:nullptr);
            };
            std::vector<std::future<Proposal>> pending;
            for (int i=a+1;i<stop;++i) pending.push_back(std::async(std::launch::async,start,i));
            std::vector<Proposal> trials;
            trials.push_back(start(a));
            for (auto& p:pending) trials.push_back(p.get());
            for (int i=a;i<stop;++i) evaluate(std::move(trials[i-a]),i,together && i==raw_count);
        }
    };
    int end=saturated?0:std::min(4,raw_count);
    wave(0,end+int(together));
    while (end<raw_count && stale<3 && best>bound) {
        int stop=std::min(end+3,raw_count);
        wave(end,stop);
        end=stop;
    }
    log.stop=best==floor?((result.incompatible || result.pinned)?"conflict_lower_bound":"site_lower_bound"):
             best==bound?"region_lower_bound":end<raw_count?"stable_collapsed":"start_limit";
    if (filtered && !together && best>floor)
        evaluate(restart(filtered->data,b,detail::start_seed(seed,key,end),progress?&pulse:nullptr,
                         probe || (saturated && !b)?&original_signature:nullptr),end,true);
    if (repeated && repeated==log.starts && !saturated) log.stop="repeated_guide";
    result.repeated_guides+=repeated;
    // Try moving a whole repeated carrier set at once. A sequence of
    // separate one-edge moves may have to cross a score barrier. Both
    // induced topologies remain intact. Always compare unmasked costs.
    if (log.carriers && !b && best>bound) {
        auto groups=detail::shared_carriers(local,Canonical(work,local));
        auto original=best;
        const int attempts=limit.starts==adaptive.starts?4:12;
        for (const auto& g:groups) {
            if (best==bound || log.group_trials>=attempts) break;
            Tree parent=work;
            for (int pivot:{g.ids.front(),g.ids.back()}) {
                if (best==bound || log.group_trials>=attempts) break;
                auto candidate=detail::group_carriers(parent,g.ids,pivot);
                ++log.group_trials;
                auto signature=newick(candidate,local);
                if (signature==best_signature || cache.contains(signature)) continue;
                Edge edge{};
                Score value=graft?graft->evaluate(candidate,edge):score(candidate,local,threads);
                result.evaluations+=graft?2*log.n-3:1;
                result.cache_hits+=graft!=nullptr;
                if (diagnostics && (result.alternatives.size()<4 || value<=result.alternatives.back().value))
                    remember(assemble(candidate,edge),value,log.id,"shared_carriers");
                if (value<best) {
                    best=value;
                    work=std::move(candidate);
                    best_signature=std::move(signature);
                    attachment=edge;
                }
            }
        }
        log.group_gain=original-best;
    }
    auto before=best;
    int cuts=probe && unchanged && repeated>=3 ? std::max(2,limit.cuts/4) :
             compact ? limit.cuts/2 : limit.cuts;
    exact(work,local,graft.get(),attachment,best,cuts,instability,nullptr);
    // A small old-free clade can also contain an SPR plateau. Explore it
    // on the local panel, then re-optimize the exterior on the original
    // sites before comparing to the incumbent whole-tree score.
    std::string source="exact_spr";
    if (graft && data.n()>256 && local.n()<=256 && best>bound &&
        (region.carriers || !unchanged || 5*region.weak>=region.internal)) {
        auto local_score=score(work,local,1);
        const auto local_floor=lower_bound(local);
        const bool deep=limit.starts==thorough.starts;
        auto consider=[&](std::optional<detail::ConstrainedTrial> trial,Score& gain,const char* name) {
            if (!trial) return;
            Edge edge;
            auto value=graft->evaluate(trial->tree,edge);
            result.evaluations+=2*log.n-3;
            ++result.cache_hits;
            if (value<best) {
                gain+=best-value;
                best=value;
                attachment=edge;
                work=std::move(trial->tree);
                local_score=trial->value;
                source=name;
            }
        };
        if (local_score>local_floor) {
            consider(detail::plateau_search(work,local,free_backbone(local),local_score,local_floor,
                         detail::start_seed(seed,key,limit.starts),deep,result.plateau,nullptr),
                     result.plateau.gain,"plateau_spr");
            if (best>bound) {
                consider(detail::tbr_search(work,local,nullptr,local_score,local_floor,deep,result.tbr),
                         result.tbr.gain,"tbr");
            }
        }
    }
    if (best<result.best) {
        auto full=assemble(work,attachment);
        if (best<before) remember(full,best,log.id,source);
        graft.reset();
        commit(std::move(full),best,&log);
    }
}

void Engine::visit(const Region& region,int round,const Limits& limit) {
    auto& log=result.regions.emplace_back();
    log.id=int(result.regions.size());
    log.round=round;
    log.n=int(region.ids.size());
    log.before=log.after=result.best;
    log.repeats=region.repeats;
    log.weak=region.weak;
    log.inner=region.internal;
    log.streak=region.streak;
    log.high_missing=region.missing;
    log.trigger=region.trigger;
    log.pairs=region.pairs;
    log.carriers=region.carriers;
    if (diagnostics) for (int v:region.ids) log.input_ranks.push_back(v+1);
    auto key=detail::region_key(data,region.ids);
    log.key=std::to_string(key);
    auto panel=detail::subset(data,region.ids,false);
    log.sites=int(panel.data.sites.size());
    log.removed=quality(result,panel.data,log.id,diagnostics);
    auto prunes=result.spr.prunes,applied=result.spr.accepted;
    if (!log.sites) {
        log.stop="no_variable_sites";
        ++result.bounded;
    } else if (region.old && log.n!=data.n()) mixed(region,panel,log,limit);
    else rebuild(region,panel,log,limit,key);
    log.prunes=int(result.spr.prunes-prunes);
    log.applied=int(result.spr.accepted-applied);
}

void Engine::plateau(bool deep) {
    if (tree.n>256 || result.best<=floor || result.neighborhoods.complete) return;
    if (progress) progress->begin(Phase::local_spr,0,result.rounds);
    // Different starting basins can remain separated by a plateau even
    // when the restart scores agree. Keep this search pool independent
    // of optional output files and deduplicate by exact unrooted topology.
    std::optional<detail::ConstrainedTrial> best;
    std::set<std::string> visited;
    const auto work=std::size_t(tree.n)*tree.n*((data.sites.size()+63)/64+1);
    int limit=deep?5:std::clamp(int(4096/work),2,4);
    auto explore=[&](const Tree& start,Score value,const std::string& key) {
        if (int(visited.size())>=limit || (best && best->value==floor) || !visited.insert(key).second) return;
        int index=(deep?2:1)+2*int(visited.size()-1);
        auto trial=detail::plateau_search(start,data,rules(),value,floor,
                                      detail::start_seed(seed,tree.n,index),deep,result.plateau,progress);
        if (trial && trial->value<(best?best->value:result.best)) best=std::move(trial);
    };
    explore(tree,result.best,newick(tree,data));
    for (auto& [rank,start]:reservoir) explore(start,rank.first,rank.second);
    if (best) {
        result.plateau.gain+=result.best-best->value;
        remember(best->tree,best->value,0,"plateau_spr");
        commit(std::move(best->tree),best->value);
        refresh();
    }
    auto bridge=detail::tbr_search(tree,data,backbone,result.best,floor,deep,result.tbr);
    if (bridge) {
        result.tbr.gain+=result.best-bridge->value;
        remember(bridge->tree,bridge->value,0,"tbr");
        commit(std::move(bridge->tree),bridge->value);
        refresh();
    }
}

void Engine::stage(const Limits& limit,int first) {
    seen.clear();
    for (int round=first;round<=limit.rounds && result.best>floor;++round) {
        if (progress) progress->begin(Phase::refine,0,round);
        Canonical c(tree,data);
        auto regions=detail::select_regions(tree,data,backbone,c,nni.final,
                                           signals(data.n()>4096 || backbone),limit.regions,seen);
        if (regions.empty()) { result.reason="regions_exhausted"; break; }
        ++result.rounds;
        if (progress) {
            progress->begin(Phase::refine,regions.size(),round);
            progress->refinement(result.best,result.baseline-result.best);
            progress->update(0);
        }
        int processed=0;
        auto baseline=result.best;
        for (auto& region:regions) {
            seen.insert(region.ids);
            pulse.completed=processed;
            visit(region,round,limit);
            ++processed;
            if (progress) {
                progress->refinement(result.best,result.baseline-result.best);
                progress->update(processed);
            }
            if (result.best==floor) break;
        }
        // Hot subtrees can require moves across regional boundaries. The
        // same directed cut kernel evaluates every permissible destination.
        if (data.n()>4096 && result.best>floor) {
            Edge unused{};
            auto before=result.best;
            if (progress) progress->begin(Phase::local_spr,0,round);
            exact(tree,data,nullptr,unused,result.best,limit.cuts,{},nullptr);
            if (result.best<before) remember(tree,result.best,0,"cross_region_spr");
        }
        refresh();
        if (result.best>floor) {
            auto patch=detail::reconnect(tree,data,backbone,nni.final,threads,first>1,
                                         result.neighborhoods,cached && tree.version==cache_version?&*cached:nullptr);
            if (patch.candidate) {
                remember(*patch.candidate,patch.value,0,"neighborhood");
                commit(std::move(*patch.candidate),patch.value);
                refresh();
            }
            if (patch.complete) {
                if (result.best!=patch.value) throw Error(4,"NNI improved exhaustive optimum");
                result.reason="exhaustive";
                break;
            }
        }
        result.reason="round_limit";
        if (result.best==baseline && (int(regions.size())<limit.regions ||
            (result.rounds>0 && std::all_of(result.regions.end()-processed,result.regions.end(),[](const auto& item) {
                if (item.stop=="region_lower_bound" || item.stop=="no_variable_sites") return true;
                bool stable=item.weak==0 || item.stop=="repeated_guide";
                return stable && std::all_of(item.overlaps.begin(),item.overlaps.end(),
                                             [&](int n){return n==item.splits;});
            })))) {
            result.reason="no_gain";
            break;
        }
    }
}
Refinement Engine::run(SearchMode mode) {
    auto start=Clock::now();
    result.mode=mode;
    if (mode!=SearchMode::fast && tree.n>=32 && result.best>floor) {
        auto steps=detail::column_steps(tree,data,threads,result.best);
        auto proof=detail::conflicts(data,steps);
        result.incompatible=int(proof.pairs.size());
        result.pinned=int(proof.paths.size());
        floor+=proof.extra();
        proof_version=tree.version;
        settled.resize(steps.size());
        auto mark=[&](const std::vector<Edge>& rows) {
            for (auto [site,other]:rows) ++settled[site];
        };
        mark(proof.pairs);
        mark(proof.paths);
        for (std::size_t j=0;j<steps.size();++j) if (settled[j]) {
            auto& counts=data.sites[j].counts;
            int k=int(std::count_if(counts.begin(),counts.end(),[](int n){return n>0;}));
            settled[j]=steps[j]==k-1+settled[j];
        }
    }
    result.bound=floor;
    auto reached=(result.incompatible || result.pinned)?"conflict_lower_bound":"site_lower_bound";
    const bool locked=backbone && backbone->m==tree.n &&
                      (backbone->exact || int(backbone->bounds.size())==tree.n-3);
    if (mode==SearchMode::fast) result.reason="fast";
    else if (result.best==floor) result.reason=reached;
    else if (locked || tree.n<4) result.reason="fixed_topology";
    else {
        remember(tree,result.best,0,"fast");
        if (tree.n<=256) offer(tree,result.best,newick(tree,data));
        // A stalled regional round can be followed by a successful
        // plateau, TBR, branch-and-bound or stepwise addition search.
        // Keep its stop reason distinct from the final search outcome.
        Score after_regions=result.best;
        auto regional_stage=[&](const Limits& limit,int first) {
            stage(limit,first);
            after_regions=result.best;
            result.regional_reason=result.best==floor?reached:result.reason;
            plateau(first>1);
        };
        regional_stage(adaptive,1);
        if (mode==SearchMode::thorough && result.best>floor && !result.neighborhoods.complete) {
            regional_stage(thorough,adaptive.rounds+1);
            if (result.best>floor && !result.neighborhoods.complete) {
                auto large=detail::broaden(tree,data,backbone,nni.final,threads,result.branch,
                                          cached && tree.version==cache_version?&*cached:nullptr);
                if (large.candidate) {
                    remember(*large.candidate,large.value,0,"branch_and_bound");
                    commit(std::move(*large.candidate),large.value);
                    refresh();
                }
                if (large.complete) {
                    if (result.best!=large.value) throw Error(4,"NNI improved branch and bound optimum");
                    result.reason="exhaustive";
                }
            }
            if (!backbone && result.best>floor && !result.neighborhoods.complete && !result.branch.whole &&
                tree.n<=128) {
                auto extra=detail::add_in_order(data,rules(),seed,threads,result);
                if (extra) {
                    remember(extra->tree,extra->value,0,"stepwise_addition");
                    if (extra->value<result.best) {
                        result.addition.gain=result.best-extra->value;
                        commit(std::move(extra->tree),extra->value);
                        refresh();
                    }
                }
            }
        }
        if (result.best==floor) result.reason=reached;
        else if (result.best<after_regions && !result.branch.whole) result.reason="heuristic_limit";
    }
    if (result.best>result.baseline || result.best<floor || result.best!=nni.final.total ||
        nni.final.version!=tree.version || nni.final.negative(true))
        throw Error(4,"unverified local search result");
    if (diagnostics) {
        if (result.regions.empty() || tree.n>4096) quality(result,data,0,true);
        detail::clusters(result,tree,data,nni.final,threads);
        auto& a=result.alternatives;
        auto primary=newick(tree,data);
        std::erase_if(a,[&](auto& t){return t.signature==primary;});
        if (a.size()>3) a.pop_back();
    }
    result.seconds=elapsed(start);
    return std::move(result);
}
} // namespace
Refinement refine(Tree& tree,Nni& n,const Data& d,const Constraint* b,SearchMode mode,
                  std::uint32_t seed,int threads,bool diagnostics,Progress* p) {
    return Engine(tree,n,d,b,seed,threads,diagnostics,p).run(mode);
}
} // namespace ml
