#include "tbr.hpp"

#include <future>
#include <numeric>
#include <random>

namespace ml::detail {
namespace {
// Wagner addition. Unplaced leaves are absent, not treated as reference
// calls. Every insertion is scored on every edge of the current tree.
ConstrainedTrial start(const Data& d,const Constraint& free,Score floor,std::uint32_t seed) {
    std::mt19937 random(seed);
    std::vector<int> order(d.n());
    std::iota(order.begin(),order.end(),0);
    std::shuffle(order.begin(),order.end(),random);
    Tree t(d.n());
    int root=t.node();
    for (int i=0;i<3;++i) t.link(root,order[i]);
    Score value=0;
    std::vector<Edge> edges;
    for (int i=3;i<t.n;++i) {
        edges.clear();
        for (int u=0;u<t.size();++u) for (int v:t.adj[u]) if (u<v) edges.emplace_back(u,v);
        auto costs=attachment_scores(t,d,order[i],order[0],edges,1);
        value=*std::min_element(costs.begin(),costs.end());
        auto choice=random()%std::count(costs.begin(),costs.end(),value);
        for (std::size_t j=0;j<costs.size();++j) if (costs[j]==value && !choice--) {
            t.insert(order[i],edges[j].first,edges[j].second);
            break;
        }
    }
    auto scan=optimize(t,d,nullptr,1);
    if ((scan.changes.empty()?scan.final.total:scan.changes.front().before)!=value)
        throw Error(4,"stepwise addition score mismatch");
    value=scan.final.total;
    PlateauStats plateau;
    auto trial=plateau_search(t,d,free,value,floor,random(),false,plateau,nullptr);
    if (trial) { t=std::move(trial->tree); value=trial->value; }
    TbrStats tbr;
    auto bridge=tbr_search(t,d,nullptr,value,floor,false,tbr);
    if (bridge) return std::move(*bridge);
    return {std::move(t),value,false};
}
} // namespace

std::optional<ConstrainedTrial> add_in_order(const Data& d,const Constraint& free,
                                            std::uint32_t seed,int threads,Refinement& result) {
    if (d.n()<4 || d.n()>128 || !free.bounds.empty() || free.target()!=d.n()-3) return {};
    std::size_t work=std::size_t(d.n())*d.n()*((d.sites.size()+63)/64+1);
    int count=std::min(64,int(98304/work));
    if (!count) return {};
    int jobs=std::min({threads,count,6});
    result.peak_workers=std::max(result.peak_workers,jobs);
    auto& stats=result.addition;
    std::vector<int> ids(d.n());
    std::iota(ids.begin(),ids.end(),0);
    auto key=region_key(d,ids);
    for (int i=0;i<count;++i) stats.seeds.push_back(start_seed(seed,key,i));
    std::vector<std::optional<ConstrainedTrial>> trials(count);
    auto run=[&](int worker) {
        for (int i=worker;i<count;i+=jobs) trials[i]=start(d,free,result.bound,stats.seeds[i]);
    };
    std::vector<std::future<void>> pending;
    for (int i=1;i<jobs;++i) pending.push_back(std::async(std::launch::async,run,i));
    run(0);
    for (auto& p:pending) p.get();
    // Reduction order is independent of job scheduling and diagnostics.
    std::optional<ConstrainedTrial> best;
    for (auto& trial:trials) {
        stats.scores.push_back(trial->value);
        if (!best || trial->value<best->value ||
            (trial->value==best->value && newick(trial->tree,d)<newick(best->tree,d)))
            best=std::move(trial);
    }
    return best;
}
} // namespace ml::detail
