#include "delphy_internal.hpp"
#include "regions.hpp"

#include <limits>
#include <random>

#include "absl/log/initialize.h"

namespace ml::delphy_bridge {

delphy::Maple_file to_maple(const Data& data) {
    static const bool initialized = [] { absl::InitializeLog(); return true; }();
    (void)initialized;

    // Delphy uses signed 32-bit indices for both sites and directed arcs.
    // In particular, Utree::make_empty allocates 4*n-2 arc slots.
    constexpr auto limit = std::numeric_limits<int>::max();
    if (data.samples.size() > limit / 4 || data.sites.size() >= limit)
        throw Error(5, "data exceed Delphy's site or arc index range");
    if (data.n() < 3 || data.tips.size() != data.samples.size() || data.sites.empty())
        throw Error(4, "invalid sparse alignment passed to Delphy");

    delphy::Maple_file result;
    auto& reference = result.ref_sequence;
    reference.reserve(data.sites.size());
    for (const auto& site : data.sites) {
        // All-unknown columns may use a placeholder in a sparse input.
        if (site.ref > 3 && site.counts != std::array<int, 4>{})
            throw Error(4, "invalid consensus state");
        reference.push_back(delphy::real_seq_letter_from_index(site.ref > 3 ? 0 : site.ref));
    }

    result.tip_descs.resize(data.n());
    for (int i = 0; i < data.n(); ++i) {
        auto& desc = result.tip_descs[i];
        desc.name = data.samples[i].id;
        desc.seq_deltas.reserve(data.tips[i].mutations.size());
        for (auto [site, base] : data.tips[i].mutations)
            desc.seq_deltas.emplace_back(site, reference.at(site),
                                         delphy::real_seq_letter_from_index(base));
        for (auto interval : data.tips[i].missing)
            desc.missations.intervals.insert(interval);
    }
    return result;
}

Tree from_utree(const delphy::Utree& src) {
    Tree out(src.num_tips);
    out.adj.resize(src.num_tips + src.num_inner_nodes_so_far);
    for (int u = 0; u < out.size(); ++u) {
        for (int arc : src.nodes[u].arcs) {
            if (arc == delphy::k_no_arc) continue;
            int v = src.target(arc);
            if (u < v) out.link(u, v);
        }
    }
    out.validate();
    if (!out.binary()) throw Error(4, "nonbinary Delphy result");
    return out;
}
} // namespace ml::delphy_bridge

namespace ml {
namespace {
Search build(const Data& data, std::uint32_t seed, int threads, Progress* progress,
             const std::string* reference,bool& repeated) {
    auto start = Clock::now();
    if (progress) progress->begin(Phase::guide,data.n());
    auto inserted=[progress](int completed,int) {
        if (progress) progress->update(completed);
    };
    Search out;
    std::mt19937 rng(seed);
    auto input = delphy_bridge::to_maple(data);
    auto& tips = input.tip_descs;
    auto guide = delphy::build_guide_tree(std::move(input.ref_sequence), tips, rng, inserted);
    out.tree = delphy_bridge::from_utree(guide);
    // Regional probes may end on an already evaluated unrooted topology.
    // This shortcut is never used by the baseline de novo pipeline.
    if (reference && newick(out.tree,data)==*reference) {
        repeated=true;
        return out;
    }
    // On strongly resolved large panels the guide is only a private
    // proposal. The caller runs exact NNI and selected all-edge SPR.
    if (reference && data.n()>=detail::large_guide) return out;
    out.initial = out.pre_spr = score(out.tree, data, threads);
    out.initial_s = elapsed(start);
    if (progress) progress->finish(Phase::guide,data.n());

    // Re-estimate the minimum on each topology. Arc counts depend on a
    // particular assignment and can disagree with the minimum under missingness.
    start = Clock::now();
    int attempted=0;
    for (int round = 1; round <= 5; ++round) {
        if (progress) progress->begin(Phase::reorder_pass,data.n(),round);
        auto proposal = delphy::build_refined_tree(guide, tips, rng, inserted);
        Tree candidate = delphy_bridge::from_utree(proposal);
        auto steps = score(candidate, data, threads);
        // A repeat that would discard a better guide must still take
        // the normal rollback and SPR path.
        if (reference && steps<=out.pre_spr && newick(candidate,data)==*reference) {
            repeated=true;
            out.tree=std::move(candidate);
            return out;
        }
        ++attempted;
        if (steps >= out.pre_spr) {
            if (steps > out.pre_spr)
                out.notes.push_back("reorder round " + std::to_string(round)
                    + " restored best topology after MP increased from "
                    + std::to_string(out.pre_spr) + " to " + std::to_string(steps));
            break;
        }
        guide = std::move(proposal);
        out.tree = std::move(candidate);
        out.pre_spr = steps;
        ++out.reorder_rounds;
    }
    out.reorder_s = elapsed(start);
    if (progress) progress->finish(Phase::reorder,attempted);

    start = Clock::now();
    if (progress) progress->begin(Phase::spr);
    auto report = delphy::spr_refine(guide, tips, rng,
        [progress](std::int64_t attempts,std::int64_t,std::int64_t) {
            if (progress) progress->update(attempts);
        });
    out.spr.attempted = out.spr.legal = report.attempts;
    out.spr.accepted = report.reattachments;
    out.spr.stop_reason = report.plateau ? "consecutive_nonimprovements" : "attempt_limit";
    auto candidate = delphy_bridge::from_utree(guide);
    auto steps = score(candidate, data, threads);
    if (steps > out.pre_spr) {
        out.notes.push_back("SPR rolled back " + std::to_string(report.reattachments)
            + " reattachments after MP increased from " + std::to_string(out.pre_spr)
            + " to " + std::to_string(steps));
        out.spr.stop_reason += "_rolled_back";
        out.spr.accepted = 0;
        out.post_spr = out.pre_spr;
    } else {
        out.tree = std::move(candidate);
        out.post_spr = steps;
    }
    out.spr_s = elapsed(start);
    if (progress) progress->finish(Phase::spr,report.attempts);
    return out;
}
} // namespace
Search de_novo(const Data& data, std::uint32_t seed, int threads, Progress* progress) {
    bool ignored=false;
    return build(data,seed,threads,progress,nullptr,ignored);
}
Tree detail::restart_free(const Data& data,std::uint32_t seed,Progress* progress,
                          const std::string& reference,bool& repeated) {
    return build(data,seed,1,progress,&reference,repeated).tree;
}
} // namespace ml
