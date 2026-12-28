#include "delphy_internal.hpp"
#include "mylineage/search.hpp"

#include <bit>
#include <random>

namespace ml {
namespace {

// Root the imported component at the neighbour of the old anchor. The output
// slots of active leaves are the final alignment indices, even when interleaved.
// Canonical traversal makes arc numbers independent of the Newick display root.
delphy::Utree restore(const Tree& tree, const Data& data, const delphy::Maple_file& input,
                      int anchor, Progress* progress) {
    Canonical c(tree, data, anchor);
    auto out = delphy::Utree::make_empty(tree.n);
    out.ref_sequence = input.ref_sequence;
    const int length = static_cast<int>(out.ref_sequence.size());
    out.globally_missing_sites.insert(delphy::Site_interval{0, length});

    std::vector<int> slots(tree.size()), arcs(tree.size()), order{c.root};
    slots[c.root] = tree.n + out.num_inner_nodes_so_far++;
    for (std::size_t i = 0; i < order.size(); ++i) {
        const int u = order[i];
        for (int v : c.children[u]) {
            if (tree.leaf(v)) {
                slots[v] = v;
                if (!out.globally_missing_sites.empty())
                    out.globally_missing_sites = delphy::intersect_interval_sets(
                        out.globally_missing_sites, input.tip_descs[v].missations.intervals);
            } else {
                slots[v] = tree.n + out.num_inner_nodes_so_far++;
            }
            arcs[v] = out.add_arc(slots[u], slots[v]);
            order.push_back(v);
        }
    }
    out.reset_focus(slots[c.root]);

    // For each site, low four bits identify the best states. High four bits
    // also include states one step worse. Keeping the parent's state among
    // these saves the transition and is optimal, including on ties. Observed
    // leaves may never choose a different state, even at cost one.
    const int block = std::clamp((8 << 20) / tree.size(), 1, 512);
    std::vector<Base> buf(std::size_t(tree.size()) * block);
    auto row = [&](int v) { return buf.data() + std::size_t(v) * block; };
    using Letter = delphy::Real_seq_letter;
    const auto leaf_mask = [](int base) { return static_cast<Base>(0x11u << base); };

    for (int first = 0, last; first < length; first = last) {
        const int width = std::min(block, length - first);
        last = first + width;
        auto* root = row(c.root);
        for (int j = 0; j < width; ++j)
            root[j] = leaf_mask(static_cast<int>(out.ref_sequence[first + j]));
        for (int u : order) {
            if (!tree.leaf(u)) continue;
            const auto& tip = data.tips[u];
            Base* leaf = row(u);
            std::copy_n(root, width, leaf);
            auto change = std::lower_bound(tip.mutations.begin(), tip.mutations.end(),
                                            std::pair<int, Base>{first, 0});
            for (; change != tip.mutations.end() && change->first < last; ++change)
                leaf[change->first - first] = leaf_mask(change->second);
            auto gap = std::upper_bound(tip.missing.begin(), tip.missing.end(), first,
                                       [](int i, auto x) { return i < x.second; });
            for (; gap != tip.missing.end() && gap->first < last; ++gap)
                std::fill(leaf + (std::max(first, gap->first) - first),
                          leaf + (std::min(last, gap->second) - first), Base{0xff});
        }
        for (int u : c.inner) {
            auto* dst = row(u);
            const auto* a = row(c.children[u][0]);
            const auto* b = row(c.children[u][1]);
            for (int j = 0; j < width; ++j) {
                const auto both = (a[j] & b[j]) & 15;
                const auto either = (a[j] | b[j]) & 15;
                dst[j] = static_cast<Base>(both ? both | (either << 4) : 0xf0 | either);
            }
        }

        // The display root in this orientation has three children. A site
        // missing in every active leaf stays at the reference, ready for the
        // first observation to reactivate it in Utree_builder::add_tip.
        const auto& children = c.children[c.root];
        for (int j = 0; j < width; ++j) {
            int site = first + j;
            auto ref = out.ref_sequence[site];
            auto best = ref;
            if (!out.globally_missing_sites.contains(site)) {
                unsigned a = row(children[0])[j] & 15;
                unsigned b = row(children[1])[j] & 15;
                unsigned d = row(children[2])[j] & 15;
                unsigned mask = a & b & d;
                if (!mask) mask = (a & b) | (a & d) | (b & d);
                if (!mask) mask = a | b | d;
                best = static_cast<Letter>(std::countr_zero(mask));
            }
            root[j] = static_cast<Base>(best);
            if (best != ref) out.deltas_ref_to_focus[site] = {ref, best};
        }
        for (int v : order) {
            if (v == c.root) continue;
            const auto* parent = row(c.parent[v]);
            auto* state = row(v);
            const int arc = arcs[v];
            for (int j = 0; j < width; ++j) {
                if (state[j] & (16u << parent[j])) {
                    state[j] = parent[j];
                    continue;
                }
                const auto from = static_cast<Letter>(parent[j]);
                const auto to = static_cast<Letter>(std::countr_zero(state[j] & 15u));
                state[j] = static_cast<Base>(to);
                out.arcs[arc].deltas[first + j] = {from, to};
                out.arcs[out.mate(arc)].deltas[first + j] = {to, from};
            }
        }
        if (progress) progress->update(last);
    }
    return out;
}

Tree extend_binary(const Tree& start, const Data& data, const Constraint& constraint,
                   std::mt19937& rng, int threads, Search* stages, Progress* progress) {
    auto input = delphy_bridge::to_maple(data);
    auto starter = restore(start, data, input, constraint.anchor, progress);
    if (starter.count_deltas() != score(start, data, threads))
        throw Error(4, "backbone traceback disagrees with independent MP score");

    std::vector<Edge> order;
    for (int i = 0; i < data.n(); ++i)
        if (!start.active(i)) order.emplace_back(i, delphy::k_no_node);
    auto inserted=[progress](int completed,int) {
        if (progress) progress->update(completed);
    };
    if (progress) progress->begin(Phase::insert,order.size());
    auto guide = delphy::extend_partial_tree(std::move(starter), input.tip_descs, order, rng, inserted);
    auto chosen = delphy_bridge::from_utree(guide);
    constraint.check(chosen, "backbone insertion");
    if (progress) progress->finish(Phase::insert,order.size());

    // Reordering only the missing tips keeps every branch of the initial old
    // topology. If a concrete assignment already attains the per-site lower
    // bound there cannot be a strictly better proposal.
    const auto bound = lower_bound(data);
    if (order.size() < 2 || guide.count_deltas() == bound) {
        if (progress) progress->skip(Phase::reorder);
        return chosen;
    }
    auto initial = score(chosen, data, threads);
    if (initial == bound) {
        if (progress) progress->skip(Phase::reorder);
        return chosen;
    }
    auto start_time = Clock::now();
    if (progress) progress->begin(Phase::rebuild,data.sites.size(),1);
    order.clear();
    delphy::for_each_tip_in_nearest_first_order(guide, rng, [&](int u, int near) {
        if (!start.active(u)) order.emplace_back(u, near);
    });
    auto restored = restore(start, data, input, constraint.anchor, progress);
    if (progress) progress->begin(Phase::reorder_pass,order.size(),1);
    auto second = delphy::extend_partial_tree(std::move(restored), input.tip_descs, order, rng, inserted);
    auto candidate = delphy_bridge::from_utree(second);
    constraint.check(candidate, "backbone reordering");
    auto steps = score(candidate, data, threads);
    if (progress) progress->finish(Phase::reorder,1);
    if (stages) {
        stages->initial = initial;
        stages->reorder_s = elapsed(start_time);
        stages->reorder_rounds = steps < initial;
        if (steps > initial)
            stages->notes.push_back("backbone reorder restored best topology after MP increased from "
                                    + std::to_string(initial) + " to " + std::to_string(steps));
    }
    if (steps < initial) return candidate;
    return chosen;
}

// In exact mode a genuine polytomy cannot be handed to the 3-slot Utree.
// Score an isolated new leaf against every real edge. The same bidirectional
// Sankoff workspace used by constrained SPR supports partial components, so
// no arbitrary binary resolution can lower the score. The edge list begins
// in canonical order and preserves the orientation of every old component.
Tree extend_polytomy(Tree tree, const Data& data, const Constraint& constraint,
                     std::mt19937& rng, int threads, Progress* progress) {
    std::vector<Edge> edges;
    {
        Canonical c(tree, data, constraint.anchor);
        auto append = [&](int u) {
            for (int v : c.children[u]) edges.emplace_back(u, v);
        };
        append(c.root);
        for (auto it = c.inner.rbegin(); it != c.inner.rend(); ++it) append(*it);
    }
    int inserted=0;
    for (int x = 0; x < data.n(); ++x) {
        if (tree.active(x)) continue;
        auto costs = detail::attachment_scores(tree, data, x, constraint.anchor, edges, threads);
        Score best = *std::min_element(costs.begin(), costs.end());
        // Distinct tips with identical calls remain distinct. If an exact
        // duplicate's pendant edge ties for minimum MP, prefer that placement
        // over other equally parsimonious locations at the polytomy.
        std::vector<std::size_t> ties, duplicates;
        for (std::size_t j = 0; j < edges.size(); ++j) {
            if (costs[j] != best) continue;
            ties.push_back(j);
            int v = edges[j].second;
            if (tree.leaf(v) && data.tips[v] == data.tips[x]) duplicates.push_back(j);
        }
        const auto& pool = duplicates.empty() ? ties : duplicates;
        const auto i = pool[std::uniform_int_distribution<std::size_t>(0, pool.size() - 1)(rng)];
        auto [u, v] = edges[i];
        int w = tree.insert(x, u, v);
        edges[i] = {u, w};
        edges.emplace_back(w, v);
        edges.emplace_back(w, x);
        if (data.n() <= 128 && score(tree, data, threads) != best)
            throw Error(4, "multifurcating insertion disagrees with full rescoring");
        if (progress) progress->update(++inserted);
    }
    constraint.check(tree, "exact multifurcating insertion");
    if (progress) {
        progress->finish(Phase::insert,inserted);
        progress->skip(Phase::reorder);
    }
    return tree;
}
} // namespace

Tree extend(Tree start, const Data& data, const Constraint& constraint,
            std::uint32_t seed, int threads, Search* stages, Progress* progress) {
    if (start.n != data.n() || start.validate(false) != constraint.m)
        throw Error(4, "incorrect active tip count before insertion");
    for (int i = 0; i < data.n(); ++i)
        if (start.active(i) != (constraint.rank[i] != 0))
            throw Error(3, "incorrect active tip before insertion: " + data.samples[i].id);
    auto projection = project(start, constraint);
    if (projection.lost || (constraint.exact && projection.added))
        throw Error(3, "invalid projected tree before insertion");
    if (constraint.m == data.n()) {
        if (progress) {
            progress->begin(Phase::reuse,constraint.m);
            progress->finish(Phase::reuse,constraint.m);
            progress->skip(Phase::reorder);
        }
        return start;
    }
    std::mt19937 rng(seed);
    if (start.binary()) {
        if (progress) progress->begin(Phase::restore,data.sites.size());
        return extend_binary(start, data, constraint, rng, threads, stages, progress);
    }
    if (!constraint.exact) throw Error(4, "unrefined starter in refine mode");
    if (progress) progress->begin(Phase::insert,data.n()-constraint.m);
    return extend_polytomy(std::move(start), data, constraint, rng, threads, progress);
}
} // namespace ml
