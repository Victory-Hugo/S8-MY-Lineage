// Broad Institute Delphy (revision in REVISION), MIT, see LICENSE.
// MY-Lineage: active tips, old-component counts, partial-tree checks and
// extension, 64-bit aggregate costs, safe single-column threshold, SPR report,
// and endpoint mismatch propagation for the attachment queue.
#include "utree.h"

#include <cmath>
#include <memory>
#include <queue>
#include <random>
#include <set>
#include <stdexcept>

namespace delphy {

auto Utree::reset_focus(Node_index F) -> void {
  focus = F;
  nodes[F].arc_to_focus = k_no_arc;
  for (auto [arc, direction] : annotated_arc_euler_tour(*this, F)) {
    if (direction == Arc_direction::entering) {
      nodes[target(arc)].arc_to_focus = mate(arc);
    }
  }
}

auto Utree::detach_tip(Node_index X) -> Node_index {
  CHECK(is_tip(X));
  CHECK_EQ(degree(X), 1);
  CHECK_NE(focus, X);
  CHECK_GE(num_tips, 3);

  // Find X's sole arc and its neighbor M
  auto arc_XM = Arc_index{k_no_arc};
  for (auto a : nodes[X].arcs) {
    if (a != k_no_arc) { arc_XM = a; break; }
  }
  CHECK_NE(arc_XM, k_no_arc);
  auto M = target(arc_XM);
  auto arc_MX = mate(arc_XM);

  // Remove arc_MX from M's arc slots
  for (auto& a : nodes[M].arcs) {
    if (a == arc_MX) { a = k_no_arc; break; }
  }

  // Clear X
  for (auto& a : nodes[X].arcs) { a = k_no_arc; }
  nodes[X].arc_to_focus = k_no_arc;

  free_arc_pair(arc_XM);
  return M;
}

auto Utree::merge_through(Node_index M) -> Arc_index {
  CHECK_EQ(degree(M), 2);
  CHECK_NE(focus, M);
  CHECK_NE(nodes[M].arc_to_focus, k_no_arc);  // M must have a valid focal link (not a sink)

  // Find M's two arcs and their targets
  auto arc_MA = Arc_index{k_no_arc};
  auto arc_MB = Arc_index{k_no_arc};
  for (auto a : nodes[M].arcs) {
    if (a != k_no_arc) {
      if (arc_MA == k_no_arc) { arc_MA = a; }
      else { arc_MB = a; }
    }
  }
  CHECK_NE(arc_MA, k_no_arc);
  CHECK_NE(arc_MB, k_no_arc);
  auto A = target(arc_MA);
  auto B = target(arc_MB);

  // Compose A->B deltas: A->M then M->B
  auto A_to_B_deltas = arcs[mate(arc_MA)].deltas;  // A->M deltas
  for (const auto& [site, delta] : arcs[arc_MB].deltas) {
    push_back_site_deltas({site, delta.from, delta.to}, A_to_B_deltas);
  }

  // Build B->A deltas by reversing
  auto B_to_A_deltas = Heap_site_deltas{};
  for (const auto& [site, delta] : A_to_B_deltas) {
    B_to_A_deltas[site] = {delta.to, delta.from};
  }

  // Allocate new A-B edge
  auto arc_AB = alloc_arc_pair();
  auto arc_BA = mate(arc_AB);
  arcs[arc_AB].target = B;
  arcs[arc_BA].target = A;
  arcs[arc_AB].deltas = std::move(A_to_B_deltas);
  arcs[arc_BA].deltas = std::move(B_to_A_deltas);

  // Update A's and B's arc slots: replace old arcs pointing to M
  auto arc_AM = find_arc(A, M);
  auto arc_BM = find_arc(B, M);
  CHECK_NE(arc_AM, k_no_arc);
  CHECK_NE(arc_BM, k_no_arc);
  for (auto& a : nodes[A].arcs) {
    if (a == arc_AM) { a = arc_AB; break; }
  }
  for (auto& a : nodes[B].arcs) {
    if (a == arc_BM) { a = arc_BA; break; }
  }

  // Update arc_to_focus: exactly one of A, B had arc_to_focus pointing through M
  if (nodes[A].arc_to_focus == arc_AM) {
    nodes[A].arc_to_focus = arc_AB;
  }
  if (nodes[B].arc_to_focus == arc_BM) {
    nodes[B].arc_to_focus = arc_BA;
  }

  // Clear M and free old arc pairs
  for (auto& a : nodes[M].arcs) { a = k_no_arc; }
  nodes[M].arc_to_focus = k_no_arc;
  free_arc_pair(arc_MA);
  free_arc_pair(arc_MB);

  return arc_AB;
}

auto Utree::remove_edge(Node_index u, Node_index v) -> void {
  auto arc_uv = find_arc(u, v);
  CHECK_NE(arc_uv, k_no_arc);
  auto arc_vu = mate(arc_uv);
  
  for (auto& a : nodes[u].arcs) { if (a == arc_uv) { a = k_no_arc; break; } }
  if (nodes[u].arc_to_focus == arc_uv) { nodes[u].arc_to_focus = k_no_arc; }
  
  for (auto& a : nodes[v].arcs) { if (a == arc_vu) { a = k_no_arc; break; } }
  if (nodes[v].arc_to_focus == arc_vu) { nodes[v].arc_to_focus = k_no_arc; }
  
  free_arc_pair(arc_uv);
}

// Relative_fitch_sets: a compact per-site Fitch set representation, stored relative to a
// reference sequence.  Nothing here is specific to how the Fitch sets are used, nor to what
// the reference sequence is -- callers supply the reference state per query.  Sites are
// partitioned by Fitch set size, each with its own representation:
//   - resolved_deltas_ (size 1): entry {from: ref, to: f} where the sole element f differs
//     from the reference state; absence means the sole element equals the reference state.
//   - ambiguous_masks_ (size 2/3): a Seq_letter bitmask, nucleotide bit set iff in the set.
//   - uninformative_sites_ (size 4, incl. globally missing): any state belongs.
// The last two are absolute (independent of the reference); only resolved_deltas_ shifts as
// the reference moves, via on_ref_change.  See
// plans/2026-06-11-01-better-tree-init-round6-unified-spr-refinement.md.
struct Relative_fitch_sets {
  Heap_site_deltas resolved_deltas_;                          // size-1 sites: {from: ref, to: f}
  absl::flat_hash_map<Site_index, Seq_letter> ambiguous_masks_;  // size-2/3 sites: bitmask
  Interval_set<> uninformative_sites_;                        // size-4 sites (incl. globally missing)

  auto clear() -> void {
    resolved_deltas_.clear();
    ambiguous_masks_.clear();
    uninformative_sites_.clear();
  }

  // Is `state` in the Fitch set at site s?  `ref_state` is the reference state at s.
  auto contains(Site_index s, Real_seq_letter state, Real_seq_letter ref_state) const -> bool {
    if (uninformative_sites_.contains(s)) { return true; }
    if (auto it = ambiguous_masks_.find(s); it != ambiguous_masks_.end()) {
      return it->second & to_seq_letter(state);
    }
    if (auto it = resolved_deltas_.find(s); it != resolved_deltas_.end()) {
      return state == it->second.to;
    }
    return state == ref_state;   // sole element equals the (implicit) reference state
  }

  // The reference state at s changed from old_state to new_state.
  auto on_ref_change(Site_index s, Real_seq_letter old_state, Real_seq_letter new_state) -> void {
    // Ambiguous and uninformative representations are absolute -> nothing to do.
    if (uninformative_sites_.contains(s)) { return; }
    if (ambiguous_masks_.contains(s)) { return; }
    pop_front_site_deltas({s, old_state, new_state}, resolved_deltas_);
  }
};

// Utree_builder: greedy parsimony placement engine for a node (tip or subtree) on a Utree.
//
// Used in two modes:
// 1. Incremental construction: build_guide_tree / build_refined_tree create a builder from
//    a reference sequence and insert tips one at a time via add_tip.
// 2. SPR refinement: spr_refine creates a builder from an existing tree and detaches/reattaches
//    tips and subtrees using init_fitch_X_for_{tip,subtree}, find_best_attachment_arc, and
//    attach_{tip,subtree}_to_focal_arc directly.
//
// The builder maintains a "focus node" whose sequence relative to the reference is tracked
// in deltas_ref_to_focus.  When evaluating a candidate edge for attaching X, the cost equals
// the number of site deltas on the new M-X edge, computed cheaply from fitch_X_ (the Fitch
// sets of X, relative to the focus) and the arc deltas on the candidate edge.
//
// A "focal arc" is an arc whose origin is the current focus node.  Several methods below
// operate on focal arcs, which allows cheap cost evaluation without moving the focus.
//
// This class is an implementation detail — not exposed in the header.
class Utree_builder {
 public:
  Utree_builder(Real_sequence ref_sequence,
                const std::vector<Tip_desc>& tip_descs,
                absl::BitGenRef bitgen,
                const std::function<void(int,int)>& progress_hook = [](int,int){})
      : tip_descs_{tip_descs}, bitgen_{bitgen}, progress_hook_{progress_hook} {
    auto N = std::ssize(tip_descs);
    if (N > 0) {
      tree_ = Utree::make_empty(N);
    }
    active_.resize(N, false);
    tree_.ref_sequence = std::move(ref_sequence);
    L_ = static_cast<int>(std::ssize(tree_.ref_sequence));
    sqrt_6L_ = std::sqrt(6.0 * L_);
  }

  Utree_builder(Utree tree,
                const std::vector<Tip_desc>& tip_descs,
                absl::BitGenRef bitgen)
      : tip_descs_{tip_descs}, bitgen_{bitgen}, tree_{std::move(tree)} {
    active_.resize(tree_.num_tips, false);
    for (int tip = 0; tip < tree_.num_tips; ++tip) {
      if (tree_.degree(tip) != 0) {
        active_[tip] = true;
        ++tips_added_;
      }
    }
    if (tips_added_ < tree_.num_tips) {
      // A partial tree never enters unrestricted SPR.
      num_old_ = tips_added_;
      assert_utree_integrity(tree_, true, &active_);
      assert_utree_matches_tip_descs(tree_, tip_descs_, true, &active_);
      count_old(active_);
    }
    L_ = static_cast<int>(std::ssize(tree_.ref_sequence));
    sqrt_6L_ = std::sqrt(6.0 * L_);
  }

  // MY-Lineage. Number of old tips reached through each directed arc.
  auto count_old(const std::vector<bool>& old) -> void {
    old_through_.assign(tree_.arcs.size(), 0);
    for (auto [a, direction] : annotated_arc_euler_tour(tree_, tree_.focus)) {
      if (direction != Arc_direction::leaving) { continue; }
      auto v = tree_.origin(a);
      int below = v < tree_.num_tips && old[v];
      for (auto b : tree_.nodes[v].arcs) {
        if (b != k_no_arc && b != a) { below += old_through_[b]; }
      }
      old_through_[tree_.mate(a)] = below;
      old_through_[a] = num_old_ - below;
    }
  }

  auto alloc_inner_node() -> Node_index {
    return tree_.num_tips + tree_.num_inner_nodes_so_far++;
  }

  // Add tip X to the tree.  Tips can be added in any order, but each tip index
  // in [0, N) must be added exactly once.
  auto add_tip(int X) -> void {
    if (X < 0 || X >= std::ssize(tip_descs_) || active_[X]) {
      throw std::logic_error("Delphy: tip slot unavailable or already active");
    }
    if (tips_added_ == 1) {
      CHECK_NE(X, tree_.focus) << "Tip " << X << " already added";
    } else if (tips_added_ >= 2) {
      CHECK_EQ(tree_.degree(X), 0) << "Tip " << X << " already added";
    }

    if (tips_added_ == 0) {
      add_first_tip(X);
    } else {
      update_globally_missing_sites(X);
      init_fitch_X_for_tip(X);
      auto [best_arc, best_cost] = options_ ? place_with_options(X) : find_best_attachment_arc();
      if (best_arc == k_no_arc) {
        attach_tip_directly_to_isolated_focus(X);
      } else {
        move_focus_updating_fitch_X(tree_.origin(best_arc));
        auto M = alloc_inner_node();
        int below = old_through_.empty() ? 0 : old_through_[best_arc];
        attach_tip_to_focal_arc(X, best_arc, M);
        if (!old_through_.empty()) {
          // M's neighbours after splitting A-B are A, B, X. X is new. The
          // original A-B pair may already have been reused for M-X.
          std::array<int,3> counts = {num_old_ - below, below, 0};
          for (int i = 0; i < 3; ++i) {
            auto a = tree_.nodes[M].arcs[i];
            old_through_[a] = counts[i];
            old_through_[tree_.mate(a)] = num_old_ - counts[i];
          }
        }
      }
    }
    active_[X] = true;
    ++tips_added_;
    if (progress_hook_) { progress_hook_(tips_added_, static_cast<int>(std::ssize(tip_descs_))); }
    if (estd::is_debug_enabled && num_old_ && tree_.num_tips <= 128) {
      assert_utree_integrity(tree_, true, &active_);
      assert_utree_matches_tip_descs(tree_, tip_descs_, true, &active_);
    }
  }

  // Return the finished tree, transferring ownership.
  auto finish() -> Utree {
    if (tips_added_ != tree_.num_tips) {
      throw std::logic_error("Delphy: incomplete active leaf set");
    }
    assert_utree_integrity(tree_, true);
    assert_utree_matches_tip_descs(tree_, tip_descs_, true);
    return std::move(tree_);
  }

  // Reposition the tree's focus.  Only valid between add_tip calls.
  auto move_focus_to(Node_index target) -> void { tree_.move_focus_to(target); }

  static constexpr auto k_min_pruning_threshold = 2;
  static constexpr auto pq_cmp = std::greater<>{};
  using Pq_entry = std::pair<int, Arc_index>;

  // Under JC69, the expected number of same-site blips (mutation+reversal pairs) on
  // a path with `cost` differing sites out of L total is approximately Poisson(sigma^2),
  // where sigma = cost / sqrt(6L).  The threshold is the 5-sigma upper bound on how many
  // blips could be simultaneously open, scaled by 10x to absorb site-rate heterogeneity.
  // See plans/2026-05-07-01-adaptive-pruning-threshold.md for the full derivation.
  auto pruning_threshold(int cost) -> int {
    auto sigma = cost / sqrt_6L_;
    auto threshold = std::ceil(10.0 * sigma * (sigma + 5));
    return static_cast<int>(std::min<double>(L_, std::max<double>(k_min_pruning_threshold, threshold)));
  }

  // Initialize the tree with the very first tip: set it as focus, copy its seq_deltas
  // into deltas_ref_to_focus, and initialize globally_missing_sites from its missation
  // intervals.
  // Pre: tips_added_ == 0.  Post: tree_ has 1 tip, no edges, focus at X.
  auto add_first_tip(int X) -> void {
    CHECK_EQ(tips_added_, 0);
    const auto& tip_X = tip_descs_[X];

    tree_.focus = X;
    tree_.globally_missing_sites = tip_X.missations.intervals;
    for (const auto& sd : tip_X.seq_deltas) {
      CHECK(not tree_.globally_missing_sites.contains(sd.site));
      tree_.deltas_ref_to_focus[sd.site] = {sd.from, sd.to};
    }
  }

  // Update tree_.globally_missing_sites to reflect the intersection with tip X's missing
  // intervals.  If any sites leave globally_missing_sites and tip X has a seq_delta there,
  // add the corresponding entry to deltas_ref_to_focus (the tree's state at that site is
  // now set to tip X's state).
  // Pre: tips_added_ >= 1.
  auto update_globally_missing_sites(int X) -> void {
    CHECK_GE(tips_added_, 1);
    const auto& tip_X = tip_descs_[X];
    const auto& miss_X = tip_X.missations.intervals;

    if (not interval_set_is_subset_of(tree_.globally_missing_sites, miss_X)) {
      auto old_globally_missing_sites = std::move(tree_.globally_missing_sites);
      tree_.globally_missing_sites = intersect_interval_sets(old_globally_missing_sites, miss_X);

      for (const auto& sd : tip_X.seq_deltas) {
        if (old_globally_missing_sites.contains(sd.site)
            && not tree_.globally_missing_sites.contains(sd.site)) {
          // Site sd.site is leaving globally_missing_sites: the tree's state there is
          // implicitly set to tip X's state, which differs from the reference
          push_back_site_deltas(sd, tree_.deltas_ref_to_focus);
        }
      }
    }
  }

  // The current focus's state at site s: deltas_ref_to_focus[s].to if present, else the
  // reference state.
  auto focus_state(Site_index s) const -> Real_seq_letter {
    auto it = tree_.deltas_ref_to_focus.find(s);
    return (it != tree_.deltas_ref_to_focus.end()) ? it->second.to : tree_.ref_sequence[s];
  }

  // Build fitch_X_ + n_mismatches_ for tip X, relative to the current focus (wherever it is).
  // For a tip, Fitch_X = {x} at non-missing sites (resolved) and {A,C,G,T} at missing sites
  // (uninformative); there are no ambiguous sites.  resolved_deltas_ = focus->X deltas at
  // non-missing sites = (ref -> X's sequence) composed with (focus -> ref).
  // Pre: tips_added_ >= 1.
  auto init_fitch_X_for_tip(int X) -> void {
    CHECK_GE(tips_added_, 1);
    const auto& tip_X = tip_descs_[X];
    const auto& miss_X = tip_X.missations.intervals;

    fitch_X_.clear();
    n_mismatches_ = 0;
    fitch_X_.uninformative_sites_ = miss_X;
    for (const auto& sd : tip_X.seq_deltas) {
      CHECK(not miss_X.contains(sd.site));
      fitch_X_.resolved_deltas_[sd.site] = {sd.from, sd.to};
    }
    for (const auto& [site, delta] : tree_.deltas_ref_to_focus) {
      if (not miss_X.contains(site)) {
        push_front_site_deltas({site, delta.to, delta.from}, fitch_X_.resolved_deltas_);
      }
    }
    n_mismatches_ = static_cast<int>(std::ssize(fitch_X_.resolved_deltas_));
  }

  // Build fitch_X_ + n_mismatches_ for the subtree rooted at X.  Pre: focus is at X's parent
  // M, and X has degree 3 (edges to M and to its two children D, E, which we derive here from
  // X's neighbors other than M).  Walks the M-X, X-D, X-E arcs to recover, per interesting
  // site, the states m (at M), d (at D), e (at E), then classifies each via the local Fitch
  // rule.  See init_fitch_X_for_subtree pseudocode in the plan.
  auto init_fitch_X_for_subtree(Node_index X) -> void {
    fitch_X_.clear();
    n_mismatches_ = 0;

    auto M = tree_.focus;
    auto arc_MX = tree_.find_arc(M, X);
    CHECK_NE(arc_MX, k_no_arc);
    // X's two arcs other than the one toward M point at its children D and E.
    auto arc_XD = k_no_arc;
    auto arc_XE = k_no_arc;
    for (auto a : tree_.nodes[X].arcs) {
      if (a == k_no_arc || tree_.target(a) == M) { continue; }
      if (arc_XD == k_no_arc) { arc_XD = a; } else { arc_XE = a; }
    }
    CHECK_NE(arc_XD, k_no_arc);
    CHECK_NE(arc_XE, k_no_arc);
    auto D = tree_.target(arc_XD);
    auto E = tree_.target(arc_XE);

    // Sites missing in both children (when both children are tips) are uninformative (size 4).
    // Globally missing sites need no handling: no edge in the tree ever carries a delta there,
    // so contains()/on_ref_change() are never queried at such a site.
    const Interval_set<>* miss_D = tree_.is_tip(D) ? &tip_descs_[D].missations.intervals : nullptr;
    const Interval_set<>* miss_E = tree_.is_tip(E) ? &tip_descs_[E].missations.intervals : nullptr;
    if (miss_D != nullptr && miss_E != nullptr) {
      intersect_interval_sets(fitch_X_.uninformative_sites_, *miss_D, *miss_E);
    }

    // Recover (m, d, e) per interesting site in one pass over each incident arc; a state
    // absent from an arc inherits X's state x.  This scales with the total number of deltas
    // on the three arcs.  Seeding: an M-X delta gives (m, x, x); a later X-D delta sets d
    // (or, if the site is absent from M-X, seeds (x, d, x)); likewise X-E sets e.
    struct Mde { Real_seq_letter m, d, e; };
    auto mde = absl::flat_hash_map<Site_index, Mde>{};
    for (const auto& [s, delta] : tree_.arcs[arc_MX].deltas) {   // M->X : from=m, to=x
      mde[s] = { .m = delta.from, .d = delta.to, .e = delta.to };
    }
    for (const auto& [s, delta] : tree_.arcs[arc_XD].deltas) {   // X->D : from=x, to=d
      if (auto it = mde.find(s); it != mde.end()) { it->second.d = delta.to; }
      else { mde[s] = { .m = delta.from, .d = delta.to, .e = delta.from }; }
    }
    for (const auto& [s, delta] : tree_.arcs[arc_XE].deltas) {   // X->E : from=x, to=e
      if (auto it = mde.find(s); it != mde.end()) { it->second.e = delta.to; }
      else { mde[s] = { .m = delta.from, .d = delta.from, .e = delta.to }; }
    }

    for (const auto& [s, v] : mde) {
      if (fitch_X_.uninformative_sites_.contains(s)) { continue; }  // size-4 already
      
      // A child that is a tip missing s acts as a wildcard: Fitch_X collapses to the other
      // child's state (both-missing was already routed to uninformative_sites_ above).
      auto d_missing = miss_D != nullptr && miss_D->contains(s);
      auto e_missing = miss_E != nullptr && miss_E->contains(s);
      if (d_missing || e_missing || v.d == v.e) {              // size 1 (resolved)
        auto f = d_missing ? v.e : v.d;                        // e_missing or d==e -> d
        if (v.m != f) {
          fitch_X_.resolved_deltas_[s] = {v.m, f};
          ++n_mismatches_;
        }
      } else {                                                 // size 2 (ambiguous)
        fitch_X_.ambiguous_masks_[s] = to_seq_letter(v.d) | to_seq_letter(v.e);
        if (v.m != v.d && v.m != v.e) { ++n_mismatches_; }
      }
    }
  }

  // MY-Lineage. Keep absolute Fitch masks for X over one queue traversal.
  // Only the overlay on the common reference is reset between searches.
  auto prepare_query_masks() -> void {
    if (query_masks_.empty()) {
      query_masks_.resize(L_);
      endpoint_mismatches_.resize(tree_.arcs.size());
      // Missing or third-state observations can require random decisions in
      // split_best_arc_inserting_M. Retain the original focal-map writes for
      // these inputs. split_edge itself assigns draws in ascending site order.
      for (const auto& tip : tip_descs_) {
        if (not tip.missations.intervals.empty()) { replay_maps_ = true; break; }
        for (const auto& sd : tip.seq_deltas) {
          auto& alt = query_masks_[sd.site];
          if (alt && alt != to_seq_letter(sd.to)) { replay_maps_ = true; break; }
          alt = to_seq_letter(sd.to);
        }
        if (replay_maps_) { break; }
      }
      for (int s = 0; s < L_; ++s) { query_masks_[s] = to_seq_letter(tree_.ref_sequence[s]); }
    }
    auto put = [&](Site_index s, Seq_letter mask) {
      query_masks_[s] = mask;
      query_touched_.push_back(s);
    };
    for (const auto& [s, d] : tree_.deltas_ref_to_focus) { put(s, to_seq_letter(d.to)); }
    for (const auto& [s, d] : fitch_X_.resolved_deltas_) { put(s, to_seq_letter(d.to)); }
    for (const auto& [s, mask] : fitch_X_.ambiguous_masks_) { put(s, mask); }
    for (auto [from, to] : fitch_X_.uninformative_sites_) {
      std::fill(query_masks_.begin() + from, query_masks_.begin() + to, Seq_letters::N);
    }
  }

  auto reset_query_masks() -> void {
    for (auto s : query_touched_) { query_masks_[s] = to_seq_letter(tree_.ref_sequence[s]); }
    query_touched_.clear();
    for (auto [from, to] : fitch_X_.uninformative_sites_) {
      for (auto s = from; s < to; ++s) { query_masks_[s] = to_seq_letter(tree_.ref_sequence[s]); }
    }
  }

  // Priority search for an edge to attach X. Keep the upstream threshold,
  // heap comparator, insertion order, tie list and number of RNG draws.
  // Return {k_no_arc, cost} for an isolated starting tip.
  // Pre: fitch_X_ / n_mismatches_ have been initialized for X, relative to the current focus.
  auto find_best_attachment_arc() -> std::pair<Arc_index, int> {
#ifndef NDEBUG
    // In small debug runs follow the same arcs in a separate copy with the
    // upstream focal evaluator. It consumes no random draws. In particular,
    // this checks the fast path even when the live focus does not move.
    std::unique_ptr<Utree_builder> oracle;
    if (tree_.num_tips <= 24 && L_ <= 128) {
      oracle = std::make_unique<Utree_builder>(*this);
    }
#endif
    prepare_query_masks();
    auto best_cost = n_mismatches_;
    auto threshold = pruning_threshold(best_cost);
    best_arcs_.clear();

    auto visit = [&](int at_source, Arc_index a) {
      // A change opening an allowed state saves one mismatch for this
      // attachment and the target. A change closing one only costs the
      // target. Unchanged sites retain the incoming endpoint mismatch.
      int saves = 0, losses = 0;
      for (const auto& [s, d] : tree_.arcs[a].deltas) {
        auto mask = query_masks_[s];
        bool left = mask & to_seq_letter(d.from);
        bool right = mask & to_seq_letter(d.to);
        saves += !left && right;
        losses += left && !right;
      }
      int cost = at_source - saves;
      endpoint_mismatches_[a] = cost + losses;
#ifndef NDEBUG
      if (oracle) { CHECK_EQ(cost, oracle->eval_focal_arc(a)); }
#endif
      if (cost < best_cost) {
        best_cost = cost;
        threshold = pruning_threshold(best_cost);
        best_arcs_.clear();
      }
      if (cost == best_cost) {
        best_arcs_.push_back(a);
      }
      pq_.push_back({cost, a});
    };

    pq_.clear();

    // Evaluate all arcs outgoing from focus
    for (auto a : tree_.nodes[tree_.focus].arcs) {
      if (a != k_no_arc) {
        visit(n_mismatches_, a);
      }
    }
    std::make_heap(pq_.begin(), pq_.end(), pq_cmp);

    // Process priority queue
    while (not pq_.empty()) {
      std::pop_heap(pq_.begin(), pq_.end(), pq_cmp);
      auto [priority, arc_R] = pq_.back();
      pq_.pop_back();

      // The upstream adaptive cutoff is heuristic in the presence of homoplasy.
      if (priority - best_cost > threshold) {
        break;
      }

      auto u = tree_.target(arc_R);
      auto at_target = endpoint_mismatches_[arc_R];
#ifndef NDEBUG
      if (oracle) {
        oracle->move_focus_updating_fitch_X(u);
        CHECK_EQ(at_target, oracle->n_mismatches_);
      }
#endif
      if (replay_maps_) {
        tree_.move_focus_to(u, [&](Arc_index a) {
          for (const auto& [s, d] : tree_.arcs[a].deltas) {
            if (!is_ambiguous(query_masks_[s])) {
              pop_front_site_deltas({s, d.from, d.to}, fitch_X_.resolved_deltas_);
            }
          }
        });
        n_mismatches_ = at_target;
      }

      for (auto a : tree_.nodes[u].arcs) {
        if (a != k_no_arc && a != tree_.mate(arc_R)) {
          visit(at_target, a);
          std::push_heap(pq_.begin(), pq_.end(), pq_cmp);
        }
      }
    }

    reset_query_masks();
    if (best_arcs_.empty()) {
      return {k_no_arc, best_cost};
    }
    auto idx = absl::Uniform<int>(bitgen_, 0, static_cast<int>(best_arcs_.size()));
    return {best_arcs_[idx], best_cost};
  }

  // MY-Lineage. Same costs as find_best_attachment_arc, without moving the focus.
  // visit_wide evaluates an arc whose origin has the given mismatch count and
  // queues it if its far side may be entered. previous_[a] is the arc from which
  // a was reached, so the path from the starting edge can be recovered.
  struct Wide_search {
    int best_cost = 0;
    int threshold = 0;
    bool exhaustive = false;
    double scale = 1.0;
    bool cutoff = false;
    std::int64_t visited = 0;
  };
  auto scaled_threshold(double scale, int cost) -> int {
    return static_cast<int>(std::min<double>(L_, scale * pruning_threshold(cost)));
  }
  auto visit_wide(Wide_search& q, int at_source, Arc_index a, Arc_index from, bool enter) -> void {
    int saves = 0, losses = 0;
    for (const auto& [s, d] : tree_.arcs[a].deltas) {
      auto mask = query_masks_[s];
      bool left = mask & to_seq_letter(d.from);
      bool right = mask & to_seq_letter(d.to);
      saves += !left && right;
      losses += left && !right;
    }
    int cost = at_source - saves;
    endpoint_mismatches_[a] = cost + losses;
    previous_[a] = from;
    ++q.visited;
    if (cost < q.best_cost) {
      q.best_cost = cost;
      q.threshold = scaled_threshold(q.scale, cost);
      best_arcs_.clear();
    }
    if (cost == q.best_cost) { best_arcs_.push_back(a); }
    if (enter && tree_.target(a) >= tree_.num_tips) {
      pq_.push_back({cost, a});
      if (not q.exhaustive) { std::push_heap(pq_.begin(), pq_.end(), pq_cmp); }
    }
  }
  template<typename Enter>
  auto run_wide(Wide_search& q, Enter may_enter) -> void {
    while (not pq_.empty()) {
      // No edge can cost less than zero. Another may tie, but a complete tie
      // list is not worth a full traversal for every duplicated sequence.
      if (q.exhaustive && q.best_cost == 0) { break; }
      if (not q.exhaustive) { std::pop_heap(pq_.begin(), pq_.end(), pq_cmp); }
      auto [priority, arc] = pq_.back();
      if (not q.exhaustive && priority - q.best_cost > q.threshold) {
        q.cutoff = true;
        break;
      }
      pq_.pop_back();
      for (auto a : tree_.nodes[tree_.target(arc)].arcs) {
        if (a != k_no_arc && a != tree_.mate(arc)) {
          visit_wide(q, endpoint_mismatches_[arc], a, arc, may_enter(a));
        }
      }
    }
  }
  // Search from the current focus with no restriction on the destination.
  auto search_from_focus(double scale, bool exhaustive) -> Wide_search {
    previous_.resize(tree_.arcs.size());
    prepare_query_masks();
    Wide_search q;
    q.best_cost = n_mismatches_;
    q.scale = scale;
    q.exhaustive = exhaustive;
    q.threshold = scaled_threshold(scale, q.best_cost);
    best_arcs_.clear();
    pq_.clear();
    for (auto a : tree_.nodes[tree_.focus].arcs) {
      if (a != k_no_arc) { visit_wide(q, n_mismatches_, a, k_no_arc, true); }
    }
    run_wide(q, [](Arc_index) { return true; });
    reset_query_masks();
    return q;
  }
  auto place_with_options(int X) -> std::pair<Arc_index, int> {
    Placement out;
    out.tip = X;
    out.start = tree_.focus;
    // The bounded search is cheap. If it already finds a zero-cost edge, or
    // empties its queue, there is nothing left for the full traversal.
    auto q = search_from_focus(options_->threshold_scale, false);
    out.start_cost = q.best_cost;
    out.visited = q.visited;
    out.cutoff = q.cutoff;
    if (options_->exhaustive && q.cutoff && q.best_cost > 0) {
      q = search_from_focus(1.0, true);
      out.visited += q.visited;
      out.cutoff = false;
    }
    if (best_arcs_.empty()) { return {k_no_arc, q.best_cost}; }
    out.cost = q.best_cost;
    out.ties = static_cast<int>(std::ssize(best_arcs_));
    auto chosen = k_no_arc;
    if (not options_->groups.empty() && options_->groups[X] > 0) {
      auto same = std::vector<Arc_index>{};
      for (auto a : best_arcs_) {
        for (auto v : {tree_.origin(a), tree_.target(a)}) {
          if (v < tree_.num_tips && options_->groups[v] == options_->groups[X]) { same.push_back(a); }
        }
      }
      if (not same.empty()) {
        chosen = same[absl::Uniform<int>(bitgen_, 0, static_cast<int>(same.size()))];
      }
    }
    if (chosen == k_no_arc) {
      chosen = best_arcs_[absl::Uniform<int>(bitgen_, 0, static_cast<int>(best_arcs_.size()))];
    }
    out.u = tree_.origin(chosen);
    out.v = tree_.target(chosen);
    if (options_->sample > 0 && queries_++ % options_->sample == 0) {
      out.full_cost = q.best_cost > 0 ? search_from_focus(1.0, true).best_cost : 0;
    }
    if (options_->observer) { options_->observer(tree_, out); }
    return {chosen, q.best_cost};
  }

  // Attach tip X with a direct edge from the current focus (no edge splitting).
  // Used when the focus is an isolated node (degree 0), i.e., the second tip being added.
  // For a tip, fitch_X_.resolved_deltas_ holds the focus->X deltas.
  // Pre: fitch_X_ is valid, tips_added_ == 1, focus has degree 0.
  // Post: tip X is wired into the tree.
  auto attach_tip_directly_to_isolated_focus(int X) -> void {
    CHECK_EQ(tips_added_, 1);
    CHECK_EQ(tree_.degree(tree_.focus), 0);
    auto arc_focus_X = tree_.add_arc(tree_.focus, X);
    for (const auto& [site, delta] : fitch_X_.resolved_deltas_) {
      tree_.arcs[arc_focus_X].deltas[site] = delta;
      tree_.arcs[tree_.mate(arc_focus_X)].deltas[site] = {delta.to, delta.from};
    }
    tree_.nodes[X].arc_to_focus = tree_.mate(arc_focus_X);
  }

  // M's state at site s: m_overrides_[s] if recorded during split_best_arc_inserting_M
  // (M departs from the focus there), else the focus's state.
  auto m_state(Site_index s) const -> Real_seq_letter {
    auto it = m_overrides_.find(s);
    return (it != m_overrides_.end()) ? it->second : focus_state(s);
  }

  // Split best_arc to insert connector node M, distributing each arc delta to the side that
  // gives M a state in Fitch_X (avoiding an M-X mutation where possible).  Initializes
  // M_to_X_deltas_ (= M->X deltas at resolved sites) and m_overrides_ (M's chosen state at
  // candidate-delta sites where M departs from the focus state, needed by subtree Step 2).
  // Shared by tip and subtree reattachment.
  auto split_best_arc_inserting_M(Arc_index best_arc, Node_index M) -> void {
    // origin(best_arc) must be the focus: the focus is the reference sequence for fitch_X_.
    CHECK_NE(best_arc, k_no_arc);
    CHECK_EQ(tree_.origin(best_arc), tree_.focus);
    M_to_X_deltas_ = fitch_X_.resolved_deltas_;
    m_overrides_.clear();
    tree_.split_edge(best_arc, M, [&](Seq_delta sd, Node_index A, Node_index B) -> Node_index {
      auto s = sd.site;
      // Placing on the A side gives M the B-side state sd.to (M departs from the focus state).
      auto place_on_A = [&]() {
        // resolved_deltas_ tracks M vs the Fitch singleton; ambiguous sites are handled in
        // subtree Step 2, so only pop for resolved sites.
        if (not fitch_X_.ambiguous_masks_.contains(s)) {
          pop_front_site_deltas({s, sd.from, sd.to}, M_to_X_deltas_);
        }
        m_overrides_[s] = sd.to;
      };
      
      if (fitch_X_.uninformative_sites_.contains(s)) {     // X missing here: either side
        return std::bernoulli_distribution{0.5}(bitgen_) ? A : B;
        
      } else if (fitch_X_.contains(s, sd.to, sd.from)) {   // X can take B's state -> M gets it
        place_on_A();
        return A;
        
      } else if (fitch_X_.contains(s, sd.from, sd.from)) { // X can take A's (focus) state
        return B;
        
      } else {                                             // M-X mutation unavoidable: random side
        auto side = std::bernoulli_distribution{0.5}(bitgen_) ? A : B;
        if (side == A) { place_on_A(); }
        return side;
      }
    });
    CHECK_EQ(tree_.target(tree_.nodes[M].arc_to_focus), tree_.focus);
  }

  // Wire the M-X edge from M_to_X_deltas_ and orient X toward the focus (via M).
  auto wire_M_X(Node_index M, Node_index X) -> void {
    auto arc_MX = tree_.add_arc(M, X);
    for (const auto& [site, delta] : M_to_X_deltas_) {
      tree_.arcs[arc_MX].deltas[site] = delta;
      tree_.arcs[tree_.mate(arc_MX)].deltas[site] = {delta.to, delta.from};
    }
    tree_.nodes[X].arc_to_focus = tree_.mate(arc_MX);
  }

  // Attach tip X by splitting best_arc to insert connector node M, then wiring M-X.
  // Pre: fitch_X_ is valid for tip X, best_arc is a focal arc (origin == focus).
  auto attach_tip_to_focal_arc(int X, Arc_index best_arc, Node_index M) -> void {
    split_best_arc_inserting_M(best_arc, M);
    wire_M_X(M, X);
  }

  // Attach subtree X (whose children are joined by arc_DE) by splitting best_arc to
  // insert M, re-inserting X into arc_DE, then wiring M-X.  Pre: fitch_X_ is valid for
  // subtree X, best_arc is a focal arc (origin == focus).
  auto attach_subtree_to_focal_arc(Node_index X, Arc_index best_arc, Node_index M,
                                   Arc_index arc_DE) -> void {
    // Step 1: split best_arc to insert M (also fills m_overrides_ for Step 2).
    split_best_arc_inserting_M(best_arc, M);

    // Check that one of M's neighbors is the focus, and prepare to rewire the X side to point towards M at the end
    CHECK_NE(tree_.nodes[M].arc_to_focus, k_no_arc);
    CHECK_EQ(tree_.target(tree_.nodes[M].arc_to_focus), tree_.focus);
    auto D = tree_.origin(arc_DE);
    auto E = tree_.target(arc_DE);

    // Step 2: split arc_DE to re-insert X, choosing X's state per (ambiguous) site to prefer
    // M's state when it lies in Fitch_X = {d, e} (avoiding an M-X mutation).  arc_DE carries
    // {from: d, to: e} at each ambiguous site.  Per split_edge's contract, returning an
    // endpoint keeps the delta on that side and gives X the opposite endpoint's state.
    tree_.split_edge(arc_DE, X, [&](Seq_delta sd, Node_index orig, Node_index dst) -> Node_index {
      auto m = m_state(sd.site);
      auto d = sd.from;
      auto e = sd.to;
      
      if (m == e) {        // x = e, no M-X mutation
        return orig;
        
      } else if (m == d) { // x = d, no M-X mutation
        return dst;
        
      } else {             // m outside {d,e}: x = d, add M-X mutation
        M_to_X_deltas_[sd.site] = {m, d};
        return dst;
      }
    });

    // Step 3: wire M-X and orient the X-side toward the focus.  wire_M_X already makes
    // X point towards M, so we just need X's non-M neighbours to point towards X (one of
    // them should already be the X-side sink, so all other X-side nodes already point towards X).
    wire_M_X(M, X);
    CHECK(tree_.nodes[D].arc_to_focus == k_no_arc || tree_.nodes[E].arc_to_focus == k_no_arc);
    tree_.nodes[D].arc_to_focus = tree_.find_arc(D, X);
    tree_.nodes[E].arc_to_focus = tree_.find_arc(E, X);
  }

  // Erase, from both directions of `arc`, deltas at sites missing at either endpoint (only
  // for endpoints that are tips).  merge_through can compose such deltas onto the merged
  // edge; they would violate the tip-adjacency invariant.
  //
  // Stripping a delta at site s because s is missing at endpoint `node` amounts to sliding
  // that mutation along the edge until it "falls off" the missing end.  If `node` is the
  // focus, that slide changes the focus's state at s from d.from to d.to (one step of a focus
  // move), so we record it in fitch_X_, n_mismatches_, and deltas_ref_to_focus -- otherwise
  // the far endpoint's real data at s would be silently lost.  Pre: fitch_X_ is valid.
  auto strip_missing_deltas(Arc_index arc) -> void {
    for (auto node : {tree_.origin(arc), tree_.target(arc)}) {
      
      if (not tree_.is_tip(node)) { continue; }
      
      const auto& miss = tip_descs_[node].missations.intervals;
      
      // Read deltas in the direction with `node` as origin: d = {from: node state, to: far}.
      auto arc_from_node = (tree_.origin(arc) == node) ? arc : tree_.mate(arc);
      auto stripped = std::vector<std::pair<Site_index, Site_delta>>{};
      for (const auto& [s, d] : tree_.arcs[arc_from_node].deltas) {
        if (miss.contains(s)) { stripped.push_back({s, d}); }
      }
      for (const auto& [s, d] : stripped) {
        if (node == tree_.focus) {                     // mutation slides off the focus, focus state changes to d.to
          n_mismatches_ += fitch_X_.contains(s, d.from, d.from)
                         - fitch_X_.contains(s, d.to, d.from);
          fitch_X_.on_ref_change(s, d.from, d.to);
          push_back_site_deltas({s, d.from, d.to}, tree_.deltas_ref_to_focus);
        }
        tree_.arcs[arc_from_node].deltas.erase(s);
        tree_.arcs[tree_.mate(arc_from_node)].deltas.erase(s);
      }
    }
  }

  // Move the focus to `target`, updating fitch_X_ and n_mismatches_ per arc delta encountered.
  // Uninformative/ambiguous sites need no special guard: contains() and on_ref_change() handle
  // them (a delta site can never be globally missing, so it is never queried spuriously).
  auto move_focus_updating_fitch_X(Node_index target) -> void {
    tree_.move_focus_to(target, [&](Arc_index a) {
      for (const auto& [site, delta] : tree_.arcs[a].deltas) {
        // Reference state is still delta.from (old) for both queries.
        n_mismatches_ += fitch_X_.contains(site, delta.from, delta.from)
                       - fitch_X_.contains(site, delta.to, delta.from);
        fitch_X_.on_ref_change(site, delta.from, delta.to);
      }
    });
  }

  auto init_component_picker() -> void {
    // Optimal abort threshold: T = sqrt(N_total * log2(N_total)).
    // Walking T nodes costs c*T; rejection sampling with acceptance rate >= T/N_total costs
    // c * log2(N_total) * (N_total/T) per pick (one arc_to_focus walk per try, ~log2(N) hops).
    // Setting equal: T^2 = N_total * log2(N_total).  The c cancels because a DFS node visit
    // and an arc_to_focus hop are the same operation.
    auto total_nodes = 2 * tree_.num_tips - 1;
    component_abort_threshold_ = static_cast<int>(
        std::sqrt(static_cast<double>(total_nodes) * std::log2(static_cast<double>(total_nodes))));
    component_dfs_stack_.reserve(component_abort_threshold_ + 1);
    component_nodes_.reserve(component_abort_threshold_ + 1);
  }

  // Pick a random node from the connected component whose sink is `sink`.
  // Walks the component via iterative DFS; falls back to rejection sampling if the component
  // is large (i.e., exceeds component_abort_threshold_), since then rejection has high
  // acceptance rate.  Pre: sink's arc_to_focus == k_no_arc.
  auto pick_random_node_in_component(Node_index sink) -> Node_index {
    CHECK_EQ(tree_.nodes[sink].arc_to_focus, k_no_arc);
    component_nodes_.clear();
    component_dfs_stack_.clear();
    for (auto a : tree_.nodes[sink].arcs) {
      if (a != k_no_arc) { component_dfs_stack_.push_back(tree_.target(a)); }
    }
    while (!component_dfs_stack_.empty()) {
      auto V = component_dfs_stack_.back(); component_dfs_stack_.pop_back();
      component_nodes_.push_back(V);
      if (static_cast<int>(component_nodes_.size()) > component_abort_threshold_) {
        // Component is large: fall back to rejection sampling (high acceptance rate).
        while (true) {
          auto S = tree_.pick_random_node(bitgen_);
          auto cur = S;
          while (tree_.nodes[cur].arc_to_focus != k_no_arc) { cur = tree_.target(tree_.nodes[cur].arc_to_focus); }
          if (cur == sink) { return S; }
        }
      }
      for (auto a : tree_.nodes[V].arcs) {
        if (a != k_no_arc && a != tree_.nodes[V].arc_to_focus) { component_dfs_stack_.push_back(tree_.target(a)); }
      }
    }
    CHECK(!component_nodes_.empty());
    return component_nodes_[absl::Uniform<int>(absl::IntervalClosedOpen, bitgen_, 0,
                                               static_cast<int>(component_nodes_.size()))];
  }

  // Evaluate the cost (n_mismatch) of attaching X at the edge for focal arc `a`: the number
  // of site deltas that would appear on the new M-X edge.  Expanding Fitch_M to {a, b} at
  // each arc-delta site can only resolve a mismatch, so cost = n_mismatches_ - savings.
  // Pre: origin(a) == tree_.focus, fitch_X_ is valid.
  auto eval_focal_arc(Arc_index a) -> int {
    CHECK_EQ(tree_.origin(a), tree_.focus);
    auto savings = 0;
    for (const auto& [site, delta] : tree_.arcs[a].deltas) {
      if (not fitch_X_.contains(site, delta.from, delta.from)
          && fitch_X_.contains(site, delta.to, delta.from)) {
        ++savings;
      }
    }
    return n_mismatches_ - savings;
  }

  const std::vector<Tip_desc>& tip_descs_;
  absl::BitGenRef bitgen_;
  std::function<void(int,int)> progress_hook_;
  Utree tree_;
  int tips_added_ = 0;
  std::vector<bool> active_;
  int num_old_ = 0;
  std::vector<int> old_through_;
  int L_ = 0;
  double sqrt_6L_ = 0.0;

  Relative_fitch_sets fitch_X_;          // Fitch sets of the node being (re)placed, vs the focus
  int n_mismatches_ = 0;                 // # sites where the focus state is not in Fitch_X
  Heap_site_deltas M_to_X_deltas_;       // Deltas from the new connector node M to X
  absl::flat_hash_map<Site_index, Real_seq_letter> m_overrides_;  // M's non-focus state at candidate-delta sites
  std::vector<Pq_entry> pq_;             // Min-heap for branch-and-bound search
  std::vector<Arc_index> best_arcs_;     // Equal-best-cost arcs for random tie-breaking
  std::vector<Seq_letter> query_masks_;  // Absolute mask of X at each site
  std::vector<Site_index> query_touched_;
  std::vector<int> endpoint_mismatches_; // Queue payload indexed by the directed arc
  bool replay_maps_ = false;
  const Placement_options* options_ = nullptr;
  std::int64_t queries_ = 0;
  std::vector<Arc_index> previous_;      // wide search only: arc from which each arc was reached

  // Scratch state for pick_random_node_in_component.
  int component_abort_threshold_ = 0;
  std::vector<Node_index> component_dfs_stack_;
  std::vector<Node_index> component_nodes_;
};

auto extend_partial_tree(
    Utree starter, const std::vector<Tip_desc>& tip_descs,
    const std::vector<std::pair<Node_index, Node_index>>& order,
    absl::BitGenRef bitgen,
    const std::function<void(int,int)>& progress_hook,
    const Placement_options* options) -> Utree {
  auto builder = Utree_builder{std::move(starter), tip_descs, bitgen};
  builder.options_ = options;
  // MY-Lineage reports only completed insertions, excluding existing old leaves.
  int completed=0;
  for (auto [tip, hint] : order) {
    if (hint != k_no_node) {
      if (!builder.active_.at(hint)) {
        throw std::logic_error("Delphy: focus hint not active");
      }
      builder.move_focus_to(hint);
    }
    builder.add_tip(tip);
    if (progress_hook) { progress_hook(++completed, static_cast<int>(order.size())); }
  }
  return builder.finish();
}

// Build a rough "guide tree" by inserting tips one at a time in input order.
// Each tip is attached at the edge where it introduces the fewest new site deltas,
// found via a priority-queue-driven branch-and-bound search.
auto build_guide_tree(
    Real_sequence ref_sequence,
    const std::vector<Tip_desc>& tip_descs,
    absl::BitGenRef bitgen,
    const std::function<void(int,int)>& progress_hook)
    -> Utree {
  auto builder = Utree_builder{std::move(ref_sequence), tip_descs, bitgen, progress_hook};
  for (auto k = 0; k < std::ssize(tip_descs); ++k) {
    builder.add_tip(k);
  }
  return builder.finish();
}

// Traverse the guide tree in nearest-first order: starting from a random tip, always visit
// the nearest unvisited tip next.  Two DFS passes annotate each arc with the nearest tip
// reachable in that direction, then a priority-queue walk peels off tips in order.
// See plans/2026-05-15-01-better-tree-init-round3-guide-tree-reordering.md for details.
auto for_each_tip_in_nearest_first_order(
    const Utree& guide_tree,
    absl::BitGenRef bitgen,
    const std::function<void(Node_index tip, Node_index closest_prev_tip)>& callback) -> void {

  auto N = guide_tree.num_tips;
  if (N == 0) { return; }
  if (N == 1) {
    callback(0, k_no_node);
    return;
  }

  // arc_nearest[a] = {tip, dist}: the nearest tip reachable from origin(a) in the direction
  // of a, and its guide-tree distance (sum of arc delta counts along the path).
  struct Arc_nearest {
    Node_index tip = k_no_node;
    std::int64_t dist = 0;
  };
  auto arc_nearest = std::vector<Arc_nearest>(std::ssize(guide_tree.arcs));

  auto R = Node_index{0};

  // Pass 1: fill in arc_nearest for every arc pointing away from R (post-order).
  // On each leaving event for arc X->P, annotate the mate arc P->X.
  for (auto [arc_X_to_P, direction] : annotated_arc_euler_tour(guide_tree, R)) {
    if (direction != Arc_direction::leaving) { continue; }

    auto X = guide_tree.origin(arc_X_to_P);
    auto arc_P_to_X = guide_tree.mate(arc_X_to_P);
    auto deltas_P_X = guide_tree.count_arc_deltas(arc_P_to_X);

    auto closest_tip_T_from_X_not_via_P = k_no_node;
    auto d_X_T = std::numeric_limits<std::int64_t>::max();
    for (auto a : guide_tree.nodes[X].arcs) {
      if (a == k_no_arc || a == arc_X_to_P) { continue; }
      if (arc_nearest[a].dist < d_X_T) {
        d_X_T = arc_nearest[a].dist;
        closest_tip_T_from_X_not_via_P = arc_nearest[a].tip;
      }
    }

    if (closest_tip_T_from_X_not_via_P == k_no_node) {
      arc_nearest[arc_P_to_X] = {X, deltas_P_X};  // X is a tip with no outgoing arcs besides arc_X_to_P
    } else {
      arc_nearest[arc_P_to_X] = {closest_tip_T_from_X_not_via_P, deltas_P_X + d_X_T};
    }
  }

  // Pass 2: fill in arc_nearest for every arc pointing toward R (pre-order).
  // On each entering event for arc P->X, annotate the mate arc X->P.
  for (auto [arc_P_to_X, direction] : annotated_arc_euler_tour(guide_tree, R)) {
    if (direction != Arc_direction::entering) { continue; }

    auto P = guide_tree.origin(arc_P_to_X);
    auto arc_X_to_P = guide_tree.mate(arc_P_to_X);
    auto deltas_X_P = guide_tree.count_arc_deltas(arc_X_to_P);

    auto closest_tip_T_from_P_not_via_X = k_no_node;
    auto d_P_T = std::numeric_limits<std::int64_t>::max();
    for (auto a : guide_tree.nodes[P].arcs) {
      if (a == k_no_arc || a == arc_P_to_X) { continue; }
      if (arc_nearest[a].dist < d_P_T) {
        d_P_T = arc_nearest[a].dist;
        closest_tip_T_from_P_not_via_X = arc_nearest[a].tip;
      }
    }

    if (closest_tip_T_from_P_not_via_X == k_no_node) {
      arc_nearest[arc_X_to_P] = {P, deltas_X_P};  // P is a tip with no outgoing arcs besides arc_P_to_X
    } else {
      arc_nearest[arc_X_to_P] = {closest_tip_T_from_P_not_via_X, deltas_X_P + d_P_T};
    }
  }

  // At this point, arc_nearest[a] is filled in for every arc a: the nearest tip reachable
  // from origin(a) in the direction of a, and its distance.

  // Pass 3: nearest-first traversal.  A min-heap tracks arcs at the boundary between the
  // visited subtree and unvisited tips.  The front entry is the arc pointing to the nearest
  // pending tip, which is added next.
  struct Pq_entry {
    std::int64_t dist;
    Arc_index arc;
    Node_index closest_prev_tip;
    std::int64_t d_closest_prev_tip;
    auto operator>(const Pq_entry& other) const -> bool { return dist > other.dist; }
  };

  auto pq = std::priority_queue<Pq_entry, std::vector<Pq_entry>, std::greater<Pq_entry>>{};

  auto S = guide_tree.pick_random_tip(bitgen);
  callback(S, k_no_node);

  for (auto a : guide_tree.nodes[S].arcs) {
    if (a != k_no_arc) {
      pq.push({arc_nearest[a].dist, a, S, 0});
    }
  }

  while (not pq.empty()) {
    auto [dist, arc, H, d_I_H] = pq.top();
    pq.pop();

    auto T = arc_nearest[arc].tip;
    auto d_T_I = dist;

    callback(T, H);

    // Walk from I toward T, pushing branching arcs at each intermediate node N.
    auto arc_into_N = arc;
    auto N = guide_tree.target(arc);
    std::int64_t d_N_I = guide_tree.count_arc_deltas(arc);

    while (N != T) {
      auto d_N_H = d_N_I + d_I_H;
      auto d_N_T = d_T_I - d_N_I;
      auto branch_closest_prev_tip = (d_N_T <= d_N_H) ? T : H;
      auto branch_d_closest_prev_tip = (d_N_T <= d_N_H) ? d_N_T : d_N_H;

      auto arc_out_of_N = k_no_arc;
      for (auto a : guide_tree.nodes[N].arcs) {
        if (a == k_no_arc || a == guide_tree.mate(arc_into_N)) { continue; }
        if (arc_nearest[a].tip == T) {
          arc_out_of_N = a;
        } else {
          pq.push({arc_nearest[a].dist, a, branch_closest_prev_tip, branch_d_closest_prev_tip});
        }
      }

      CHECK_NE(arc_out_of_N, k_no_arc);
      arc_into_N = arc_out_of_N;
      N = guide_tree.target(arc_out_of_N);
      d_N_I += guide_tree.count_arc_deltas(arc_out_of_N);
    }
  }
}

auto build_refined_tree(
    const Utree& guide_tree,
    const std::vector<Tip_desc>& tip_descs,
    absl::BitGenRef bitgen,
    const std::function<void(int,int)>& progress_hook) -> Utree {

  auto ref_sequence_copy = guide_tree.ref_sequence;
  auto builder = Utree_builder{std::move(ref_sequence_copy), tip_descs, bitgen, progress_hook};
  for_each_tip_in_nearest_first_order(guide_tree, bitgen,
      [&](Node_index tip, Node_index closest_prev_tip) {
        if (closest_prev_tip != k_no_node) {
          builder.move_focus_to(closest_prev_tip);
        }
        builder.add_tip(tip);
      });
  return builder.finish();
}

// Unified SPR refinement of tip and subtree placements.  For each random internal edge M-X
// (M degree 3), detach the M-X side, search for the best reattachment edge on the M-side, and
// reattach there.  Aborts early after N consecutive non-improvements.
// progress_hook(attempts_so_far, max_attempts, cur_deltas): called after each attempt.
auto spr_refine(
    Utree& tree, const std::vector<Tip_desc>& tip_descs,
    absl::BitGenRef bitgen,
    const std::function<void(std::int64_t,std::int64_t,std::int64_t)>& progress_hook)
    -> Spr_report {

  auto N = tree.num_tips;
  Spr_report report;
  if (N <= 2) { return report; }

  auto builder = Utree_builder{std::move(tree), tip_descs, bitgen};
  auto& t = builder.tree_;  // `tree` moved into builder; `t` is shorthand for builder.tree_
  auto max_attempts = std::int64_t{30} * N;
  builder.init_component_picker();
  auto consecutive_non_improvements = 0;
  auto cur_deltas = t.count_deltas();

  for (std::int64_t attempt = 0; attempt < max_attempts; ++attempt) {
    // Pick a random internal edge M-X: M is a random degree-3 node (rejection-sampled, so a
    // non-internal pick does not waste an attempt), and a random incident arc gives X.
    Node_index M;
    do { M = t.pick_random_node(bitgen); } while (t.degree(M) != 3);
    auto m_arcs = t.nodes[M].arcs;   // all three non-k_no_arc (degree 3)
    auto arc_MX = m_arcs[absl::Uniform<int>(bitgen, 0, 3)];
    CHECK_NE(arc_MX, k_no_arc);
    auto X = t.target(arc_MX);

    // Layout around M (X may be a tip or an internal node -- not yet distinguished here):
    //
    //        P
    //        |
    //   Q -- M ------------ X
    //
    // M's other two neighbors P, Q, and their arc delta counts.
    auto arc_MP = k_no_arc;
    auto arc_MQ = k_no_arc;
    for (auto a : m_arcs) {
      if (a == arc_MX) { continue; }
      if (arc_MP == k_no_arc) { arc_MP = a; } else { arc_MQ = a; }
    }
    auto P = t.target(arc_MP);
    std::int64_t d_MX = t.count_arc_deltas(arc_MX);
    auto d_MP = t.count_arc_deltas(arc_MP);
    auto d_MQ = t.count_arc_deltas(arc_MQ);

    std::int64_t old_cost = 0;
    auto best_cost = 0;
    auto best_arc = k_no_arc;

    if (t.is_tip(X)) {
      //
      // ---- TIP SPR ----
      //
      // X is a tip; fitch_X_ is built from its descriptor after detach.
      
      if (t.focus == X) { t.move_focus_to(M); }
      t.detach_tip(X);                             // X deg 0 (isolated); M deg 2 (P, Q)
      if (t.focus == M) { t.move_focus_to(P); }    // plain move: fitch_X_ not built yet
      auto arc_PQ = t.merge_through(M);
      
      // Init fitch_X_ before stripping: strip may slide a mutation off the focus (an arc_PQ
      // endpoint), which updates fitch_X_ via on_ref_change and so needs it valid.
      t.move_focus_to(t.origin(arc_PQ));
      builder.init_fitch_X_for_tip(X);
      builder.strip_missing_deltas(arc_PQ);
      
      auto d_PQ = t.count_arc_deltas(arc_PQ);
      old_cost = d_MX + d_MP + d_MQ - d_PQ;

      // Rollback eval at P-Q, then search from a random M-side node unless P-Q already wins.
      best_arc = arc_PQ;
      best_cost = builder.eval_focal_arc(arc_PQ);
      if (best_cost >= old_cost) {
        Node_index S;
        do { S = t.pick_random_node(bitgen); } while (S == X);  // X isolated: any other node
        builder.move_focus_updating_fitch_X(S);
        auto [found_arc, found_cost] = builder.find_best_attachment_arc();
        if (found_cost < best_cost) { best_arc = found_arc; best_cost = found_cost; }
      }
      builder.move_focus_updating_fitch_X(t.origin(best_arc));
      report.reattachments += ((best_arc & ~1) != (arc_PQ & ~1));
      builder.attach_tip_to_focal_arc(X, best_arc, M);

    } else {
      // ---- SUBTREE SPR ----
      //
      // X is internal (degree 3): edge M-X with both endpoints degree 3.
      //
      CHECK_EQ(t.degree(X), 3);

      // The 5-edge star M-X, with M's other neighbors P, Q and X's other neighbors D, E.
      // Detaching cuts M-X, then merges through M (into a P-Q edge, the M-side) and through X
      // (into a D-E edge, the X-side); M and X become free nodes, reused when reattaching X's
      // subtree onto the best edge found on the M-side:
      //
      //     P       D                 P       D
      //      \     /                  |       |
      //       M---X       ===>        |       |
      //      /     \                  Q       E
      //     Q       E              (arc_PQ) (arc_DE)
      //     `--- M-side ---'        M-side   X-side
      //
      // X's two neighbors D, E (other than M) and their arc delta counts.
      auto arc_XM = t.mate(arc_MX);
      auto arc_XD = k_no_arc;
      auto arc_XE = k_no_arc;
      for (auto a : t.nodes[X].arcs) {
        if (a == k_no_arc || a == arc_XM) { continue; }
        if (arc_XD == k_no_arc) { arc_XD = a; } else { arc_XE = a; }
      }
      auto D = t.target(arc_XD);
      auto d_XD = t.count_arc_deltas(arc_XD);
      auto d_XE = t.count_arc_deltas(arc_XE);

      t.move_focus_to(M);
      builder.init_fitch_X_for_subtree(X);

      // Detach: cut M-X.  The tree's focus is now at M, making M a sink on the M side.
      // On the X side, although X is not the tree's focus, it does become a sink, which
      // complicates t.merge_through(X).  We rearrange arc_to_focus pointers away from X
      // and to one of its X-side neighbours temporarily (everything is patched back up
      // again later in attach_subtree_to_focal_arc).
      t.remove_edge(M, X);                         // M deg 2 (P, Q); X deg 2 (D, E)
      auto arc_DX = t.mate(arc_XD);
      CHECK_EQ(t.nodes[D].arc_to_focus, arc_DX);
      CHECK_EQ(t.nodes[X].arc_to_focus, k_no_arc);
      t.nodes[D].arc_to_focus = k_no_arc;          // D becomes the X-side sink
      t.nodes[X].arc_to_focus = arc_XD;            // X -> D

      // Merge both connectors out.
      auto arc_DE = t.merge_through(X);            // focus at M; X has focal link X->D; X freed
      builder.strip_missing_deltas(arc_DE);

      builder.move_focus_updating_fitch_X(P);      // move off M (required: focus != M for merge)
      auto arc_PQ = t.merge_through(M);            // M freed (reused later)
      builder.strip_missing_deltas(arc_PQ);

      auto d_PQ = t.count_arc_deltas(arc_PQ);
      auto d_DE = t.count_arc_deltas(arc_DE);
      old_cost = d_MX + d_MP + d_MQ + d_XD + d_XE - d_PQ - d_DE;

      // Rollback eval at P-Q, then search from a random M-side node unless P-Q already wins.
      // Settle the focus at P (origin of arc_PQ) for eval_focal_arc.
      builder.move_focus_updating_fitch_X(P);
      best_arc = arc_PQ;
      best_cost = builder.eval_focal_arc(arc_PQ);
      if (best_cost >= old_cost) {
        auto S = builder.pick_random_node_in_component(P);  // P is now the M-side sink
        builder.move_focus_updating_fitch_X(S);
        auto [found_arc, found_cost] = builder.find_best_attachment_arc();
        if (found_cost < best_cost) { best_arc = found_arc; best_cost = found_cost; }
      }
      builder.move_focus_updating_fitch_X(t.origin(best_arc));
      report.reattachments += ((best_arc & ~1) != (arc_PQ & ~1));
      builder.attach_subtree_to_focal_arc(X, best_arc, M, arc_DE);
    }

    auto delta_change = best_cost - old_cost;
    cur_deltas += delta_change;
    consecutive_non_improvements = (delta_change < 0) ? 0 : consecutive_non_improvements + 1;
    ++report.attempts;
    if (progress_hook) { progress_hook(attempt + 1, max_attempts, cur_deltas); }
    if (consecutive_non_improvements >= N) { report.plateau = true; break; }
  }

  tree = builder.finish();
  return report;
}

// MY-Lineage. Old-tip counts and required-split flags are kept current for every
// arc, so the legality of crossing an edge is decided locally.
auto spr_refine_backbone(
    Utree& tree, const std::vector<Tip_desc>& tip_descs, const Backbone& backbone,
    absl::BitGenRef bitgen, std::int64_t max_attempts, double threshold_scale,
    const std::function<void(std::int64_t,std::int64_t)>& progress_hook)
    -> Backbone_spr_report {
  Backbone_spr_report report;
  auto N = tree.num_tips;
  if (N <= 3) { report.converged = true; return report; }

  auto builder = Utree_builder{std::move(tree), tip_descs, bitgen};
  auto& t = builder.tree_;
  const auto m = static_cast<int>(std::count(backbone.old.begin(), backbone.old.end(), true));
  builder.num_old_ = m;
  builder.count_old(backbone.old);
  auto& through = builder.old_through_;
  auto required = backbone.required;
  required.resize(t.arcs.size() / 2);
  builder.previous_.resize(t.arcs.size());
  auto cur_deltas = t.count_deltas();

  // k old tips lie beyond arc a. Its reverse sees the others.
  auto label = [&](Arc_index a, int k, bool flag) {
    through[a] = k;
    through[t.mate(a)] = m - k;
    required[a / 2] = flag;
  };
  auto others = [&](Node_index node, Node_index except) {
    auto out = std::array<Arc_index, 2>{k_no_arc, k_no_arc};
    auto i = 0;
    for (auto a : t.nodes[node].arcs) {
      if (a != k_no_arc && t.target(a) != except) { out.at(i++) = a; }
    }
    CHECK_EQ(i, 2);
    return out;
  };

  // Debug only: spell out the old split of every edge and compare with the flags.
  const bool audit = estd::is_debug_enabled && N <= 64;
  auto old_splits = [&]() {
    auto masks = std::vector<std::uint64_t>(t.arcs.size());
    const auto full = [&] {
      auto all = std::uint64_t{0};
      for (auto i = 0; i < N; ++i) { if (backbone.old[i]) { all |= std::uint64_t{1} << i; } }
      return all;
    }();
    for (auto [a, direction] : annotated_arc_euler_tour(t, t.focus)) {
      if (direction != Arc_direction::leaving) { continue; }
      auto v = t.origin(a);
      auto below = v < N && backbone.old[v] ? std::uint64_t{1} << v : 0;
      for (auto b : t.nodes[v].arcs) { if (b != k_no_arc && b != a) { below |= masks[b]; } }
      masks[t.mate(a)] = below;
      masks[a] = full & ~below;
    }
    return masks;
  };
  auto needed = std::set<std::uint64_t>{};
  if (audit) {
    const auto masks = old_splits();
    for (auto a : arc_euler_tour(t, t.focus)) { if (required[a / 2]) { needed.insert(masks[a]); } }
  }

  auto cuts = std::vector<std::pair<Node_index, Node_index>>{};
  while (report.attempts < max_attempts) {
    // Attempts since the last improvement in this pass. Each pass has its own
    // order, so attempts of two passes do not add up to full coverage.
    auto idle = std::int64_t{0};
    cuts.clear();
    for (auto u = N; u < N + t.num_inner_nodes_so_far; ++u) {
      if (t.degree(u) != 3) { continue; }
      for (auto a : t.nodes[u].arcs) { cuts.emplace_back(u, t.target(a)); }
    }
    std::shuffle(cuts.begin(), cuts.end(), bitgen);
    const auto total = std::ssize(cuts);
    for (auto [M, X] : cuts) {
      if (report.attempts >= max_attempts) { break; }
      // An earlier move of this pass may have removed the edge.
      auto arc_MX = t.find_arc(M, X);
      if (arc_MX == k_no_arc) { continue; }
      ++report.attempts;
      ++idle;
      const auto k = through[arc_MX];
      const bool flag_x = required[arc_MX / 2];
      report.attempts_with_old += k > 0;

      const auto [arc_MP, arc_MQ] = others(M, X);
      const auto P = t.target(arc_MP), Q = t.target(arc_MQ);
      const auto old_p = through[arc_MP], old_q = through[arc_MQ];
      const bool flag_p = required[arc_MP / 2], flag_q = required[arc_MQ / 2];
      auto removed = std::int64_t{t.count_arc_deltas(arc_MX)} + t.count_arc_deltas(arc_MP)
                   + t.count_arc_deltas(arc_MQ);

      const bool tip = X < N;
      auto arc_DE = k_no_arc;
      auto D = k_no_node, E = k_no_node;
      auto old_d = 0, old_e = 0;
      auto flag_d = false, flag_e = false;
      auto arc_PQ = k_no_arc;
      if (tip) {
        if (t.focus == X) { t.move_focus_to(M); }
        t.detach_tip(X);
        if (t.focus == M) { t.move_focus_to(P); }
        arc_PQ = t.merge_through(M);
        t.move_focus_to(t.origin(arc_PQ));
        builder.init_fitch_X_for_tip(X);
        builder.strip_missing_deltas(arc_PQ);
      } else {
        const auto [arc_XD, arc_XE] = others(X, M);
        D = t.target(arc_XD);
        E = t.target(arc_XE);
        old_d = through[arc_XD];
        old_e = through[arc_XE];
        flag_d = required[arc_XD / 2];
        flag_e = required[arc_XE / 2];
        removed += t.count_arc_deltas(arc_XD) + t.count_arc_deltas(arc_XE);
        // Same sequence of steps as in spr_refine.
        t.move_focus_to(M);
        builder.init_fitch_X_for_subtree(X);
        t.remove_edge(M, X);
        t.nodes[D].arc_to_focus = k_no_arc;
        t.nodes[X].arc_to_focus = arc_XD;
        arc_DE = t.merge_through(X);
        builder.strip_missing_deltas(arc_DE);
        builder.move_focus_updating_fitch_X(P);
        arc_PQ = t.merge_through(M);
        builder.strip_missing_deltas(arc_PQ);
        removed -= t.count_arc_deltas(arc_DE);
      }
      if (t.origin(arc_PQ) != P) { arc_PQ = t.mate(arc_PQ); }
      const auto arc_QP = t.mate(arc_PQ);
      builder.move_focus_updating_fitch_X(P);
      const auto old_cost = removed - t.count_arc_deltas(arc_PQ);
      // Counts pointing away from the old position exclude X, as required by
      // the crossing rule. The two sides of this edge do so during the search.
      through[arc_PQ] = old_q;
      through[arc_QP] = old_p;

      auto best_arc = arc_PQ;
      auto best_cost = builder.eval_focal_arc(arc_PQ);
      if (best_cost >= old_cost && best_cost > 0) {
        // Can X cross arc a without losing its split? With all remaining old
        // tips beyond a, the pendant edge of X itself displays that split.
        // Otherwise a second edge must display it right behind a.
        auto crossable = [&](Arc_index a, bool flag) {
          if (k == 0 || not flag || through[a] == m - k) { return true; }
          for (auto b : t.nodes[t.target(a)].arcs) {
            if (b != k_no_arc && b != t.mate(a) && through[b] == 0) { return true; }
          }
          return false;
        };
        auto enter = [&](Arc_index a) { return crossable(a, required[a / 2]); };
        builder.prepare_query_masks();
        auto q = Utree_builder::Wide_search{};
        q.best_cost = best_cost;
        q.scale = threshold_scale;
        q.threshold = builder.scaled_threshold(threshold_scale, best_cost);
        builder.best_arcs_.clear();
        builder.pq_.clear();
        builder.visit_wide(q, builder.n_mismatches_, arc_PQ, k_no_arc, crossable(arc_PQ, flag_q));
        if (crossable(arc_QP, flag_p)) {
          for (auto a : t.nodes[P].arcs) {
            if (a != k_no_arc && a != arc_PQ) {
              builder.visit_wide(q, builder.n_mismatches_, a, arc_QP, enter(a));
            }
          }
        }
        builder.run_wide(q, enter);
        builder.reset_query_masks();
        report.visited += q.visited;
        if (q.best_cost < best_cost) {
          best_cost = q.best_cost;
          best_arc = builder.best_arcs_[absl::Uniform<int>(
              bitgen, 0, static_cast<int>(builder.best_arcs_.size()))];
        }
      }

      const bool moved = best_arc != arc_PQ;
      const auto far = through[best_arc];
      const bool flag_far = moved ? static_cast<bool>(required[best_arc / 2]) : flag_q;
      auto near_flag = flag_p;        // split displayed between the new position and its origin side
      if (moved && k == 0) {
        label(arc_PQ, old_q, flag_q);
        near_flag = flag_far;
      } else if (moved) {
        // Crossed arcs in order, from the old position up to the destination.
        auto path = std::vector<Arc_index>{};
        for (auto a = builder.previous_[best_arc]; ; a = builder.previous_[a]) {
          path.push_back(a);
          if (a == arc_PQ || a == arc_QP) { break; }
        }
        std::reverse(path.begin(), path.end());
        // Each crossed edge gains X on its far side. The merged edge then keeps
        // the split of the side left behind.
        const bool via_q = path.front() == arc_PQ;
        auto rest = via_q ? old_p : old_q;     // old tips passed so far
        auto last = via_q ? old_q : old_p;
        near_flag = via_q ? flag_p : flag_q;
        auto advance = [&](Arc_index a) {
          const auto v = through[a];
          if (v == last) { return; }
          if (v == 0) {
            near_flag = flag_x;
          } else {
            // With no old tip left behind, the new split is that of the sibling
            // edge. Otherwise it conflicts with the split displayed just before
            // on this path. All required ones are in the tree, so it is free.
            auto flag = false;
            if (rest == 0) {
              for (auto b : t.nodes[t.origin(a)].arcs) {
                // The arc back towards X may show the same count. Skip it.
                if (b != a && b != t.mate(builder.previous_[a])) { flag = required[b / 2]; }
              }
            }
            near_flag = flag;
          }
          rest += last - v;
          last = v;
        };
        // Finish reading the old labels before writing new ones.
        auto updates = std::vector<std::tuple<Arc_index, int, bool>>{};
        updates.emplace_back(path.front(), last + k, near_flag);
        for (auto i = std::size_t{1}; i < path.size(); ++i) {
          advance(path[i]);
          updates.emplace_back(path[i], through[path[i]] + k, near_flag);
        }
        advance(best_arc);
        for (auto [a, count, flag] : updates) { label(a, count, flag); }
      }
      const auto u = t.origin(best_arc), v = t.target(best_arc);
      builder.move_focus_updating_fitch_X(u);
      if (tip) {
        builder.attach_tip_to_focal_arc(X, best_arc, M);
      } else {
        builder.attach_subtree_to_focal_arc(X, best_arc, M, arc_DE);
        label(t.find_arc(X, D), old_d, flag_d);
        label(t.find_arc(X, E), old_e, flag_e);
      }
      label(t.find_arc(M, v), far, flag_far);
      label(t.find_arc(M, u), m - far - k, near_flag);
      label(t.find_arc(M, X), k, flag_x);

      const auto change = best_cost - old_cost;
      cur_deltas += change;
      if (change < 0) { idle = 0; }
      report.accepted += moved;
      report.accepted_with_old += moved && k > 0;
      if (audit) {
        assert_utree_integrity(t, true);
        const auto masks = old_splits();
        auto shown = std::set<std::uint64_t>{};
        for (auto a : arc_euler_tour(t, t.focus)) {
          CHECK_EQ(static_cast<bool>(required[a / 2]), needed.contains(masks[a]))
              << "k=" << k << " old_p=" << old_p << " old_q=" << old_q << " far=" << far << " m=" << m;
          if (required[a / 2]) { shown.insert(masks[a]); }
        }
        CHECK(shown == needed) << "k=" << k << " old_p=" << old_p << " old_q=" << old_q << " far=" << far;
        CHECK_EQ(cur_deltas, t.count_deltas());
        const auto counts = through;
        builder.count_old(backbone.old);
        for (auto a : arc_euler_tour(t, t.focus)) { CHECK_EQ(counts[a], through[a]); }
      }
      if (progress_hook) { progress_hook(report.attempts, cur_deltas); }
    }
    ++report.sweeps;
    if (idle >= total) { report.converged = true; break; }
  }
  tree = builder.finish();
  return report;
}

auto assert_utree_integrity(
    const Utree& tree, bool force, const std::vector<bool>* active) -> void {
  if (not estd::is_debug_enabled && not force) { return; }

  auto num_nodes = tree.num_tips + tree.num_inner_nodes_so_far;

  // Empty tree: nothing to check
  if (num_nodes == 0) {
    CHECK_EQ(tree.focus, k_no_node);
    return;
  }

  // Node degree: a single-node tree has degree 0; otherwise tips have 1, inner nodes have 3
  if (num_nodes == 1) {
    CHECK_EQ(tree.degree(0), 0);
  } else {
    for (auto i = Node_index{0}; i < tree.num_tips; ++i) {
      CHECK_EQ(tree.degree(i), (active == nullptr || (*active)[i]) ? 1 : 0) << "Tip " << i;
    }
    for (auto i = tree.num_tips; i < num_nodes; ++i) {
      CHECK(tree.degree(i) == 2 || tree.degree(i) == 3) << "Inner node " << i;
    }
  }

  // Arc free list: walk and collect free pair base indices
  auto free_pairs = absl::flat_hash_set<Arc_index>{};
  auto num_arcs = std::ssize(tree.arcs);
  for (auto cur = tree.arc_free_list_head; cur != k_no_arc; cur = tree.arcs[cur].next_free_arc) {
    CHECK_GE(cur, 0) << "Free list index out of range";
    CHECK_LT(cur, num_arcs) << "Free list index out of range";
    auto base = cur & ~1;
    CHECK_EQ(cur, base) << "Free list entry " << cur << " is not the base of its pair";
    CHECK(free_pairs.insert(base).second) << "Cycle in free list at arc " << base;
  }

  // Arc wiring (allocated arcs only)
  for (auto base = Arc_index{0}; base < num_arcs; base += 2) {
    if (free_pairs.contains(base)) { continue; }
    auto a = base;
    auto a_mate = tree.mate(a);

    auto target_a = tree.target(a);
    auto origin_a = tree.origin(a);
    CHECK_GE(target_a, 0) << "Arc " << a << " target out of range";
    CHECK_LT(target_a, num_nodes) << "Arc " << a << " target " << target_a << " out of range";
    CHECK_GE(origin_a, 0) << "Arc " << a << " origin out of range";
    CHECK_LT(origin_a, num_nodes) << "Arc " << a << " origin " << origin_a << " out of range";
    CHECK_NE(origin_a, target_a) << "Self-loop at arc " << a;

    // Target contains mate in its arc slots
    auto found_mate_in_target = false;
    for (auto slot : tree.nodes[target_a].arcs) {
      if (slot == a_mate) { found_mate_in_target = true; break; }
    }
    CHECK(found_mate_in_target) << "Arc " << a << " target " << target_a
        << " does not contain mate " << a_mate;

    // Origin contains a in its arc slots
    auto found_a_in_origin = false;
    for (auto slot : tree.nodes[origin_a].arcs) {
      if (slot == a) { found_a_in_origin = true; break; }
    }
    CHECK(found_a_in_origin) << "Arc " << a << " origin " << origin_a
        << " does not contain arc " << a;

    // Deltas are exact reverses
    CHECK_EQ(std::ssize(tree.arcs[a].deltas), std::ssize(tree.arcs[a_mate].deltas))
        << "Arc " << a << " and mate have different delta counts";
    for (const auto& [site, delta] : tree.arcs[a].deltas) {
      CHECK(not tree.globally_missing_sites.contains(site))
          << "Arc " << a << " has delta at globally missing site " << site;
      auto it = tree.arcs[a_mate].deltas.find(site);
      CHECK(it != tree.arcs[a_mate].deltas.end())
          << "Arc " << a << " has delta at site " << site << " but mate does not";
      CHECK_EQ(it->second.from, delta.to)
          << "Arc " << a << " site " << site << ": mate from != arc to";
      CHECK_EQ(it->second.to, delta.from)
          << "Arc " << a << " site " << site << ": mate to != arc from";
    }
  }

  // Graph is a tree + arc_to_focus via Euler tour from focus.
  // Each non-focus node should be entered exactly once. A cycle or extra edge would cause
  // a node to be entered more than once; a disconnected node would never be entered.
  CHECK_GE(tree.focus, 0);
  CHECK_LT(tree.focus, num_nodes);
  CHECK_EQ(tree.nodes[tree.focus].arc_to_focus, k_no_arc);

  auto enter_count = std::vector<int>(num_nodes, 0);
  enter_count[tree.focus] = 1;  // focus is the DFS source, not yielded
  for (auto [arc, direction] : annotated_arc_euler_tour(tree, tree.focus)) {
    if (direction == Arc_direction::entering) {
      auto node = tree.target(arc);
      CHECK_GE(node, 0) << "Euler tour target out of range";
      CHECK_LT(node, num_nodes) << "Euler tour target " << node << " out of range";
      ++enter_count[node];
      CHECK_LE(enter_count[node], 1)
          << "Node " << node << " entered more than once (not a tree)";
    } else {
      // Leaving arc goes from its origin toward the focus — it is that node's arc_to_focus
      auto node = tree.origin(arc);
      CHECK_GE(node, 0) << "Euler tour origin out of range";
      CHECK_LT(node, num_nodes) << "Euler tour origin " << node << " out of range";
      CHECK_EQ(tree.nodes[node].arc_to_focus, arc)
          << "Node " << node << " arc_to_focus mismatch";
    }
  }
  for (auto i = Node_index{0}; i < num_nodes; ++i) {
    bool required = active == nullptr || i >= tree.num_tips || (*active)[i];
    CHECK_EQ(enter_count[i], int(required)) << "Unexpected Euler count at node " << i;
  }

  // deltas_ref_to_focus sanity
  auto L = std::ssize(tree.ref_sequence);
  for (const auto& [site, delta] : tree.deltas_ref_to_focus) {
    CHECK_GE(site, 0) << "deltas_ref_to_focus site out of range";
    CHECK_LT(site, L) << "deltas_ref_to_focus site " << site << " out of range";
    CHECK_EQ(delta.from, tree.ref_sequence[site])
        << "deltas_ref_to_focus site " << site << ": from != ref_sequence";
    CHECK_NE(delta.from, delta.to)
        << "deltas_ref_to_focus site " << site << ": self-delta";
    CHECK(not tree.globally_missing_sites.contains(site))
        << "deltas_ref_to_focus at globally missing site " << site;
  }

  // Arc delta sanity (sites in range, no self-deltas)
  for (auto base = Arc_index{0}; base < num_arcs; base += 2) {
    if (free_pairs.contains(base)) { continue; }
    for (const auto& [site, delta] : tree.arcs[base].deltas) {
      CHECK_GE(site, 0) << "Arc " << base << " delta site out of range";
      CHECK_LT(site, L) << "Arc " << base << " delta site " << site << " out of range";
      CHECK_NE(delta.from, delta.to)
          << "Arc " << base << " site " << site << ": self-delta";
    }
  }

  // Path consistency via Euler tour
  auto ref_to_cur = tree.deltas_ref_to_focus;
  for (auto [arc, direction] : annotated_arc_euler_tour(tree, tree.focus)) {
    for (const auto& [site, delta] : tree.arcs[arc].deltas) {
      auto it = ref_to_cur.find(site);
      if (it != ref_to_cur.end()) {
        CHECK_EQ(it->second.to, delta.from)
            << "Path inconsistency at site " << site << " on arc " << arc;
      } else {
        CHECK_EQ(tree.ref_sequence[site], delta.from)
            << "Path inconsistency at site " << site << " on arc " << arc
            << " (expected ref state)";
      }
      push_back_site_deltas({site, delta.from, delta.to}, ref_to_cur);
    }
  }
  // CHECK not CHECK_EQ: Heap_site_deltas has no operator<<
  CHECK(ref_to_cur == tree.deltas_ref_to_focus) << "Euler tour did not round-trip";
}

auto assert_utree_matches_tip_descs(
    const Utree& tree, const std::vector<Tip_desc>& tip_descs, bool force,
    const std::vector<bool>* active) -> void {
  if (not estd::is_debug_enabled && not force) { return; }

  auto N = std::ssize(tip_descs);
  CHECK_EQ(tree.num_tips, N);

  auto L = std::ssize(tree.ref_sequence);

  // Validate tip_descs inputs
  for (auto i = Node_index{0}; i < N; ++i) {
    const auto& td = tip_descs[i];

    // Missation intervals: non-empty, in range, sorted, non-overlapping, non-consecutive
    td.missations.intervals.assert_valid(L);

    // seq_deltas: unique sites, in range, from == ref, from != to, not missing
    auto seen_sites = absl::flat_hash_set<Site_index>{};
    for (const auto& sd : td.seq_deltas) {
      CHECK_GE(sd.site, 0) << "Tip " << i << " seq_delta site out of range";
      CHECK_LT(sd.site, L) << "Tip " << i << " seq_delta site " << sd.site << " out of range";
      CHECK_EQ(sd.from, tree.ref_sequence[sd.site])
          << "Tip " << i << " seq_delta site " << sd.site << ": from != ref_sequence";
      CHECK_NE(sd.from, sd.to)
          << "Tip " << i << " seq_delta site " << sd.site << ": self-delta";
      CHECK(not td.missations.intervals.contains(sd.site))
          << "Tip " << i << " seq_delta at missing site " << sd.site;
      CHECK(seen_sites.insert(sd.site).second)
          << "Tip " << i << " duplicate seq_delta at site " << sd.site;
    }
  }

  // Globally missing = intersection of all tip missing intervals
  if (N == 0) {
    CHECK(tree.globally_missing_sites.empty());
    return;
  }
  auto expected_globally_missing_sites = Interval_set<>{{0, static_cast<int>(L)}};
  for (auto i = Node_index{0}; i < N; ++i) {
    if (active != nullptr && !(*active)[i]) { continue; }
    expected_globally_missing_sites =
        intersect_interval_sets(expected_globally_missing_sites, tip_descs[i].missations.intervals);
  }
  CHECK_EQ(tree.globally_missing_sites, expected_globally_missing_sites);

  // Tip sequences via Euler tour
  auto ref_to_cur = tree.deltas_ref_to_focus;
  auto check_tip = [&](Node_index tip) {
    const auto& td = tip_descs[tip];
    const auto& miss = td.missations.intervals;

    // Every seq_delta must appear in ref_to_cur
    for (const auto& sd : td.seq_deltas) {
      auto it = ref_to_cur.find(sd.site);
      CHECK(it != ref_to_cur.end())
          << "Tip " << tip << " site " << sd.site << ": expected delta not in ref_to_cur";
      CHECK_EQ(it->second.from, sd.from)
          << "Tip " << tip << " site " << sd.site << ": from mismatch";
      CHECK_EQ(it->second.to, sd.to)
          << "Tip " << tip << " site " << sd.site << ": to mismatch";
    }

    // Every ref_to_cur entry not in seq_deltas must be at a missing site
    auto seq_delta_sites = absl::flat_hash_set<Site_index>{};
    for (const auto& sd : td.seq_deltas) { seq_delta_sites.insert(sd.site); }
    for (const auto& [site, delta] : ref_to_cur) {
      if (not seq_delta_sites.contains(site)) {
        CHECK(miss.contains(site))
            << "Tip " << tip << " site " << site
            << ": extra ref_to_cur entry at non-missing site";
      }
    }
  };

  // Check focus if it's a tip
  if (tree.focus < N) {
    check_tip(tree.focus);
  }

  for (auto [arc, direction] : annotated_arc_euler_tour(tree, tree.focus)) {
    for (const auto& [site, delta] : tree.arcs[arc].deltas) {
      push_back_site_deltas({site, delta.from, delta.to}, ref_to_cur);
    }
    if (direction == Arc_direction::entering) {
      auto node = tree.target(arc);
      if (node < N) {
        const auto& miss = tip_descs[node].missations.intervals;
        for (const auto& [site, delta] : tree.arcs[arc].deltas) {
          CHECK(not miss.contains(site))
              << "Tip " << node << ": delta at missing site " << site;
        }
        check_tip(node);
      }
    }
  }
}

}  // namespace delphy
