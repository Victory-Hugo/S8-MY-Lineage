#pragma once

#include "tree.hpp"
#include <memory>

namespace ml {
// A binary region joins the fixed exterior through the edge inside--outside.
// ids maps local tips to global leaves. global_sites maps all locally variable
// columns of the original (unfiltered) data back to their whole-tree indices.
// Keep full and local alive and unchanged for the lifetime of this object.
class RegionalGraft {
    struct Impl;
    std::unique_ptr<Impl> impl;
public:
    RegionalGraft(const Tree& full, const Data& full_data, int inside, int outside,
                  const std::vector<int>& ids, const Data& local,
                  const std::vector<int>& global_sites, Score baseline, int threads);
    ~RegionalGraft();
    RegionalGraft(RegionalGraft&&) noexcept;
    RegionalGraft& operator=(RegionalGraft&&) noexcept;

    const Tree& original() const;
    Edge original_edge() const;
    // Returns the exact best whole-tree MP score. best is in local indices.
    Score evaluate(const Tree& local_candidate, Edge& best) const;
    // The full set of scores is useful for differential checks and diagnostics.
    std::vector<std::pair<Edge,Score>> scores(const Tree& local_candidate) const;
    // Try x->parent in the local tree before subdividing attachment. Enumerate
    // every nontrivial destination including the stem to the fixed exterior.
    // On strict improvement, update the topology, attachment and global score.
    bool spr(Tree& local, Edge& attachment, int x, int parent, Score& current,
             SprStats& stats) const;
    Tree assemble(const Tree& local_candidate, Edge best) const;
    std::size_t patterns() const;
    Score bound() const; // optimum if every column could choose its own topology
};
} // namespace ml
