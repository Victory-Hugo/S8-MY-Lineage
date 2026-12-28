#pragma once
#include "core.hpp"
namespace ml {
inline Edge ordered(int u, int v) { return {std::min(u,v),std::max(u,v)}; }
inline std::uint64_t key(int u, int v) {
    return (std::uint64_t(unsigned(u))<<32) | unsigned(v);
}
// Rooted view of an undirected component. parent[root] == -1.
struct Orientation {
    std::vector<int> parent, order;
    Orientation(const Tree&, int root);
};
struct Canonical {
    int anchor, root;
    std::vector<int> rank, parent, minimum, lo, hi;
    std::vector<std::vector<int>> children;
    std::vector<int> inner; // lower ends of internal edges, canonical postorder
    Canonical(const Tree&, const Data&, int anchor=-1);
};
std::string label(char kind, int index); // zero-based
// Map each edge of the smaller tree to its zero-based canonical index in the larger tree.
std::vector<int> match_subset(const Tree& larger, const Tree& smaller, const Data&);
} // namespace ml
