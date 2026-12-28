#pragma once
#include "tree.hpp"
#include <memory>
namespace ml {
struct Alternative {
    int x, y;
    bool legal;
    Score delta{};
};
struct Evidence {
    int u, v; // u on anchor side
    int group{-1};
    // Binary and small neighborhoods have an explicit entry per swap.
    // Large polytomies retain exact aggregate evidence and the first
    // best legal move after scoring bounded batches.
    std::vector<Alternative> alternatives;
    struct Summary;
    std::shared_ptr<const Summary> summary;
    std::optional<Score> gap(bool only_legal=false) const;
    Score n_alt() const;
    Score n_legal() const;
    std::optional<std::pair<Score,Alternative>> best_legal() const;
    std::string classification() const;
};
struct Scan {
    std::uint64_t version{};
    Score total{};
    std::vector<Evidence> edges;
    Score negative(bool legal) const;
};
struct Move {
    int edge;
    Score alternative;
    Score before, after;
    std::uint64_t version;
};
struct Nni {
    Scan final;
    int passes{};
    std::vector<Move> changes;
};
Score constant_offset(const Data&);
Scan examine(const Tree&,const Data&,const Constraint*,int threads=1,Progress* progress=nullptr,int pass=0,
             std::size_t polytomy_batch=1u<<18);
Nni optimize(Tree&,const Data&,const Constraint*,int threads=1,Progress* progress=nullptr);
struct Decision {
    bool retained{}, protect{};
    int rank{-1}; // zero-based collapsed postorder
    std::string reason;
};
struct Collapse {
    Tree tree;
    std::vector<Decision> decisions;
};
Collapse collapse(const Tree&,const Data&,const Constraint*,const Scan&,Progress* progress=nullptr);
struct Destination {
    Edge edge;
    bool legal{};
    std::optional<Score> value;
};
struct Regraft {
    int old{};
    Score before{};
    std::vector<Destination> choices;
    int best{-1}; // best legal candidate, even if not improving
};
// Evaluate a fixed oriented prune x (subtree) -> parent, with optional destination restriction.
Regraft regrafts(const Tree&,const Data&,const Constraint&,int x,int parent,int threads=1,
                 const std::vector<Edge>* only=nullptr, bool all_scores=false);
bool spr_step(Tree&,const Data&,const Constraint&,int x,int parent,SprStats&,int threads=1,
              const std::vector<Edge>* only=nullptr);
Search constrained(const Data&,const Constraint&,std::uint32_t seed,int threads,Progress* progress=nullptr);
namespace detail {
using Destinations=std::vector<std::pair<Edge,Score>>;
// Each row is sorted by residual edge. Values are deltas to the same
// input tree. Caller supplies binary cuts and bounds the number of rows.
std::vector<Destinations> batch_deltas(const Tree&,const Data&,const std::vector<Edge>& cuts,
                                     int threads,std::optional<Score> expected);
// Sum the MP scores of all full trees formed by joining the detached component at x
// to the indicated edges of the remaining component rooted at a terminal leaf.
std::vector<Score> attachment_scores(const Tree& forest,const Data&,int x,int anchor,
                                    const std::vector<Edge>& edges,int threads,
                                    const std::vector<int>* columns=nullptr);
}
} // namespace ml
