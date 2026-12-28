#pragma once
#include "mylineage/refinement.hpp"

namespace ml::detail {
// Each (inside, outside) arc contributes a fixed component. Four bits per
// component encode all minimizing states, not one arbitrary reconstruction.
using Ports=std::vector<Edge>;
constexpr int max_ports=12;
using Patterns=std::vector<std::uint64_t>;
std::vector<Patterns> boundary_patterns(const Tree&,const Data&,int anchor,int threads,
                                       Score expected,const std::vector<Ports>&);
struct NeighborhoodResult {
    std::optional<Tree> candidate;
    Score value{};
    bool complete{};
};
// Reconnect up to eight fixed components exhaustively within each selected
// connected binary neighborhood. The input tree and scan are never mutated.
NeighborhoodResult reconnect(const Tree&,const Data&,const Constraint*,const Scan&,int threads,
                             bool thorough,NeighborhoodStats&,const Signals* signals=nullptr);
// A postfix expression roots a binary resolution at port zero. Nonnegative
// entries push the indicated other port, -1 merges the two most recent.
struct Resolution {
    std::vector<int> expression;
    Score gain{};
    bool complete{};
};
Resolution resolve(int count,const std::vector<unsigned>& current,unsigned old,
                   const std::vector<unsigned>& required,const Patterns&,Score budget,BranchStats&);
NeighborhoodResult broaden(const Tree&,const Data&,const Constraint*,const Scan&,int threads,
                            BranchStats&,const Signals* signals=nullptr);
} // namespace ml::detail
