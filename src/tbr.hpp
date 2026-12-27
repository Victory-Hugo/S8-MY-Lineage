#pragma once
#include "regions.hpp"

namespace ml::detail {
// A bisection suppresses both degree-three endpoints of the cut. Entry
// zero on each side denotes the edge made by suppressing that endpoint.
struct Bisection {
    Edge cut;
    std::array<std::vector<Edge>,2> stems;
    std::vector<Score> scores;
    Score at(std::size_t i,std::size_t j) const { return scores.at(i*stems[1].size()+j); }
};
std::vector<Edge> legal_stems(const Tree&,const Data&,const Constraint&,int x,int p);
Bisection bisect(const Tree&,const Data&,const Constraint*,Edge,Score);
Tree reconnect_sides(const Tree&,const Bisection&,std::size_t left,std::size_t right);
std::vector<Score> connection_scores(const Tree& forest,const Data&,int left,int right,
                                     const std::array<std::vector<Edge>,2>&);
std::optional<ConstrainedTrial> tbr_search(const Tree&,const Data&,const Constraint*,Score,
                                          Score floor,bool deep,TbrStats&);
} // namespace ml::detail
