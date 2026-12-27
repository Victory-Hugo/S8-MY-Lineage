#pragma once
#include "mylineage/refinement.hpp"
#include <set>

namespace ml::detail {
struct Region {
    std::vector<int> ids;                  // ascending original input offsets
    int old{}, weak{}, internal{}, missing{}, streak{};
    Score repeats{};
    std::string trigger;
};
using LeafSets=std::set<std::vector<int>>;
std::vector<Region> select_regions(const Tree&,const Data&,const Constraint*,const Canonical&,
                                   const Scan&,const Signals&,int budget,const LeafSets& seen);
std::optional<Edge> boundary_edge(const Tree&,const std::vector<int>& ids);
std::uint64_t region_key(const Data&,const std::vector<int>& ids);
std::uint32_t start_seed(std::uint32_t seed,std::uint64_t region,int i);
std::vector<Edge> priority_cuts(const Tree&,const Data&,const Signals&,const std::vector<int>* restrict,
                                const std::vector<int>& instability);
struct ConstrainedTrial { Tree tree; Score value; bool old; };
std::optional<ConstrainedTrial> guided_spr(const Tree&,const Data&,const Constraint&,Edge,
                                           SprStats&,int,Score,const std::vector<int>* omit);
bool scored_spr(Tree&,const Data&,const Constraint&,int x,int parent,SprStats&,int,Score&);
} // namespace ml::detail
