#pragma once
#include "mylineage/refinement.hpp"
#include <set>

namespace ml::detail {
struct Region {
    std::vector<int> ids;                  // ascending original input offsets
    int old{}, weak{}, internal{}, missing{}, streak{};
    Score repeats{};
    std::string trigger;
    int pairs{},carriers{};
};
using LeafSets=std::set<std::vector<int>>;
struct CarrierSet {
    std::vector<int> ids;
    int markers{};
    bool near{};
};
std::vector<CarrierSet> shared_carriers(const Data&,const Canonical&,const Signals* =nullptr);
Tree group_carriers(const Tree&,const std::vector<int>& ids,int pivot);
struct ConflictBound {
    std::vector<Edge> pairs,paths;
    Score extra() const { return Score(pairs.size()+paths.size()); }
};
ConflictBound conflicts(const Data&,const std::vector<int>& steps,
                        const std::vector<Base>* exterior=nullptr);
std::vector<Region> select_regions(const Tree&,const Data&,const Constraint*,const Canonical&,
                                   const Scan&,const Signals&,int budget,const LeafSets& seen);
std::optional<Edge> boundary_edge(const Tree&,const std::vector<int>& ids);
std::uint64_t region_key(const Data&,const std::vector<int>& ids);
std::uint32_t start_seed(std::uint32_t seed,std::uint64_t region,int i);
std::vector<Edge> priority_cuts(const Tree&,const Data&,const Signals&,const std::vector<int>* restrict,
                                const std::vector<int>& instability);
// Use the exact local NNI/SPR kernels in place of a second upstream
// stochastic SPR when a large guide is already strongly resolved.
constexpr int large_guide=512;
Scan polish(Tree&,const Data&);
Tree restart_free(const Data&,std::uint32_t seed,Progress*,const std::string& reference,bool& repeated);
struct ConstrainedTrial { Tree tree; Score value; bool old; };
std::optional<ConstrainedTrial> guided_spr(const Tree&,const Data&,const Constraint&,Edge,
                                           SprStats&,int,Score,const std::vector<int>* omit);
std::optional<ConstrainedTrial> plateau_search(const Tree&,const Data&,const Constraint&,
        Score initial,Score floor,std::uint32_t seed,bool deep,PlateauStats&,Progress*);
std::optional<ConstrainedTrial> add_in_order(const Data&,const Constraint&,std::uint32_t seed,
                                            int threads,Refinement&);
bool batch_step(Tree&,const Data&,const std::vector<Edge>&,SprStats&,int threads,Score&);
bool scored_spr(Tree&,const Data&,const Constraint&,int x,int parent,SprStats&,int,Score&);
} // namespace ml::detail
