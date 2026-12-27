#pragma once
#include "search.hpp"

namespace ml {
enum class SearchMode { fast, adaptive, thorough };
inline const char* mode_name(SearchMode value) {
    switch(value) {
        case SearchMode::adaptive: return "adaptive";
        case SearchMode::thorough: return "thorough";
        default: return "fast";
    }
}
Collapse diagnostic_collapse(const Tree&,const Data&,const Constraint*,const Scan&);
struct RegionLog {
    int id{}, round{}, n{}, starts{}, ties{}, prunes{}, applied{}, removed{}, sites{};
    std::size_t patterns{};
    Score before{}, after{}, repeats{};
    bool accepted{};
    int weak{}, inner{}, high_missing{}, streak{};
    std::string strategy, stop, key, trigger;
    std::vector<std::uint32_t> seeds;
    std::vector<Score> scores;
    std::vector<int> overlaps, changes, input_ranks;
    std::vector<std::string> sources;
    int common{}, splits{};
    int pairs{},carriers{},group_trials{};
    Score group_gain{};
};
struct Diagnostic {
    int region{};
    std::string kind;
    std::int64_t position{}, end{};
    int sample{-1}, count{}, total{};
    std::string feature;
    Score delta{};
    std::string source;
};
struct Candidate {
    Tree tree;
    Score value{};
    int region{};
    std::string source;
    std::string signature;
};
struct NeighborhoodStats {
    int inspected{}, skipped{}, changed{}, largest{};
    std::int64_t topologies{}, legal{}, patterns{};
    Score gain{};
    bool complete{};
};
struct PlateauStats {
    int sweeps{},cuts{},ties{},uphill{},improvements{};
    Score destinations{},gain{};
};
struct TbrStats {
    int sweeps{}, cuts{}, improvements{};
    Score connections{}, gain{};
};
struct BranchStats {
    int windows{}, complete{}, largest{};
    Score evaluated{}, pruned{}, blocked{}, gain{};
    bool whole{};
};
struct AdditionStats {
    std::vector<std::uint32_t> seeds;
    std::vector<Score> scores;
    Score gain{};
};
struct Refinement {
    SearchMode mode{SearchMode::fast};
    Score baseline{}, best{}, bound{};
    int incompatible{}, pinned{}, repeated_guides{}, reused_starts{};
    NeighborhoodStats neighborhoods;
    PlateauStats plateau;
    TbrStats tbr;
    BranchStats branch;
    AdditionStats addition;
    int rounds{}, accepted{}, rescans{}, starts{}, peak_workers{1};
    std::int64_t evaluations{}, patterns{}, bounded{}, cache_hits{}, dropped{}, duplicates{};
    double seconds{};
    std::string reason,regional_reason;
    std::vector<RegionLog> regions;
    std::vector<Diagnostic> diagnostics;
    std::vector<Candidate> alternatives;
    SprStats spr;
};
// Start from the validated fast solution. Keep NNI evidence synchronized with the tree.
Refinement refine(Tree&,Nni&,const Data&,const Constraint*,SearchMode,std::uint32_t,
                  int threads,bool diagnostics,Progress* progress=nullptr);
namespace detail {
struct Differences {
    int lost{}, added{}, common{};
    std::vector<int> tips, missing_edges, extra_edges;
};
Differences differences(const Tree& reference,const Tree& other,const Data& d);
void report(Refinement&,Diagnostic row);
std::vector<int> column_steps(const Tree&,const Data&,int threads,std::optional<Score> expected);
void clusters(Refinement&,const Tree&,const Data&,const Scan&,int threads);
struct Signals {
    // Indexed by the child in an orientation from the canonical anchor leaf.
    std::vector<Score> repeats, changes, potential;
    std::vector<Edge> events; // (child, original column) in informative columns
    bool truncated{};
};
struct SignalOptions {
    bool events{}, bounds{}, recurrent_only{};
    const std::vector<Base>* settled{};
};
Signals characterize(const Tree&,const Data&,int anchor,int threads,Score expected,SignalOptions);
struct Panel {
    Data data;
    std::vector<int> sites; // indices in the original data
};
Panel subset(const Data&,const std::vector<int>& ids,bool filter);
}
} // namespace ml
