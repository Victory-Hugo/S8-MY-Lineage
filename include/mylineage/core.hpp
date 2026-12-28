#pragma once
#include "progress.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <filesystem>
#include <map>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

namespace ml {
namespace fs = std::filesystem;
using Score = std::int64_t;
using Base = std::uint8_t; // A,C,G,T = 0,1,2,3. Unknown = 4.
using Edge = std::pair<int,int>;
using Clock = std::chrono::steady_clock;
inline double elapsed(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now() - start).count();
}
struct Error : std::runtime_error {
    int code;
    Error(int code, const std::string& msg) : std::runtime_error(msg), code(code) {}
};
struct Tip {
    std::vector<std::pair<int,Base>> mutations;  // sorted, zero-based index in sites
    std::vector<std::pair<int,int>> missing;     // sorted disjoint half-open intervals
    bool operator==(const Tip&) const = default;
};
struct Sample {
    std::string id;
    std::int64_t called{}, unknown{};
    int group{}; // one-based
};
struct Site {
    std::int64_t pos{};  // original coordinate, one-based
    std::string alleles;
    Base ref{};
    std::array<int,4> counts{}; // number of known observations per base
};
struct Data {
    std::vector<Sample> samples;
    std::vector<Site> sites;  // all retained columns, including constants
    std::vector<Tip> tips;
    std::unordered_map<std::string,int> by_id;
    std::string format, sha256;
    std::int64_t sites_read{}, unknown_calls{}, all_missing{};
    int n_haplotypes{};
    std::map<std::string,std::int64_t> skipped;
    double read_s{}, encode_s{};
    int n() const { return static_cast<int>(samples.size()); }
};
bool valid_id(std::string_view id);
Data read_data(const fs::path& file, Progress* progress=nullptr);
std::string sha256_file(const fs::path& file, Progress* progress=nullptr);

struct Tree {
    int n{}; // final leaf capacity; inactive vertices have no neighbours
    std::vector<std::vector<int>> adj;
    std::uint64_t version{};
    explicit Tree(int n=0) : n(n), adj(n) {}
    int node() { adj.emplace_back(); return static_cast<int>(adj.size())-1; }
    int size() const { return static_cast<int>(adj.size()); }
    bool leaf(int x) const { return x<n; }
    bool active(int x) const { return !adj.at(x).empty(); }
    void link(int u, int v);
    void cut(int u, int v);
    int insert(int tip, int u, int v);
    void swap_branches(int u, int v, int x, int y); // ux,vy -> uy,vx
    int validate(bool full=true) const; // return number of active leaves
    int inner_count() const;
    bool binary() const;
    bool operator==(const Tree&) const = default;
};
Tree parse_newick(const std::string& text, const Data& data);
Tree read_tree(const fs::path& file, const Data& data);
std::string newick(const Tree&, const Data&, int outgroup=-1);
Tree refine_tree(Tree tree, const Data&);
struct Constraint {
    Tree old;
    bool exact{};
    int anchor{-1}, m{};
    std::vector<int> rank; // one-based DFS rank, 0 = new
    std::vector<Edge> bounds; // required intervals in canonical postorder
    std::unordered_map<std::uint64_t,int> index;
    Constraint(const Tree& old, const Data& data, bool exact);
    int target() const { return exact ? old.n-m+int(bounds.size()) : old.n-3; }
    bool legal(const Tree& tree) const;
    void check(const Tree& tree, const std::string& stage, bool primary=true) const;
};
struct Projection {
    int lost{}, added{}, first_missing{-1};
    std::vector<int> counts; // number of representatives per required interval
    std::unordered_map<std::uint64_t,int> groups; // sorted pair of nodes -> zero-based B index
};
Projection project(const Tree&, const Constraint&);
Score score(const Tree&, const Data&, int threads=1);
Score lower_bound(const Data&);
struct SprStats {
    std::int64_t attempted{}, legal{}, accepted{}, attempted_with_old{},
                 legal_with_old{}, accepted_with_old{}, rejected_constraints{};
    std::string stop_reason;
    std::vector<std::string> witnesses;
    std::int64_t prunes{}, prunes_with_old{}, scored{}, bounded{};
};
// One round of split-preserving SPR with sparse incremental costs.
struct SparseSpr {
    std::int64_t attempts{},attempts_with_old{},accepted{},accepted_with_old{},sweeps{},visited{};
    Score before{},after{};
    bool converged{};
    double seconds{};
};
// Insertion candidates of a backbone run. Empty in the fast mode.
struct InsertionStats {
    std::vector<std::pair<std::string,Score>> candidates; // in order of evaluation
    std::string chosen;
    double scale{};
    std::int64_t placed{},tied{},cutoffs{},visited{};
};
struct Search {
    Tree tree;
    Score initial{}, pre_spr{}, post_spr{};
    double initial_s{}, reorder_s{}, spr_s{};
    int reorder_rounds{};
    SprStats spr;
    InsertionStats insertion;
    std::vector<SparseSpr> sparse;
    std::vector<std::string> notes;
};
Search de_novo(const Data&, std::uint32_t seed, int threads, Progress* progress=nullptr);
// Start from the supplied old tree (already refined if appropriate). Return a full tree.
Tree extend(Tree start, const Data&, const Constraint&, std::uint32_t seed, int threads,
            Search* stages=nullptr, Progress* progress=nullptr);
} // namespace ml
