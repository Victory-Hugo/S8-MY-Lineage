// Topology-only driver for Broad Institute Delphy, see upstream/LICENSE.
// The search order and stopping rule follow core/utree.cpp, build_initial_phylo_tree.
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <unordered_set>
#include "absl/log/initialize.h"
#include "io.h"
#include "utree.h"

namespace {
using namespace delphy;
using Clock = std::chrono::steady_clock;

Maple_file load_alignment(const std::string& path) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error("Cannot open " + path);
  auto fa = read_fasta(in, [](int, size_t){}, [](const auto& id, const auto&) {
    throw std::runtime_error("Invalid state in " + id);
  });
  if (in.bad()) throw std::runtime_error("Read failed");
  if (fa.size() < 3) throw std::runtime_error("Need at least 3 sequences");
  std::unordered_set<std::string> ids;
  const auto length = fa.front().sequence.size();
  for (const auto& e : fa) {
    if (e.id.empty() || !ids.insert(e.id).second)
      throw std::runtime_error("Empty or duplicate sequence ID: " + e.id);
    if (!length || e.sequence.size() != length)
      throw std::runtime_error("Expected a nonempty alignment of equal length");
  }
  // Preserve the order, consensus rule and missing data of fasta_to_maple.
  // No sample dates are needed for unrooted MP.
  Maple_file m;
  m.ref_sequence = deduce_consensus_sequence(
      fa | std::views::transform([](const auto& e) -> const Sequence& { return e.sequence; }));
  for (auto& e : fa) {
    auto d = calculate_delta_from_reference(e.id, e.sequence, m.ref_sequence);
    m.tip_descs.push_back({.name=std::move(e.id), .seq_deltas=std::move(d.seq_deltas),
                           .missations=std::move(d.missations)});
  }
  return m;
}

void write_name(std::ostream& out, const std::string& name) {
  if (name.find_first_of("()[],:;' \t\r\n") == std::string::npos) {
    out << name;
    return;
  }
  out << '\'';
  for (auto c : name) {
    if (c == '\'') out << '\'';
    out << c;
  }
  out << '\'';
}

void write_topology(const Utree& tree, const std::vector<Tip_desc>& tips, std::ostream& out) {
  // Place a degree-two display root on an existing edge. Suppressing it
  // yields the original unrooted tree, with no new unrooted bipartition.
  auto visit = [&](auto&& self, Node_index x, Node_index parent) -> void {
    if (tree.is_tip(x)) {
      write_name(out, tips.at(x).name);
      return;
    }
    int children = 0;
    out << '(';
    for (auto a : tree.nodes[x].arcs) {
      if (a == k_no_arc || tree.target(a) == parent) continue;
      if (children++) out << ',';
      self(self, tree.target(a), x);
    }
    if (children != 2) throw std::runtime_error("Nonbinary internal node");
    out << ')';
  };
  const auto x = tree.num_tips;
  const auto y = tree.target(tree.nodes.at(x).arcs[0]);
  out << '(';
  visit(visit, x, y);
  out << ',';
  visit(visit, y, x);
  out << ");\n";
}

double seconds(Clock::time_point t) {
  return std::chrono::duration<double>(Clock::now()-t).count();
}
} // namespace

int main(int argc, char** argv) try {
  absl::InitializeLog();
  std::string input, output;
  unsigned seed = 1;
  for (int i = 1; i < argc; ++i) {
    std::string key = argv[i];
    if (key == "--help") {
      std::cout << "delphy-mp --msa aligned.fa --out topology.nwk [--seed 1]\n";
      return 0;
    }
    if (++i == argc) throw std::invalid_argument("Missing value for " + key);
    std::string value = argv[i];
    if (key == "--msa") input = value;
    else if (key == "--out") output = value;
    else if (key == "--seed") {
      auto end = value.data()+value.size();
      auto [ptr, error] = std::from_chars(value.data(), end, seed);
      if (error != std::errc{} || ptr != end) throw std::invalid_argument("Invalid seed");
    } else throw std::invalid_argument("Unknown option " + key);
  }
  if (input.empty() || output.empty() || output == input ||
      (std::filesystem::exists(output) && std::filesystem::equivalent(input,output)))
    throw std::invalid_argument("Specify distinct --msa and --out paths");
  auto start = Clock::now();
  auto m = load_alignment(input);
  auto sites = m.ref_sequence.size();
  auto& tips = m.tip_descs;
  auto prepare = seconds(start);
  std::mt19937 rng(seed);
  start = Clock::now();
  auto tree = build_guide_tree(std::move(m.ref_sequence), tips, rng);
  int guide_count = tree.count_deltas();
  auto guide = seconds(start);
  start = Clock::now();
  int best = guide_count;
  int accepted = 0;
  for (int round = 1; round <= 5; ++round) {
    auto refined = build_refined_tree(tree, tips, rng);
    int changes = refined.count_deltas();
    if (changes >= best) break;
    best = changes;
    tree = std::move(refined);
    ++accepted;
  }
  auto reorder = seconds(start);
  start = Clock::now();
  spr_refine(tree, tips, rng);
  int final_count = tree.count_deltas();
  auto spr = seconds(start);
  std::ofstream out(output);
  out.exceptions(std::ios::badbit | std::ios::failbit);
  write_topology(tree, tips, out);
  out.close();
  std::cout << std::setprecision(12) << R"({"n":)" << tips.size()
            << R"(,"sites":)" << sites << R"(,"seed":)" << seed
            << R"(,"prepare_s":)" << prepare << R"(,"guide_s":)" << guide
            << R"(,"reorder_s":)" << reorder << R"(,"spr_s":)" << spr
            << R"(,"accepted_rounds":)" << accepted << R"(,"guide_deltas":)" << guide_count
            << R"(,"refined_deltas":)" << best << R"(,"final_deltas":)" << final_count << "}\n";
  return 0;
} catch (const std::exception& e) {
  std::cerr << "delphy-mp: " << e.what() << '\n';
  return 1;
}
