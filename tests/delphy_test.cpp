// Exercise the actual sparse adapter and incremental Delphy entry points.
// The small Sankoff oracle below neither reads arc assignments nor calls score().
#include "mylineage/search.hpp"

#include <fstream>
#include <iostream>
#include <numeric>
#include <random>

namespace {
using namespace ml;
using Alignment = std::vector<std::string>;

void expect(bool ok, const std::string& what) {
    if (!ok) throw std::runtime_error(what);
}

Data synthetic(const fs::path& file, const Alignment& rows) {
    std::ofstream out(file);
    out.exceptions(std::ios::failbit | std::ios::badbit);
    for (std::size_t i = 0; i < rows.size(); ++i)
        out << '>' << char('A' + i) << '\n' << rows[i] << '\n';
    out.close();
    return read_data(file);
}

Score sankoff(const Tree& tree, const Alignment& rows) {
    int root = tree.n;
    while (!tree.active(root)) ++root;
    std::vector<int> parent(tree.size(), -1), nodes{root};
    for (std::size_t i = 0; i < nodes.size(); ++i) {
        int u = nodes[i];
        for (int v : tree.adj[u]) if (v != parent[u]) {
            parent[v] = u;
            nodes.push_back(v);
        }
    }
    std::vector<std::array<int, 4>> cost(tree.size());
    Score total = 0;
    for (std::size_t s = 0; s < rows[0].size(); ++s) {
        for (auto p = nodes.rbegin(); p != nodes.rend(); ++p) {
            int v = *p;
            for (int b = 0; b < 4; ++b) {
                int value = 0;
                if (tree.leaf(v)) {
                    char call = rows[v][s];
                    if (call != 'N' && call != "ACGT"[b]) value = 100000;
                } else {
                    for (int w : tree.adj[v]) if (w != parent[v]) {
                        int best = 100000;
                        for (int a = 0; a < 4; ++a)
                            best = std::min(best, cost[w][a] + (a != b));
                        value += best;
                    }
                }
                cost[v][b] = value;
            }
        }
        total += *std::min_element(cost[root].begin(), cost[root].end());
    }
    return total;
}

void check_denovo(const Data& d, std::uint32_t seed, const Alignment* rows = nullptr) {
    auto a = de_novo(d, seed, 1);
    auto b = de_novo(d, seed, 2);
    expect(a.tree.binary() && a.tree.validate() == d.n(), "de novo leaf/degree mismatch");
    expect(a.initial >= a.pre_spr && a.pre_spr >= a.post_spr, "de novo MP regression");
    expect(a.post_spr == score(a.tree, d), "de novo score mismatch");
    if (rows) expect(a.post_spr == sankoff(a.tree, *rows), "de novo vs independent Sankoff");
    expect(a.tree == b.tree && a.post_spr == b.post_spr && a.spr.accepted == b.spr.accepted
        && a.spr.attempted == b.spr.attempted, "non-deterministic Delphy chain");
    expect(a.spr.attempted >= d.n() && a.spr.attempted <= 30LL * d.n()
        && a.spr.legal == a.spr.attempted && a.spr.accepted <= a.spr.attempted
        && !a.spr.stop_reason.empty(), "incorrect SPR counters");
}

void fixtures(const fs::path& dir, const fs::path& file) {
    constexpr std::uint32_t seed = 20261226;
    for (const char* name : {"positive.fa", "tie.fa", "conflict.fa", "paired.fa",
                            "paired.vcf", "ambiguous.fa", "constant.fa", "strict-data.fa"})
        check_denovo(read_data(dir / "tiny" / name), seed);
    for (const Alignment& rows : {Alignment{"A", "A", "A"}, Alignment{"AN", "NC", "TG"}})
        check_denovo(synthetic(file, rows), seed, &rows);
    auto d = read_data(dir / "tiny/strict-data.fa");
    auto old = read_tree(dir / "tiny/star.nwk", d);
    Constraint c(old, d, true);
    auto t = extend(old, d, c, seed, 1);
    c.check(t, "strict fixture");
    expect(newick(t, d) == newick(read_tree(dir / "tiny/strict.nwk", d), d),
           "strict fixture assignment");

    // A and D are new sisters. F is another new leaf on the same old path.
    d = synthetic(file, {"AGGG", "GGGA", "AAAA", "AGGG", "GGGA", "AAGA", "AAAA"});
    old = parse_newick("((B,E),(C,G));", d);
    Constraint path(old, d, true);
    for (int i = 0; i < 16; ++i) {
        t = extend(old, d, path, seed + i, 1);
        path.check(t, "repeated edge subdivision");
        expect(score(t, d) == 4 && project(t, path).counts.at(0) == 3,
               "incorrect insertions into old segments or new-only clade");
    }

    // B and C have identical calls but occupy distinct old positions.
    // Old-common gaps cross slab boundaries, one is first observed as
    // non-reference, another is reactivated only by the final new tip.
    Alignment rows(7, std::string(1050, 'N'));
    for (int i = 0; i < 7; ++i) {
        rows[i][0] = "GAAGTGC"[i];
        rows[i][1049] = "AGGTATA"[i];
    }
    rows[0][511] = 'T';
    rows[3][511] = rows[5][511] = 'A';
    rows[5][512] = 'C';
    rows[5][1024] = 'T';
    d = synthetic(file, rows);
    old = parse_newick("((B,E),(C,G));", d);
    Constraint gaps(old, d, true);
    t = extend(old, d, gaps, seed, 1);
    gaps.check(t, "reactivation");
    expect(score(t, d) == sankoff(t, rows), "gap reactivation score");
    auto rerooted = parse_newick("(C,G,(E,B));", d);
    auto alt = extend(rerooted, d, Constraint(rerooted, d, true), seed, 2);
    expect(newick(t, d) == newick(alt, d), "display root changed old-tree extension");
    Constraint locked(t, d, true);
    expect(extend(t, d, locked, seed, 1) == t, "no-new-tip path rewired the tree");
}

// A real high-degree starter has no hidden binary helper edges. Compare every
// destination score with a copy, explicit edge split and full-state DP.
int check_polytomy(const Data& d, const Alignment& rows, const Tree& old, int x,
                   std::uint32_t seed) {
    Constraint c(old, d, true);
    std::vector<Edge> edges;
    for (int u = 0; u < old.size(); ++u)
        for (int v : old.adj[u]) if (u < v) edges.emplace_back(u, v);
    auto scores = detail::attachment_scores(old, d, x, c.anchor, edges, 1);
    for (std::size_t i = 0; i < edges.size(); ++i) {
        auto candidate = old;
        candidate.insert(x, edges[i].first, edges[i].second);
        expect(scores[i] == sankoff(candidate, rows), "high-degree attachment score");
    }
    auto product = extend(old, d, c, seed, 1);
    c.check(product, "random strict polytomy");
    if (c.m + 1 == d.n())
        expect(sankoff(product, rows) == *std::min_element(scores.begin(), scores.end()),
               "strict insertion did not choose a best edge");
    return int(edges.size());
}

void random_cases(const fs::path& file) {
    std::mt19937 rng(391725);
    int high = 0, candidates = 0, reorders = 0;
    for (int trial = 0; trial < 120; ++trial) {
        int n = 4 + int(rng() % 9), length = 1 + int(rng() % 29);
        Alignment rows(n, std::string(length, 'A'));
        for (auto& row : rows) {
            for (char& call : row) call = "ACGTNNN"[rng() % 7];
            row[rng() % length] = "ACGT"[rng() % 4];
        }
        auto d = synthetic(file, rows);
        auto seed = rng();
        check_denovo(d, seed, &rows);

        std::vector<int> order(n);
        std::iota(order.begin(), order.end(), 0);
        std::shuffle(order.begin(), order.end(), rng);
        const int m = 3 + int(rng() % (n - 3));
        Tree base(n);
        int hub = base.node();
        for (int i = 0; i < m; ++i) base.link(order[i], hub);
        if (m > 4) {
            // Include stars with binary branches attached to a polytomy.
            int w = base.node();
            for (int i : {order[0], order[1]}) { base.cut(hub, i); base.link(w, i); }
            base.link(w, hub);
        }
        if (m > 3) {
            candidates += check_polytomy(d, rows, base, order[m], seed);
            ++high;
        }
        auto binary = refine_tree(base, d);
        Constraint c(base, d, false);
        Search stages;
        auto tree = extend(binary, d, c, seed, 1, &stages);
        c.check(tree, "random refine");
        expect(score(tree, d) == sankoff(tree, rows), "binary extension score");
        if (stages.reorder_s > 0) {
            ++reorders;
            expect(score(tree, d) <= stages.initial, "reordering regression");
        }
    }
    expect(high > 0 && reorders > 0, "missing randomized coverage");
    std::cout << "PASS Delphy: 120 random alignments, " << reorders
              << " reorder trials, " << high << " multifurcating starters, "
              << candidates << " independently rescored insertions\n";
}

// Exercise both queue paths and many same-arc ties. In Debug the builder also
// evaluates every queued arc and popped endpoint by the original moving-focus
// method on a private tree, including the complete biallelic fast path.
void queue_cases(const fs::path& file) {
    std::mt19937 rng(895163);
    for (const std::string alphabet : {"A", "AG", "AGNN", "ACGT", "ACGTNNNNN"}) {
        Alignment rows(18, std::string(88, 'A'));
        for (auto& row : rows) {
            for (char& call : row) call = alphabet[rng() % alphabet.size()];
            row.front() = 'A';
        }
        auto d = synthetic(file, rows);
        check_denovo(d, 4244622422u, &rows);
    }
}
} // namespace

int main(int argc, char** argv) try {
    if (argc != 3) throw std::runtime_error("expected fixture and scratch directories");
    std::filesystem::path file = std::filesystem::path(argv[2]) / "test.fa";
    std::filesystem::create_directories(file.parent_path());
    fixtures(argv[1], file);
    random_cases(file);
    queue_cases(file);
    return 0;
} catch (const std::exception& e) {
    std::cerr << "delphy_test: " << e.what() << '\n';
    return 1;
}
