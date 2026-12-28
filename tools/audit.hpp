#pragma once
// Standalone verifier for unrooted binary trees. No product headers, code,
// mutation lists, site filters or cached scores are used in this executable.
#include <nlohmann/json.hpp>
#include <zlib.h>

#include <algorithm>
#include <array>
#include <bit>
#include <cctype>
#include <charconv>
#include <climits>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace {
using Json = nlohmann::json;
using Word = std::uint64_t;
using Set = std::array<Word,4>; // Four bit planes across 64 alignment columns
using Score = std::int64_t;

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

struct Alignment {
    std::map<std::string,int> ids;
    std::vector<std::string> names;
    std::vector<std::vector<Set>> tips;
    std::size_t sites{};
    Score unknown{};

    void add(const std::string& name, const std::string& sequence) {
        static constexpr auto code = [] {
            std::array<int,256> value{};
            value.fill(-1);
            int b = 0;
            for (char c : std::string_view("ACGT")) {
                value[c] = value[c + 32] = b++;
            }
            for (char c : std::string_view("RYSWKMBDHVNryswkmbdhvn?-.")) value[c] = 4;
            return value;
        }();
        require(names.size() < INT_MAX / 2 && sequence.size() <= INT_MAX,
                "FASTA exceeds verifier capacity");
        require(!name.empty() && !sequence.empty(), "empty FASTA ID or row");
        require(ids.emplace(name, static_cast<int>(names.size())).second, "duplicate FASTA ID");
        if (tips.empty()) sites = sequence.size();
        require(sequence.size() == sites, "unequal FASTA lengths");
        names.push_back(name);
        auto& blocks = tips.emplace_back((sites + 63) / 64);
        for (std::size_t j = 0; j < sites; ++j) {
            auto& plane = blocks[j / 64];
            const Word bit = Word{1} << (j % 64);
            int b = code[static_cast<unsigned char>(sequence[j])];
            if (b < 0) throw std::runtime_error("invalid FASTA character at column " +
                                                std::to_string(j + 1));
            if (b == 4) {
                for (auto& mask : plane) mask |= bit;
                ++unknown;
            } else {
                plane[b] |= bit;
            }
        }
        // Pad with all states allowed. Padded columns always cost zero.
        if (sites % 64) for (auto& mask : blocks.back()) mask |= ~Word{0} << (sites % 64);
    }
};

Alignment read_alignment(const char* path) {
    std::unique_ptr<gzFile_s,decltype(&gzclose)> input(gzopen(path, "rb"), &gzclose);
    require(input != nullptr, "could not open FASTA");
    Alignment data;
    std::string line, name, sequence;
    auto consume = [&] {
        if (line.ends_with('\r')) line.pop_back();
        if (line.empty()) return;
        if (line.front() == '>') {
            if (!name.empty()) data.add(name, sequence);
            const auto start = line.find_first_not_of(' ', 1);
            require(start != std::string::npos, "empty FASTA header");
            name = line.substr(start, line.find_last_not_of(' ') - start + 1);
            sequence.clear();
        } else {
            require(!name.empty(), "missing FASTA header");
            sequence += line;
        }
    };
    std::vector<char> buf(1U << 18);
    for (;;) {
        int count = gzread(input.get(), buf.data(), static_cast<unsigned>(buf.size()));
        require(count >= 0, "FASTA decompression error");
        if (count == 0) break;
        const char* p = buf.data();
        const char* end = p + count;
        while (p < end) {
            const auto* eol = static_cast<const char*>(std::memchr(p, '\n', end - p));
            if (!eol) {
                line.append(p, end);
                break;
            }
            line.append(p, eol);
            consume();
            line.clear();
            p = eol + 1;
        }
    }
    require(gzclose(input.release()) == Z_OK, "incomplete FASTA stream");
    if (!line.empty()) consume();
    if (!name.empty()) data.add(name, sequence);
    require(data.names.size() >= 3, "at least three tips are required");
    return data;
}

using Graph = std::vector<std::vector<int>>;

class Newick {
    std::string text;
    std::size_t pos{};

    char peek() {
        for (;;) {
            while (pos < text.size() && std::isspace(static_cast<unsigned char>(text[pos]))) ++pos;
            if (pos == text.size()) return 0;
            if (text[pos] != '[') return text[pos];
            int depth = 1;
            ++pos;
            while (depth && pos < text.size()) {
                if (text[pos] == '[') ++depth;
                if (text[pos] == ']') --depth;
                ++pos;
            }
            require(!depth, "unterminated Newick comment");
        }
    }

    std::string label() {
        if (peek() == '\'') {
            ++pos;
            std::string name;
            while (pos < text.size()) {
                char c = text[pos++];
                if (c == '\'') {
                    if (pos == text.size() || text[pos] != '\'') return name;
                    ++pos;
                }
                name.push_back(c);
            }
            throw std::runtime_error("unterminated Newick quote");
        }
        const auto start = pos;
        while (pos < text.size() && !std::isspace(static_cast<unsigned char>(text[pos])) &&
               std::string_view("(),:;[]'").find(text[pos]) == std::string_view::npos) ++pos;
        require(start < pos, "missing Newick label");
        return text.substr(start, pos - start);
    }

    void suffix(bool internal) {
        if (internal && std::string_view(",);:").find(peek()) == std::string_view::npos)
            (void)label();
        if (peek() == ':') {
            ++pos;
            (void)label(); // branch lengths are immaterial for unit-cost MP
        }
    }

public:
    explicit Newick(const char* path) {
        std::ifstream input(path);
        require(static_cast<bool>(input), "could not open Newick");
        text.assign(std::istreambuf_iterator<char>(input), {});
        require(!input.bad() && text.find('\0') == std::string::npos, "bad Newick stream");
    }

    Graph parse(const Alignment& data, bool binary=true) {
        const int n = static_cast<int>(data.names.size());
        Graph graph(n);
        std::vector<int> stack;
        int root = -1;
        bool need_child = true;
        for (;;) {
            const char token = peek();
            require(token != 0, "Newick ended before semicolon");
            if (need_child) {
                const bool internal = token == '(';
                int node;
                if (internal) {
                    ++pos;
                    require(graph.size() < INT_MAX, "too many Newick nodes");
                    node = static_cast<int>(graph.size());
                    graph.emplace_back();
                } else {
                    auto it = data.ids.find(label());
                    require(it != data.ids.end(), "Newick ID absent from FASTA");
                    node = it->second;
                    require(graph[node].empty(), "duplicate Newick leaf");
                    suffix(false);
                }
                if (stack.empty()) {
                    require(root == -1 && internal, "expected one Newick tree");
                    root = node;
                } else {
                    const int parent = stack.back();
                    graph[parent].push_back(node);
                    graph[node].push_back(parent);
                }
                if (internal) stack.push_back(node);
                need_child = internal;
            } else if (token == ',') {
                require(!stack.empty(), "misplaced Newick comma");
                ++pos;
                need_child = true;
            } else if (token == ')') {
                require(!stack.empty(), "unbalanced Newick parentheses");
                stack.pop_back();
                ++pos;
                suffix(true);
            } else {
                require(token == ';' && stack.empty(), "unexpected Newick token");
                ++pos;
                require(peek() == 0, "more than one Newick tree");
                break;
            }
        }
        for (int i = 0; i < n; ++i) require(graph[i].size() == 1, "FASTA ID missing from tree");
        const bool display = graph[root].size() == 2;
        if (display) {
            const int x = graph[root][0], y = graph[root][1];
            std::replace(graph[x].begin(), graph[x].end(), root, y);
            std::replace(graph[y].begin(), graph[y].end(), root, x);
            graph[root].clear();
        }
        for (int i = n; i < static_cast<int>(graph.size()); ++i) {
            if (display && i == root) continue;
            require(graph[i].size() >= 3 && (!binary || graph[i].size() == 3), "audit_score requires an unrooted binary tree");
        }
        return graph;
    }
};

struct Fork {
    int node, parent, sibling, left, right, lo, hi;
    Score delta1{}, delta2{};
};
struct Topology {
    int size, anchor, root;
    std::vector<Fork> post; // The last fork (anchor's neighbour) is not an internal edge.
};

Topology orient(const Alignment& data, Graph graph) {
    const int n = static_cast<int>(data.names.size());
    const int size = static_cast<int>(graph.size());
    const int anchor = data.ids.begin()->second;
    const int root = graph[anchor].front();
    std::vector<int> parent(size, -1), order{root}, minimum(size);
    parent[root] = anchor;
    for (std::size_t j = 0; j < order.size(); ++j) {
        int v = order[j];
        std::erase(graph[v], parent[v]);
        for (int child : graph[v]) {
            parent[child] = v;
            order.push_back(child);
        }
    }
    for (auto it = order.rbegin(); it != order.rend(); ++it) {
        const int v = *it;
        if (v < n) {
            minimum[v] = v;
        } else {
            auto& children = graph[v];
            if (data.names[minimum[children[0]]] > data.names[minimum[children[1]]])
                std::swap(children[0], children[1]);
            minimum[v] = minimum[children[0]];
        }
    }

    Topology tree{size, anchor, root, {}};
    int rank = 1;
    std::vector<int> low(size), high(size);
    std::vector<std::pair<int,bool>> stack{{root, false}};
    while (!stack.empty()) {
        const auto [v, done] = stack.back();
        stack.pop_back();
        if (v < n) {
            low[v] = high[v] = ++rank;
        } else if (!done) {
            stack.emplace_back(v, true);
            stack.emplace_back(graph[v][1], false);
            stack.emplace_back(graph[v][0], false);
        } else {
            const int l = graph[v][0], r = graph[v][1], p = parent[v];
            low[v] = low[l];
            high[v] = high[r];
            const int sibling = v == root ? -1 : graph[p][graph[p][0] == v ? 1 : 0];
            tree.post.push_back({v, p, sibling, l, r, low[v], high[v]});
        }
    }
    require(rank == n && static_cast<int>(tree.post.size()) == n - 2, "inconsistent orientation");
    return tree;
}

// A component sends a bit plane for each state that attains its minimum.
// If two sets intersect, the minimum can keep the same state at the join.
// Otherwise the union is optimal and the join incurs one additional change.
Word disjoint(const Set& a, const Set& b) {
    return ~((a[0] & b[0]) | (a[1] & b[1]) | (a[2] & b[2]) | (a[3] & b[3]));
}

Set joined(const Set& a, const Set& b, Word changes) {
    Set out;
    for (int i = 0; i < 4; ++i) out[i] = (a[i] & b[i]) | ((a[i] | b[i]) & changes);
    return out;
}

int pairing(const Set& a, const Set& b, const Set& c, const Set& d) {
    const Word ab = disjoint(a,b), cd = disjoint(c,d);
    return std::popcount(ab) + std::popcount(cd) +
           std::popcount(disjoint(joined(a,b,ab), joined(c,d,cd)));
}

Score evaluate(const Alignment& data, Topology& tree) {
    std::vector<Set> down(tree.size), up(tree.size);
    Score total = 0;
    for (std::size_t w = 0; w < data.tips.front().size(); ++w) {
        for (std::size_t i = 0; i < data.tips.size(); ++i) down[i] = data.tips[i][w];
        for (const auto& f : tree.post) {
            const Word loss = disjoint(down[f.left], down[f.right]);
            total += std::popcount(loss);
            down[f.node] = joined(down[f.left], down[f.right], loss);
        }
        up[tree.root] = down[tree.anchor];
        total += std::popcount(disjoint(up[tree.root], down[tree.root]));
        for (auto it = tree.post.rbegin() + 1; it != tree.post.rend(); ++it) {
            auto& f = *it;
            // A always contains the global minimum tip. C and D were sorted
            // by component minima before the canonical postorder traversal.
            const auto& a = up[f.parent];
            const auto& b = down[f.sibling];
            const auto& c = down[f.left];
            const auto& d = down[f.right];
            const Word ab = disjoint(a,b);
            up[f.node] = joined(a,b,ab);
            const int current = std::popcount(ab) + std::popcount(disjoint(c,d)) +
                                std::popcount(disjoint(up[f.node], down[f.node]));
            f.delta1 += pairing(a,c,b,d) - current;
            f.delta2 += pairing(a,d,b,c) - current;
        }
    }
    return total;
}

std::vector<std::string> split(std::string line) {
    if (line.ends_with('\r')) line.pop_back();
    std::vector<std::string> fields;
    for (std::size_t start = 0;;) {
        auto tab = line.find('\t', start);
        fields.emplace_back(line.substr(start, tab - start));
        if (tab == std::string::npos) return fields;
        start = tab + 1;
    }
}

struct Audit {
    int checked{}, differences{};
    std::string first;
    void mismatch(const std::string& problem) {
        if (++differences == 1) first = problem;
    }
};

std::string edge_id(std::size_t i) {
    std::ostringstream id;
    id << 'E' << std::setw(6) << std::setfill('0') << i + 1;
    return id.str();
}

Audit compare(const Topology& tree, const char* path) {
    std::ifstream input(path);
    std::string line;
    require(static_cast<bool>(std::getline(input, line)), "empty or unreadable edges.tsv");
    const auto names = split(line);
    std::map<std::string,std::size_t> col;
    for (std::size_t j = 0; j < names.size(); ++j)
        require(col.emplace(names[j], j).second, "duplicate edges.tsv column");
    for (const auto* key : {"edge_id","lo","hi","side_size","delta1","delta2","gap_raw"})
        require(col.contains(key), "missing required edges.tsv column");

    Audit audit;
    std::map<std::string,std::size_t> pending;
    for (std::size_t i = 0; i + 1 < tree.post.size(); ++i) pending.emplace(edge_id(i), i);
    while (std::getline(input, line)) {
        const auto fields = split(line);
        require(fields.size() == names.size(), "wrong number of edges.tsv columns");
        const auto& id = fields[col.at("edge_id")];
        const auto edge = pending.find(id);
        if (edge == pending.end()) {
            audit.mismatch("unknown or repeated edge " + id);
            continue;
        }
        const auto& f = tree.post[edge->second];
        pending.erase(edge);
        ++audit.checked;
        auto check = [&](const std::string& key, Score expected) {
            if (!col.contains(key)) return;
            const auto& value = fields[col.at(key)];
            if (value != std::to_string(expected))
                audit.mismatch(id + " " + key + " expected " + std::to_string(expected) + ", observed " + value);
        };
        check("lo", f.lo);
        check("hi", f.hi);
        check("side_size", f.hi - f.lo + 1);
        check("degree_u", 3);
        check("degree_v", 3);
        check("n_alt", 2);
        check("delta1", f.delta1);
        check("delta2", f.delta2);
        check("gap_raw", std::min(f.delta1, f.delta2));
    }
    require(!input.bad(), "error reading edges.tsv");
    for (const auto& item : pending) audit.mismatch("missing edge " + item.first);
    return audit;
}
} // namespace
