// Independent C++20 test oracle. No calls into the tree builder.
// verify_topology --primary main.nwk --collapsed small.nwk --ids all.ids
//                 [--backbone old.nwk] [--mode refine|exact]
// 0 valid, 1 constraint violation, 2 malformed input or command.
// Complete bit vectors, no fingerprints. For N leaves, each split occupies
// ceil(N/64) words. Worst-case storage O(N^2/64 + input bytes). Iterative
// parsing and traversal also support deep ladder trees. Intended for tests.
#include <algorithm>
#include <bit>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <iterator>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {
using std::size_t;
using std::string;
using Names = std::set<string>;
using Index = std::map<string, size_t>;
using Bits = std::vector<std::uint64_t>;
using Splits = std::set<Bits>;

struct Violation : std::runtime_error { using std::runtime_error::runtime_error; };

string read(const string& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("cannot open " + path);
    string s{std::istreambuf_iterator<char>(f), std::istreambuf_iterator<char>()};
    if (f.bad()) throw std::runtime_error("cannot read " + path);
    if (s.starts_with("\xEF\xBB\xBF")) s.erase(0, 3);
    return s;
}

Names ids(const string& path) {
    Names names;
    std::istringstream in(read(path));
    for (string s; std::getline(in, s); ) {
        if (s.ends_with('\r')) s.pop_back();
        if (s.find_first_not_of(" \t") == string::npos || s.find('\0') != string::npos)
            throw std::runtime_error("empty or malformed ID in " + path);
        if (!names.insert(s).second) throw std::runtime_error("duplicate ID in " + path + ": " + s);
    }
    if (names.size() < 3) throw std::runtime_error("expected at least three IDs");
    return names;
}

struct Node { string name; size_t children; };
struct Tree { std::vector<Node> postorder; Names leaves; };

class Newick {
    string file, text;
    size_t pos = 0;
    [[noreturn]] void fail(const string& msg) const {
        throw std::runtime_error(file + " byte " + std::to_string(pos+1) + ": " + msg);
    }
    // Ignore whitespace and bracketed comments, including nested comments.
    char peek() {
        while (pos < text.size()) {
            if (string(" \t\r\n").find(text[pos]) != string::npos) { ++pos; continue; }
            if (text[pos] != '[') return text[pos];
            size_t depth = 1;
            ++pos;
            while (depth && pos < text.size()) {
                if (text[pos] == '[') ++depth;
                if (text[pos] == ']') --depth;
                ++pos;
            }
            if (depth) fail("unterminated comment");
        }
        return '\0';
    }
    bool take(char c) {
        if (peek() != c) return false;
        ++pos;
        return true;
    }
    string word() {
        const size_t first = pos;
        pos = text.find_first_of("()[],:;' \t\r\n", first);
        if (pos == string::npos) pos = text.size();
        return text.substr(first, pos-first);
    }
    string label() {
        if (!take('\'')) return word();
        string out;
        while (pos < text.size()) {
            const char c = text[pos++];
            if (c != '\'') out.push_back(c);
            else if (pos < text.size() && text[pos] == '\'') { ++pos; out.push_back(c); }
            else return out;
        }
        fail("unterminated quoted label");
    }
    void ignore_length() {
        if (!take(':')) return;
        peek();
        string value = word();
        if (value.starts_with("+-")) fail("invalid branch length");
        if (value.starts_with('+')) value.erase(0, 1);
        double x = 0;
        const char* end = value.data() + value.size();
        auto [next, error] = std::from_chars(value.data(), end, x);
        if (error != std::errc{} || next != end || !std::isfinite(x)) fail("invalid branch length");
    }
public:
    explicit Newick(const string& path) : file(path), text(read(path)) {
        if (text.find('\0') != string::npos) fail("embedded NUL byte");
    }
    Tree parse() {
        Tree t;
        std::vector<size_t> pending;
        for (;;) {
            if (take('(')) { pending.push_back(0); continue; }
            string leaf = label();
            if (leaf.find_first_not_of(" \t\r\n") == string::npos) fail("missing leaf name");
            if (!t.leaves.insert(leaf).second) fail("duplicate leaf " + leaf);
            t.postorder.push_back({std::move(leaf), 0});
            for (;;) {
                ignore_length();
                if (pending.empty()) {
                    if (!take(';') || peek() != '\0') fail("expected a single semicolon-terminated tree");
                    if (t.leaves.size() < 3) fail("tree needs at least three leaves");
                    return t;
                }
                ++pending.back();
                if (take(',')) break;
                if (!take(')')) fail("expected comma or closing parenthesis");
                if (pending.back() < 2) fail("unary internal node");
                t.postorder.push_back({{}, pending.back()});
                pending.pop_back();
                label(); // Optional internal name or support, never a leaf.
            }
        }
    }
};

// The first m bit positions belong to old leaves. Bit 0 is the common
// anchor. Complementary root halves and repeated projections deduplicate.
void insert_split(Splits& out, Bits bits, size_t n) {
    bits.resize((n+63)/64);
    if (bits.front() & 1U) for (auto& word : bits) word = ~word;
    if (n%64) bits.back() &= (std::uint64_t{1} << (n%64))-1;
    size_t count = 0;
    for (auto word : bits) count += std::popcount(word);
    if (count >= 2 && count <= n-2) out.insert(std::move(bits));
}

Splits splits(const Tree& tree, const Index& index) {
    const size_t n = tree.leaves.size();
    const size_t width = (n+63)/64;
    Splits result;
    std::vector<Bits> stack;
    for (const auto& node : tree.postorder) {
        Bits bits(width);
        if (!node.children) {
            const size_t i = index.at(node.name);
            bits.at(i/64) |= std::uint64_t{1} << (i%64);
        } else {
            for (size_t i = 0; i < node.children; ++i) {
                for (size_t j = 0; j < width; ++j) bits[j] |= stack.back()[j];
                stack.pop_back();
            }
            insert_split(result, bits, n);
        }
        stack.push_back(std::move(bits));
    }
    return result;
}

Splits project(const Splits& all, size_t m) {
    Splits result;
    if (m) for (const auto& side : all) insert_split(result, side, m);
    return result;
}

size_t absent(const Splits& expected, const Splits& seen) {
    size_t missing = 0;
    for (const auto& split : expected) if (!seen.contains(split)) ++missing;
    return missing;
}

int check(int argc, char** argv) {
    const Names keys{"--primary", "--collapsed", "--ids", "--backbone", "--mode"};
    std::map<string,string> args;
    for (int i = 1; i < argc; i += 2) {
        string key = argv[i];
        if (!keys.contains(key) || args.contains(key)) throw std::runtime_error("unknown or duplicate option " + key);
        if (i+1 >= argc || string(argv[i+1]).empty() || string(argv[i+1]).starts_with("--"))
            throw std::runtime_error("missing value for " + key);
        args.emplace(key, argv[i+1]);
    }
    for (auto key : {"--primary", "--collapsed", "--ids"})
        if (!args.contains(key)) throw std::runtime_error(string("missing ") + key);
    const string mode = args.contains("--mode") ? args.at("--mode") : "refine";
    if (mode != "refine" && mode != "exact") throw std::runtime_error("mode must be refine or exact");

    const Names names = ids(args.at("--ids"));
    const Tree main = Newick(args.at("--primary")).parse();
    const Tree small = Newick(args.at("--collapsed")).parse();
    const Tree old = args.contains("--backbone") ? Newick(args.at("--backbone")).parse() : Tree{};
    if (main.leaves != names) throw Violation("primary leaf set differs from --ids");
    if (small.leaves != names) throw Violation("collapsed leaf set differs from --ids");
    Index index;
    for (const auto& s : old.leaves) {
        if (!names.contains(s)) throw Violation("missing backbone leaf " + s);
        index.emplace(s, index.size());
    }
    for (const auto& s : names) index.emplace(s, index.size());
    const size_t n = names.size(), m = old.leaves.size();
    const Splits required = splits(old, index);
    const Splits primary = splits(main, index), collapsed = splits(small, index);
    const Splits pm = project(primary, m), pc = project(collapsed, m);
    const size_t target = mode == "exact" && m ? n-m+required.size() : n-3;
    const size_t lost_m = absent(required, pm), lost_c = absent(required, pc);
    const size_t added_m = absent(pm, required), added_c = absent(pc, required);
    const size_t invented = absent(collapsed, primary);
    const bool ok = primary.size() == target && !invented && !lost_m && !lost_c
                    && (mode == "refine" || (!added_m && !added_c));
    std::cout << "status=" << (ok ? "PASS" : "FAIL") << " mode=" << mode
              << " leaves=" << n << " old_leaves=" << m << " required=" << required.size()
              << " primary=" << primary.size() << " target=" << target
              << " collapsed=" << collapsed.size() << " not_in_primary=" << invented
              << "\nprimary_projected=" << pm.size() << " primary_missing=" << lost_m
              << " primary_added=" << added_m << " collapsed_projected=" << pc.size()
              << " collapsed_missing=" << lost_c << " collapsed_added=" << added_c << '\n';
    if (m == 3) std::cout << "Three backbone leaves define no nontrivial unrooted split.\n";
    return ok ? 0 : 1;
}
} // namespace

int main(int argc, char** argv) {
    try { return check(argc, argv); }
    catch (const Violation& e) { std::cerr << "FAIL: " << e.what() << '\n'; return 1; }
    catch (const std::exception& e) { std::cerr << "ERROR: " << e.what() << '\n'; return 2; }
}
