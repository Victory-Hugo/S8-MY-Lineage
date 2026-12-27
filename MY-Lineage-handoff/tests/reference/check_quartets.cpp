// Independent MY-Lineage development fixture. Build with a C++20 compiler.
// Usage: check_quartets tests/tiny/quartets-625.tsv
#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
constexpr std::string_view dna = "ACGT";

int cost(char tip, char internal) { return tip != 'N' && tip != internal; }

int enumerate(char a, char b, char c, char d) {
    int best = 6;
    for (char x : dna) for (char y : dna)
        best = std::min(best, cost(a,x)+cost(b,x)+(x!=y)+cost(c,y)+cost(d,y));
    return best;
}

unsigned mask(char c) {
    if (c == 'N') return 15u;
    const auto i = dna.find(c);
    if (i == std::string_view::npos) throw std::runtime_error("bad DNA state");
    return 1u << i;
}

int fitch(char a, char b, char c, char d) {
    int changes = 0;
    auto merge = [&changes](unsigned x, unsigned y) {
        if (x&y) return x&y;
        ++changes;
        return x|y;
    };
    auto left = merge(mask(a),mask(b));
    auto right = merge(mask(c),mask(d));
    merge(left,right);
    return changes;
}

int check(char a, char b, char c, char d) {
    int e = enumerate(a,b,c,d);
    if (e!=fitch(a,b,c,d)) throw std::runtime_error("Fitch vs enumeration mismatch");
    return e;
}

int main(int argc, char** argv) try {
    if (argc!=2) throw std::runtime_error("pass path to quartets-625.tsv");
    std::ifstream in(argv[1]);
    std::string row, s, extra;
    if (!std::getline(in,row) || row!="ABCD\tAB_CD\tAC_BD\tAD_BC\tgap")
        throw std::runtime_error("header or file missing");
    std::set<std::string> inputs;
    std::array<int,3> bins{};
    while (std::getline(in,row)) {
        std::istringstream fields(row);
        int a,b,c,gap;
        if (!(fields>>s>>a>>b>>c>>gap) || (fields>>extra) || s.size()!=4 ||
            !inputs.insert(s).second) throw std::runtime_error("invalid row: "+row);
        if (check(s[0],s[1],s[2],s[3])!=a || check(s[0],s[2],s[1],s[3])!=b ||
            check(s[0],s[3],s[1],s[2])!=c || std::min(b,c)-a!=gap)
            throw std::runtime_error("score mismatch: "+row);
        ++bins[(gap>0) ? 2 : (gap<0) ? 0 : 1];
    }
    if (inputs.size()!=625 || in.bad()) throw std::runtime_error("incomplete input");
    std::cout<<"625 quartets, 1875 scores verified. negative="<<bins[0]
             <<" zero="<<bins[1]<<" positive="<<bins[2]<<'\n';
    return 0;
} catch(const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
