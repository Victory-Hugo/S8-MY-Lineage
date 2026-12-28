#include "audit.hpp"

int main(int argc, char** argv) try {
    require(argc == 3 || argc == 4, "usage: audit_score FASTA[.gz] tree.nwk [edges.tsv]");
    auto data = read_alignment(argv[1]);
    auto tree = orient(data, Newick(argv[2]).parse(data));
    const Score total = evaluate(data, tree);
    std::array<int,3> bins{};
    for (std::size_t i = 0; i + 1 < tree.post.size(); ++i) {
        const auto& f = tree.post[i];
        const auto gap = std::min(f.delta1, f.delta2);
        ++bins[gap < 0 ? 0 : gap > 0 ? 2 : 1];
    }
    Audit audit;
    if (argc == 4) audit = compare(tree, argv[3]);
    Json result{
        {"status", audit.differences ? "mismatch" : "ok"},
        {"n", data.names.size()}, {"sites", data.sites}, {"unknown_calls", data.unknown},
        {"score", total}, {"edges", tree.post.size() - 1},
        {"negative", bins[0]}, {"zero", bins[1]}, {"positive", bins[2]},
        {"edges_checked", audit.checked}, {"mismatches", audit.differences}
    };
    if (audit.differences) result["first_difference"] = audit.first;
    std::cout << result.dump(-1, ' ', false, Json::error_handler_t::replace) << '\n';
    return audit.differences ? 1 : 0;
} catch (const std::exception& e) {
    std::cerr << "audit_score: " << e.what() << '\n';
    std::cout << "{\"status\":\"error\"}\n";
    return 2;
}
