#pragma once
#include "refinement.hpp"
namespace ml {
inline constexpr auto revision="750f0024c0a0695be01995117794575b41f520f9";
struct Options {
    fs::path input,output,backbone;
    bool exact{};
    bool quiet{},no_progress{};
    SearchMode mode{SearchMode::fast};
    bool diagnostics{};
    std::optional<std::string> outgroup;
    int threads{1};
    std::uint32_t seed{20261226};
    bool evidence{};
    fs::path groups,audit_tree;
};
int workers_used();
void run(const Options&);
} // namespace ml
