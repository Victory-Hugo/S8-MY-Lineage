#pragma once
#include "mylineage/refinement.hpp"

namespace ml::detail {
struct ExtraFiles {
    std::map<std::string,std::string> contents;
    std::vector<Score> negative;
    ExtraFiles(const Refinement&,const Data&,const Tree&,const Constraint*,int outgroup,int threads);
    void verify(const fs::path&,const Refinement&,const Data&,const Constraint*,int threads) const;
};
} // namespace ml::detail
