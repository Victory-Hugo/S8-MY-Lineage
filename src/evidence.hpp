#pragma once
#include "mylineage/search.hpp"
#include <functional>

namespace ml::detail {
struct AuditCounts {
    std::vector<int> steps, terminal_repeats;
};
// Deltas are against the current primary split, in edges.tsv order.
using VoteSink=std::function<void(int edge,int column,int delta1,int delta2)>;
AuditCounts trace_columns(const Tree&,const Data&,const Scan&,const VoteSink&,
                           const std::function<void(int,int)>& terminal={});
struct EvidenceSummary {
    Score recurrent{}, flagged{}, conflicts{}, groups{}, votes{};
    std::string group_hash;
};
struct Group { std::vector<int> members,ignored; };
using Groups=std::map<std::string,Group>;
struct GroupSet { std::string hash; Groups groups; };
GroupSet prepare_groups(const fs::path&,const Data&);
EvidenceSummary write_evidence(const fs::path& dir,const GroupSet&,
                               const Data&,const Tree&,const Scan&,const Collapse&);
}
