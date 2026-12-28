#pragma once
#include <cstdint>

namespace ml {
// Optional observer. All callbacks run on the caller's thread. A new phase in
// the same step (e.g. FASTA replay, a new NNI pass) replaces the live counter.
// Only a successful check of the whole step generates a finish event.
enum class Phase {
    read, encode, digest,
    guide, restore, insert, reuse,
    reorder, rebuild, reorder_pass,
    spr, prune,
    nni, neighbors, scan, refine, local_spr,
    collapse,
    write, verify
};
struct Progress {
    using Count = std::uint64_t;
    virtual ~Progress() = default;
    // A zero total denotes an open-ended operation. Never substitute an
    // iteration budget for a total when a search may converge earlier.
    virtual void begin(Phase, Count total=0, int round=0) noexcept = 0;
    virtual void update(Count completed) noexcept = 0;
    virtual void refinement(std::int64_t,std::int64_t) noexcept {}
    virtual void finish(Phase, Count completed) noexcept = 0;
    virtual void skip(Phase) noexcept = 0;
};
} // namespace ml
