#include "neighborhood.hpp"

#include <bit>

namespace ml::detail {
namespace {
using Word=std::uint64_t;
using States=std::array<Word,4>;
using Block=std::array<States,max_ports>;
struct Shape {
    std::array<int,2*max_ports-3> code{};
    int length{};
    void push(int v) { code.at(length++)=v; }
    // In postfix order each token ends one subtree and therefore
    // identifies exactly one edge, including the stem toward port zero.
    Shape insert(int edge,int leaf) const {
        Shape result;
        for (int i=0;i<length;++i) {
            result.push(code[i]);
            if (i==edge) {
                result.push(leaf);
                result.push(-1);
            }
        }
        return result;
    }
};

Shape original(int n,const std::vector<unsigned>& splits) {
    Shape shape;
    auto write=[&](auto&& self,unsigned set)->void {
        if (std::has_single_bit(set)) {
            shape.push(std::countr_zero(set));
            return;
        }
        unsigned part=set&-set;
        for (unsigned s:splits)
            if (s!=set && (s&set)==s && (s&part)==part) part=s;
        self(self,part);
        self(self,set^part);
        shape.push(-1);
    };
    write(write,(1u<<n)-2);
    return shape;
}

struct Solver {
    int n;
    std::vector<Block> blocks;
    std::array<int,max_ports> order{};
    std::array<Score,max_ports+1> pending{};
    std::array<std::vector<bool>,max_ports+1> forbidden;
    Score budget,best;
    BranchStats& stats;
    Resolution result;

    Solver(int k,const Patterns& patterns,Score work,BranchStats& stats)
            :n(k),blocks((patterns.size()+63)/64),budget(work),stats(stats) {
        // Singleton observations force a state on this component. Start
        // with the best observed ports to tighten partial-tree bounds.
        std::array<int,max_ports> known{};
        for (std::size_t j=0;j<patterns.size();++j) for (int v=0;v<n;++v) {
            unsigned mask=unsigned(patterns[j]>>(4*v))&15;
            known[v]+=std::has_single_bit(mask);
            for (int a=0;a<4;++a) if (mask&(1u<<a)) blocks[j/64][v][a]|=Word(1)<<(j%64);
        }
        for (int i=0;i<n;++i) order[i]=i;
        std::stable_sort(order.begin()+1,order.begin()+n,[&](int x,int y){return known[x]>known[y];});
        // A state forced by a future singleton but absent from every
        // placed (non-wildcard) mask costs an additional change. Remove
        // wildcard leaves and contract unobserved state components into
        // neighbors: this saves at least one change per such state while
        // preserving all placed calls. If all are wildcards, the first
        // required state can be free.
        for (auto pattern:patterns) {
            unsigned forced=0,seen=0;
            for (int v=0;v<n;++v) {
                unsigned mask=unsigned(pattern>>(4*v))&15;
                if (std::has_single_bit(mask)) forced|=mask;
            }
            for (int i=0;i<n;++i) {
                unsigned mask=unsigned(pattern>>(4*order[i]))&15;
                if (mask!=15) seen|=mask;
                pending[i+1]+=std::max(0,std::popcount(forced&~seen)-int(!seen));
            }
        }
    }
    // A partial tree cannot be extended if a projected edge crosses a
    // required old split. In a resolved binary tree compatibility with
    // every edge is also sufficient for the split to be present.
    void constrain(unsigned old,const std::vector<unsigned>& required) {
        if (required.empty()) return;
        unsigned used=0;
        for (int i=0;i<n;++i) {
            used|=1u<<order[i];
            if (i<3) continue;
            auto& flags=forbidden[i+1];
            flags.resize(1u<<n);
            for (unsigned s=used;s;s=(s-1)&used) {
                auto a=s&old,b=(used^s)&old;
                for (unsigned need:required)
                    if ((a&need) && (a&~need) && (b&need) && (b&~need)) {
                        flags[s]=true;
                        break;
                    }
            }
        }
    }
    bool legal(const Shape& shape,int k) const {
        if (forbidden[k].empty()) return true;
        std::array<unsigned,max_ports> stack;
        int top=0;
        for (int i=0;i<shape.length;++i) {
            int v=shape.code[i];
            if (v>=0) stack[top++]=1u<<v;
            else {
                --top;
                stack[top-1]|=stack[top];
                if (forbidden[k][stack[top-1]]) return false;
            }
        }
        return true;
    }
    Score cost(const Shape& shape,int k,Score cutoff) const {
        Score value=pending[k];
        for (const auto& block:blocks) {
            std::array<States,max_ports> stack;
            int top=0;
            for (int i=0;i<shape.length;++i) {
                int v=shape.code[i];
                if (v>=0) stack[top++]=block[v];
                else {
                    const auto& b=stack[--top];
                    auto& a=stack[top-1];
                    Word shared=0;
                    for (int x=0;x<4;++x) shared|=a[x]&b[x];
                    value+=std::popcount(~shared);
                    for (int x=0;x<4;++x) a[x]=(a[x]&b[x])|((a[x]|b[x])&~shared);
                }
            }
            Word shared=0;
            for (int x=0;x<4;++x) shared|=stack[0][x]&block[0][x];
            value+=std::popcount(~shared);
            if (value>=cutoff) break;
        }
        return value;
    }
    bool search(const Shape& partial,int k) {
        for (int i=0;i<partial.length;++i) {
            budget-=(2*k-1)*Score(blocks.size());
            if (budget<0) return false;
            auto trial=partial.insert(i,order[k]);
            if (!legal(trial,k+1)) { ++stats.blocked; continue; }
            ++stats.evaluated;
            auto lower=cost(trial,k+1,best);
            if (lower>=best) { ++stats.pruned; continue; }
            if (k+1==n) {
                best=lower;
                result.expression.assign(trial.code.begin(),trial.code.begin()+trial.length);
            } else if (!search(trial,k+1)) return false;
        }
        return true;
    }
};
} // namespace

Resolution resolve(int count,const std::vector<unsigned>& current,unsigned old,
                   const std::vector<unsigned>& required,const Patterns& patterns,
                   Score budget,BranchStats& stats) {
    if (count<4 || count>max_ports || int(current.size())!=count-3)
        throw Error(4,"invalid branch and bound neighborhood");
    ++stats.windows;
    stats.largest=std::max(stats.largest,count);
    if (patterns.empty()) { ++stats.complete; return {{},0,true}; }
    Solver solver(count,patterns,budget,stats);
    // Padding must always intersect, including in the last partial word.
    if (patterns.size()%64) {
        Word padding=~Word{}<<(patterns.size()%64);
        for (auto& tip:solver.blocks.back()) tip[0]|=padding;
    }
    solver.constrain(old,required);
    auto start=original(count,current);
    if (!solver.legal(start,count)) throw Error(4,"starting resolution violates old split");
    auto initial=solver.best=solver.cost(start,count,INT64_MAX);
    Shape base;
    base.push(solver.order[1]);
    base.push(solver.order[2]);
    base.push(-1);
    solver.result.complete=solver.search(base,3);
    stats.complete+=solver.result.complete;
    solver.result.gain=initial-solver.best;
    return std::move(solver.result);
}
} // namespace ml::detail
