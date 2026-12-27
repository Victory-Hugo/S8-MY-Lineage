#include "mylineage/refinement.hpp"

namespace ml {
namespace {
Collapse build(const Tree& t,const Data& d,const Constraint* b,const Scan& scan,Progress* progress,bool formal) {
    if (scan.version!=t.version || (formal && scan.negative(true)) || int(scan.edges.size())!=t.inner_count())
        throw Error(4,"unsafe collapse: stale or non-optimal evidence");
    Collapse result{Tree(t.n),std::vector<Decision>(scan.edges.size())};
    auto& out=result.tree;
    auto& choices=result.decisions;
    if (progress && !choices.empty()) progress->begin(Phase::collapse,choices.size());
    std::vector<int> best(b ? b->bounds.size() : 0,-1);
    for (int i=0;i<int(scan.edges.size());++i) {
        const auto& e=scan.edges[i];
        auto raw=e.gap();
        auto& choice=choices[i];
        choice.retained=raw && *raw>0;
        choice.reason=e.classification();
        if (e.group>=0) {
            int& j=best.at(e.group);
            if (j<0 || raw>scan.edges[j].gap()) j=i;
        }
    }
    for (int i:best) {
        if (i<0) throw Error(4,"unrepresented old split");
        auto& choice=choices[i];
        if (!choice.retained) {
            choice.retained=choice.protect=true;
            choice.reason=choice.reason=="tie" ? "constraint_only" : "constraint_"+choice.reason;
        }
    }
    Canonical c(t,d);
    std::vector<int> map(t.size(),-1);
    map[c.root]=out.node();
    // Reversing postorder ensures that a retained ancestor already has a
    // node. All consecutive collapsed edges inherit that node in one pass.
    for (int i=int(c.inner.size())-1;i>=0;--i) {
        int v=c.inner[i], u=c.parent[v];
        if (scan.edges[i].u!=u || scan.edges[i].v!=v) throw Error(4,"evidence order mismatch");
        map[v]=map[u];
        if (choices[i].retained) {
            map[v]=out.node();
            out.link(map[u],map[v]);
        }
        if (progress && i%128==0) progress->update(choices.size()-i);
    }
    for (int i=0;i<t.n;++i) out.link(i,map[c.parent[i]]);
    auto indices=match_subset(t,out,d);
    for (int j=0;j<int(indices.size());++j) choices[indices[j]].rank=j;
    for (auto& choice:choices) if (choice.retained!=(choice.rank>=0))
        throw Error(4,"inconsistent collapsed rank");
    if (b) b->check(out,"collapse",false);
    if (progress) {
        if (choices.empty()) progress->skip(Phase::collapse);
        else progress->finish(Phase::collapse,choices.size());
    }
    return result;
}
} // namespace
Collapse collapse(const Tree& t,const Data& d,const Constraint* b,const Scan& s,Progress* p) {
    return build(t,d,b,s,p,true);
}
// Diagnostic candidates preserve their actual topology, including any
// improvable NNI. Collapse rules and the backbone checks remain identical.
Collapse diagnostic_collapse(const Tree& t,const Data& d,const Constraint* b,const Scan& s) {
    return build(t,d,b,s,nullptr,false);
}
} // namespace ml
