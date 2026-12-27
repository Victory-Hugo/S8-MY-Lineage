#include "tbr.hpp"

namespace ml::detail {
namespace {
Edge suppress(Tree& forest,int u) {
    if (forest.adj.at(u).size()!=2) throw Error(4,"invalid bisection endpoint");
    auto a=forest.adj[u][0],b=forest.adj[u][1];
    forest.cut(u,a);
    forest.cut(u,b);
    forest.link(a,b);
    return ordered(a,b);
}
int terminal(const Tree& forest,Edge stem) {
    auto [u,v]=stem;
    while (!forest.leaf(u)) {
        int next=forest.adj[u][0];
        if (next==v) next=forest.adj[u][1];
        v=u; u=next;
    }
    return u;
}
} // namespace

Bisection bisect(const Tree& t,const Data& d,const Constraint* b,Edge cut,Score current) {
    auto [u,v]=cut;
    Bisection out;
    out.cut=cut;
    Tree forest=t;
    forest.cut(u,v);
    out.stems[0].push_back(suppress(forest,u));
    out.stems[1].push_back(suppress(forest,v));
    int left=terminal(forest,out.stems[0][0]),right=terminal(forest,out.stems[1][0]);
    // The central split persists. Every other required projected split
    // belongs to one side: a split with representatives on both sides
    // would project to the central split itself. Thus a pair is legal iff
    // both individual reattachments are legal with the other side fixed.
    for (int k=0;k<2;++k) {
        auto& row=out.stems[k];
        if (b) {
            auto edges=legal_stems(t,d,*b,k?u:v,k?v:u);
            row.insert(row.end(),edges.begin(),edges.end());
        } else {
            Orientation oriented(forest,k?right:left);
            for (int x:oriented.order) if (oriented.parent[x]>=0) {
                Edge e=ordered(x,oriented.parent[x]);
                if (e!=row[0]) row.push_back(e);
            }
            std::sort(row.begin()+1,row.end());
        }
    }
    out.scores=connection_scores(forest,d,left,right,out.stems);
    if (out.at(0,0)!=current) throw Error(4,"TBR original score mismatch");
    return out;
}

Tree reconnect_sides(const Tree& t,const Bisection& parts,std::size_t i,std::size_t j) {
    auto [u,v]=parts.cut;
    Tree trial=t;
    trial.cut(u,v);
    auto restore=[&](int endpoint,int side,std::size_t index) {
        if (suppress(trial,endpoint)!=parts.stems[side].front()) throw Error(4,"stale TBR stem");
        auto [x,y]=parts.stems[side].at(index);
        trial.cut(x,y);
        trial.link(x,endpoint);
        trial.link(y,endpoint);
    };
    restore(u,0,i);
    restore(v,1,j);
    trial.link(u,v);
    return trial;
}

// SPR keeps one of the two roots fixed. Look for pairs of new positions
// that are profitable only when both roots change. Work is capped by the
// size of the cross products and the number of 64-column blocks.
std::optional<ConstrainedTrial> tbr_search(const Tree& input,const Data& d,const Constraint* b,
                                          Score initial,Score floor,bool deep,TbrStats& stats) {
    if (input.n<6 || input.n>256 || floor==initial) return {};
    std::size_t budget=deep?16000000:4000000;
    const auto words=(d.sites.size()+63)/64+1;
    if (words*input.n>budget) return {};
    Tree work=parse_newick(newick(input,d),d);
    Score value=initial;
    for (int round=0;round<(deep?3:1) && value>floor;++round) {
        Canonical order(work,d);
        struct Cut { Edge edge; std::size_t cost; };
        std::vector<Cut> candidates;
        for (int v:order.inner) {
            int u=order.parent[v];
            if (work.adj[u].size()!=3 || work.adj[v].size()!=3) continue;
            int k=order.hi[v]-order.lo[v]+1;
            if (k<3 || work.n-k<3) continue;
            auto cost=words*((2*k-3)*(2*(work.n-k)-3)+8*work.n);
            if (cost<=budget) candidates.push_back({{u,v},cost});
        }
        if (candidates.empty()) break;
        ++stats.sweeps;
        struct Move { Tree tree; Score cost; };
        std::optional<Move> best;
        std::vector<Tree> reserve;
        for (auto& cut:candidates) {
            if (budget<cut.cost) continue;
            budget-=cut.cost;
            auto parts=bisect(work,d,b,cut.edge,value);
            ++stats.cuts;
            stats.connections+=Score(parts.scores.size());
            for (std::size_t i=1;i<parts.stems[0].size();++i)
                for (std::size_t j=1;j<parts.stems[1].size();++j) {
                    auto cost=parts.at(i,j);
                    if (cost<(best?best->cost:value))
                        best=Move{reconnect_sides(work,parts,i,j),cost};
                    else if (!best && cost==value && reserve.size()<std::size_t(deep?12:4))
                        reserve.push_back(reconnect_sides(work,parts,i,j));
                }
            if (best && best->cost==floor) break;
        }
        if (!best) for (auto& trial:reserve) {
            auto scan=optimize(trial,d,b,1);
            if ((scan.changes.empty()?scan.final.total:scan.changes.front().before)!=value)
                throw Error(4,"TBR tied placement mismatch");
            if (scan.final.total<(best?best->cost:value))
                best=Move{std::move(trial),scan.final.total};
        }
        if (!best) break;
        ++stats.improvements;
        work=std::move(best->tree);
        value=best->cost;
        if (b) b->check(work,"TBR");
        if (score(work,d,1)!=value) throw Error(4,"TBR decreased score not reproduced");
    }
    if (value>=initial) return {};
    return ConstrainedTrial{std::move(work),value,false};
}
} // namespace ml::detail
