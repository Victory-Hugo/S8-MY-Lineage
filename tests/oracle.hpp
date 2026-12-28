#pragma once
#include "mylineage/search.hpp"
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <set>

namespace oracle {
using namespace ml;
inline void require(bool ok,const std::string& where) {
    if (!ok) throw std::runtime_error(where);
}
using Matrix=std::vector<std::string>;
inline Data encode(const Matrix& matrix) {
    Data d;
    int n=int(matrix.size());
    d.tips.resize(n);
    for (int i=0;i<n;++i) {
        auto name=i<26 ? std::string(1,char('A'+i)) : "t"+std::to_string(i);
        d.by_id.emplace(name,i);
        d.samples.push_back({name});
    }
    for (int s=0;s<int(matrix[0].size());++s) {
        Site site;
        auto state=[&](int i){return int(std::string_view("ACGTN").find(matrix[i][s]));};
        for (int i=0;i<n;++i) if (state(i)<4) ++site.counts[state(i)];
        site.ref=std::max_element(site.counts.begin(),site.counts.end())-site.counts.begin();
        d.sites.push_back(site);
        for (int i=0;i<n;++i) {
            if (state(i)==4) d.tips[i].missing.emplace_back(s,s+1);
            else if (state(i)!=site.ref) d.tips[i].mutations.emplace_back(s,state(i));
        }
    }
    return d;
}
inline Matrix decode(const Data& d) {
    Matrix matrix(d.n());
    for (int i=0;i<d.n();++i) {
        for (auto& s:d.sites) matrix[i]+="ACGT"[s.ref];
        for (auto [j,b]:d.tips[i].mutations) matrix[i][j]="ACGT"[b];
        for (auto [l,r]:d.tips[i].missing) std::fill(matrix[i].begin()+l,matrix[i].begin()+r,'N');
    }
    return matrix;
}
// Deliberately slow, absolute four-state costs and actual state transitions.
// Only used on tiny cases. No calls into the product score or orientation code.
inline Score sankoff(const Tree& t,const Matrix& m) {
    using Cost=std::array<int,4>;
    int root=t.n;
    while (t.adj[root].empty()) ++root;
    Score s=0;
    for (int col=0;col<int(m[0].size());++col) {
        auto visit=[&](auto&& self,int u,int p)->Cost {
            Cost cost{};
            if (u<t.n) {
                char call=m.at(u).at(col);
                for (int a=0;a<4;++a) cost[a]=(call=='N' || "ACGT"[a]==call)?0:100000;
            }
            for (int v:t.adj[u]) if (v!=p) {
                auto child=self(self,v,u);
                for (int a=0;a<4;++a) {
                    int best=100000;
                    for (int b=0;b<4;++b) best=std::min(best,child[b]+(a!=b));
                    cost[a]+=best;
                }
            }
            return cost;
        };
        auto cost=visit(visit,root,-1);
        s+=*std::min_element(cost.begin(),cost.end());
    }
    return s;
}

using Splits=std::set<unsigned>;
inline std::vector<Edge> edges(const Tree& t) {
    std::vector<Edge> result;
    for (int u=0;u<t.size();++u) for (int v:t.adj[u]) if (u<v) result.emplace_back(u,v);
    return result;
}
inline unsigned side(const Tree& t,int x,int p) {
    if (x<t.n) return 1u<<x;
    unsigned mask=0;
    for (int v:t.adj[x]) if (v!=p) mask|=side(t,v,x);
    return mask;
}
inline Splits splits(const Tree& t) {
    require(t.n<=30,"small-tree oracle only");
    Splits result;
    for (auto [u,v]:edges(t)) if (u>=t.n && v>=t.n)
        result.insert(std::min(side(t,u,v),side(t,v,u)));
    return result;
}
// Independent direct deletion and contraction. No interval or anchor lookup.
inline Splits prune(Tree t,const Tree& old) {
    for (int x=0;x<t.n;++x) if (old.adj[x].empty() && !t.adj[x].empty()) {
        int p=t.adj[x][0];
        std::erase(t.adj[p],x); t.adj[x].clear();
        if (t.adj[p].size()==2) {
            int a=t.adj[p][0], b=t.adj[p][1];
            std::erase(t.adj[a],p); std::erase(t.adj[b],p);
            t.adj[a].push_back(b); t.adj[b].push_back(a);
            t.adj[p].clear();
        }
    }
    return splits(t);
}
inline bool legal(const Tree& t,const Constraint& b) {
    auto expected=splits(b.old), got=prune(t,b.old);
    return int(splits(t).size())==b.target() && (b.exact ? expected==got :
        std::includes(got.begin(),got.end(),expected.begin(),expected.end()));
}
inline void projection(const Tree& t,const Constraint& b) {
    auto got=prune(t,b.old), expected=splits(b.old);
    int lost=0,added=0;
    for (auto x:expected) lost+=!got.contains(x);
    for (auto x:got) added+=!expected.contains(x);
    auto p=project(t,b);
    require(lost==p.lost && added==p.added,"interval versus pruning mismatch");
}
struct Random {
    Matrix matrix;
    Data data;
    Tree old, start;
    bool exact;
    explicit Random(int seed) {
        std::mt19937 rng(91823+seed);
        int n=3+seed%10, m=3+int(rng()%(n-2));
        int length=2+int(rng()%15);
        matrix.resize(n);
        for (auto& seq:matrix) {
            for (int i=0;i<length;++i) seq+="ACGTNN"[rng()%6];
            seq+=seq[0]; seq+='A';
        }
        data=encode(matrix);
        std::vector<int> ids(n);
        std::iota(ids.begin(),ids.end(),0);
        std::shuffle(ids.begin(),ids.end(),rng);
        exact=(seed/10)%2;
        old=Tree(n);
        int center=old.node();
        for (int i=0;i<3;++i) old.link(ids[i],center);
        auto insert=[&](Tree& t,int leaf) {
            auto options=edges(t);
            auto [a,b]=options[rng()%options.size()];
            t.insert(leaf,a,b);
        };
        for (int i=3;i<m;++i) {
            if (rng()%2) old.link(ids[i],n+int(rng()%(old.size()-n)));
            else insert(old,ids[i]);
        }
        start=exact ? old : refine_tree(old,data);
        for (int i=m;i<n;++i) insert(start,ids[i]);
        start.validate();
    }
};
} // namespace oracle
