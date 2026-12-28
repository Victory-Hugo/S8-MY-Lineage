#include "mylineage/regional_graft.hpp"
#include "regions.hpp"
#include "mylineage/search.hpp"

#include <numeric>
#include <bit>

namespace ml {
namespace detail {
std::vector<Base> exterior_masks(const Tree&,const Data&,int,int,const std::vector<int>&,int);
}
namespace {
void require(bool ok,const char* why) { if (!ok) throw Error(4,why); }

// Cache one four-bit minimizer mask per variable column. An exterior with a
// single called base needs no traversal. If the whole tree has at most one
// repeated state the site has the same score on every topology (mask zero).
std::vector<Base> boundary(const Tree& tree,const Data& full,int inside,int outside,
                           const Data& local,const std::vector<int>& sites,int threads) {
    std::vector<Base> states(sites.size());
    std::vector<int> mixed,index;
    int last=-1;
    for (int j=0;j<int(sites.size());++j) {
        int s=sites[j];
        require(s>last && s<int(full.sites.size()),"invalid regional column mapping");
        last=s;
        int repeated=0,mask=0;
        for (int b=0;b<4;++b) {
            int global=full.sites[s].counts[b], count=local.sites[j].counts[b];
            require(global>=count,"regional allele count exceeds global count");
            repeated+=global>=2;
            if (global>count) mask|=1<<b;
        }
        if (repeated<=1) continue;
        if (!(mask&(mask-1))) states[j]=Base(mask?mask:15);
        else { mixed.push_back(s); index.push_back(j); }
    }
    auto masks=detail::exterior_masks(tree,full,inside,outside,mixed,threads);
    for (int i=0;i<int(mixed.size());++i) states[index[i]]=masks[i];
    return states;
}

// Exact partition refinement. Start with equal exterior masks and reference
// bases, then split classes only at non-reference calls and missing entries.
// No hash collisions, and no tips x sites matrix. A representative carries
// the multiplicity of its column and retains the original local position.
std::vector<int> multiplicities(const Data& d,const std::vector<Base>& ext) {
    struct Group {
        int size{}, tip{-1};
        std::array<int,5> next{};
    };
    std::vector<int> group(ext.size());
    std::array<std::array<int,4>,16> initial{};
    std::vector<Group> classes(1);
    std::vector<int> unused;
    auto create=[&] {
        if (unused.empty()) {
            classes.emplace_back();
            return int(classes.size())-1;
        }
        auto k=unused.back(); unused.pop_back(); classes[k]=Group{};
        return k;
    };
    for (int j=0;j<int(group.size());++j) if (ext[j]) {
        int& g=initial[ext[j]][d.sites[j].ref];
        if (!g) g=create();
        group[j]=g;
        ++classes[g].size;
    }
    for (int tip=0;tip<d.n();++tip) {
        auto split=[&](int j,Base call) {
            int g=group[j];
            if (!g) return;
            if (classes[g].tip!=tip) {
                classes[g].tip=tip;
                classes[g].next.fill(0);
            }
            int next=classes[g].next[call];
            if (!next) {
                next=create(); // may reallocate classes
                classes[g].next[call]=next;
            }
            ++classes[next].size;
            group[j]=next;
            if (!--classes[g].size) unused.push_back(g);
        };
        for (auto [j,b]:d.tips[tip].mutations) split(j,b);
        for (auto [l,r]:d.tips[tip].missing)
            for (int j=l;j<r;++j) split(j,4);
    }
    for (int& g:group) {
        int n=classes[g].size;
        classes[g].size=0;
        g=n;
    }
    return group;
}

// At a site, an external component contributes its minimum + 0 or 1
// depending on whether the attachment state belongs to its minimizer set.
// Represent that set for the existing exact regraft kernel by a fixed star
// of four auxiliary tips. One vote per present base, all others unknown.
// Its cost differs from the true exterior by a topology-independent constant.
// The star exists only in the scoring scratch tree, never in an output tree.
Data compress(const Data& d,const std::vector<Base>& ext,const std::vector<int>& weights,
              unsigned bit) {
    Data out;
    int n=d.n();
    out.samples.resize(n+4);
    out.tips.resize(n+4);
    std::vector<int> offset(weights.size()+1);
    for (int j=0;j<int(weights.size());++j) {
        offset[j+1]=offset[j];
        if (!(weights[j]&bit)) continue;
        int col=offset[j+1]++;
        auto site=d.sites[j];
        for (int b=0;b<4;++b) {
            auto& tip=out.tips[n+b];
            if (ext[j]!=15 && (ext[j]&(1<<b))) {
                ++site.counts[b];
                if (b!=site.ref) tip.mutations.emplace_back(col,b);
            } else if (!tip.missing.empty() && tip.missing.back().second==col) {
                ++tip.missing.back().second;
            } else tip.missing.emplace_back(col,col+1);
        }
        out.sites.push_back(std::move(site));
    }
    for (int i=0;i<n;++i) {
        auto& tip=out.tips[i];
        for (auto [j,b]:d.tips[i].mutations)
            if (offset[j]<offset[j+1]) tip.mutations.emplace_back(offset[j],b);
        for (auto [l,r]:d.tips[i].missing)
            if (offset[l]<offset[r]) tip.missing.emplace_back(offset[l],offset[r]);
    }
    return out;
}

void check_local(const Tree& t,int n) {
    require(t.n==n && t.binary(),"invalid regional candidate");
    t.validate();
}

int shift(int u,int n) { return u<n ? u : u+4; }
int unshift(int u,int n) { return u<n ? u : u-4; }

// Local leaves keep their indices. Four virtual leaves precede the internal
// nodes and the last node is the centre of the exterior star. Inserting the
// edges in canonical order also makes the residual SPR traversal deterministic.
Tree forest(const Tree& t,const Canonical& c,std::vector<Edge>* edges=nullptr) {
    Tree f(t.n+4);
    f.adj.resize(t.size()+4);
    int star=f.node();
    for (int i=0;i<4;++i) f.link(star,t.n+i);
    std::vector<int> queue{c.root};
    for (std::size_t i=0;i<queue.size();++i) {
        int u=queue[i];
        for (int v:c.children[u]) {
            int a=shift(u,t.n),b=shift(v,t.n);
            f.link(a,b);
            if (edges) edges->emplace_back(a,b);
            if (!t.leaf(v)) queue.push_back(v);
        }
    }
    return f;
}

void connect(Tree& f,int joint,int x,Edge dest) {
    auto [a,b]=dest;
    f.cut(a,b);
    f.link(joint,a); f.link(joint,b); f.link(joint,x);
}

Edge suppress(Tree& f,int p) {
    require(f.adj[p].size()==2,"invalid regional SPR joint");
    int a=f.adj[p][0],b=f.adj[p][1];
    f.cut(p,a); f.cut(p,b); f.link(a,b);
    return {a,b};
}
} // namespace

struct RegionalGraft::Impl {
    const Tree& full;
    const Data& local;
    std::uint64_t version;
    int inside,outside,threads;
    std::vector<int> slots;
    Tree original;
    Edge original_edge;
    std::pair<Edge,Score> original_best;
    std::vector<std::pair<Score,Data>> batches;
    Score offset{},floor{};
    std::size_t patterns{};

    Impl(const Tree& t,const Data& d,int in,int out,const std::vector<int>& ids,
         const Data& region,const std::vector<int>& sites,Score before,int workers)
        :full(t),local(region),version(t.version),inside(in),outside(out),threads(workers),
         slots(ids),original(local.n()) {
        require(workers>0 && full.n==d.n() && ids.size()==local.samples.size() &&
                ids.size()>=4 && local.n()<d.n() && local.tips.size()==ids.size() &&
                sites.size()==local.sites.size(),"invalid regional dimensions");
        require(inside>=full.n && inside<full.size() && full.adj[inside].size()==3 &&
                std::count(full.adj[inside].begin(),full.adj[inside].end(),outside)==1,
                "invalid regional boundary");
        full.validate();
        extract(ids);
        auto ext=boundary(full,d,inside,outside,local,sites,threads);
        auto weights=multiplicities(local,ext);
        // Binary decomposition of multiplicities lets the bit-parallel scorer
        // evaluate each column at most log2(weight)+1 times, bounding the
        // number of data views even with many different multiplicities.
        unsigned bits=0;
        for (int w:weights) { bits|=unsigned(w); patterns+=w!=0; }
        for (unsigned bit=1;bits;bit<<=1) if (bits&bit) {
            batches.emplace_back(bit,compress(local,ext,weights,bit));
            bits^=bit;
        }
        // All omitted columns, including locally invariant and entirely
        // missing ones, contribute a constant for every internal topology.
        auto prior=scores(original);
        auto it=std::find_if(prior.begin(),prior.end(),
                             [&](const auto& e){return e.first==original_edge;});
        require(it!=prior.end(),"missing original regional edge");
        offset=before-it->second;
        original_best=*std::min_element(prior.begin(),prior.end(),
            [](const auto& a,const auto& b){return a.second<b.second;});
        original_best.second+=offset;
        // The tip states alone need k-1 substitutions. Add the score
        // of the exterior star and one obligatory extra change iff no
        // known local base is an exterior minimizer. The offset restores
        // the real exterior cost and all excluded columns exactly.
        floor=offset;
        for (int j=0;j<int(ext.size());++j) if (ext[j]) {
            unsigned observed=0;
            for (int a=0;a<4;++a) if (local.sites[j].counts[a]) observed|=1u<<a;
            floor+=std::popcount(observed)-1+!(observed&ext[j]);
            if (ext[j]!=15) floor+=std::popcount(unsigned(ext[j]))-1;
        }
        // Matched columns intersect the exterior minimizers, so the
        // extra step proven locally is not in the exterior offset.
        if (floor<before) {
            auto costs=detail::column_steps(original,local,threads,std::nullopt);
            floor+=Score(detail::conflicts(local,costs,&ext).extra());
        }
        require(floor<=original_best.second,"regional lower bound exceeds observed score");
    }

    void extract(const std::vector<int>& ids) {
        std::vector<int> local_id(full.size(),-1);
        for (int i=0;i<local.n();++i) {
            require(ids[i]>=0 && ids[i]<full.n && (!i || ids[i]>ids[i-1]),
                    "regional leaf mapping must be sorted and distinct");
            local_id[ids[i]]=i;
        }
        std::vector<Edge> queue{{inside,outside}};
        for (std::size_t i=0;i<queue.size();++i) {
            auto [u,p]=queue[i];
            require(full.adj[u].size()==3,"regional subtree is not binary");
            for (int v:full.adj[u]) if (v!=p) {
                if (full.leaf(v)) require(local_id[v]>=0,"wrong regional leaf set");
                else {
                    local_id[v]=original.node();
                    slots.push_back(v);
                    queue.emplace_back(v,u);
                }
                if (u!=inside) original.link(local_id[u],local_id[v]);
            }
        }
        int a=-1,b=-1;
        for (int v:full.adj[inside]) if (v!=outside) { a=b; b=local_id[v]; }
        original_edge=ordered(a,b);
        original.link(a,b);
        check_local(original,local.n());
    }

    std::vector<Score> values(const Tree& f,int x,int anchor,const std::vector<Edge>& edges) const {
        std::vector<Score> result(edges.size(),offset);
        for (auto& [weight,d]:batches) {
            auto scores=detail::attachment_scores(f,d,x,anchor,edges,threads);
            for (std::size_t i=0;i<scores.size();++i) result[i]+=weight*scores[i];
        }
        return result;
    }

    std::vector<std::pair<Edge,Score>> scores(const Tree& t) const {
        require(full.version==version,"stale regional scoring cache");
        check_local(t,local.n());
        Canonical c(t,local);
        std::vector<Edge> edges;
        auto f=forest(t,c,&edges);
        auto scores=values(f,f.size()-1,c.anchor,edges);
        std::vector<std::pair<Edge,Score>> result;
        for (std::size_t i=0;i<edges.size();++i) {
            auto [a,b]=edges[i];
            result.emplace_back(ordered(unshift(a,t.n),unshift(b,t.n)),scores[i]);
        }
        return result;
    }

    bool spr(Tree& t,Edge& attachment,int x,int parent,Score& current,SprStats& stats) const {
        require(full.version==version,"stale regional SPR cache");
        check_local(t,local.n());
        auto adjacent=[&](int u,int v) {
            return u>=0 && u<t.size() &&
                std::find(t.adj[u].begin(),t.adj[u].end(),v)!=t.adj[u].end();
        };
        require(adjacent(x,parent) && adjacent(attachment.first,attachment.second),
                "invalid regional SPR edge");
        if (t.leaf(parent)) return false;
        auto f=forest(t,Canonical(t,local));
        const int star=f.size()-1,joint=f.node();
        auto [a,b]=attachment;
        connect(f,joint,star,{shift(a,t.n),shift(b,t.n)});
        // Both directions are supported, even if x contains the entire fixed
        // exterior. If the cut coincides with the boundary, take the half at x.
        int tip=shift(x,t.n);
        int p=ordered(a,b)==ordered(x,parent) ? joint : shift(parent,t.n);
        f.cut(tip,p);
        auto orig=suppress(f,p);
        Orientation r(f,orig.first);
        int anchor=-1;
        std::vector<Edge> edges{orig};
        for (int u:r.order) {
            if (u<t.n && anchor<0) anchor=u;
            // No destinations within the star. Its stem is a real edge.
            if (u==orig.first || u==orig.second || (u>=t.n && u<f.n)) continue;
            edges.emplace_back(u,r.parent[u]);
        }
        require(anchor>=0,"missing residual regional SPR leaf");
        auto scores=values(f,tip,anchor,edges);
        require(scores.front()==current,"regional SPR starting score mismatch");
        // The original placement is a consistency check, not an attempted move.
        ++stats.prunes;
        auto count=Score(edges.size()-1);
        stats.attempted+=count; stats.legal+=count; stats.scored+=count;
        auto best=std::min_element(scores.begin(),scores.end());
        if (*best>=current) return false;
        connect(f,p,tip,edges[best-scores.begin()]);
        // A move onto the stem, or a cut at the boundary, may transfer the
        // attachment to another vertex. Reuse the free internal slot in t.
        int root=f.adj[star].back();
        require(root>=f.n,"missing regional SPR boundary");
        f.cut(root,star);
        auto [left,right]=suppress(f,root);
        auto local_id=[&](int u){return unshift(u==joint?root:u,t.n);};
        Tree candidate(t.n);
        candidate.adj.resize(t.size());
        candidate.version=t.version;
        for (int u=0;u<f.size();++u) if (u!=star && (u<t.n || u>=f.n))
            for (int v:f.adj[u]) if (u<v) candidate.link(local_id(u),local_id(v));
        check_local(candidate,local.n());
        auto next=ordered(local_id(left),local_id(right));
        t=std::move(candidate);
        attachment=next;
        current=*best;
        ++stats.accepted;
        return true;
    }

    Tree assemble(const Tree& t,Edge edge) const {
        require(full.version==version,"stale regional graft");
        check_local(t,local.n());
        std::vector<int> map(t.size(),-1);
        Tree result=full;
        int k=0;
        for (int u=0;u<t.size();++u) if (t.active(u)) {
            map[u]=slots.at(k++);
            result.adj[map[u]].clear();
        }
        result.adj[inside]={outside};
        bool found=false;
        for (int u=0;u<t.size();++u) for (int v:t.adj[u]) if (u<v) {
            if (Edge{u,v}==ordered(edge.first,edge.second)) {
                result.link(map[u],inside);
                result.link(map[v],inside);
                found=true;
            } else result.link(map[u],map[v]);
        }
        require(found,"regional attachment is not an edge");
        result.validate();
        return result;
    }
};

RegionalGraft::RegionalGraft(const Tree& t,const Data& d,int in,int out,
                             const std::vector<int>& ids,const Data& region,
                             const std::vector<int>& sites,Score baseline,int threads)
    :impl(std::make_unique<Impl>(t,d,in,out,ids,region,sites,baseline,threads)) {}
RegionalGraft::~RegionalGraft()=default;
RegionalGraft::RegionalGraft(RegionalGraft&&) noexcept=default;
RegionalGraft& RegionalGraft::operator=(RegionalGraft&&) noexcept=default;
const Tree& RegionalGraft::original() const { return impl->original; }
Edge RegionalGraft::original_edge() const { return impl->original_edge; }
std::size_t RegionalGraft::patterns() const { return impl->patterns; }
Score RegionalGraft::bound() const { return impl->floor; }
std::vector<std::pair<Edge,Score>> RegionalGraft::scores(const Tree& t) const {
    return impl->scores(t);
}
Score RegionalGraft::evaluate(const Tree& t,Edge& best) const {
    if (&t==&impl->original) {
        require(impl->full.version==impl->version,"stale regional scoring cache");
        best=impl->original_best.first;
        return impl->original_best.second;
    }
    auto values=impl->scores(t);
    auto it=std::min_element(values.begin(),values.end(),
                             [](const auto& a,const auto& b){return a.second<b.second;});
    best=it->first;
    return it->second;
}
Tree RegionalGraft::assemble(const Tree& t,Edge edge) const { return impl->assemble(t,edge); }
bool RegionalGraft::spr(Tree& t,Edge& edge,int x,int parent,Score& current,SprStats& stats) const {
    return impl->spr(t,edge,x,parent,current,stats);
}
} // namespace ml
