#include "mylineage/refinement.hpp"

#include <bit>
#include <atomic>
#include <future>
#include <limits>
#include <numeric>
#include <thread>

namespace ml {
static thread_local int worker_peak=1;
int workers_used() { return worker_peak; }
namespace {
using Word=std::uint64_t;
constexpr int width=64;
struct Mask { Word s[4]; };
constexpr Mask any{{~Word{},~Word{},~Word{},~Word{}}};
inline Word overlap(const Mask& a,const Mask& b) {
    return (a.s[0]&b.s[0]) | (a.s[1]&b.s[1]) | (a.s[2]&b.s[2]) | (a.s[3]&b.s[3]);
}
// A Fitch merge is the unit-cost Sankoff message: only minimizers and the
// minimum cost need to travel along an arc. All other parent states cost +1.
inline Mask join(const Mask& a,const Mask& b, Word& disjoint) {
    disjoint=~overlap(a,b);
    Mask out;
    for (int j=0;j<4;++j) out.s[j]=(a.s[j]&b.s[j])|((a.s[j]|b.s[j])&disjoint);
    return out;
}
inline Mask join(const Mask& a,const Mask& b) {
    Word ignored;
    return join(a,b,ignored);
}
inline int local(const Mask& a,const Mask& b,const Mask& c,const Mask& d) {
    Word x,y;
    const Mask ab=join(a,b,x), cd=join(c,d,y);
    return std::popcount(x)+std::popcount(y)+std::popcount(~overlap(ab,cd));
}
struct Votes {
    std::array<int,4> count{};
    void adjust(const Mask& m,int bit,int sign) {
        for (int j=0;j<4;++j) count[j]+=sign*int((m.s[j]>>bit)&1);
    }
    int best() const { return *std::max_element(count.begin(),count.end()); }
    unsigned winners(int max) const {
        unsigned m=0;
        for (int j=0;j<4;++j) m|=unsigned(count[j]==max)<<j;
        return m;
    }
    int write(Mask& m,int bit) const {
        int v=best();
        for (int j=0;j<4;++j) m.s[j]|=Word(count[j]==v)<<bit;
        return v;
    }
    int paired(const Votes& other) const {
        int p=best(), q=other.best();
        return int(!(winners(p)&other.winners(q)))-p-q; // common additive degree omitted
    }
};
struct Pattern {
    int extent{}, repeated{};
    explicit Pattern(const Site& site) {
        for (int n : site.counts) { extent+=n>0; repeated+=n>=2; }
    }
    int floor() const { return std::max(0,extent-1); }
};
struct Columns {
    std::vector<int> positions;
    // index[s] = number of selected columns strictly before original column s
    std::vector<int> index;
    Score offset{};
    explicit Columns(const Data& d,bool full,const std::vector<int>* only=nullptr) : index(d.sites.size()+1) {
        if (d.sites.size()>std::size_t(INT32_MAX)) throw Error(5,"too many sites");
        if (only) {
            positions=*only;
            for (int i:positions) ++index.at(i+1);
            std::partial_sum(index.begin(),index.end(),index.begin());
            return;
        }
        for (int s=0;s<int(d.sites.size());++s) {
            Pattern p(d.sites[s]);
            // At most one repeated known state: assign it to all internal
            // vertices. Every other observed state then costs exactly one.
            if (full && p.repeated<=1) offset+=p.floor();
            else if (p.extent>=2) positions.push_back(s);
            index[s+1]=int(positions.size());
        }
    }
};
struct Rooted : Orientation {
    std::vector<std::vector<int>> children;
    Rooted(const Tree& t,int root) : Orientation(t,root), children(t.size()) {
        for (int u : order) if (parent[u]>=0) children[parent[u]].push_back(u);
    }
};
constexpr std::size_t event_limit=1u<<20;
struct Partial {
    std::vector<Edge> events;
    Score sum{};
    std::vector<Score> delta;
    explicit Partial(std::size_t n):delta(n) {}
    void add(const Partial& rhs) {
        sum+=rhs.sum;
        events.insert(events.end(),rhs.events.begin(),rhs.events.begin()+
                      std::min(rhs.events.size(),event_limit-events.size()));
        for (std::size_t i=0;i<delta.size();++i) delta[i]+=rhs.delta[i];
    }
};

struct Block {
    int first{};
    const Columns* columns{};
    const Data* data{};
    const Tree& t;
    int stride;
    std::vector<Mask> down_mem, up_mem;
    Mask* down(int v) { return down_mem.data()+std::size_t(v)*stride; }
    Mask* up(int v) { return up_mem.data()+std::size_t(v)*stride; }
    Mask* incoming(const Rooted& r,int u,int from) {
        return from==r.parent[u] ? up(u) : down(from);
    }
    Block(const Tree& tree,int stride,bool both)
        :t(tree),stride(stride),down_mem(std::size_t(t.size())*stride),
         up_mem(both ? down_mem.size() : 0) {}

    // Build only this slab of the alignment directly from the sparse observations.
    void tips(const Data& d,const Columns& c,int begin,int words) {
        first=begin; columns=&c; data=&d;
        std::vector<Mask> consensus(words,any);
        int end=std::min<std::int64_t>(c.positions.size(),Score(begin)+Score(words)*width);
        for (int i=begin;i<end;++i) {
            Base ref=d.sites[c.positions[i]].ref;
            for (int j=0;j<4;++j) if (j!=ref)
                consensus[(i-begin)/width].s[j]&=~(Word(1)<<(i%width));
        }
        int first=c.positions[begin], last=c.positions[end-1];
        for (int v=0; v<d.n(); ++v) if (t.active(v) || !up_mem.empty()) {
            Mask* row=down(v);
            std::copy_n(consensus.data(),words,row);
            const auto& m=d.tips[v].mutations;
            auto cur=std::lower_bound(m.begin(),m.end(),first,
                [](auto& a,int pos){return a.first<pos;});
            for (;cur!=m.end() && cur->first<=last; ++cur) {
                auto [s,b]=*cur;
                if (c.index[s+1]==c.index[s]) continue;
                int i=c.index[s]-begin;
                Word bit=Word(1)<<(i%width);
                row[i/width].s[d.sites[s].ref]&=~bit;
                row[i/width].s[b]|=bit;
            }
            const auto& missing=d.tips[v].missing;
            auto it=std::lower_bound(missing.begin(),missing.end(),first,
                [](const Edge& a,int pos){return a.second<=pos;});
            for (;it!=missing.end() && it->first<=last; ++it) {
                int a=std::max(begin,c.index[it->first])-begin;
                int z=std::min(end,c.index[it->second])-begin;
                while (a<z) {
                    int len=std::min(width-a%width,z-a);
                    Word bits=(~Word{}>>(width-len))<<(a%width);
                    for (auto& val : row[a/width].s) val|=bits;
                    a+=len;
                }
            }
        }
    }
    template<bool collect=false>
    Score postorder(const Rooted& r,int words,std::vector<int>* per_column=nullptr) {
        auto changes=[&](int word,Word set) {
            while (set) {
                auto col=columns->positions.at(first+word*width+std::countr_zero(set));
                ++(*per_column)[col];
                set&=set-1;
            }
        };
        Score total=0;
        for (auto it=r.order.rbegin();it!=r.order.rend();++it) {
            int v=*it;
            if (t.leaf(v)) continue;
            auto& ch=r.children[v];
            Mask* out=down(v);
            if (ch.size()==2) {
                auto a=down(ch[0]), b=down(ch[1]);
                for (int i=0;i<words;++i) {
                    Word cost;
                    out[i]=join(a[i],b[i],cost);
                    total+=std::popcount(cost);
                    if constexpr (collect) changes(i,cost);
                }
            } else {
                for (int i=0;i<words;++i) {
                    out[i]={};
                    for (int bit=0;bit<width;++bit) {
                        Votes votes;
                        for (int x : ch) votes.adjust(down(x)[i],bit,1);
                        int step=int(ch.size())-votes.write(out[i],bit);
                        total+=step;
                        if constexpr (collect) if (step)
                            (*per_column)[columns->positions.at(first+i*width+bit)]+=step;
                    }
                }
            }
        }
        int root=r.order.front();
        if (t.leaf(root) && !r.children[root].empty()) {
            int child=r.children[root][0];
            for (int i=0;i<words;++i) {
                auto cost=~overlap(down(root)[i],down(child)[i]);
                total+=std::popcount(cost);
                if constexpr (collect) changes(i,cost);
            }
        }
        return total;
    }
    void preorder(const Rooted& r,int words) {
        int root=r.order.front(), child=r.children[root][0];
        std::copy_n(down(root),words,up(child));
        for (int u : r.order) if (!t.leaf(u)) {
            auto& ch=r.children[u];
            if (ch.size()==2) {
                auto a=down(ch[0]), b=down(ch[1]), p=up(u);
                auto x=up(ch[0]), y=up(ch[1]);
                for (int i=0;i<words;++i) {
                    x[i]=join(b[i],p[i]); y[i]=join(a[i],p[i]);
                }
            } else {
                for (int x : ch) std::fill_n(up(x),words,Mask{});
                for (int i=0;i<words;++i) for (int bit=0;bit<width;++bit) {
                    Votes votes;
                    votes.adjust(up(u)[i],bit,1);
                    for (int x : ch) votes.adjust(down(x)[i],bit,1);
                    for (int x : ch) {
                        auto minus=votes;
                        minus.adjust(down(x)[i],bit,-1);
                        minus.write(up(x)[i],bit);
                    }
                }
            }
        }
    }
    void alternatives(const Rooted& r,const std::vector<Evidence>& edges,int words,Partial& out) {
        std::size_t idx=0;
        for (const auto& e : edges) {
            int u=e.u, v=e.v;
            if (t.adj[u].size()==3 && t.adj[v].size()==3) {
                Mask *a=up(u), *b=down(e.alternatives[0].x),
                     *c=down(e.alternatives[0].y), *d=down(e.alternatives[1].y);
                Score d1=0,d2=0;
                for (int i=0;i<words;++i) {
                    int base=local(a[i],b[i],c[i],d[i]);
                    d1+=local(a[i],c[i],b[i],d[i])-base;
                    d2+=local(a[i],d[i],b[i],c[i])-base;
                }
                out.delta[idx++]+=d1; out.delta[idx++]+=d2;
            } else {
                for (int i=0;i<words;++i) for (int bit=0;bit<width;++bit) {
                    Votes a,b;
                    for (int w:t.adj[u]) if (w!=v) a.adjust(incoming(r,u,w)[i],bit,1);
                    for (int w:t.adj[v]) if (w!=u) b.adjust(down(w)[i],bit,1);
                    int current=a.paired(b);
                    std::size_t j=idx;
                    for (const auto& alt:e.alternatives) {
                        auto p=a,q=b;
                        auto x=incoming(r,u,alt.x)[i], y=down(alt.y)[i];
                        p.adjust(x,bit,-1); p.adjust(y,bit,1);
                        q.adjust(y,bit,-1); q.adjust(x,bit,1);
                        out.delta[j++]+=p.paired(q)-current;
                    }
                }
                idx+=e.alternatives.size();
            }
        }
    }
};

// Choose one minimum-cost reconstruction. For a tied internal state retain
// the parent if possible, otherwise choose the first minimizer A,C,G,T.
// The anchor tip may itself be missing and then follows its neighbour.
Mask choose(Mask opt,const Mask& parent) {
    Word match=overlap(opt,parent),free=~match;
    for (int j=0;j<4;++j) {
        Word bit=opt.s[j]&free;
        opt.s[j]=(parent.s[j]&match)|bit;
        free&=~bit;
    }
    return opt;
}
void trace(Block& b,const Rooted& r,int words,Partial& part,bool record,bool bounds) {
    const int root=r.order.front(),child=r.children[root][0];
    auto size=b.t.size();
    std::array<Word,64> redundant{};
    for (int j=0;j<words;++j) {
        auto start=choose(b.down(child)[j],Mask{});
        b.down(root)[j]=choose(b.down(root)[j],start);
        Word once=0,twice=0,thrice=0,four=0;
        for (int u:r.order) if(u!=root) {
            const auto& parent=b.down(r.parent[u])[j];
            auto& here=b.down(u)[j];
            // Removing the edge cannot save a step when both detached
            // component minima admit the same state. A site already at its
            // lower bound cannot improve either, even after reattachment.
            if (bounds) b.up(u)[j].s[1]=~overlap(here,b.up(u)[j]);
            here=choose(here,parent);
            Word change=~overlap(here,parent);
            b.up(u)[j].s[0]=change;
            four|=thrice&change; thrice|=twice&change;
            twice|=once&change; once|=change;
        }
        // A site with k observed bases needs at least k-1 changes.
        Word extra=four;
        for(int k=0;k<width;++k) {
            auto i=std::size_t(b.first)+j*width+k;
            if(i>=b.columns->positions.size())break;
            auto floor=Pattern(b.data->sites[b.columns->positions[i]]).floor();
            extra|=(floor==1?twice:floor==2?thrice:four)&(Word(1)<<k);
        }
        redundant[j]=extra;
    }
    for (int j=0;j<words;++j) for (int u:r.order) if (u!=root) {
        Word change=b.up(u)[j].s[0];
        part.delta[u]+=std::popcount(change&redundant[j]);
        part.delta[u+size]+=std::popcount(change);
        if (bounds) part.delta[u+2*size]+=std::popcount(b.up(u)[j].s[1]&redundant[j]);
        if(record)while(change && part.events.size()<event_limit) {
            auto i=std::size_t(b.first)+j*width+std::countr_zero(change);
            part.events.emplace_back(u,b.columns->positions.at(i));
            change&=change-1;
        }
    }
}

// Blocks never share writable state. The deterministic reduction is exact:
// n and site count fit signed 32-bit indices, so even (n-1)*sites fits int64.
template<class F>
Partial evaluate(const Tree& t,const Data& d,bool full,int threads,std::size_t n,bool both,F f,
                 Progress* progress=nullptr,int pass=0,const std::vector<int>* only=nullptr) {
    if (t.n!=d.n() || d.tips.size()!=d.samples.size()) throw Error(4,"score dimension mismatch");
    Columns c(d,full,only);
    Partial total(n);
    total.sum=c.offset;
    if (c.positions.empty()) return total;
    std::atomic<std::size_t> completed{0};
    if (progress) progress->begin(Phase::scan,c.positions.size(),pass);
    const int words=int((c.positions.size()+width-1)/width);
    const auto bytes=sizeof(Mask)*t.size()*(both?2:1);
    constexpr std::size_t budget=256*1024*1024;
    int workers=std::min({threads,words,32,int(std::max<std::size_t>(1,budget/bytes))});
    worker_peak=std::max(worker_peak,workers);
    int stride=std::clamp<int>(budget/bytes/workers,1,std::min(64,words));
    auto run=[&](int id) {
        int first=int(Score(words)*id/workers), limit=int(Score(words)*(id+1)/workers);
        Block b(t,std::min(stride,limit-first),both);
        Partial part(n);
        for (int word=first; word<limit; word+=stride) {
            int len=std::min(stride,limit-word);
            b.tips(d,c,word*width,len);
            f(b,len,part);
            if (progress) {
                // Count actual sites, never the padding at the end of a word.
                auto sites=std::min<std::size_t>(len*width,c.positions.size()-word*width);
                auto count=completed.fetch_add(sites,std::memory_order_relaxed)+sites;
                if (id==0) progress->update(count);
            }
        }
        return part;
    };
    std::vector<std::future<Partial>> jobs;
    for (int i=1;i<workers;++i) jobs.push_back(std::async(std::launch::async,run,i));
    total.add(run(0));
    for (auto& job:jobs) {
        total.add(job.get());
        if (progress) progress->update(completed.load(std::memory_order_relaxed));
    }
    return total;
}
} // namespace

Score lower_bound(const Data& d) {
    Score s=0;
    for (auto& col:d.sites) s+=Pattern(col).floor();
    return s;
}
Score constant_offset(const Data& d) { return Columns(d,true).offset; }
Score score(const Tree& t,const Data& d,int threads) {
    int n=t.validate(false), a=0;
    while (!t.active(a)) ++a;
    Rooted r(t,a);
    return evaluate(t,d,n==d.n(),threads,0,false,[&](Block& b,int len,Partial& p) {
        p.sum+=b.postorder(r,len);
    }).sum;
}
namespace detail {
std::vector<int> column_steps(const Tree& t,const Data& d,int threads,Score expected) {
    std::vector<int> counts(d.sites.size());
    for (std::size_t j=0;j<d.sites.size();++j) {
        Pattern p(d.sites[j]);
        if (p.repeated<=1) counts[j]=p.floor();
    }
    Rooted r(t,0);
    // Workers own disjoint sets of input columns, including on the
    // irregular last word. Collisions of VCF coordinates are not merged.
    auto raw=evaluate(t,d,true,threads,0,false,[&](Block& b,int len,Partial& p){
        p.sum+=b.postorder<true>(r,len,&counts);
    }).sum;
    if (raw!=expected || std::accumulate(counts.begin(),counts.end(),Score{})!=raw)
        throw Error(4,"site-wise evidence does not sum to the full score");
    return counts;
}
std::vector<Base> exterior_masks(const Tree& full,const Data& d,int inside,int outside,
                                 const std::vector<int>& sites,int threads) {
    std::vector<Base> masks(sites.size());
    if (sites.empty()) return masks;
    Tree components=full;
    components.cut(inside,outside);
    Rooted r(components,outside);
    // Keep the original active tips even for a singleton exterior component.
    evaluate(full,d,false,threads,0,false,[&](Block& b,int len,Partial&) {
        b.postorder(r,len);
        auto root=b.down(outside);
        const auto end=std::min<Score>(len*width,Score(sites.size())-b.first);
        for (int i=0;i<end;++i) {
            unsigned mask=0;
            for (int j=0;j<4;++j) mask|=((root[i/width].s[j]>>(i%width))&1)<<j;
            masks[b.first+i]=Base(mask);
        }
    },nullptr,0,&sites);
    return masks;
}
Signals characterize(const Tree& t,const Data& d,int anchor,int threads,bool events,Score expected,bool bounds) {
    Rooted r(t,anchor);
    auto p=evaluate(t,d,true,threads,(bounds?3:2)*std::size_t(t.size()),true,[&](Block& b,int len,Partial& a) {
        a.sum+=b.postorder(r,len);
        if (bounds) b.preorder(r,len);
        trace(b,r,len,a,events,bounds);
    });
    if (p.sum!=expected ||
        std::accumulate(p.delta.begin()+t.size(),p.delta.begin()+2*t.size(),constant_offset(d))!=expected)
        throw Error(4,"ancestral reconstruction score mismatch");
    Signals result;
    result.repeats.assign(p.delta.begin(),p.delta.begin()+t.size());
    result.changes.assign(p.delta.begin()+t.size(),p.delta.begin()+2*t.size());
    if (bounds) result.potential.assign(p.delta.begin()+2*t.size(),p.delta.end());
    result.truncated=events && expected-constant_offset(d)>Score(p.events.size());
    result.events=std::move(p.events);
    return result;
}
Score score_alternatives(const Tree& t,const Data& d,int anchor,
                         std::vector<Evidence>& edges,int threads,Progress* progress,int pass) {
    Rooted r(t,anchor);
    std::size_t n=0;
    for (const auto& e:edges) n+=e.alternatives.size();
    auto result=evaluate(t,d,true,threads,n,true,[&](Block& b,int len,Partial& p){
        p.sum+=b.postorder(r,len);
        b.preorder(r,len);
        b.alternatives(r,edges,len,p);
    },progress,pass);
    std::size_t i=0;
    for (auto& e:edges) for (auto& alt:e.alternatives) alt.delta=result.delta[i++];
    return result.sum;
}
std::vector<Score> attachment_scores(const Tree& forest,const Data& d,int x,int anchor,
                                    const std::vector<Edge>& edges,int threads,
                                    const std::vector<int>* columns) {
    Rooted detached(forest,x), residual(forest,anchor);
    if (detached.parent[anchor]!=-2 || residual.children[anchor].size()!=1)
        throw Error(4,"invalid pruned components");
    bool full=true;
    for (int i=0;i<forest.n;++i) if (i!=x && !forest.active(i)) {full=false; break;}
    auto result=evaluate(forest,d,full,threads,edges.size(),true,[&](Block& b,int len,Partial& p){
        p.sum+=b.postorder(detached,len)+b.postorder(residual,len);
        b.preorder(residual,len);
        auto tip=b.down(x);
        for (std::size_t j=0;j<edges.size();++j) {
            auto [u,v]=edges[j];
            if (residual.parent[u]!=v) std::swap(u,v);
            if (residual.parent[u]!=v) throw Error(4,"destination outside residual component");
            auto a=b.down(u), c=b.up(u);
            // Subdividing an edge is free. Its optimal states form join(a,c).
            // The sole extra cost is a possible mismatch with the pruned root.
            for (int i=0;i<len;++i)
                p.delta[j]+=std::popcount(~overlap(join(a[i],c[i]),tip[i]));
        }
    },nullptr,0,columns);
    for (auto& v:result.delta) v+=result.sum;
    return result.delta;
}
} // namespace detail
} // namespace ml
