#include "mylineage/refinement.hpp"
#include "neighborhood.hpp"
#include "tbr.hpp"
#include "evidence.hpp"

#include <bit>
#include <atomic>
#include <future>
#include <limits>
#include <memory>
#include <numeric>
#include <thread>
#include <type_traits>

namespace ml {
static thread_local int worker_peak=1;
int workers_used() { return worker_peak; }
namespace {
using Word=std::uint64_t;
constexpr int width=64;
template<int N> struct StateMask { Word s[N]; };
using Mask=StateMask<4>;
template<int N> inline Word overlap(const StateMask<N>& a,const StateMask<N>& b) {
    Word same=0;
    for (int j=0;j<N;++j) same|=a.s[j]&b.s[j];
    return same;
}
// A Fitch merge is the unit-cost Sankoff message: only minimizers and the
// minimum cost need to travel along an arc. All other parent states cost +1.
template<int N> inline StateMask<N> join(const StateMask<N>& a,const StateMask<N>& b, Word& disjoint) {
    disjoint=~overlap(a,b);
    StateMask<N> out;
    for (int j=0;j<N;++j) {
        auto common=a.s[j]&b.s[j];
        if constexpr (N==2) out.s[j]=common|disjoint;
        else out.s[j]=common|((a.s[j]|b.s[j])&disjoint);
    }
    return out;
}
template<int N> inline StateMask<N> join(const StateMask<N>& a,const StateMask<N>& b) {
    Word ignored;
    return join(a,b,ignored);
}
// A state shared by at least three components gives the same local
// cost on all resolutions. Otherwise the only one-step resolution(s)
// are the perfect matchings of intersecting mask pairs. All remaining
// resolutions tie (two steps, or three when every pair is disjoint).
template<int N> inline Word informative(const StateMask<N>& a,const StateMask<N>& b,const StateMask<N>& c,const StateMask<N>& d) {
    Word triple=0;
    for (int k=0;k<N;++k) {
        auto x=a.s[k],y=b.s[k],z=c.s[k],w=d.s[k];
        triple|=(x&y&(z|w)) | (z&w&(x|y));
    }
    return ~triple;
}
template<int N> struct Ballot {
    std::array<int,N> count{};
    void adjust(const StateMask<N>& m,int bit,int sign) {
        for (int j=0;j<N;++j) count[j]+=sign*int((m.s[j]>>bit)&1);
    }
    int best() const { return *std::max_element(count.begin(),count.end()); }
    unsigned winners(int max) const {
        unsigned m=0;
        for (int j=0;j<N;++j) m|=unsigned(count[j]==max)<<j;
        return m;
    }
    int write(StateMask<N>& m,int bit) const {
        int v=best();
        for (int j=0;j<N;++j) m.s[j]|=Word(count[j]==v)<<bit;
        return v;
    }
    int paired(const Ballot& other) const {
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
    std::size_t binary{};
    static bool biallelic(const Site& s) {
        return s.ref<4 && s.counts[s.ref] && Pattern(s).extent<=2;
    }
    Columns()=default;
    void reindex() {
        std::fill(index.begin(),index.end(),0);
        for (int i:positions) ++index.at(i+1);
        std::partial_sum(index.begin(),index.end(),index.begin());
    }
    Columns extract_binary(const Data& d) {
        Columns out;
        out.index.resize(index.size());
        out.positions.reserve(binary);
        std::size_t next=0;
        for (int j:positions) {
            if (biallelic(d.sites[j])) out.positions.push_back(j);
            else positions[next++]=j;
        }
        positions.resize(next);
        reindex();
        out.reindex();
        return out;
    }
    std::vector<int> positions;
    // index[s] = number of selected columns strictly before original column s
    std::vector<int> index;
    Score offset{};
    explicit Columns(const Data& d,bool full,const std::vector<int>* only=nullptr) : index(d.sites.size()+1) {
        if (d.sites.size()>std::size_t(INT32_MAX)) throw Error(5,"too many sites");
        if (only) {
            positions=*only;
            reindex();
            for (int i:positions) binary+=biallelic(d.sites[i]);
            return;
        }
        for (int s=0;s<int(d.sites.size());++s) {
            Pattern p(d.sites[s]);
            // At most one repeated known state: assign it to all internal
            // vertices. Every other observed state then costs exactly one.
            if (full && p.repeated<=1) offset+=p.floor();
            else if (p.extent>=2) {
                positions.push_back(s);
                auto ref=d.sites[s].ref;
                binary+=p.extent==2 && ref<4 && d.sites[s].counts[ref];
            }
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
    Score sum{},recorded{};
    std::vector<Score> delta;
    explicit Partial(std::size_t n):delta(n) {}
    void add(const Partial& rhs) {
        sum+=rhs.sum;
        recorded+=rhs.recorded;
        events.insert(events.end(),rhs.events.begin(),rhs.events.begin()+
                      std::min(rhs.events.size(),event_limit-events.size()));
        for (std::size_t i=0;i<delta.size();++i) delta[i]+=rhs.delta[i];
    }
};

template<int N>
struct Block {
    using Mask=StateMask<N>;
    using Votes=Ballot<N>;
    int first{};
    const Columns* columns{};
    const Data* data{};
    const Tree& t;
    int stride;
    // Every used cell is initialized by tips/postorder or preorder.
    // Avoid touching hundreds of MiB twice on each scoring pass.
    std::unique_ptr<Mask[]> down_mem, up_mem;
    Mask* down(int v) { return down_mem.get()+std::size_t(v)*stride; }
    Mask* up(int v) { return up_mem.get()+std::size_t(v)*stride; }
    Mask* incoming(const Rooted& r,int u,int from) {
        return from==r.parent[u] ? up(u) : down(from);
    }
    Block(const Tree& tree,int stride,bool both)
        :t(tree),stride(stride),
         down_mem(std::make_unique_for_overwrite<Mask[]>(std::size_t(t.size())*stride)),
         up_mem(both?std::make_unique_for_overwrite<Mask[]>(std::size_t(t.size())*stride):nullptr) {}
    int bits(int i) const {
        return int(std::min<Score>(width,Score(columns->positions.size())-first-Score(width)*i));
    }

    // Build only this slab of the alignment directly from the sparse observations.
    void tips(const Data& d,const Columns& c,int begin,int words) {
        first=begin; columns=&c; data=&d;
        Mask any;
        for (auto& m:any.s) m=~Word{};
        std::vector<Mask> consensus(words,any);
        int end=std::min<std::int64_t>(c.positions.size(),Score(begin)+Score(words)*width);
        for (int i=begin;i<end;++i) {
            Base ref=N==2?0:d.sites[c.positions[i]].ref;
            for (int j=0;j<N;++j) if (j!=ref)
                consensus[(i-begin)/width].s[j]&=~(Word(1)<<(i%width));
        }
        int first=c.positions[begin], last=c.positions[end-1];
        for (int v=0; v<d.n(); ++v) if (t.active(v) || up_mem) {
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
                row[i/width].s[N==2?0:d.sites[s].ref]&=~bit;
                row[i/width].s[N==2?1:b]|=bit;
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
        std::vector<Base> masks;
        for (const auto& e : edges) {
            if (e.alternatives.empty()) continue; // scored in polytomy batches
            int u=e.u, v=e.v;
            if (t.adj[u].size()==3 && t.adj[v].size()==3) {
                Mask *a=up(u), *b=down(e.alternatives[0].x),
                     *c=down(e.alternatives[0].y), *d=down(e.alternatives[1].y);
                Score current=0,first=0,second=0;
                for (int i=0;i<words;++i) {
                    Word use=informative(a[i],b[i],c[i],d[i]);
                    if (!use) continue;
                    current+=std::popcount(use&overlap(a[i],b[i])&overlap(c[i],d[i]));
                    first+=std::popcount(use&overlap(a[i],c[i])&overlap(b[i],d[i]));
                    second+=std::popcount(use&overlap(a[i],d[i])&overlap(b[i],c[i]));
                }
                out.delta[idx++]+=current-first; out.delta[idx++]+=current-second;
            } else {
                // At one site a neighbor contributes one of only 15
                // masks. Cache each distinct swap of votes, independent of
                // the number of arms sharing it. Ignore word padding.
                if (masks.empty()) masks.resize(t.size());
                for (int i=0;i<words;++i) for (int bit=0;bit<bits(i);++bit) {
                    Votes a,b;
                    auto record=[&](int w,const Mask& state,Votes& votes) {
                        votes.adjust(state,bit,1);
                        unsigned value=0;
                        for (int j=0;j<N;++j) value|=((state.s[j]>>bit)&1)<<j;
                        masks[w]=Base(value);
                    };
                    for (int w:t.adj[u]) if (w!=v) record(w,incoming(r,u,w)[i],a);
                    for (int w:t.adj[v]) if (w!=u) record(w,down(w)[i],b);
                    int current=a.paired(b);
                    std::array<std::int8_t,256> table;
                    table.fill(127);
                    std::size_t j=idx;
                    for (const auto& alt:e.alternatives) {
                        auto x=masks[alt.x], y=masks[alt.y];
                        auto& delta=table[(x<<4)|y];
                        if (delta==127) {
                            auto p=a,q=b;
                            for (int k=0;k<N;++k) {
                                int move=((y>>k)&1)-((x>>k)&1);
                                p.count[k]+=move;
                                q.count[k]-=move;
                            }
                            delta=std::int8_t(p.paired(q)-current);
                        }
                        out.delta[j++]+=delta;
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
void trace(Block<4>& b,const Rooted& r,int words,Partial& part,detail::SignalOptions request) {
    const int root=r.order.front(),child=r.children[root][0];
    auto size=b.t.size();
    std::array<Word,64> once{},twice{},thrice{},four{},redundant{},possible{};
    for (int j=0;j<words;++j) {
        auto start=choose(b.down(child)[j],Mask{});
        b.down(root)[j]=choose(b.down(root)[j],start);
    }
    // Visit each vertex's consecutive words together. The old up vector
    // can be overwritten once its directed pruning bound is known.
    for (int u:r.order) if (u!=root) {
        auto parent=b.down(r.parent[u]),here=b.down(u),up=b.up(u);
        for (int j=0;j<words;++j) {
            if (request.bounds) up[j].s[1]=~overlap(here[j],up[j]);
            here[j]=choose(here[j],parent[j]);
            Word change=~overlap(here[j],parent[j]);
            up[j].s[0]=change;
            four[j]|=thrice[j]&change; thrice[j]|=twice[j]&change;
            twice[j]|=once[j]&change; once[j]|=change;
        }
    }
    for (int j=0;j<words;++j) {
        // A site with k observed bases needs at least k-1 changes. A group
        // already attaining its joint lower bound cannot give a net gain.
        Word extra=four[j],settled=0;
        for (int k=0;k<width;++k) {
            auto i=std::size_t(b.first)+j*width+k;
            if (i>=b.columns->positions.size()) break;
            int site=b.columns->positions[i];
            auto floor=Pattern(b.data->sites[site]).floor();
            extra|=(floor==1?twice[j]:floor==2?thrice[j]:four[j])&(Word(1)<<k);
            if (request.settled && request.settled->at(site)) settled|=Word(1)<<k;
        }
        redundant[j]=extra;
        possible[j]=extra&~settled;
    }
    // Record in original column-block order, independent of thread count.
    for (int j=0;j<words;++j) for (int u:r.order) if (u!=root) {
        Word change=b.up(u)[j].s[0];
        part.delta[u]+=std::popcount(change&redundant[j]);
        part.delta[u+size]+=std::popcount(change);
        if (request.bounds) part.delta[u+2*size]+=std::popcount(b.up(u)[j].s[1]&possible[j]);
        if (!request.events) continue;
        if (request.recurrent_only) change&=redundant[j];
        part.recorded+=std::popcount(change);
        while (change && part.events.size()<event_limit) {
            auto i=std::size_t(b.first)+j*width+std::countr_zero(change);
            part.events.emplace_back(u,b.columns->positions.at(i));
            change&=change-1;
        }
    }
}

// Blocks never share writable state. The deterministic reduction is exact:
// n and site count fit signed 32-bit indices, so even (n-1)*sites fits int64.
template<bool compact=false,class F>
Partial evaluate(const Tree& t,const Data& d,bool full,int threads,std::size_t n,bool both,F f,
                 Progress* progress=nullptr,int pass=0,const std::vector<int>* only=nullptr,bool scan=false) {
    if (t.n!=d.n() || d.tips.size()!=d.samples.size()) throw Error(4,"score dimension mismatch");
    Columns c(d,full,only);
    Partial total(n);
    total.sum=c.offset;
    if (c.positions.empty()) return total;
    std::atomic<std::size_t> completed{0};
    if (progress) progress->begin(Phase::scan,c.positions.size(),pass);
    auto process=[&]<int states>(const Columns& cols) {
        const int words=int((cols.positions.size()+width-1)/width);
        const auto bytes=sizeof(StateMask<states>)*t.size()*(both?2:1);
        constexpr std::size_t budget=256*1024*1024;
        int workers=std::min({threads,words,32,int(std::max<std::size_t>(1,budget/bytes))});
        // A single pair of high-degree vertices can contribute millions
        // of swaps. Keep an independent limit on replicated delta vectors.
        if (n) workers=std::min(workers,int(std::max<std::size_t>(1,budget/2/sizeof(Score)/n)));
        // Small internal panels are quicker without starting a thread per
        // word. A user-visible NNI scan keeps the requested parallelism.
        if (!scan) workers=int(std::min<Score>(workers,1+Score(words)*t.size()/16384));
        worker_peak=std::max(worker_peak,workers);
        int stride=std::clamp<int>(budget/bytes/workers,1,std::min(64,words));
        auto run=[&](int id) {
            int first=int(Score(words)*id/workers), limit=int(Score(words)*(id+1)/workers);
            Block<states> b(t,std::min(stride,limit-first),both);
            Partial part=id?Partial(n):std::move(total);
            for (int word=first; word<limit; word+=stride) {
                int len=std::min(stride,limit-word);
                b.tips(d,cols,word*width,len);
                f(b,len,part);
                if (progress) {
                    auto sites=std::min<std::size_t>(len*width,cols.positions.size()-word*width);
                    auto count=completed.fetch_add(sites,std::memory_order_relaxed)+sites;
                    if (id==0) progress->update(count);
                }
            }
            return part;
        };
        std::vector<std::future<Partial>> jobs;
        for (int i=1;i<workers;++i) jobs.push_back(std::async(std::launch::async,run,i));
        total=run(0);
        for (auto& job:jobs) {
            total.add(job.get());
            if (progress) progress->update(completed.load(std::memory_order_relaxed));
        }
    };
    if constexpr (compact) {
        // Only costs and differences are requested. The names of the two
        // bases at a binary site are immaterial, even if calls are missing.
        // Keep the full alphabet when actual ancestral states are needed.
        if (c.binary==c.positions.size()) {
            process.template operator()<2>(c);
            return total;
        }
        if (c.binary>=256 && c.binary>c.positions.size()/2) {
            auto binary=c.extract_binary(d);
            process.template operator()<2>(binary);
        }
    }
    process.template operator()<4>(c);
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
    return evaluate<true>(t,d,n==d.n(),threads,0,false,[&](auto& b,int len,Partial& p) {
        p.sum+=b.postorder(r,len);
    }).sum;
}
namespace detail {
// Stream one slab at a time. Non-informative columns cannot change an
// NNI score or exceed the site floor. Padding is unknown in all tips.
AuditCounts trace_columns(const Tree& t,const Data& d,const Scan& scan,const VoteSink& emit,
                           const std::function<void(int,int)>& terminal) {
    AuditCounts result;
    result.steps.resize(d.sites.size());
    result.terminal_repeats.resize(t.n);
    for (std::size_t j=0;j<d.sites.size();++j) {
        Pattern pat(d.sites[j]);
        if (pat.repeated<=1) result.steps[j]=pat.floor();
    }
    Rooted r(t,Canonical(t,d).anchor);
    auto raw=evaluate<true>(t,d,true,1,0,true,[&](auto& b,int len,Partial& p){
        p.sum+=b.template postorder<true>(r,len,&result.steps);
        b.preorder(r,len);
        auto column=[&](int j,int bit){return b.columns->positions.at(b.first+j*width+bit);};
        for (int j=0;j<len;++j) {
            Word recurrent=0;
            for (int bit=0;bit<b.bits(j);++bit) {
                int s=column(j,bit);
                if (result.steps[s]>Pattern(d.sites[s]).floor()) recurrent|=Word(1)<<bit;
            }
            if (!recurrent) continue;
            // Disjoint optimal states: masking this call lowers the score by one.
            for (int x=0;x<t.n;++x) {
                auto other=x==r.order.front()?b.down(r.children[x][0]):b.up(x);
                Word mask=recurrent&~overlap(b.down(x)[j],other[j]);
                result.terminal_repeats[x]+=std::popcount(mask);
                if (terminal) for (;mask;mask&=mask-1) terminal(x,column(j,std::countr_zero(mask)));
            }
        }
        for (int k=0;k<int(scan.edges.size());++k) {
            const auto& e=scan.edges[k];
            if (t.adj[e.u].size()!=3 || t.adj[e.v].size()!=3) continue;
            auto a=b.up(e.u), x=b.down(e.alternatives.at(0).x);
            auto y=b.down(e.alternatives.at(0).y), z=b.down(e.alternatives.at(1).y);
            for (int j=0;j<len;++j) {
                Word use=informative(a[j],x[j],y[j],z[j]);
                if (!use) continue;
                Word cur=use&overlap(a[j],x[j])&overlap(y[j],z[j]);
                Word one=use&overlap(a[j],y[j])&overlap(x[j],z[j]);
                Word two=use&overlap(a[j],z[j])&overlap(x[j],y[j]);
                for (Word diff=(cur^one)|(cur^two);diff;diff&=diff-1) {
                    int bit=std::countr_zero(diff);
                    Word m=Word(1)<<bit;
                    emit(k,column(j,bit),int(bool(cur&m))-int(bool(one&m)),
                         int(bool(cur&m))-int(bool(two&m)));
                }
            }
        }
    }).sum;
    if (raw!=scan.total || std::accumulate(result.steps.begin(),result.steps.end(),Score{})!=raw)
        throw Error(4,"evidence site sum differs from MP");
    return result;
}

std::vector<int> column_steps(const Tree& t,const Data& d,int threads,std::optional<Score> expected) {
    std::vector<int> counts(d.sites.size());
    for (std::size_t j=0;j<d.sites.size();++j) {
        Pattern p(d.sites[j]);
        if (p.repeated<=1) counts[j]=p.floor();
    }
    Rooted r(t,0);
    // Workers own disjoint sets of input columns, including on the
    // irregular last word. Collisions of VCF coordinates are not merged.
    auto raw=evaluate<true>(t,d,true,threads,0,false,[&](auto& b,int len,Partial& p){
        p.sum+=b.template postorder<true>(r,len,&counts);
    }).sum;
    if ((expected && raw!=*expected) || std::accumulate(counts.begin(),counts.end(),Score{})!=raw)
        throw Error(4,"site-wise evidence does not sum to the full score");
    return counts;
}
std::vector<Patterns> boundary_patterns(const Tree& t,const Data& d,int anchor,int threads,
                                       Score expected,const std::vector<Ports>& windows) {
    Rooted r(t,anchor);
    std::vector<Patterns> result(windows.size());
    for (auto& row:result) row.resize(d.sites.size());
    for (auto& arcs:windows) if (arcs.size()<4 || arcs.size()>max_ports)
        throw Error(4,"invalid neighborhood size");
    auto raw=evaluate(t,d,true,threads,0,true,[&](Block<4>& b,int len,Partial& p) {
        p.sum+=b.postorder(r,len);
        b.preorder(r,len);
        // Each worker writes disjoint site intervals. When all except at
        // most one component admit a common state, connecting them costs
        // the same 0 or 1 on every topology, so omit the entire pattern.
        for (std::size_t w=0;w<windows.size();++w) {
            const auto& ports=windows[w];
            std::array<const Mask*,max_ports> states{};
            int count=0;
            for (auto [u,v]:ports) states[count++]=b.incoming(r,u,v);
            for (int i=0;i<len;++i) {
                Word relevant=~Word{};
                for (int a=0;a<4 && relevant;++a) {
                    Word absent=0,multiple=0;
                    for (int k=0;k<count;++k) {
                        auto not_allowed=~states[k][i].s[a];
                        multiple|=absent&not_allowed;
                        absent|=not_allowed;
                    }
                    relevant&=multiple;
                }
                while (relevant) {
                    int bit=std::countr_zero(relevant);
                    std::uint64_t pattern=0;
                    for (int k=0;k<count;++k) for (int a=0;a<4;++a)
                        pattern|=std::uint64_t((states[k][i].s[a]>>bit)&1)<<(4*k+a);
                    result[w][b.first+width*i+bit]=pattern;
                    relevant&=relevant-1;
                }
            }
        }
    });
    if (raw.sum!=expected) throw Error(4,"neighborhood input score mismatch");
    for (auto& row:result) {
        std::erase(row,0u);
        std::sort(row.begin(),row.end());
    }
    return result;
}
std::vector<Base> exterior_masks(const Tree& full,const Data& d,int inside,int outside,
                                 const std::vector<int>& sites,int threads) {
    std::vector<Base> masks(sites.size());
    if (sites.empty()) return masks;
    Tree components=full;
    components.cut(inside,outside);
    Rooted r(components,outside);
    // Keep the original active tips even for a singleton exterior component.
    evaluate(full,d,false,threads,0,false,[&](Block<4>& b,int len,Partial&) {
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
Signals characterize(const Tree& t,const Data& d,int anchor,int threads,Score expected,SignalOptions request) {
    bool bounds=request.bounds;
    Rooted r(t,anchor);
    auto p=evaluate(t,d,true,threads,(bounds?3:2)*std::size_t(t.size()),true,[&](Block<4>& b,int len,Partial& a) {
        a.sum+=b.postorder(r,len);
        if (bounds) b.preorder(r,len);
        trace(b,r,len,a,request);
    });
    if (p.sum!=expected ||
        std::accumulate(p.delta.begin()+t.size(),p.delta.begin()+2*t.size(),constant_offset(d))!=expected)
        throw Error(4,"ancestral reconstruction score mismatch");
    Signals result;
    result.repeats.assign(p.delta.begin(),p.delta.begin()+t.size());
    result.changes.assign(p.delta.begin()+t.size(),p.delta.begin()+2*t.size());
    if (bounds) result.potential.assign(p.delta.begin()+2*t.size(),p.delta.end());
    result.truncated=p.recorded>Score(p.events.size());
    result.events=std::move(p.events);
    return result;
}
Score score_alternatives(const Tree& t,const Data& d,int anchor,
                         std::vector<Evidence>& edges,int threads,Progress* progress,int pass) {
    Rooted r(t,anchor);
    std::size_t n=0;
    for (const auto& e:edges) n+=e.alternatives.size();
    auto result=evaluate<true>(t,d,true,threads,n,true,[&](auto& b,int len,Partial& p){
        p.sum+=b.postorder(r,len);
        b.preorder(r,len);
        b.alternatives(r,edges,len,p);
    },progress,pass,nullptr,true);
    std::size_t i=0;
    for (auto& e:edges) for (auto& alt:e.alternatives) alt.delta=result.delta[i++];
    return result.sum;
}
// For multiple directed cuts on the same snapshot, reuse a single pair
// of tree traversals. Moving a component only changes the message coming
// from the cut along the path to a destination. The opposite message and
// all off-path messages are already available. The residual tree score
// is common to every insertion and cancels in the difference.
std::vector<Destinations> batch_deltas(const Tree& t,const Data& d,const std::vector<Edge>& cuts,
                                      int threads,std::optional<Score> expected) {
    struct Route { int from,to,sibling,previous; };
    struct Walk {
        int x,p,a,b;
        std::vector<Route> routes;
    };
    std::vector<Walk> walks;
    std::size_t total=0,longest=0;
    auto arms=[&](int v,int back) {
        if (t.adj[v].size()!=3) throw Error(4,"nonbinary SPR path");
        int x=-1,y=-1;
        for (int u:t.adj[v]) if (u!=back) { x=y; y=u; }
        return Edge{x,y};
    };
    for (auto [x,p]:cuts) {
        if (t.leaf(p) || std::find(t.adj.at(p).begin(),t.adj.at(p).end(),x)==t.adj[p].end())
            throw Error(4,"invalid batch prune");
        auto [a,b]=arms(p,x);
        Walk walk{x,p,a,b,{}};
        auto& routes=walk.routes;
        auto expand=[&](int v,int back,int previous) {
            if (t.leaf(v)) return;
            auto [l,r]=arms(v,back);
            routes.push_back({v,l,r,previous});
            routes.push_back({v,r,l,previous});
        };
        expand(a,p,-1); expand(b,p,-2);
        for (int i=0;i<int(routes.size());++i) expand(routes[i].to,routes[i].from,i);
        total+=1+routes.size();
        longest=std::max(longest,routes.size());
        walks.push_back(std::move(walk));
    }
    Rooted r(t,0);
    auto result=evaluate<true>(t,d,true,threads,total,true,[&](auto& block,int len,Partial& part) {
        part.sum+=block.postorder(r,len);
        block.preorder(r,len);
        using Row=typename std::remove_reference_t<decltype(block)>::Mask;
        auto memory=std::make_unique_for_overwrite<Row[]>(longest*len);
        std::size_t offset=0;
        for (auto& walk:walks) {
            auto tip=block.incoming(r,walk.p,walk.x);
            auto a=block.incoming(r,walk.p,walk.a),b=block.incoming(r,walk.p,walk.b);
            Score before=0;
            for (int j=0;j<len;++j)
                before+=std::popcount(~overlap(join(a[j],b[j]),tip[j]));
            part.delta[offset++]+=before;
            for (std::size_t i=0;i<walk.routes.size();++i) {
                auto [u,v,s,prev]=walk.routes[i];
                auto near=prev<0?(prev==-1?b:a):memory.get()+std::size_t(prev)*len;
                auto other=block.incoming(r,u,s),far=block.incoming(r,u,v);
                auto out=memory.get()+i*len;
                Score extra=0;
                for (int j=0;j<len;++j) {
                    out[j]=join(near[j],other[j]);
                    extra+=std::popcount(~overlap(join(out[j],far[j]),tip[j]));
                }
                part.delta[offset++]+=extra;
            }
        }
    });
    if (expected && *expected!=result.sum) throw Error(4,"batch SPR input score mismatch");
    std::size_t offset=0;
    std::vector<Destinations> values;
    for (auto& walk:walks) {
        auto before=result.delta[offset++];
        auto& row=values.emplace_back();
        row.reserve(walk.routes.size());
        for (auto [u,v,s,prev]:walk.routes)
            row.emplace_back(ordered(u,v),result.delta[offset++]-before);
        std::sort(row.begin(),row.end());
    }
    return values;
}
// Joining two components adds exactly the cost of a possible mismatch
// between the sets of optimal states on their respective subdivided edges.
// Compute the sets once on each side, then evaluate their Cartesian product.
std::vector<Score> connection_scores(const Tree& forest,const Data& d,int left,int right,
                                      const std::array<std::vector<Edge>,2>& stems) {
    std::array<Rooted,2> roots{Rooted(forest,left),Rooted(forest,right)};
    if (roots[0].parent[right]!=-2) throw Error(4,"TBR components still connected");
    const auto rows=stems[0].size(),cols=stems[1].size();
    auto result=evaluate<true>(forest,d,true,1,rows*cols,true,[&](auto& b,int len,Partial& p) {
        using Row=typename std::remove_reference_t<decltype(b)>::Mask;
        auto buf=std::make_unique_for_overwrite<Row[]>((rows+cols)*len);
        auto dest=buf.get();
        for (int k=0;k<2;++k) {
            const auto& root=roots[k];
            p.sum+=b.postorder(root,len);
            b.preorder(root,len);
            for (auto [u,v]:stems[k]) {
                if (root.parent[u]!=v) std::swap(u,v);
                if (root.parent[u]!=v) throw Error(4,"TBR stem outside component");
                auto a=b.down(u),c=b.up(u);
                for (int i=0;i<len;++i) *dest++=join(a[i],c[i]);
            }
        }
        for (std::size_t x=0;x<rows;++x) {
            auto a=buf.get()+x*len;
            for (std::size_t y=0;y<cols;++y) {
                auto c=buf.get()+(rows+y)*len;
                Score extra=0;
                for (int i=0;i<len;++i) extra+=std::popcount(~overlap(a[i],c[i]));
                p.delta[x*cols+y]+=extra;
            }
        }
    });
    for (auto& cost:result.delta) cost+=result.sum;
    return result.delta;
}
std::vector<Score> attachment_scores(const Tree& forest,const Data& d,int x,int anchor,
                                    const std::vector<Edge>& edges,int threads,
                                    const std::vector<int>* columns) {
    Rooted detached(forest,x), residual(forest,anchor);
    if (detached.parent[anchor]!=-2 || residual.children[anchor].size()!=1)
        throw Error(4,"invalid pruned components");
    bool full=true;
    for (int i=0;i<forest.n;++i) if (i!=x && !forest.active(i)) {full=false; break;}
    auto result=evaluate<true>(forest,d,full,threads,edges.size(),true,[&](auto& b,int len,Partial& p){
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
