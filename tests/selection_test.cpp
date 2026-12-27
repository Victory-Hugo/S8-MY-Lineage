#include "../src/regions.hpp"
#include "oracle.hpp"

namespace {
using namespace oracle;
using IDs=std::vector<int>;

Data make_data(const Matrix& m) {
    auto d=encode(m);
    for (int j=0;j<int(d.sites.size());++j) d.sites[j].pos=700+j*13;
    for (int i=0;i<d.n();++i) {
        d.samples[i].unknown=std::count(m[i].begin(),m[i].end(),'N');
        d.unknown_calls+=d.samples[i].unknown;
    }
    return d;
}
int brute_missing(const Matrix& m,const IDs& ids,bool filter,Matrix& local,IDs& columns) {
    int dropped=0;
    for (int j=0;j<int(m[0].size());++j) {
        std::set<char> known;
        int gaps=0;
        for (auto v:ids) {
            char base=m[v][j];
            if (base=='N') ++gaps; else known.insert(base);
        }
        bool high=10*gaps>int(ids.size());
        dropped+=high;
        if (known.size()<2 || (filter && high)) continue;
        for (int i=0;i<int(ids.size());++i) local[i]+=m[ids[i]][j];
        columns.push_back(j);
    }
    return dropped;
}
int check_panel(const Matrix& m,const Data& d,const IDs& ids,bool filter) {
    auto local=detail::subset(d,ids,filter);
    Matrix expected(ids.size());
    IDs positions;
    int high=brute_missing(m,ids,filter,expected,positions);
    auto& view=local.data;
    require(positions==local.sites && decode(view)==expected,"sparse panel changed genotypes");
    for (int j=0;j<int(positions.size());++j) {
        auto& s=view.sites[j];
        std::array<int,4> counts{};
        for (auto& row:expected) if (row[j]!='N')
            ++counts[std::string_view("ACGT").find(row[j])];
        require(s.counts==counts && s.ref==std::max_element(counts.begin(),counts.end())-counts.begin() &&
                s.pos==d.sites[positions[j]].pos,"panel consensus, coordinates or frequencies");
    }
    for (int i=0;i<int(ids.size());++i) {
        auto& sample=view.samples[i];
        require(sample.id==d.samples[ids[i]].id && sample.unknown==
                std::count(expected[i].begin(),expected[i].end(),'N'),"panel labels or local missing calls");
    }
    return high;
}

// Recover a region's internal edges directly from explicit leaf sets,
// then measure every weak path. Include an internal boundary on both
// sides, just as for the weak/total edge counts.
void check_weak_paths(const Tree& t,const Scan& scan,unsigned members,const detail::Region& r) {
    std::vector<IDs> adj(t.size());
    int weak=0,inner=0,longest=0;
    for (const auto& e:scan.edges) {
        if ((side(t,e.u,e.v)&~members) && (side(t,e.v,e.u)&~members)) continue;
        ++inner;
        if (e.gap().value_or(0)>1) continue;
        ++weak;
        adj[e.u].push_back(e.v);
        adj[e.v].push_back(e.u);
    }
    auto walk=[&](auto&& self,int u,int parent,int distance)->void {
        longest=std::max(longest,distance);
        for (int v:adj[u]) if (v!=parent) self(self,v,u,distance+1);
    };
    for (int u=t.n;u<t.size();++u) walk(walk,u,-1,0);
    require(inner==r.internal && weak==r.weak && longest==r.streak,
            "oriented regional weak path differs from direct traversal");
}

void terminal_boundary() {
    auto d=make_data({"AG","AA","GA","GG","AA","AA","AA","AA","AA","AA"});
    auto t=parse_newick("(A,(((B,((((C,D),J),I),F)),E),H),G);",d);
    Canonical c(t,d);
    auto scan=examine(t,d,nullptr);
    auto sig=detail::characterize(t,d,c.anchor,1,scan.total,{.events=true});
    auto regions=detail::select_regions(t,d,nullptr,c,scan,sig,16,{});
    require(regions.size()>=2 && regions[0].streak==7 && regions[1].ids.size()==9 &&
            regions[1].weak==7 && regions[1].streak==7,"terminal boundary erased weak path");
    std::cout<<"PASS seven-edge weak path preserved across terminal boundary\n";
}

int random_cases() {
    int visited=0,prunes=0,opposite=0;
    for (int seed=1;seed<=160;++seed) {
        Random a(seed);
        if (a.start.n<4) continue;
        const auto& t=a.start;
        auto d=make_data(a.matrix);
        Constraint lock(a.old,d,a.exact);
        Canonical c(t,d);
        auto scan=examine(t,d,&lock);
        auto sig=detail::characterize(t,d,c.anchor,2,sankoff(t,a.matrix),{.events=true,.bounds=true});
        auto columns=detail::column_steps(t,d,2,scan.total);
        for (int j=0;j<int(columns.size());++j) {
            Matrix site;
            for (const auto& s:a.matrix) site.push_back(s.substr(j,1));
            require(columns[j]==sankoff(t,site),"per-site score differs from absolute Sankoff");
        }
        auto regions=detail::select_regions(t,d,&lock,c,scan,sig,16,{});
        require(!regions.empty(),"empty small selection");
        for (const auto& region:regions) {
            ++visited;
            auto& ids=region.ids;
            require(region.missing==check_panel(a.matrix,d,ids,false),"directed missing count");
            check_panel(a.matrix,d,ids,true);
            int old=0;
            unsigned mask=0;
            for (int i:ids) {old+=bool(lock.rank[i]); mask|=1u<<i;}
            require(old==region.old,"wrong old leaf count");
            check_weak_paths(t,scan,mask,region);
            auto shuffled=ids;
            std::reverse(shuffled.begin(),shuffled.end());
            auto key=detail::region_key(d,ids);
            require(key==detail::region_key(d,shuffled) && detail::start_seed(333,key,0)==333 &&
                    detail::start_seed(333,key,1)!=detail::start_seed(333,key,2),"unstable seeds");
            if (int(ids.size())==t.n) continue;
            auto edge=detail::boundary_edge(t,ids);
            require(edge && side(t,edge->first,edge->second)==mask,"wrong orientation");
            opposite+=bool(mask&(1u<<c.anchor));
        }
        Orientation o(t,c.anchor);
        for (int x=0;x<t.size();++x) if (t.active(x)) {
            for (int p:t.adj[x]) if (t.adj[p].size()==3) {
                int v=o.parent[x]==p?x:p;
                auto choices=regrafts(t,d,lock,x,p,1,nullptr,true);
                for (auto& dest:choices.choices) {
                    require(choices.before-*dest.value<=sig.potential.at(v),"incorrect pruning bound");
                    ++prunes;
                }
            }
        }
    }
    require(opposite>0 && prunes>100,"insufficient selection coverage");
    std::cout<<"PASS "<<visited<<" panels with direct genotype/QC checks and "<<prunes<<" SPR bounds\n";
    return visited;
}
Tree balanced(int n) {
    Tree t(n);
    auto add=[&](auto&& self,int a,int b)->int {
        if (a+1==b) return a;
        int u=t.node(),mid=(a+b)/2;
        t.link(u,self(self,a,mid)); t.link(u,self(self,mid,b));
        return u;
    };
    int x=add(add,0,n/2),y=add(add,n/2,n);
    t.link(x,y);
    return t;
}
// A cluster with several weaker, independent pairs competes with >24
// stronger pairs elsewhere. Neither IDs nor genomic positions encode priority.
void competing() {
    constexpr int n=8192, base=5632, width=256, noise=48, pairs=6;
    Matrix m(n,std::string(3*noise+2*pairs,'A'));
    for (int i=0;i<noise;++i) {
        int x=1024+(i/3)*32+(i%3)*8;
        for (int j=3*i;j<3*i+3;++j) m[x][j]=m[x+7][j]='G';
    }
    for (int i=0;i<pairs;++i) {
        int j=3*noise+i*2;
        for (int col:{j,j+1}) {
            m[base+i*8][col]=m[base+width-1-i*8][col]='C';
            if (col==j) m[base+93][col]='N';
        }
        if (!i) m[3808][j]='C';
    }
    auto d=make_data(m);
    auto t=balanced(n);
    IDs target(width);
    std::iota(target.begin(),target.end(),base);
    for (int root:{0,base+9}) {
        // Exercise a descendant and a complementary side of the same split.
        Canonical c(t,d,root);
        auto scan=examine(t,d,nullptr);
        auto sig=detail::characterize(t,d,c.anchor,2,scan.total,{.events=true});
        auto selected=detail::select_regions(t,d,nullptr,c,scan,sig,16,{});
        auto hit=std::find_if(selected.begin(),selected.end(),[&](const auto& r){return r.ids==target;});
        require(hit!=selected.end() && hit->trigger=="paired_changes","secondary recurrent region masked");
        require(hit->pairs==pairs,"wrong number of internal pairs");
    }
    auto nni=optimize(t,d,nullptr,2);
    require(nni.changes.empty() && nni.final.total==313,"changed planted NNI optimum");
    auto result=refine(t,nni,d,nullptr,SearchMode::adaptive,20261226,2,false);
    require(result.best==156 && result.best==lower_bound(d) && !nni.final.negative(true),
            "failed to recover planted minimum");
    for (int i=0;i<pairs;++i) {
        int x=base+i*8, y=base+width-1-i*8;
        require(t.adj[x].front()==t.adj[y].front(),"lost an unambiguous planted split");
    }
    require(std::any_of(result.regions.begin(),result.regions.end(),[](const auto& r) {
        return r.n==width && r.accepted && r.trigger=="paired_changes";
    }),"did not directly improve secondary region");
    std::cout<<"PASS distributed pairs, missing calls, outlier and opposite orientations\n";
}
// Independently read the four observed pairs from the unsparsified data.
// Each site can pay for one certificate at most, even on a dense matrix.
void matching() {
    int total=0;
    for (int seed=0;seed<200;++seed) {
        std::mt19937 rng(seed);
        int n=4+int(rng()%50);
        Matrix m(n);
        for (int j=0;j<96;++j) {
            auto choices=j%5?"AC":"AGT";
            int k=j%5?2:3;
            // The first quarter are clean clade markers or have a few
            // missing calls. The remainder are conflicting noisy markers.
            for (int i=0;i<n;++i) {
                char call=j<24?"AC"[i<n/2]:choices[rng()%k];
                m[i]+=rng()%5?call:'N';
            }
        }
        auto d=make_data(m);
        auto t=balanced(n);
        auto cost=sankoff(t,m);
        auto steps=detail::column_steps(t,d,1,cost);
        auto pairs=detail::conflicts(d,steps).pairs;
        std::set<int> used;
        for (auto [a,b]:pairs) {
            require(used.insert(a).second && used.insert(b).second,"reused conflict column");
            std::set<std::pair<char,char>> witness;
            for (auto& row:m)
                if (row[a]!='N' && row[b]!='N') witness.emplace(row[a],row[b]);
            require(witness.size()==4 && steps[a]>1 && steps[b]==1,"invalid incompatibility");
        }
        require(lower_bound(d)+Score(pairs.size())<=cost,"incompatibility bound too high");
        total+=int(pairs.size());
    }
    require(total>500,"insufficient verified incompatible columns");
    // Duplicate conflicting patterns are independent, missing cells are not.
    auto d=make_data({"AAAA","AAGG","GGAA","GGGG"});
    require(detail::conflicts(d,{1,1,2,2}).pairs.size()==2,"missed repeated conflict");
    d=make_data({"AA","AG","GA","NG","GN"});
    require(detail::conflicts(d,{1,2}).pairs.empty(),"unobserved pair imputed");
    std::cout<<"PASS "<<total<<" disjoint four-combination conflicts checked on dense observations\n";
}
void shared() {
    // Too many changes for the bounded pair detector. Recover the smaller
    // carrier set across an outlier even with different patterns of missingness.
    constexpr int n=8192,first=4608;
    Matrix m(n,"AAA");
    IDs members;
    for (int offset:{0,10,18,26,34,42,60,70,78,88,112,126}) {
        int x=first+offset;
        m[x]="GTA";
        members.push_back(x);
    }
    m[121][1]='T';
    m[first+95][0]='N';
    m[first+15][1]='N';
    auto d=make_data(m);
    auto t=balanced(n);
    auto scan=examine(t,d,nullptr);
    for (int root:{0,first+1}) {
        Canonical c(t,d,root);
        auto sig=detail::characterize(t,d,c.anchor,2,scan.total,{.events=true,.recurrent_only=true});
        auto groups=detail::shared_carriers(d,c,&sig);
        require(groups.size()==1 && groups.front().ids==members && groups.front().near,
                "failed to identify one additional remote carrier");
        auto regions=detail::select_regions(t,d,nullptr,c,scan,sig,16,{});
        require(!regions.empty() && regions.front().ids.size()==128 &&
                regions.front().trigger=="shared_carriers" && regions.front().ids.front()==first &&
                regions.front().carriers==1,"wrong aggregate carrier coverage");
    }
    auto next=detail::group_carriers(t,members,members.front());
    require(score(next,d)<scan.total && detail::boundary_edge(next,members).has_value(),
            "simultaneous grouping not recovered");
    require(detail::shared_carriers(d,Canonical(next,d)).empty(),"already represented split nominated");
    for (int seed=0;seed<120;++seed) {
        std::mt19937 g(seed);
        constexpr int small=18;
        IDs leaves(small);
        std::iota(leaves.begin(),leaves.end(),0);
        std::shuffle(leaves.begin(),leaves.end(),g);
        leaves.resize(3+g()%12);
        std::sort(leaves.begin(),leaves.end());
        auto orig=balanced(small);
        auto grouped=detail::group_carriers(orig,leaves,leaves[g()%leaves.size()]);
        require(detail::boundary_edge(grouped,leaves).has_value(),"not grouped");
        for (bool inside:{false,true}) {
            Tree mask(small);
            auto u=mask.node();
            for (int x=0;x<small;++x)
                if (std::binary_search(leaves.begin(),leaves.end(),x)==inside) mask.link(u,x);
            require(prune(orig,mask)==prune(grouped,mask),"carrier move changed induced topology");
        }
    }
    std::cout<<"PASS recurrent sparse carriers, approximate match, 240 induced topologies\n";
}
void planted() {
    constexpr int n=8192;
    Matrix m(n,std::string(9,'A'));
    for (int j=0;j<7;++j) m[32][j]=m[39][j]='G';
    m[32][7]=m[33][7]='N'; m[39][7]='C';
    auto d=make_data(m);
    auto t=balanced(n);
    Canonical c(t,d);
    auto scan=examine(t,d,nullptr);
    auto sig=detail::characterize(t,d,c.anchor,2,scan.total,{.events=true});
    auto first=detail::select_regions(t,d,nullptr,c,scan,sig,16,{});
    IDs planted{32,33,34,35,36,37,38,39};
    require(!first.empty() && first.front().ids==planted && first.front().trigger=="paired_changes",
            "planted recurrent cluster missed");
    std::array<int,5> sizes{};
    auto scale=[](int k){return (k>32)+(k>128)+(k>512)+(k>2048);};
    detail::LeafSets seen;
    for (auto& x:first) {
        int k=int(x.ids.size());
        require(k>=4 && k<=4096,"selection size");
        ++sizes[scale(k)];
        seen.insert(x.ids);
    }
    for (int v:sizes) require(v>0,"missing region scale");
    auto next=detail::select_regions(t,d,nullptr,c,scan,sig,16,seen);
    first.insert(first.end(),next.begin(),next.end());
    for (int i=0;i<int(first.size());++i) for (int j=0;j<i;++j) {
        auto& a=first[i].ids; auto& b=first[j].ids;
        if (scale(int(a.size()))!=scale(int(b.size()))) continue;
        IDs common;
        std::set_intersection(a.begin(),a.end(),b.begin(),b.end(),std::back_inserter(common));
        require(common.size()*5<4*std::min(a.size(),b.size()),"redundant proposals within scale");
    }
    std::cout<<"PASS T15 planted recurrent cluster and 5-scale deduplication across rounds\n";
}
}
int main() try {
    random_cases(); terminal_boundary(); planted(); competing(); matching(); shared();
} catch (const std::exception& e) {
    std::cerr<<"FAIL "<<e.what()<<'\n';
    return 1;
}
