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
        auto sig=detail::characterize(t,d,c.anchor,2,true,sankoff(t,a.matrix),true);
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
void planted() {
    constexpr int n=8192;
    Matrix m(n,std::string(9,'A'));
    for (int j=0;j<7;++j) m[32][j]=m[39][j]='G';
    m[32][7]=m[33][7]='N'; m[39][7]='C';
    auto d=make_data(m);
    auto t=balanced(n);
    Canonical c(t,d);
    auto scan=examine(t,d,nullptr);
    auto sig=detail::characterize(t,d,c.anchor,2,true,scan.total);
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
    random_cases(); planted();
} catch (const std::exception& e) {
    std::cerr<<"FAIL "<<e.what()<<'\n';
    return 1;
}
