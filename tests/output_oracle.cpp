// Black-box end-to-end oracle. Reads the installed program's Newicks and tables
// independently. Uses explicit leaf sets and scalar four-state cost vectors.
#include "../tools/audit.hpp"
#include <filesystem>
#include <numeric>
#include <random>
#include <set>
#include <sys/wait.h>
#include <unistd.h>

namespace fs = std::filesystem;
namespace {
using Mask = unsigned;
using Splits = std::set<Mask>;
using Row = std::map<std::string,std::string>;
using Matrix = std::vector<std::string>;
using std::to_string;
constexpr int na = INT_MAX;
struct Totals {
    int runs{}, binary{}, high{}, blocked{}, conflicts{}, forced{}, chains{};
    int additions{}, moved{}, moved_exact{}, multi_with_new{};
};
std::vector<Row> rows(const fs::path& file) {
    std::ifstream in(file);
    std::string line;
    require(bool(std::getline(in,line)), "missing table header");
    auto header=split(line);
    std::vector<Row> result;
    while (std::getline(in,line)) {
        auto fields=split(line);
        require(fields.size()==header.size(),"row width");
        auto& row=result.emplace_back();
        for(std::size_t i=0;i<fields.size();++i)
            require(row.emplace(header[i],fields[i]).second,"duplicate column");
    }
    return result;
}
void expect(const Row& r,const std::string& key,const std::string& value) {
    if(r.at(key)!=value)
        throw std::runtime_error(key+" expected "+value+", got "+r.at(key));
}
void expect(const Row& r,const std::string& key,int value) {
    expect(r,key,value==na ? "NA" : to_string(value));
}
void write_text(const fs::path& p,const std::string& s) {
    std::ofstream out(p);
    out.exceptions(std::ios::badbit | std::ios::failbit);
    out<<s;
    out.close();
}
void invoke(const fs::path& exe,const fs::path& dir,int seed,bool exact,const char* mode) {
    const auto id=to_string(seed);
    pid_t child=fork();
    require(child>=0,"fork failed");
    if (!child) {
        if (chdir(dir.c_str()) || !freopen("product.log","a",stderr)) _exit(126);
        execl(exe.c_str(),exe.c_str(),"-i","case.fa","-g","old.nwk","-o","out","--seed",id.c_str(),
              "--backbone-mode",exact?"exact":"refine","--search",mode,"--outgroup","C",static_cast<char*>(nullptr));
        _exit(127);
    }
    int status{};
    require(waitpid(child,&status,0)==child && WIFEXITED(status) && !WEXITSTATUS(status),"product failed");
}
Mask side(const Graph& g,int u,int p,int n) {
    if (u<n) return Mask{1}<<u;
    Mask result{};
    for(int v:g[u]) if (v!=p) result|=side(g,v,u,n);
    return result;
}
Mask projection(Mask bits,Mask old) {
    bits&=old;
    if(bits & (old&-old)) bits^=old;
    return std::popcount(bits)<2 || std::popcount(old^bits)<2 ? 0 : bits;
}
Splits projected(const Graph& g,int n,Mask old) {
    Splits result;
    for(int u=n;u<int(g.size());++u) for(int v:g[u]) if(v>u) {
        if(auto s=projection(side(g,v,u,n),old)) result.insert(s);
    }
    return result;
}
bool fits(const Splits& current,const Splits& required,bool exact) {
    return exact ? current==required :
        std::includes(current.begin(),current.end(),required.begin(),required.end());
}
int sankoff(const Graph& g,const Matrix& matrix) {
    int score=0;
    for(int j=0;j<int(matrix.front().size());++j) {
        auto visit=[&](auto&& self,int u,int p)->std::array<int,4> {
            std::array<int,4> cost{};
            if (u<int(matrix.size())) {
                auto observed=matrix[u][j];
                for(int i=0;i<4;++i) cost[i]=observed=='N'||observed=="ACGT"[i] ? 0 : 1000;
            }
            for(int v:g[u]) if(v!=p) {
                auto sub=self(self,v,u);
                for(int i=0;i<4;++i) {
                    int best=1000;
                    for(int k=0;k<4;++k) best=std::min(best,sub[k]+(i!=k));
                    cost[i]+=best;
                }
            }
            return cost;
        };
        auto cost=visit(visit,g[0][0],-1);
        score+=*std::min_element(cost.begin(),cost.end());
    }
    return score;
}
std::vector<int> ordered(const Graph& g,int u,int parent,int n) {
    auto result=g.at(u);
    std::erase(result,parent);
    std::sort(result.begin(),result.end(),[&](int a,int b){
        return std::countr_zero(side(g,a,u,n))<std::countr_zero(side(g,b,u,n));
    });
    return result;
}
struct Branch {int u,v,lo,hi; Mask mask;};
struct Index {
    std::vector<Branch> edges;
    std::map<Mask,int> by_mask;
    std::vector<int> rank;
    Index(const Graph& g,int n,Mask active) :rank(n) {
        const int root=g[std::countr_zero(active)][0];
        int next=0;
        auto visit=[&](auto&& self,int u,int p)->void {
            if(u<n) {rank[u]=++next;return;}
            int lo=next+1;
            for(int v:ordered(g,u,p,n)) self(self,v,u);
            if(u!=root) {
                auto mask=side(g,u,p,n);
                require(by_mask.emplace(mask,int(edges.size())).second,"repeated split");
                edges.push_back({p,u,lo,next,mask});
            }
        };
        visit(visit,root,-1);
        require(next==std::popcount(active),"missing leaf");
    }
};
std::string backbone(int i) {
    auto id=edge_id(i); id[0]='B'; return id;
}
Graph swapped(Graph g,int u,int v,int x,int y) {
    for(auto [a,b,c]:{std::array{u,x,y},std::array{v,y,x},std::array{x,u,v},std::array{y,v,u}})
        std::replace(g[a].begin(),g[a].end(),b,c);
    return g;
}
struct Case {
    Matrix matrix;
    Alignment names;
    Graph old;
    Mask old_mask{},all{};
    std::vector<int> order;
    int n,m;
    Case(const fs::path& dir,int seed) {
        std::mt19937 rng(seed);
        n=3+seed%10;
        m=3+int(rng()%(n-2));
        all=(1u<<n)-1;
        matrix.resize(n);
        order.resize(n);
        std::iota(order.begin(),order.end(),0);
        std::shuffle(order.begin(),order.end(),rng);
        int length=2+rng()%30;
        for(int i=0;i<n;++i) {
            std::string name(1,char('A'+i));
            auto& obs=matrix[i];
            for(int j=0;j<length;++j) obs+=seed%17 ? "ACGTNN"[rng()%6] : 'A';
            obs+=obs.front(); obs+='G';
            if(i && seed%13==0) obs=matrix[i-1];
            names.add(name,obs);
        }
        std::string text;
        for(int i:order) text+=">"+names.names[i]+"\n"+matrix[i]+"\n";
        write_text(dir/"case.fa",text);
        auto pool=order;
        std::shuffle(pool.begin(),pool.end(),rng);
        pool.resize(m);
        old.resize(n);
        for(int i:pool) old_mask|=1u<<i;
        auto combine=[&](int count) {
            auto u=int(old.size());
            old.emplace_back();
            for(int j=0;j<count;++j) {
                int v=pool.back(); pool.pop_back();
                old[v].push_back(u); old[u].push_back(v);
            }
            pool.push_back(u);
        };
        while(pool.size()>3 && rng()%5) {
            std::shuffle(pool.begin(),pool.end(),rng);
            combine(2+int(rng()%std::min<std::size_t>(3,pool.size()-3)));
        }
        combine(int(pool.size()));
        auto encode=[&](auto&& self,int u,int p)->std::string {
            if(u<n) return names.names[u];
            std::string s="(";
            for(int v:old[u]) if(v!=p) {
                if(s.size()!=1) s+=",";
                s+=self(self,v,u);
            }
            return s+")";
        };
        write_text(dir/"old.nwk",encode(encode,pool[0],-1)+";\n");
    }
};
void verify(const fs::path& dir,const Case& data,bool exact,Totals& totals) {
    const int n=data.n;
    const auto g=Newick((dir/"primary.nwk").c_str()).parse(data.names,false);
    const auto h=Newick((dir/"collapsed.nwk").c_str()).parse(data.names,false);
    const auto old=data.old_mask, all=data.all;
    const Index original(data.old,n,old),primary(g,n,all),small(h,n,all);
    const auto required=projected(data.old,n,old), initial=projected(g,n,old), final=projected(h,n,old);
    require(fits(initial,required,exact) && fits(final,required,exact),"projection mismatch");
    int target=exact ? n-data.m+int(required.size()) : n-3;
    require(int(primary.edges.size())==target,"resolution");
    const auto edges=rows(dir/"edges.tsv"), constraints=rows(dir/"constraints.tsv"), samples=rows(dir/"samples.tsv");
    require(edges.size()==primary.edges.size() && constraints.size()==required.size() &&
            int(samples.size())==n,"table length");
    std::map<std::string,int> haplotypes;
    for(int i=0;i<n;++i) {
        int x=data.order[i];
        const auto& calls=data.matrix[x];
        const auto& row=samples[i];
        int unknown=int(std::count(calls.begin(),calls.end(),'N'));
        haplotypes.emplace(calls,int(haplotypes.size())+1);
        expect(row,"id",data.names.names[x]); expect(row,"input_rank",i+1);
        expect(row,"called",int(calls.size())-unknown); expect(row,"unknown",unknown);
        expect(row,"haplotype_group",haplotypes.at(calls)); expect(row,"qc","pass");
        expect(row,"role",old&(1u<<x)?"old":"new");
        expect(row,"primary_dfs_rank",primary.rank[x]); expect(row,"collapsed_dfs_rank",small.rank[x]);
    }
    auto j=Json::parse(std::ifstream(dir/"run.json"));
    auto& top=j.at("topology");
    require(top.at("primary_lost")==0 && top.at("collapsed_lost")==0 &&
            top.at("primary_added")==initial.size()-required.size() &&
            top.at("collapsed_added")==final.size()-required.size() &&
            top.at("primary_splits")==target && top.at("collapsed_splits")==small.edges.size(),"JSON projections");
    require(j.at("data").at("n_haplotypes")==haplotypes.size(),"JSON haplotype count");
    if(data.m<n) {
        ++totals.additions;
        const int moved=j.at("spr").at("accepted_with_old");
        totals.moved+=moved;
        totals.moved_exact+=exact?moved:0;
        totals.multi_with_new+=target<n-3;
    }
    const int score=sankoff(g,data.matrix);
    require(j.at("score").at("final")==score,"absolute MP mismatch");
    int blocked=0, positive=0, ties=0, conflicts=0;
    std::vector<std::vector<int>> groups(required.size());
    std::vector<int> gaps(edges.size()), protect(edges.size());
    for(int i=0;i<int(edges.size());++i) {
        const auto& row=edges[i];
        auto [u,v,lo,hi,mask]=primary.edges[i];
        expect(row,"edge_id",edge_id(i)); expect(row,"lo",lo); expect(row,"hi",hi);
        expect(row,"side_size",std::popcount(mask));
        expect(row,"degree_u",int(g[u].size())); expect(row,"degree_v",int(g[v].size()));
        auto group=original.by_mask.find(projection(mask,old));
        if(group!=original.by_mask.end()) {
            groups[group->second].push_back(i); expect(row,"backbone_id",backbone(group->second));
        } else expect(row,"backbone_id","NA");
        auto a=ordered(g,u,v,n), b=ordered(g,v,u,n);
        const bool binary=a.size()==2 && b.size()==2;
        int raw=na, legal=na, count=0;
        std::set<Splits> unique;
        for(int x:a) for(int y:b) {
            auto candidate=swapped(g,u,v,x,y);
            auto topology=projected(candidate,n,all);
            const int delta=sankoff(candidate,data.matrix)-score;
            const bool ok=fits(projected(candidate,n,old),required,exact);
            if(binary && x==a[1]) {
                auto number=y==b[0] ? "1" : "2";
                expect(row,std::string("delta")+number,delta);
                expect(row,std::string("legal")+number,int(ok));
            }
            if(!unique.insert(topology).second) continue;
            raw=std::min(raw,delta);
            if(ok) {++count;legal=std::min(legal,delta);}
            else if(delta<0) ++blocked;
        }
        if(binary) totals.binary+=int(unique.size());
        else {
            totals.high+=int(unique.size());
            for(auto key:{"delta1","delta2","legal1","legal2"}) expect(row,key,"NA");
        }
        require(legal>=0 && raw!=na,"unresolved improvement or no neighbour");
        expect(row,"gap_raw",raw); expect(row,"gap_legal",legal);
        expect(row,"n_alt",int(unique.size())); expect(row,"n_legal",count);
        expect(row,"evidence",raw>0?"positive":raw<0?"conflict":"tie");
        positive+=raw>0; conflicts+=raw<0; ties+=raw==0;
        gaps[i]=raw;
    }
    auto& counts=j.at("nni");
    require(counts.at("positive")==positive && counts.at("tie")==ties && counts.at("conflict")==conflicts &&
            counts.at("blocked_negative_final")==blocked && counts.at("legal_negative_final")==0,"JSON counts");
    totals.blocked+=blocked; totals.conflicts+=conflicts;
    std::array<int,3> support{};
    for(int k=0;k<int(groups.size());++k) {
        const auto& members=groups[k];
        const auto& row=constraints[k];
        require(!members.empty(),"lost group");
        totals.chains+=members.size()>1;
        auto better=[&](int x,int y){return gaps[x]<gaps[y];};
        auto [low,high]=std::minmax_element(members.begin(),members.end(),better);
        auto first=*std::max_element(members.begin(),members.end(),better);
        if(gaps[*high]<=0) {protect[first]=1;++totals.forced;}
        int tied=0,conflict=0,saved=0;
        std::string ids,kept;
        for(int i:members) {
            ids+=(ids.empty()?"":",")+edge_id(i); tied+=gaps[i]==0; conflict+=gaps[i]<0;
            if(protect[i] || gaps[i]>0) {kept+=(kept.empty()?"":",")+edge_id(i);++saved;}
        }
        expect(row,"backbone_id",backbone(k)); expect(row,"old_lo",original.edges[k].lo);
        expect(row,"old_hi",original.edges[k].hi); expect(row,"primary_count",int(members.size()));
        expect(row,"retained_count",saved); expect(row,"forced",protect[first]);
        expect(row,"tie_count",tied); expect(row,"conflict_count",conflict);
        expect(row,"worst_gap",gaps[*low]); expect(row,"representative_ids",ids); expect(row,"retained_ids",kept);
        // New tips on the side of the listed old interval and on the other side.
        const Mask listed=original.edges[k].mask;
        int inside=n,outside=n;
        for(int i:members) if(protect[i] || gaps[i]>0) {
            Mask near=primary.edges[i].mask;
            if((near&old)!=listed) near=all&~near;
            require((near&old)==listed,"side of a backbone split");
            inside=std::min(inside,std::popcount(near&~old));
            outside=std::min(outside,std::popcount(all&~near&~old));
        }
        expect(row,"new_inside",inside); expect(row,"new_outside",outside);
        ++support[gaps[*high]>0?0:gaps[*high]==0?1:2];
    }
    auto& why=top.at("required_support");
    require(why.at("supported")==support[0] && why.at("tied")==support[1] && why.at("conflicting")==support[2] &&
            why.at("untested")==0 && why.at("kept_by_constraint_only")==support[1]+support[2],"support summary");
    Splits expected;
    for(int i=0;i<int(edges.size());++i) {
        Mask mask=primary.edges[i].mask;
        const bool keep=protect[i] || gaps[i]>0;
        if(keep) expected.insert(mask);
        expect(edges[i],"protected",protect[i]); expect(edges[i],"retained",int(keep));
        expect(edges[i],"collapsed_rank",keep ? small.by_mask.at(mask)+1 : na);
    }
    require(expected==projected(h,n,all),"wrong set of contracted edges");
    ++totals.runs;
}
} // namespace

int main(int argc,char** argv) try {
    require(argc==3,"output_oracle executable temp_directory");
    fs::path root=fs::path(argv[2])/to_string(getpid());
    require(fs::create_directories(root),"new testing directory required");
    Totals t;
    const auto exe=fs::absolute(argv[1]);
    for(int seed=54170;seed<54410;++seed) {
        Case data(root,seed);
        for(const char* mode:{"fast","adaptive"}) for(bool exact:{false,true}) try {
            invoke(exe,root,seed,exact,mode);
            verify(root/"out",data,exact,t);
            fs::remove_all(root/"out");
        } catch(const std::exception& e) {
            throw std::runtime_error("seed "+to_string(seed)+(exact?" exact ":" refine ")+
                                     e.what()+" (see "+root.string()+")");
        }
    }
    require(t.runs==960 && t.high && t.blocked && t.conflicts && t.forced && t.chains &&
            t.moved && t.moved_exact && t.multi_with_new,"insufficient coverage");
    std::cout<<"PASS independent output oracle seeds=240 runs="<<t.runs<<" binary_alternatives="<<t.binary
             <<" high_alternatives="<<t.high<<" blocked_negatives="<<t.blocked
             <<" conflicts="<<t.conflicts<<" forced_groups="<<t.forced<<" repeated_groups="<<t.chains
             <<" extension_runs="<<t.additions<<" extension_old_moves="<<t.moved
             <<" exact_extension_old_moves="<<t.moved_exact<<" exact_multifurcating_extensions="<<t.multi_with_new<<'\n';
    fs::remove_all(root);
} catch(const std::exception& e) {
    std::cerr<<"FAIL output oracle: "<<e.what()<<'\n';
    return 1;
}
