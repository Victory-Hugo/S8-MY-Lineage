#include "oracle.hpp"
using namespace oracle;
namespace {
void fixtures(const fs::path& dir) {
    for (int pass=0;pass<4;++pass) {
        auto d=read_data(dir/(pass ? "favor-illegal.fa" : "favor-legal.fa"));
        Tree t=read_tree(dir/"start.nwk",d), snapshot=t;
        Constraint b(read_tree(dir/(pass==3?"soft.nwk":"old.nwk"),d),d,pass==0 || pass==2);
        auto neighbour=[&](std::string id){return t.adj[d.by_id.at(id)].front();};
        int x=neighbour("a"), p=neighbour("e");
        auto good=ordered(neighbour("x"),neighbour("y")), bad=ordered(d.by_id.at("c"),neighbour("c"));
        std::vector<Edge> only;
        if (pass!=0) only.push_back(bad);
        if (pass!=1) only.push_back(good);
        auto r=regrafts(t,d,b,x,p,1,&only,true);
        require(r.old==2 && r.before==(pass?7:5) && r.choices.size()==only.size(),"directed cut");
        for (auto& c:r.choices) {
            if (c.edge==bad) require(c.legal==(pass==3) && *c.value==4,"forbidden minimum");
            if (c.edge==good) require(c.legal && *c.value==(pass?6:4),"allowed move");
        }
        auto before=examine(t,d,&b);
        SprStats stats;
        bool accepted=spr_step(t,d,b,x,p,stats,1,&only);
        require(accepted==(pass!=1) && stats.accepted_with_old==int(accepted) &&
                stats.attempted_with_old==int(only.size()),"step outcome");
        if (!accepted) {
            require(t==snapshot,"version, adjacency and node slots changed on rejection");
            auto after=examine(t,d,&b);
            require(after.total==before.total && after.edges.size()==before.edges.size(),"rollback score");
            for (std::size_t i=0;i<after.edges.size();++i) {
                require(before.edges[i].group==after.edges[i].group,"rollback projection");
                for (int j=0;j<2;++j)
                    require(before.edges[i].alternatives[j].delta==after.edges[i].alternatives[j].delta,
                            "rollback messages");
            }
        } else {
            auto target=read_tree(dir/(pass==3?"illegal.nwk":"legal.nwk"),d);
            require(splits(t)==splits(target) && legal(t,b),"wrong attachment");
        }
        std::cout<<"PASS SPR case="<<pass+1<<" old=2 before="<<r.before<<" accepted="<<accepted
                 <<" rejected="<<stats.rejected_constraints<<" after="<<sankoff(t,decode(d))<<'\n';
        auto result=optimize(t,d,&b);
        auto c=collapse(t,d,&b,result.final);
        require(project(parse_newick(newick(c.tree,d),d),b).lost==0,"collapse after SPR");
    }
}
void random_checks() {
    std::array<int,4> kinds{};
    int directed=0,legal_count=0,total=0,accepted=0;
    for (int seed=0;seed<240;++seed) try {
        Random test(seed);
        const auto& t=test.start;
        Constraint b(test.old,test.data,test.exact);
        const auto original=sankoff(t,test.matrix);
        for (int p=t.n;p<t.size();++p) for (int x:t.adj[p]) {
            auto r=regrafts(t,test.data,b,x,p,1,nullptr,true);
            ++directed;
            auto tips=side(t,x,p);
            int old=0,all=0;
            for (int i=0;i<t.n;++i) if (tips&(1u<<i)) {++all; old+=test.old.active(i);}
            require(old==r.old,"old count");
            ++kinds[old==0 ? 0 : old<all ? 3 : old==1 ? 1 : 2];
            // Build the residual graph independently, mark the detached nodes.
            Tree f=t;
            std::erase(f.adj[p],x); std::erase(f.adj[x],p);
            std::set<int> detached;
            auto mark=[&](auto&& self,int v)->void {
                if (detached.insert(v).second) for (int w:f.adj[v]) self(self,w);
            };
            mark(mark,x);
            Edge same{-1,-1};
            if (f.adj[p].size()==2) {
                int a=f.adj[p][0], c=f.adj[p][1];
                same=ordered(a,c);
                std::erase(f.adj[a],p); std::erase(f.adj[c],p);
                f.adj[a].push_back(c); f.adj[c].push_back(a); f.adj[p].clear();
            }
            std::set<Splits> distinct;
            std::optional<Score> minimum;
            for (auto [a,c]:edges(f)) {
                if (detached.contains(a) || same==Edge{a,c}) continue;
                Tree trial=f;
                int w=trial.size(); trial.adj.push_back({a,c,x});
                std::erase(trial.adj[a],c); std::erase(trial.adj[c],a);
                for (int v:{a,c,x}) trial.adj[v].push_back(w);
                trial.validate();
                auto topology=splits(trial);
                require(topology!=splits(t) && distinct.insert(topology).second,"redundant candidate");
                auto candidate=std::find_if(r.choices.begin(),r.choices.end(),
                    [&](const auto& dest){return dest.edge==Edge{a,c};});
                require(candidate!=r.choices.end(),"absent destination");
                bool ok=legal(trial,b);
                auto cost=sankoff(trial,test.matrix);
                require(candidate->legal==ok && candidate->value==cost,"legal set or MP mismatch");
                if (ok && (!minimum || cost<*minimum)) minimum=cost;
                legal_count+=ok; ++total;
            }
            require(distinct.size()==r.choices.size(),"extra destination");
            require(minimum ? r.best>=0 && r.choices[r.best].value==minimum : r.best<0,"best legal cost");
            Tree moved=t;
            SprStats stats;
            bool accepted_here=spr_step(moved,test.data,b,x,p,stats);
            require(accepted_here==bool(minimum && *minimum<original),"commit test");
            if (!accepted_here) require(t==moved,"rollback");
            else {
                ++accepted;
                require(legal(moved,b) && sankoff(moved,test.matrix)==*minimum,"rescore after commit");
            }
        }
    } catch (const std::exception& e) { throw std::runtime_error("seed="+std::to_string(91823+seed)+" "+e.what()); }
    std::cout<<"PASS SPR seeds=240 directed="<<directed<<" new="<<kinds[0]<<" single_old="<<kinds[1]
             <<" multiple_old="<<kinds[2]<<" mixed="<<kinds[3]<<" destinations="<<total<<" legal="
             <<legal_count<<" accepted="<<accepted<<'\n';
}
} // namespace
int main(int argc,char** argv) try {
    require(argc==3,"expected fixtures and scratch path");
    fixtures(fs::path(argv[1])/"spr"); random_checks();
    return 0;
} catch (const std::exception& e) {std::cerr<<"FAIL "<<e.what()<<'\n'; return 1;}
