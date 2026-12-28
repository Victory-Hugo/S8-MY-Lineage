#include "oracle.hpp"
using namespace oracle;
namespace {
void verify(const Data& d,const Matrix& m,const Constraint* b,Search& search) {
    auto& t=search.tree;
    require(search.post_spr==sankoff(t,m) && search.post_spr<=search.pre_spr &&
            search.pre_spr<=search.initial,"search score");
    if (b) require(legal(t,*b),"search projection");
    auto result=optimize(t,d,b);
    auto score=sankoff(t,m);
    require(score==result.final.total && !result.final.negative(true),"terminal score");
    for (auto& edge:result.final.edges) for (auto a:edge.alternatives) {
        auto candidate=t;
        candidate.swap_branches(edge.u,edge.v,a.x,a.y);
        auto actual=sankoff(candidate,m);
        require(score+a.delta==actual,"final candidate score");
        if (!b || legal(candidate,*b)) require(actual>=score,"terminal improvement");
    }
    auto c=collapse(t,d,b,result.final);
    auto parent=splits(t),small=splits(c.tree);
    require(std::includes(parent.begin(),parent.end(),small.begin(),small.end()),"collapse");
    if (b) {
        auto got=prune(c.tree,b->old),old=splits(b->old);
        require(std::includes(got.begin(),got.end(),old.begin(),old.end()) &&
                (!b->exact || got==old),"projected collapse");
    }
}
// Recursively extend every labelled tree on 3..7 leaves in a fixed order.
// This has no production counterpart and is only a quality check.
Score optimum(const Matrix& matrix,int& count) {
    Tree t(matrix.size());
    int root=t.node();
    for (int i=0;i<3;++i) t.link(root,i);
    auto visit=[&](auto&& self,const Tree& state,int next)->Score {
        if (next==state.n) { ++count; return sankoff(state,matrix); }
        Score best=INT64_MAX;
        for (auto [u,v]:edges(state)) {
            Tree trial=state;
            trial.insert(next,u,v);
            best=std::min(best,self(self,trial,next+1));
        }
        return best;
    };
    return visit(visit,t,3);
}
} // namespace
int main() try {
    int candidates=0,old_commits=0,locked=0,trees=0,tiny=0,hits=0;
    Score worst=0;
    std::int64_t sparse_moves=0;
    for (int seed=0;seed<200;++seed) try {
        Random task(seed+700);
        auto& d=task.data;
        // Keep the same observations but permute the physical leaf slots.
        std::mt19937 random(8475+seed);
        std::vector<int> order(d.n());
        std::iota(order.begin(),order.end(),0); std::shuffle(order.begin(),order.end(),random);
        Matrix m(d.n());
        for (int i=0;i<d.n();++i) m[order[i]]=task.matrix[i];
        Data data=encode(m);
        for (int i=0;i<d.n();++i) data.samples[order[i]].id=d.samples[i].id;
        data.by_id.clear();
        for (int i=0;i<d.n();++i) data.by_id[data.samples[i].id]=i;
        Constraint b(parse_newick(newick(task.old,d),data),data,task.exact);
        auto extended=constrained(data,b,seed,1);
        old_commits+=extended.spr.accepted_with_old;
        locked+=b.m==data.n();
        verify(data,m,&b,extended);
        {
            auto wide=constrained(data,b,seed,1,nullptr,Placement::wide);
            auto again=constrained(data,b,seed,3,nullptr,Placement::wide);
            require(wide.tree==again.tree && wide.post_spr==again.post_spr,"placement depends on threads");
            auto lowest=wide.pre_spr;
            for (const auto& [name,value]:wide.insertion.candidates) lowest=std::min(lowest,value);
            require(lowest==wide.pre_spr,"a better insertion candidate was discarded");
            candidates+=int(wide.insertion.candidates.size());
            for (const auto& r:wide.sparse) sparse_moves+=r.accepted;
            // The previous insertion heuristic is always one of the candidates.
            if (!wide.insertion.candidates.empty()) require(wide.pre_spr<=extended.pre_spr,"wide insertion raised MP");
            verify(data,m,&b,wide);
        }
        auto free=de_novo(data,seed,1);
        verify(data,m,nullptr,free);
        if (seed<80 && data.n()<=7) {
            auto diff=sankoff(free.tree,m)-optimum(m,trees);
            require(diff>=0,"impossible global optimum");
            ++tiny; hits+=diff==0; worst=std::max(worst,diff);
        }
    } catch (const std::exception& e) {
        throw std::runtime_error("seed "+std::to_string(seed)+" "+e.what());
    }
    require(candidates>0 && sparse_moves>0 && old_commits>0 && locked>0 && tiny==40,"pipeline coverage");
    std::cout<<"PASS random pipeline cases=200 constrained + 200 de novo, accepted_with_old="
             <<old_commits<<" all_old="<<locked<<" exhaustive_topologies="<<trees
             <<" insertion_candidates="<<candidates<<" sparse_moves="<<sparse_moves<<" optimal="<<hits<<"/"<<tiny<<" worst_gap="<<worst<<'\n';
    return 0;
} catch (const std::exception& e) {std::cerr<<"FAIL "<<e.what()<<'\n';return 1;}
