// Developer-only measurements for adding samples to a fixed backbone.
// Reads the named files, writes TSV to stdout and never creates a tree file
// unless an output path is given.
#include "mylineage/search.hpp"

#include <fstream>
#include <iostream>
#include <random>
#include <sstream>

namespace {
using namespace ml;

Tree starter(const Constraint& b,const Data& d) {
    return parse_newick(newick(b.exact ? b.old : refine_tree(b.old,d),d),d);
}
std::vector<Edge> all_edges(const Tree& t) {
    std::vector<Edge> out;
    for (int u=0;u<t.size();++u) for (int v:t.adj[u]) if (u<v) out.emplace_back(u,v);
    return out;
}
std::vector<double> numbers(const std::string& list) {
    std::vector<double> out;
    std::istringstream in(list);
    for (std::string x;std::getline(in,x,',');) out.push_back(std::stod(x));
    return out;
}

// For each stopping threshold build one complete tree. Every step-th
// insertion is also scored exactly on all edges of the tree it saw. A chosen
// edge above the exact minimum is split into two causes: the bounded search
// stopped before reaching a cheaper edge, or the current ancestral states
// ranked the edges differently from a full reconstruction.
void place(const Data& d,const Constraint& b,const std::string& scales,int step,std::uint32_t seed,int threads) {
    const auto base=starter(b,d);
    std::vector<int> order;
    for (int i=0;i<d.n();++i) if (!base.active(i)) order.push_back(i);
    std::cout<<"threshold\ttips\tmp\tseconds\tevaluated_arcs\tstopped_early\ttied\tsampled\toptimal\texcess_steps"
               "\tworst\tmissed_by_search\tmissed_by_states\tfirst_failure\n";
    for (double scale:numbers(scales)) {
        detail::InsertPlan plan;
        plan.order=order;
        plan.exhaustive=scale<=0; // zero requests a scan of every edge
        plan.scale=scale<=0?1:scale;
        std::int64_t visited=0,cutoffs=0,tied=0,sampled=0,optimal=0,excess=0,worst=0,search=0,states=0;
        std::string first="NA";
        plan.trace=[&](const detail::Insertion& x) {
            visited+=x.visited; cutoffs+=x.cutoff; tied+=x.ties>1;
        };
        // Sampling copies the tree, so keep it out of the timed run.
        const auto start=Clock::now();
        auto t=detail::insert_tips(base,d,b.anchor,plan,seed);
        const auto seconds=elapsed(start);
        b.check(t,"benchmark insertion");
        if (step>0) {
            plan.trace=nullptr;
            plan.sample=step;
            plan.observer=[&](const Tree& tree,const detail::Insertion& x) {
                ++sampled;
                auto edges=all_edges(tree);
                auto costs=detail::attachment_scores(tree,d,x.tip,b.anchor,edges,threads);
                auto best=*std::min_element(costs.begin(),costs.end());
                auto at=std::find(edges.begin(),edges.end(),ordered(x.u,x.v));
                if (at==edges.end()) throw Error(4,"chosen edge absent");
                auto loss=costs[at-edges.begin()]-best;
                if (!loss) { ++optimal; return; }
                excess+=loss;
                worst=std::max<std::int64_t>(worst,loss);
                // The same query with an unlimited queue tells the causes apart.
                (x.full_cost<x.cost?search:states)+=1;
                if (first=="NA") first=d.samples[x.tip].id+":+"+std::to_string(loss);
            };
            detail::insert_tips(base,d,b.anchor,plan,seed);
        }
        std::cout<<(scale<=0?"all":std::to_string(scale))<<'\t'<<order.size()<<'\t'<<score(t,d,threads)<<'\t'<<seconds
                 <<'\t'<<visited<<'\t'<<cutoffs<<'\t'<<tied<<'\t'<<sampled<<'\t'<<optimal<<'\t'<<excess<<'\t'<<worst
                 <<'\t'<<search<<'\t'<<states<<'\t'<<first<<std::endl;
    }
}
// Exact directed cuts with different budgets, always from the same tree.
void cuts(const Data& d,const Constraint& b,const Tree& initial,const std::string& budgets,std::uint32_t seed,int threads) {
    std::cout<<"budget\tprunes\tdestinations\taccepted\tbefore\tafter\tseconds\tstop\n";
    const auto before=score(initial,d,threads);
    for (double budget:numbers(budgets)) {
        auto t=initial;
        auto value=before;
        SprStats stats;
        const auto start=Clock::now();
        detail::exact_cuts(t,d,b,seed,int(budget),threads,stats,value);
        std::cout<<int(budget)<<'\t'<<stats.prunes<<'\t'<<stats.attempted<<'\t'<<stats.accepted<<'\t'<<before<<'\t'
                 <<value<<'\t'<<elapsed(start)<<'\t'<<stats.stop_reason<<std::endl;
    }
}
void sparse(const Data& d,const Constraint& b,const Tree& initial,const std::string& scales,std::uint32_t seed,
            int threads) {
    std::cout<<"threshold\tround\tattempts\tattempts_with_old\taccepted\taccepted_with_old\tpasses\tevaluated_arcs"
               "\tconverged\tbefore\tafter\tseconds\n";
    for (double scale:numbers(scales)) {
        auto t=initial;
        for (int round=0;round<3;++round) {
            auto r=detail::sparse_spr(t,d,b,seed+round,Score(30)*d.n(),threads,nullptr,scale);
            std::cout<<scale<<'\t'<<round+1<<'\t'<<r.attempts<<'\t'<<r.attempts_with_old<<'\t'<<r.accepted<<'\t'
                     <<r.accepted_with_old<<'\t'<<r.sweeps<<'\t'<<r.visited<<'\t'<<r.converged<<'\t'<<r.before<<'\t'
                     <<r.after<<'\t'<<r.seconds<<std::endl;
            if (r.before==r.after) break;
        }
    }
}
} // namespace

int main(int argc,char** argv) try {
    const std::string command=argc>1?argv[1]:"";
    if ((command=="place" && argc!=8) || ((command=="cuts" || command=="sparse") && argc!=8) ||
        (command!="place" && command!="cuts" && command!="sparse")) {
        std::cerr<<"insertion_benchmark place  DATA BACKBONE THRESHOLDS SAMPLE_STEP SEED THREADS\n"
                   "insertion_benchmark cuts   DATA BACKBONE TREE BUDGETS SEED THREADS\n"
                   "insertion_benchmark sparse DATA BACKBONE TREE THRESHOLDS SEED THREADS\n"
                   "Lists are comma separated. Threshold 0 evaluates every edge.\n";
        return 2;
    }
    auto d=read_data(argv[2]);
    Constraint b(read_tree(argv[3],d),d,false);
    const auto seed=std::uint32_t(std::stoul(argv[6]));
    const int threads=std::stoi(argv[7]);
    if (command=="place") { place(d,b,argv[4],std::stoi(argv[5]),seed,threads); return 0; }
    auto t=read_tree(argv[4],d);
    b.check(t,"supplied tree");
    if (command=="cuts") cuts(d,b,t,argv[5],seed,threads);
    else sparse(d,b,t,argv[5],seed,threads);
    return 0;
} catch (const std::exception& e) { std::cerr<<"FAIL "<<e.what()<<'\n'; return 1; }
