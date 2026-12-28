#include "delphy_internal.hpp"
#include "mylineage/search.hpp"
#include <fstream>
#include <iostream>
#include <random>
#include <iomanip>
#include <numeric>
namespace {
using namespace ml;
std::mt19937 gen(895163);
void log(const delphy::Utree& t, const Data& d, const std::mt19937& r) {
   auto tree = delphy_bridge::from_utree(t);
   auto rng = r;
   std::cout<<score(tree,d)<<'\t'<<t.count_deltas()<<'\t'<<rng()<<'\t'<<t.focus<<'\t'<<newick(tree,d);
   for(int u=0;u<t.num_tips+t.num_inner_nodes_so_far;++u){
     std::cout<<u<<'/'<<t.nodes[u].arc_to_focus<<' ';
     for(int a : t.nodes[u].arcs){
       if(a<0)continue;
       std::cout<<a<<"->"<<t.target(a)<<'=';
       std::vector<std::array<int,3>> ds;
       for(const auto& [s,d]:t.arcs[a].deltas) ds.push_back({s,int(d.from),int(d.to)});
       std::sort(ds.begin(),ds.end());
       for(auto [s,f,to]:ds) std::cout<<s<<':'<<f<<to<<',';
       std::cout<<' ';
     }
   }
   std::cout<<'\n';
}
void check(const Data& d,std::uint32_t seed) {
  std::mt19937 rng(seed);
  auto input=delphy_bridge::to_maple(d);
  auto guide=delphy::build_guide_tree(std::move(input.ref_sequence),input.tip_descs,rng);
  log(guide,d,rng);
  auto best=score(delphy_bridge::from_utree(guide),d);
  for(int i=0;i<5;++i){
    auto next=delphy::build_refined_tree(guide,input.tip_descs,rng);
    log(next,d,rng);
    auto steps=score(delphy_bridge::from_utree(next),d);
    if(steps>=best)break;
    guide=std::move(next);
    best=steps;
  }
  auto spr=delphy::spr_refine(guide,input.tip_descs,rng,[](std::int64_t a,std::int64_t m,std::int64_t cur){
    std::cout<<a<<'/'<<m<<'='<<cur<<' ';
  });
  std::cout<<spr.attempts<<' '<<spr.reattachments<<' '<<spr.plateau<<'\n';
  log(guide,d,rng);
  if(d.n()>3) {
    Tree old(d.n());
    int hub=old.node();
    int m=3+int(gen()%(d.n()-3));
    std::vector<int> ids(d.n());
    std::iota(ids.begin(),ids.end(),0);
    std::shuffle(ids.begin(),ids.end(),gen);
    for(int i=0;i<m;++i)old.link(hub,ids[i]);
    old=refine_tree(old,d);
    Constraint c(old,d,true);
    Search stages;
    auto full=extend(old,d,c,seed,1,&stages);
    std::cout<<"extended "<<stages.initial<<' '<<stages.reorder_rounds<<' '<<score(full,d)<<' '<<newick(full,d);
  }
}
}
int main(int argc,char**argv){
  if(argc!=3)return 2;
  int count=std::stoi(argv[1]);
  for(int i=0;i<count;++i){
   int n=3+int(gen()%16);
   int l=i%9==0 ? 1:1+int(gen()%96);
   std::ofstream out(argv[2]);
   std::string chars;
   switch(i%7){
    case 0: chars="A"; break;
    case 1: chars="ACGT"; break;
    case 2: chars="AGNN"; break;
    case 3: chars="ACGTNNNNN"; break;
    case 4: chars="AG"; break;
    case 5: chars=std::string(100,'A')+"GNNG"; break;
    default: chars="ACGTNNN";
   }
   for(int j=0;j<n;++j){
     std::string seq(l,'A');
     for(auto& c:seq)c=chars[gen()%chars.size()];
     if(seq.find_first_not_of('N')==std::string::npos)seq[gen()%l]='A';
     out<<">s"<<j<<'\n'<<seq<<'\n';
   }
   out.close();
   auto seed=gen();
   std::cout<<"trial="<<i<<" n="<<n<<" l="<<l<<" seed="<<seed<<" type="<<i%7<<'\n';
   check(read_data(argv[2]),seed);
  }
}
