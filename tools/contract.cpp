// Numeric supplement to the unmodified handoff script. No linkage to MY-Lineage.
#include "audit.hpp"
#include <filesystem>
#include <set>
namespace fs=std::filesystem;
namespace {
using Bits=std::vector<Word>;
using Fields=std::map<std::string,std::string>;
using Table=std::vector<Fields>;
std::string bytes(const fs::path& p) {
    std::ifstream in(p);
    require(bool(in),"unreadable contract file");
    return {std::istreambuf_iterator<char>(in),{}};
}
Table rows(const fs::path& p) {
    std::istringstream input(bytes(p));
    std::string line;
    std::getline(input,line);
    auto header=split(line);
    Table table;
    while (std::getline(input,line)) {
        auto cells=split(line);
        require(cells.size()==header.size(),"ragged TSV");
        auto& row=table.emplace_back();
        for (std::size_t i=0;i<cells.size();++i) row.emplace(header[i],cells[i]);
    }
    return table;
}
struct Sets {
    std::vector<Bits> below;
    std::vector<int> ranks;
    std::size_t n{};
    int anchor{};
    Sets(const Topology& t,const Alignment& d,const Alignment& old)
      :below(t.size,Bits((old.ids.size()+63)/64)),ranks(d.names.size()),
       n(old.ids.size()),anchor(old.ids.begin()->second) {
        ranks[t.anchor]=1;
        for (const auto& [id,i]:old.ids) below[d.ids.at(id)][i/64]|=Word(1)<<(i%64);
        for (auto& f:t.post) {
            if (f.left<int(ranks.size())) ranks[f.left]=f.lo;
            if (f.right<int(ranks.size())) ranks[f.right]=f.hi;
            for (std::size_t i=0;i<below[f.node].size();++i)
                below[f.node][i]=below[f.left][i]|below[f.right][i];
        }
    }
    Bits normalize(Bits bits) const {
        if ((bits[anchor/64]>>(anchor%64))&1) {
            for (Word& value:bits) value=~value;
            if (n%64) bits.back()&=(Word(1)<<(n%64))-1;
        }
        return bits;
    }
};
std::string id_B(int i) { auto id=edge_id(i); id[0]='B'; return id; }
void large(const fs::path& source,const fs::path& results,const std::string& which) {
    auto dir=source/which;
    auto d=read_alignment((dir/"all.fa.gz").c_str());
    const auto expected=Json::parse(bytes(dir/"expected.json"));
    Alignment old;
    std::istringstream list(bytes(dir/"old.ids"));
    for (std::string name;std::getline(list,name);) old.add(name,"A");
    auto ref=orient(old,Newick((dir/"old.nwk").c_str()).parse(old));
    Sets original(ref,old,old);
    std::map<Bits,int> required;
    for (int i=0;i<int(ref.post.size())-1;++i) required.emplace(original.below[ref.post[i].node],i);
    for (auto ext:{"fa","vcf"}) {
        auto out=results/(which+"-"+ext);
        auto run=Json::parse(bytes(out/"run.json"));
        auto& topology=run.at("topology");
        auto& nni=run.at("nni");
        auto& data=run.at("data");
        require(run.at("status")=="ok" && data.at("n")==10000 && data.at("n_old")==5000 &&
                data.at("n_new")==5000 && data.at("sites_used")==expected.at("variable_sites") &&
                topology.at("required")==4997 && topology.at("primary_lost")==0 &&
                topology.at("collapsed_lost")==0 && topology.at("primary_added")==0 &&
                topology.at("collapsed_added")==0 && topology.at("removed")==0 &&
                topology.at("primary_splits")==9997 && topology.at("collapsed_splits")==9997 &&
                nni.at("positive")==9997 && nni.at("legal_negative_final")==0 &&
                run.at("spr").at("attempted_with_old")>0,"large metadata");
        auto tree=orient(d,Newick((out/"primary.nwk").c_str()).parse(d));
        auto score=evaluate(d,tree);
        require(score==expected.at("truth_fitch_steps") && score==run.at("score").at("final"),"MP score");
        auto audit=compare(tree,(out/"edges.tsv").c_str());
        require(!audit.differences && audit.checked==9997,"edge deltas");
        require(bytes(out/"primary.nwk")==bytes(out/"collapsed.nwk"),"unexpected contraction");
        Sets active(tree,d,old);
        auto samples=rows(out/"samples.tsv"),edges=rows(out/"edges.tsv"),groups=rows(out/"constraints.tsv");
        require(samples.size()==10000 && edges.size()==9997 && groups.size()==4997,"table lengths");
        std::vector<std::string> ids(groups.size());
        std::vector<int> count(groups.size());
        for (int i=0;i<10000;++i) {
            auto& row=samples[i];
            auto& name=d.names[i];
            require(row.at("id")==name && row.at("input_rank")==std::to_string(i+1) &&
                    row.at("role")== (old.ids.contains(name)?"old":"new") &&
                    row.at("primary_dfs_rank")==std::to_string(active.ranks[i]) &&
                    row.at("primary_dfs_rank")==row.at("collapsed_dfs_rank"),"sample row");
        }
        int blocked=0;
        for (int i=0;i<9997;++i) {
            auto& f=tree.post[i]; auto& row=edges[i];
            auto hit=required.find(active.normalize(active.below[f.node]));
            std::string id="NA";
            if (hit!=required.end()) {
                int index=hit->second;
                id=id_B(index);
                if (count[index]++) ids[index]+=",";
                ids[index]+=edge_id(i);
            }
            // In a binary backbone an alternate AC|BD or AD|BC is legal
            // iff its projection is trivial or already belongs to the old set.
            auto allowed=[&](int branch) {
                Bits bits=active.below[f.sibling];
                int k=0;
                for (std::size_t j=0;j<bits.size();++j) {
                    bits[j]|=active.below[branch][j]; k+=std::popcount(bits[j]);
                }
                return k<2 || k>4998 || required.contains(active.normalize(std::move(bits)));
            };
            bool l1=allowed(f.right),l2=allowed(f.left);
            std::string legal_gap="NA";
            if (l1 || l2) legal_gap=std::to_string(l1 && l2 ? std::min(f.delta1,f.delta2) :
                                                    l1 ? f.delta1 : f.delta2);
            blocked+=!l1+!l2;
            require(row.at("backbone_id")==id && row.at("edge_id")==edge_id(i) &&
                    row.at("retained")=="1" && row.at("protected")=="0" &&
                    row.at("legal1")==std::to_string(l1) && row.at("legal2")==std::to_string(l2) &&
                    row.at("n_legal")==std::to_string(l1+l2) && row.at("gap_legal")==legal_gap &&
                    row.at("evidence")=="positive" && row.at("collapsed_rank")==std::to_string(i+1) &&
                    std::min(f.delta1,f.delta2)>0,"origin, legality, rank or evidence");
        }
        for (int j=0;j<4997;++j) {
            auto& row=groups[j];
            require(count[j]>0 && row.at("backbone_id")==id_B(j) &&
                    row.at("primary_count")==std::to_string(count[j]) &&
                    row.at("retained_count")==row.at("primary_count") && row.at("forced")=="0" &&
                    row.at("old_lo")==std::to_string(ref.post[j].lo) &&
                    row.at("old_hi")==std::to_string(ref.post[j].hi) &&
                    row.at("representative_ids")==ids[j] && row.at("retained_ids")==ids[j],"group row");
        }
        std::cout<<which<<'\t'<<ext<<"\t4997\t9997\t9997\t"<<score<<"\t9997\t0\t"<<blocked;
        for (auto field:{"read_s","encode_s","backbone_s","initial_s","reorder_s","spr_s","nni_s",
                        "collapse_s","verify_s","write_s","total_s","peak_rss_mib"})
            std::cout<<'\t'<<run.at("performance").at(field);
        std::cout<<'\n';
    }
    for (auto name:{"primary.nwk","collapsed.nwk","samples.tsv","edges.tsv","constraints.tsv"})
        require(bytes(results/(which+"-fa")/name)==bytes(results/(which+"-vcf")/name),"format mismatch");
}
} // namespace
int main(int argc,char** argv) try {
    require(argc==3,"usage: contract handoff/tests completed-directory");
    fs::path source=argv[1], results=argv[2];
    for (auto [name,g]:std::map<std::string,int>{{"positive",1},{"tie",0},{"conflict",-1}}) {
        auto row=rows(results/(name+"-locked")/"edges.tsv").at(0);
        require(row.at("gap_raw")==std::to_string(g) && row.at("gap_legal")=="NA" &&
            row.at("protected")==std::to_string(g<=0) && row.at("retained")=="1","locked quartet");
        auto free=rows(results/(name+"-free")/"edges.tsv").at(0);
        require(std::stoi(free.at("gap_raw"))==std::abs(g) &&
             free.at("retained")==std::to_string(g!=0),"free quartet");
    }
    std::cout<<"dataset\tformat\told_restored\tprimary_truth\tcollapsed_truth\tmp\tpositive\tlegal_negative"
               "\tblocked_alternates\tread_s\tencode_s\tbackbone_s\tinitial_s\treorder_s\tspr_s\tnni_s"
               "\tcollapse_s\tverify_s\twrite_s\ttotal_s\tpeak_rss_mib\n";
    large(source,results,"twins"); large(source,results,"mixed");
    std::cerr<<"PASS independent scores, raw/legal alternatives, constraints, ranks and cross-format equality\n";
    return 0;
} catch (const std::exception& e) {std::cerr<<"FAIL "<<e.what()<<'\n';return 1;}
