#include "diagnostics.hpp"
#include <sstream>

namespace ml::detail {
namespace {
template<class T> std::string list(const std::vector<T>& v) {
    if (v.empty()) return "NA";
    std::ostringstream s;
    for (std::size_t i=0;i<v.size();++i) s<<(i?",":"")<<v[i];
    return std::move(s).str();
}
std::string edges(const std::vector<int>& v) {
    std::vector<std::string> names;
    for (int i:v) names.push_back(label('E',i));
    return list(names);
}
std::string id(int i) { return "alternative_0"+std::to_string(i+1); }
std::string path(int i) { return "alternatives/"+id(i); }
std::string regions_table(const Refinement& r) {
    std::ostringstream s;
    s<<"region\tround\tn\ttrigger\tstrategy\trepeats\tweak\tinternal\tweak_run\thigh_missing_sites"
       "\tvariable_sites\tremoved_in_probe\tcompressed_patterns\tstarts\tseeds\tsources\tscores"
       "\tbest_count\tcommon_by_start\tinternal_splits\tchanged_by_start\tprunes\tspr_improved"
       "\tbefore\tafter\tgain\taccepted\tstop\tleaf_key\tinput_ranks\tpaired_branches\tshared_carriers\tgroup_trials\tgroup_gain\n";
    for (auto& l:r.regions)
        s<<l.id<<'\t'<<l.round<<'\t'<<l.n<<'\t'<<l.trigger<<'\t'<<(l.strategy.empty()?"NA":l.strategy)
         <<'\t'<<l.repeats<<'\t'<<l.weak<<'\t'<<l.inner<<'\t'<<l.streak<<'\t'<<l.high_missing
         <<'\t'<<l.sites<<'\t'<<l.removed<<'\t'<<l.patterns<<'\t'<<l.starts<<'\t'<<list(l.seeds)
         <<'\t'<<list(l.sources)<<'\t'<<list(l.scores)<<'\t'<<l.ties<<'\t'<<list(l.overlaps)
         <<'\t'<<l.splits<<'\t'<<list(l.changes)<<'\t'<<l.prunes<<'\t'<<l.applied<<'\t'<<l.before
         <<'\t'<<l.after<<'\t'<<l.before-l.after<<'\t'<<l.accepted<<'\t'<<l.stop<<'\t'<<l.key
         <<'\t'<<list(l.input_ranks)<<'\t'<<l.pairs<<'\t'<<l.carriers<<'\t'<<l.group_trials<<'\t'<<l.group_gain<<'\n';
    return std::move(s).str();
}
} // namespace
ExtraFiles::ExtraFiles(const Refinement& r,const Data& d,const Tree& primary,const Constraint* b,
                       int outgroup,int threads) {
    contents["regions.tsv"]=regions_table(r);
    std::ostringstream sensitivity,alternatives;
    sensitivity<<"region\tkind\tposition\tend\tunit\tsample\tcount\ttotal\tfeature\tsource\tdelta\n";
    auto unit=d.format=="VCF"?"bp":"column";
    for (const auto& q:r.diagnostics) {
        sensitivity<<q.region<<'\t'<<q.kind<<'\t';
        if (q.position) sensitivity<<q.position<<'\t'<<q.end<<'\t'<<unit;
        else sensitivity<<"NA\tNA\tNA";
        sensitivity<<'\t'<<(q.sample>=0?d.samples.at(q.sample).id:"NA")<<'\t'<<q.count<<'\t'
                   <<q.total<<'\t'<<q.feature<<'\t'<<q.source<<'\t'<<q.delta<<'\n';
    }
    alternatives<<"id\tregion\tsource\tscore\tdelta\tnegative\tcommon\tlost\tadded\tchanged_samples"
                  "\tchanged_input_ranks\tlost_primary_edges\tadded_alternative_edges\tprimary\tcollapsed\n";
    std::vector<int> reference;
    if (!r.alternatives.empty()) reference=column_steps(primary,d,threads,r.best);
    for (int i=0;i<int(r.alternatives.size());++i) {
        const auto& a=r.alternatives[i];
        a.tree.validate();
        if (b) b->check(a.tree,"alternative");
        auto scan=examine(a.tree,d,b,threads);
        if (scan.total!=a.value || scan.total<r.best) throw Error(4,"alternate MP score mismatch");
        negative.push_back(scan.negative(true));
        auto small=diagnostic_collapse(a.tree,d,b,scan);
        auto diff=differences(primary,a.tree,d);
        if (!diff.lost && !diff.added) throw Error(4,"alternative duplicates primary");
        auto nwk=path(i)+".primary.nwk",folded=path(i)+".collapsed.nwk";
        contents[nwk]=newick(a.tree,d,outgroup);
        contents[folded]=newick(small.tree,d,outgroup);
        std::vector<int> ranks;
        auto raw=column_steps(a.tree,d,threads,scan.total);
        for (std::size_t j=0;j<raw.size();++j) if (raw[j]!=reference[j]) {
            sensitivity<<a.region<<"\tsite_delta\t"<<d.sites[j].pos<<'\t'<<d.sites[j].pos<<'\t'
                       <<unit<<"\tNA\t"<<raw[j]<<'\t'<<reference[j]<<"\tinput_site_"<<j+1<<'\t'
                       <<id(i)<<'\t'<<raw[j]-reference[j]<<'\n';
        }
        for (int v:diff.tips) {
            ranks.push_back(v+1);
            sensitivity<<a.region<<"\tplacement\tNA\tNA\tNA\t"<<d.samples[v].id
                       <<"\t1\t1\talternate_vs_primary\t"<<id(i)<<'\t'<<scan.total-r.best<<'\n';
        }
        alternatives<<id(i)<<'\t'<<a.region<<'\t'<<a.source<<'\t'<<a.value<<'\t'<<a.value-r.best
                    <<'\t'<<negative.back()<<'\t'<<diff.common<<'\t'<<diff.lost<<'\t'<<diff.added
                    <<'\t'<<ranks.size()<<'\t'<<list(ranks)<<'\t'<<edges(diff.missing_edges)
                    <<'\t'<<edges(diff.extra_edges)<<'\t'<<nwk<<'\t'<<folded<<'\n';
    }
    contents["sensitivity.tsv"]=std::move(sensitivity).str();
    contents["alternatives.tsv"]=std::move(alternatives).str();
}
void ExtraFiles::verify(const fs::path& dir,const Refinement& r,const Data& d,const Constraint* b,
                        int threads) const {
    for (int i=0;i<int(r.alternatives.size());++i) {
        auto a=read_tree(dir/(path(i)+".primary.nwk"),d);
        auto small=read_tree(dir/(path(i)+".collapsed.nwk"),d);
        a.validate(); small.validate();
        if (b) { b->check(a,"alternate readback"); b->check(small,"alternate collapse readback",false); }
        match_subset(a,small,d);
        auto check=examine(a,d,b,threads);
        auto& expected=r.alternatives[i];
        if (check.total!=expected.value || check.negative(true)!=negative[i] ||
            newick(a,d)!=expected.signature ||
            newick(diagnostic_collapse(a,d,b,check).tree,d)!=newick(small,d))
            throw Error(4,"alternative readback changed topology, score or support");
    }
}
} // namespace ml::detail
