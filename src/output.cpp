#include "ui.hpp"
#include "diagnostics.hpp"
#include <nlohmann/json.hpp>
#include <htslib/hts.h>
#include <sys/resource.h>
#include <unistd.h>
#include <cstdlib>
#include <fstream>
#include <sstream>

namespace ml {
namespace {
using Json=nlohmann::json;
class Staging {
    fs::path dest;
public:
    fs::path path;
    explicit Staging(fs::path target) : dest(fs::absolute(target)) {
        // Resolve the parent on disk: link/.. is the parent of the link's
        // target. Keep the final name separate so symlinks remain detectable.
        while (dest.has_relative_path() && (dest.filename().empty() || dest.filename()=="."))
            dest=dest.parent_path();
        fs::create_directories(dest.parent_path());
        dest=fs::canonical(dest.parent_path())/dest.filename();
        if (fs::exists(dest) && fs::equivalent(dest,fs::current_path()))
            throw Error(5,"refusing to replace the current working directory: "+dest.string());
        if (fs::is_symlink(dest) || (fs::exists(dest) && (!fs::is_directory(dest) || !fs::is_empty(dest))))
            throw Error(5,"refusing nonempty, non-directory or symlink output: "+dest.string());
        std::string pattern=(dest.parent_path()/".my-lineage.incomplete.XXXXXX").string();
        if (!::mkdtemp(pattern.data())) throw Error(5,"cannot create staging directory near "+dest.string());
        path=pattern;
    }
    ~Staging() {
        std::error_code ec;
        if (!path.empty()) fs::remove_all(path,ec);
    }
    void publish() { fs::rename(path,dest); path.clear(); }
};
void write(const fs::path& file,const std::string& text) {
    std::ofstream out(file,std::ios::binary);
    out.exceptions(std::ios::badbit|std::ios::failbit);
    out<<text;
    out.close();
}
void verify_file(const fs::path& file,const std::string& expected) {
    std::ifstream in(file,std::ios::binary);
    std::ostringstream received;
    received<<in.rdbuf();
    if (in.bad() || !in) throw Error(5,"readback failed: "+file.filename().string());
    if (received.str()!=expected) throw Error(4,"output mismatch: "+file.filename().string());
}
std::string number(std::optional<Score> n) { return n ? std::to_string(*n) : "NA"; }
using Tables=std::map<std::string,std::string>;
Tables tabulate(const Data& d,const Tree& primary,const Constraint* b,const Scan& scan,
                const Collapse& collapsed) {
    Canonical a(primary,d),c(collapsed.tree,d);
    std::ostringstream samples,edges,constraints;
    samples<<"id\tinput_rank\trole\tcalled\tunknown\thaplotype_group\tqc\tprimary_dfs_rank\tcollapsed_dfs_rank\n";
    for (int i=0;i<d.n();++i) {
        auto& s=d.samples[i];
        samples<<s.id<<'\t'<<i+1<<'\t'<<(!b?"de_novo":b->rank[i]?"old":"new")
               <<'\t'<<s.called<<'\t'<<s.unknown<<'\t'<<s.group<<"\tpass\t"
               <<a.rank[i]<<'\t'<<c.rank[i]<<'\n';
    }
    edges<<"edge_id\tlo\thi\tside_size\tdegree_u\tdegree_v\tdelta1\tdelta2\tlegal1\tlegal2"
           "\tn_alt\tn_legal\tgap_raw\tgap_legal\tevidence\tbackbone_id\tprotected\tretained"
           "\tcollapsed_rank\treason\n";
    std::vector<std::vector<int>> groups(b ? b->bounds.size() : 0);
    for (int i=0;i<int(scan.edges.size());++i) {
        const auto& e=scan.edges[i];
        const auto& choice=collapsed.decisions.at(i);
        int v=e.v;
        edges<<label('E',i)<<'\t'<<a.lo[v]<<'\t'<<a.hi[v]<<'\t'<<a.hi[v]-a.lo[v]+1
             <<'\t'<<primary.adj[e.u].size()<<'\t'<<primary.adj[v].size()<<'\t';
        auto& alt=e.alternatives;
        if (alt.size()==2)
            edges<<alt[0].delta<<'\t'<<alt[1].delta<<'\t'<<alt[0].legal<<'\t'<<alt[1].legal;
        else edges<<"NA\tNA\tNA\tNA";
        edges<<'\t'<<e.n_alt()<<'\t'<<e.n_legal()<<'\t'<<number(e.gap())<<'\t'<<number(e.gap(true))
             <<'\t'<<e.classification()<<'\t'<<(e.group<0 ? "NA" : label('B',e.group))
             <<'\t'<<choice.protect<<'\t'<<choice.retained<<'\t'
             <<(choice.retained ? std::to_string(choice.rank+1) : "NA")<<'\t'<<choice.reason<<'\n';
        if (e.group>=0) groups.at(e.group).push_back(i);
    }
    constraints<<"backbone_id\told_lo\told_hi\tprimary_count\tretained_count\trepresentative_ids"
                 "\tforced\ttie_count\tconflict_count\tworst_gap\tretained_ids\n";
    for (int i=0;i<int(groups.size());++i) {
        auto [lo,hi]=b->bounds[i];
        std::optional<Score> worst;
        int keep=0,forced=0,ties=0,conflict=0;
        std::string ids,kept_ids;
        for (int j:groups[i]) {
            auto& decision=collapsed.decisions[j];
            auto g=scan.edges[j].gap();
            if (g) {
                if (!worst || *g<*worst) worst=g;
                ties+=*g==0; conflict+=*g<0;
            }
            forced+=decision.protect;
            ids+=(ids.empty()?"":",")+label('E',j);
            if (decision.retained) {
                ++keep;
                kept_ids+=(kept_ids.empty()?"":",")+label('E',j);
            }
        }
        if (!keep || forced>1) throw Error(4,"invalid protection for "+label('B',i));
        constraints<<label('B',i)<<'\t'<<lo<<'\t'<<hi<<'\t'<<groups[i].size()<<'\t'<<keep
                   <<'\t'<<ids<<'\t'<<forced<<'\t'<<ties<<'\t'<<conflict<<'\t'<<number(worst)
                   <<'\t'<<kept_ids<<'\n';
    }
    return {{"samples.tsv",samples.str()},{"edges.tsv",edges.str()},{"constraints.tsv",constraints.str()}};
}
struct Timings {
    double nni{},collapse{},verify{},write{},backbone{},until_spr{};
};
Json metadata(const Options& o,const Data& d,const Constraint* b,const std::string& hash,
              const Search& s,const Nni& n,const Collapse& c,const Refinement& r,const Timings& t,double total) {
    auto& f=n.final;
    auto& stats=s.spr;
    int m=b ? b->m : 0, kept=c.tree.inner_count();
    Json info={
        {"schema_version","1.0"},{"program",MY_PROGRAM_NAME},{"version",MY_VERSION},{"status","ok"},
        {"seed",o.seed},{"random_engine","std::mt19937"},{"threads",o.threads},{"workers_peak",std::max(r.peak_workers,workers_used())},
        {"input_format",d.format},{"input_sha256",d.sha256},
        {"backbone_mode",b?Json(b->exact?"exact":"refine"):Json(nullptr)},
        {"backbone_sha256",b?Json(hash):Json(nullptr)},{"outgroup",o.outgroup?Json(*o.outgroup):Json(nullptr)},
        {"delphy_revision",revision},{"compiler",__VERSION__},{"htslib",hts_version()},{"notes",s.notes},
        {"data",{{"n",d.n()},{"n_old",m},{"n_new",b?Json(d.n()-m):Json(nullptr)},
            {"sites_read",d.sites_read},{"sites_used",d.sites.size()},{"constant_offset",constant_offset(d)},
            {"site_lower_bound",lower_bound(d)},{"n_haplotypes",d.n_haplotypes},{"unknown_calls",d.unknown_calls},
            {"all_unknown_sites",d.all_missing},{"skipped_by_reason",d.skipped}}},
        {"score",{{"initial",s.initial},{"pre_spr",s.pre_spr},{"post_spr",s.post_spr},{"post_nni",r.baseline},{"final",f.total}}},
        {"search",{{"mode",mode_name(r.mode)},{"baseline",r.baseline},{"gain",r.baseline-r.best},
            {"lower_bound",r.bound},{"incompatible_pairs",r.incompatible},{"disjoint_paths",r.pinned},{"bound_reached",r.best==r.bound},
            {"rounds",r.rounds},{"regions",r.regions.size()},{"accepted_regions",r.accepted},
            {"starts",r.starts},{"post_region_passes",r.rescans},{"stop_reason",r.reason},
            {"regional_stop_reason",r.regional_reason.empty()?Json(nullptr):Json(r.regional_reason)},
            {"diagnostics",o.diagnostics},{"alternatives",r.alternatives.size()},{"detail_omitted",r.dropped},
            {"candidate_evaluations",r.evaluations},{"patterns",r.patterns},{"boundary_reuses",r.cache_hits},
            {"identical_candidates",r.duplicates},{"repeated_guides",r.repeated_guides},
            {"reused_starts",r.reused_starts},{"bounded",r.bounded},{"prunes",r.spr.prunes},{"scored_destinations",r.spr.scored},
            {"spr_accepted",r.spr.accepted},{"prunes_with_old",r.spr.prunes_with_old},
            {"spr_accepted_with_old",r.spr.accepted_with_old},{"blocked_destinations",r.spr.rejected_constraints}}},
        {"reorder_rounds",s.reorder_rounds},
        {"spr",{{"attempted",stats.attempted},{"legal",stats.legal},{"accepted",stats.accepted},
            {"attempted_with_old",stats.attempted_with_old},{"legal_with_old",stats.legal_with_old},
            {"accepted_with_old",stats.accepted_with_old},{"rejected_constraints",stats.rejected_constraints},
            {"unit",b?"destination":"prune"},{"stop_reason",stats.stop_reason},{"witnesses",stats.witnesses},
            {"prunes",b?stats.prunes:stats.attempted},{"prunes_with_old",stats.prunes_with_old},
            {"scored_destinations",b?Json(stats.scored):Json(nullptr)},
            {"bounded_destinations",b?Json(stats.bounded):Json(nullptr)}}},
        {"nni",{{"accepted",n.changes.size()},{"full_passes",n.passes},{"evaluated_edges_final",f.edges.size()},
            {"legal_negative_final",f.negative(true)},{"blocked_negative_final",f.negative(false)},
            {"positive",0},{"tie",0},{"conflict",0},{"untested",0},{"moves",Json::array()}}},
        {"topology",{{"primary_binary",s.tree.binary()},{"primary_splits",f.edges.size()},
            {"collapsed_splits",kept},{"removed",int(f.edges.size())-kept},
            {"required",nullptr},{"primary_lost",nullptr},{"primary_added",nullptr},
            {"collapsed_lost",nullptr},{"collapsed_added",nullptr},{"projection_ok",nullptr},
            {"subset_ok",true},{"leaf_set_ok",true}}},
        {"performance",{{"read_s",d.read_s},{"encode_s",d.encode_s},{"backbone_s",t.backbone},
            {"initial_s",s.initial_s},{"reorder_s",s.reorder_s},{"spr_s",s.spr_s},{"through_spr_s",t.until_spr},
            {"nni_s",t.nni},{"refinement_s",r.seconds},{"collapse_s",t.collapse},{"verify_s",t.verify},{"write_s",t.write},
            {"total_s",total},{"overlap","through_spr_s and total_s are cumulative"}}}
    };
    const auto& ps=r.plateau;
    info["search"]["plateau"]={{"sweeps",ps.sweeps},{"cuts",ps.cuts},{"ties",ps.ties},
        {"uphill",ps.uphill},{"improvements",ps.improvements},{"gain",ps.gain},
        {"destinations",ps.destinations}};
    const auto& ts=r.tbr;
    info["search"]["tbr"]={{"sweeps",ts.sweeps},{"cuts",ts.cuts},{"connections",ts.connections},
        {"improvements",ts.improvements},{"gain",ts.gain}};
    const auto& as=r.addition;
    info["search"]["stepwise_addition"]={{"seeds",as.seeds},{"scores",as.scores},{"gain",as.gain}};
    const auto& bs=r.branch;
    info["search"]["branch_and_bound"]={{"windows",bs.windows},{"largest",bs.largest},
        {"complete_windows",bs.complete},{"evaluated",bs.evaluated},{"pruned",bs.pruned},
        {"blocked",bs.blocked},{"gain",bs.gain},{"whole_tree_exhausted",bs.whole}};
    const auto& nb=r.neighborhoods;
    info["search"]["neighborhoods"]={{"inspected",nb.inspected},{"largest",nb.largest},
        {"skipped",nb.skipped},{"changed",nb.changed},{"topologies",nb.topologies},
        {"legal",nb.legal},{"variable_patterns",nb.patterns},{"gain",nb.gain},
        {"whole_tree_exhausted",nb.complete}};
    auto& history=info["search"]["history"]=Json::array();
    for (const auto& l:r.regions) {
        history.push_back({{"region",l.id},{"round",l.round},{"n",l.n},{"key",l.key},{"trigger",l.trigger},{"paired_branches",l.pairs},
            {"shared_carriers",l.carriers},{"group_trials",l.group_trials},{"group_gain",l.group_gain},
            {"strategy",l.strategy},{"starts",l.starts},{"seeds",l.seeds},{"sources",l.sources},
            {"scores",l.scores},{"best_count",l.ties},{"common",l.overlaps},{"splits",l.splits},
            {"changed_tips",l.changes},{"prunes",l.prunes},{"before",l.before},{"after",l.after},
            {"accepted",l.accepted},{"stop",l.stop}});
    }
    for (const auto& e:f.edges) ++info["nni"][e.classification()].get_ref<Json::number_integer_t&>();
    for (auto& move:n.changes)
        info["nni"]["moves"].push_back({{"edge_before",label('E',move.edge)},{"candidate",move.alternative+1},
            {"before",move.before},{"after",move.after},{"version",move.version}});
    if (b) {
        auto primary=project(s.tree,*b), small=project(c.tree,*b);
        auto& top=info["topology"];
        top["required"]=b->bounds.size();
        top["primary_lost"]=primary.lost; top["primary_added"]=primary.added;
        top["collapsed_lost"]=small.lost; top["collapsed_added"]=small.added;
        top["projection_ok"]=true;
    }
    struct rusage usage{};
    if (::getrusage(RUSAGE_SELF,&usage)!=0) throw Error(5,"cannot query peak RSS");
    info["performance"]["peak_rss_mib"]=usage.ru_maxrss/1024.0;
    return info;
}
} // namespace

void run(const Options& o) {
    auto start=Clock::now();
    Staging stage(o.output);
    ui::Console console(o);
    auto* progress=console.observer();
    Timings times;
    auto d=read_data(o.input,progress);
    int outgroup=-1;
    if (o.outgroup) {
        auto it=d.by_id.find(*o.outgroup);
        if (it==d.by_id.end()) throw Error(2,"outgroup absent from data: "+*o.outgroup);
        outgroup=it->second;
    }
    std::optional<Constraint> old;
    std::string hash;
    if (!o.backbone.empty()) {
        auto begin=Clock::now();
        hash=sha256_file(o.backbone);
        old.emplace(read_tree(o.backbone,d),d,o.exact);
        if (sha256_file(o.backbone)!=hash) throw Error(5,"backbone changed while reading");
        if (project(old->old,*old).lost) throw Error(3,"backbone import mismatch");
        times.backbone=elapsed(begin);
    }
    const auto* b=old ? &*old : nullptr;
    console.input(d,b?b->m:0);
    if (auto skipped=d.sites_read-std::int64_t(d.sites.size());skipped>0)
        console.info("Skipped "+std::to_string(skipped)+" records (see run.json)");
    auto s=b ? constrained(d,*b,o.seed,o.threads,progress) : de_novo(d,o.seed,o.threads,progress);
    times.until_spr=elapsed(start);
    if (b && b->m==3) s.notes.push_back("Three old leaves imply no nontrivial unrooted split.");
    if (constant_offset(d)==lower_bound(d)) s.notes.push_back("No parsimony-informative columns.");
    for (auto& msg:s.notes) console.warn(msg);
    console.scores(s);
    auto begin=Clock::now();
    auto n=optimize(s.tree,d,b,o.threads,progress);
    if (n.final.total>s.post_spr || s.post_spr>s.pre_spr || s.pre_spr>s.initial ||
        n.final.total<lower_bound(d) || n.final.negative(true)) throw Error(4,"invalid MP trajectory");
    if (b) b->check(s.tree,"final NNI");
    times.nni=elapsed(begin);
    auto r=refine(s.tree,n,d,b,o.mode,o.seed,o.threads,o.diagnostics,progress);
    if (progress) progress->finish(Phase::nni,n.passes);
    if (o.mode!=SearchMode::fast || o.diagnostics)
        console.info(std::string("Search ")+mode_name(o.mode)+", regions="+std::to_string(r.regions.size())+
                     ", starts="+std::to_string(r.starts)+", MP="+std::to_string(r.best)+
                     ", gain="+std::to_string(r.baseline-r.best)+", alternatives="+std::to_string(r.alternatives.size()));
    if (r.dropped) console.warn("Diagnostic detail limit reached. See run.json for omitted count.");
    begin=Clock::now();
    auto c=collapse(s.tree,d,b,n.final,progress);
    times.collapse=elapsed(begin);
    begin=Clock::now();
    int files=o.diagnostics ? 9+2*int(r.alternatives.size()):6;
    if (progress) progress->begin(Phase::write,files);
    write(stage.path/"primary.nwk",newick(s.tree,d,outgroup));
    if (progress) progress->update(1);
    write(stage.path/"collapsed.nwk",newick(c.tree,d,outgroup));
    int written=2;
    if (progress) progress->update(written);
    for (auto& [name,text]:tabulate(d,s.tree,b,n.final,c)) {
        write(stage.path/name,text);
        if (progress) progress->update(++written);
    }
    std::optional<detail::ExtraFiles> extra;
    if (o.diagnostics) {
        fs::create_directory(stage.path/"alternatives");
        extra.emplace(r,d,s.tree,b,outgroup,o.threads);
        for (auto& [name,text]:extra->contents) {
            write(stage.path/name,text);
            if (progress) progress->update(++written);
        }
    }
    times.write=elapsed(begin);
    begin=Clock::now();
    if (progress) progress->begin(Phase::verify,files);
    try {
        Tree a=read_tree(stage.path/"primary.nwk",d),small=read_tree(stage.path/"collapsed.nwk",d);
        a.validate(); small.validate();
        if (b) { b->check(a,"primary readback"); b->check(small,"collapsed readback",false); }
        if (newick(a,d)!=newick(s.tree,d) || newick(small,d)!=newick(c.tree,d))
            throw Error(4,"Newick round trip changed topology");
        match_subset(a,small,d);
        int verified=2;
        if (progress) progress->update(verified);
        auto fresh=examine(a,d,b,o.threads);
        if (fresh.total!=n.final.total || fresh.negative(true)) throw Error(4,"invalid final score");
        auto recompressed=collapse(a,d,b,fresh);
        if (newick(recompressed.tree,d)!=newick(small,d)) throw Error(4,"collapse mismatch");
        for (auto& [name,text]:tabulate(d,a,b,fresh,recompressed)) {
            verify_file(stage.path/name,text);
            if (progress) progress->update(++verified);
        }
        if (extra) {
            extra->verify(stage.path,r,d,b,o.threads);
            for (auto& [name,text]:extra->contents) {
                verify_file(stage.path/name,text);
                if (progress) progress->update(++verified);
            }
        }
    } catch (const Error& e) {
        if (e.code==5) throw;
        throw Error(4,std::string("publication check: ")+e.what());
    }
    times.verify=elapsed(begin);
    auto info=metadata(o,d,b,hash,s,n,c,r,times,elapsed(start));
    auto text=info.dump(2)+"\n";
    write(stage.path/"run.json",text);
    verify_file(stage.path/"run.json",text);
    if (progress) progress->update(files);
    stage.publish();
    if (progress) progress->finish(Phase::write,files);
    console.done(o,n.final.total,n.final.edges.size(),c.tree.inner_count(),elapsed(start));
}
} // namespace ml
