#include "evidence.hpp"
#include <fstream>
#include <numeric>
#include <set>

namespace ml::detail {
namespace {
using Counts=std::array<int,4>;
int called(const Counts& c) { return std::accumulate(c.begin(),c.end(),0); }
int states(const Counts& c) { return std::count_if(c.begin(),c.end(),[](int n){return n>0;}); }
std::string counts(const Counts& c) {
    return std::to_string(c[0])+","+std::to_string(c[1])+","+std::to_string(c[2])+","+std::to_string(c[3]);
}
std::string rate(Score a,Score n) { return n?std::to_string(double(a)/n):"NA"; }
void flag(std::string& s,const std::string& reason) {
    if (!s.empty()) s+=',';
    s+=reason;
}
std::ofstream table(const fs::path& dir,const char* name,const char* header) {
    std::ofstream f(dir/name);
    f.exceptions(std::ios::failbit|std::ios::badbit);
    f<<header<<'\n';
    return f;
}
struct Votes { int plus[2]{},minus[2]{},both{},against{}; };
Groups read_groups(const fs::path& path,const Data& d) {
    std::ifstream f(path);
    if (!f) throw Error(5,"cannot read groups TSV");
    Groups groups;
    std::map<std::string,std::set<int>> seen;
    std::string line;
    std::size_t row=0;
    while (std::getline(f,line)) {
        ++row;
        if (!line.empty() && line.back()=='\r') line.pop_back();
        if (row==1 && line=="group\tsample\trole") continue;
        auto a=line.find('\t'),b=line.rfind('\t');
        if (row==1 || a==b || line.find('\t',a+1)!=b)
            throw Error(2,"expected groups TSV group/sample/role at row "+std::to_string(row));
        auto name=line.substr(0,a),id=line.substr(a+1,b-a-1),role=line.substr(b+1);
        if (!valid_id(name)) throw Error(2,"invalid group name at row "+std::to_string(row));
        auto found=d.by_id.find(id);
        if (found==d.by_id.end() || (role!="member" && role!="ignore") ||
            !seen[name].insert(found->second).second)
            throw Error(2,"unknown sample, duplicate or invalid role at groups row "+std::to_string(row));
        auto& group=groups[name];
        (role=="member"?group.members:group.ignored).push_back(found->second);
    }
    if (f.bad()) throw Error(5,"reading groups failed");
    if (groups.empty()) throw Error(2,"empty groups table");
    for (auto& [name,g]:groups)
        if (g.members.size()<2 || d.samples.size()-g.members.size()-g.ignored.size()<2)
            throw Error(2,"group requires at least two members and two comparison samples: "+name);
    return groups;
}
// Aggregate sparse deviations and a difference array for missing intervals.
std::vector<Counts> subset(const Data& d,const std::vector<int>& ids) {
    std::vector<Counts> out(d.sites.size());
    std::vector<int> diff(d.sites.size()+1);
    for (int x:ids) {
        for (auto [j,b]:d.tips[x].mutations) ++out[j][b];
        for (auto [lo,hi]:d.tips[x].missing) { ++diff[lo]; --diff[hi]; }
    }
    int known=int(ids.size());
    for (std::size_t j=0;j<out.size();++j) {
        known-=diff[j];
        out[j][d.sites[j].ref]=known-called(out[j]);
    }
    return out;
}
void group_report(const fs::path& dir,const Groups& groups,const Data& d,const Tree& t,
                  const Scan& scan,const Collapse& c,std::vector<int>& mismatches,EvidenceSummary& summary) {
    auto fit=table(dir,"groups.tsv","group\tmembers\tother\tignored\tstate\tcrossing_edges\tnearest_edge\tside\tshared\tmissing\textra\tties\tdistinct_sides\tprimary_state\tmatching_sites\tcrossing_sites");
    auto diff=table(dir,"group_samples.tsv","group\tid\tinput_rank\treason");
    auto loci=table(dir,"group_sites.tsv","group\tcolumn\tposition\tsignal\tmember_ACGT\tother_ACGT\tmember_unknown\tother_unknown");
    auto cross=table(dir,"group_edges.tsv","group\tedge_id\tinterval_members\tinterval_other\tretained");
    Canonical a(t,d);
    for (const auto& [name,g]:groups) {
        int n=int(g.members.size()),m=d.n()-n-int(g.ignored.size());
        std::vector<int> in(d.n()+1),out(d.n()+1,1);
        out[0]=0;
        for (int x:g.members) { in[a.rank[x]]=1; out[a.rank[x]]=0; }
        for (int x:g.ignored) out[a.rank[x]]=0;
        for (int j=1;j<=d.n();++j) { in[j]+=in[j-1]; out[j]+=out[j-1]; }
        int best=-1,shared=0,extra=0,crossing=0,ties=0;
        bool reverse=false,primary_match=false,primary_cross=false;
        // In the circular DFS order of non-ignored samples an oriented
        // side is identified by its starting offset and length. Multiple
        // edges may induce exactly the same side after removing ignored tips.
        std::set<Edge> sides;
        auto consider=[&](int k,int x,int y,bool rev,int start) {
            Score cmp=Score(x)*(n+extra)-Score(shared)*(n+y);
            if (cmp<0) return;
            if (cmp>0) { ties=0; sides.clear(); }
            sides.emplace(start%(n+m),x+y);
            ++ties;
            if (!cmp && best>=0 && scan.edges[k].gap()<=scan.edges[best].gap()) return;
            best=k; shared=x; extra=y; reverse=rev;
        };
        for (int k=0;k<int(scan.edges.size());++k) {
            int v=scan.edges[k].v,lo=a.lo[v]-1,hi=a.hi[v];
            int x=in[hi]-in[lo],y=out[hi]-out[lo];
            primary_match|=(x==n && y==0) || (x==0 && y==m);
            bool retained=c.decisions[k].retained;
            if (x && x<n && y && y<m) {
                primary_cross=true;
                crossing+=retained;
                cross<<name<<'\t'<<label('E',k)<<'\t'<<x<<'\t'<<y<<'\t'<<retained<<'\n';
            }
            if (!retained || x+y<2 || n+m-x-y<2) continue;
            consider(k,x,y,false,in[lo]+out[lo]);
            consider(k,n-x,m-y,true,in[hi]+out[hi]);
        }
        bool match=shared==n && !extra;
        if (match && crossing) throw Error(4,"inconsistent group split");
        fit<<name<<'\t'<<n<<'\t'<<m<<'\t'<<g.ignored.size()<<'\t'
           <<(match?"match":crossing?"conflict":"unresolved")<<'\t'<<crossing<<'\t';
        if (best<0) fit<<"NA\tNA\tNA\tNA\tNA";
        else fit<<label('E',best)<<'\t'<<(reverse?"complement":"interval")<<'\t'
                <<shared<<'\t'<<n-shared<<'\t'<<extra;
        fit<<'\t'<<ties<<'\t'<<sides.size()<<'\t'<<(primary_match?"match":primary_cross?"conflict":"unresolved");
        if (!primary_cross) { fit<<"\tNA\tNA\n"; continue; }
        if (crossing) {
            ++summary.conflicts;
            int v=scan.edges[best].v;
            for (int x=0;x<d.n();++x) {
                int j=a.rank[x];
                bool inside=(a.lo[v]<=j && j<=a.hi[v])!=reverse;
                bool member=in[j]>in[j-1];
                if (inside==member || (!member && out[j]==out[j-1])) continue;
                if (sides.size()==1) ++mismatches[x];
                diff<<name<<'\t'<<d.samples[x].id<<'\t'<<x+1<<'\t'<<(member?"missing_member":"extra_member")<<'\n';
            }
        }
        auto members=subset(d,g.members),ignore=subset(d,g.ignored);
        int support=0,against=0;
        for (std::size_t j=0;j<d.sites.size();++j) {
            auto x=members[j],y=d.sites[j].counts;
            int common=0;
            for (int b=0;b<4;++b) { y[b]-=x[b]+ignore[j][b]; common+=x[b]>0 && y[b]>0; }
            bool clean=!common && states(x)==1 && states(y)==1 && called(x)>=2 && called(y)>=2;
            if (!clean && common<2) continue;
            if (clean) ++support; else ++against;
            loci<<name<<'\t'<<j+1<<'\t'<<d.sites[j].pos<<'\t'<<(clean?"match":"crossing")
                <<'\t'<<counts(x)<<'\t'<<counts(y)<<'\t'<<n-called(x)<<'\t'<<m-called(y)<<'\n';
        }
        fit<<'\t'<<support<<'\t'<<against<<'\n';
    }
    fit.close(); diff.close(); loci.close(); cross.close();
}
double median(std::vector<double> v) {
    std::sort(v.begin(),v.end());
    return (v[v.size()/2]+v[(v.size()-1)/2])/2;
}
double cutoff(std::vector<double> v) {
    auto mid=median(v);
    for (auto& x:v) x=std::abs(x-mid);
    return mid+3.5*1.4826*median(v);
}
} // namespace

GroupSet prepare_groups(const fs::path& path,const Data& d) {
    if (path.empty()) return {};
    GroupSet input;
    input.hash=sha256_file(path);
    input.groups=read_groups(path,d);
    if (sha256_file(path)!=input.hash) throw Error(5,"groups changed during read");
    return input;
}

EvidenceSummary write_evidence(const fs::path& dir,const GroupSet& input,
                               const Data& d,const Tree& t,const Scan& scan,const Collapse& c) {
    EvidenceSummary summary;
    fs::create_directory(dir);
    std::vector<int> mismatch(d.n());
    summary.group_hash=input.hash;
    summary.groups=input.groups.size();
    if (summary.groups) group_report(dir,input.groups,d,t,scan,c,mismatch,summary);
    auto trace=table(dir,"branch_sites.tsv","edge_id\tcolumn\tposition\tdelta1\tdelta2");
    std::vector<Votes> votes(scan.edges.size());
    auto terminal=table(dir,"sample_sites.tsv","input_rank\tcolumn\tposition\tbase\texcess_drop");
    std::vector<double> repeat(d.n());
    auto audit=trace_columns(t,d,scan,[&](int k,int j,int x,int y){
        auto& v=votes[k];
        v.plus[0]+=x>0; v.plus[1]+=y>0;
        v.minus[0]+=x<0; v.minus[1]+=y<0;
        v.both+=x>0 && y>0;
        v.against+=x<0 || y<0;
        ++summary.votes;
        trace<<label('E',k)<<'\t'<<j+1<<'\t'<<d.sites[j].pos<<'\t'<<x<<'\t'<<y<<'\n';
    },[&](int x,int j){
        const auto& m=d.tips[x].mutations;
        auto it=std::lower_bound(m.begin(),m.end(),std::pair{j,Base(0)});
        auto b=it!=m.end() && it->first==j ? it->second : d.sites[j].ref;
        // Masking the sole carrier removes a state and also lowers the
        // parsimony floor by one, so it does not explain any excess.
        bool drop=d.sites[j].counts[b]>1;
        repeat[x]+=drop;
        terminal<<x+1<<'\t'<<j+1<<'\t'<<d.sites[j].pos<<'\t'<<"ACGT"[b]<<'\t'<<drop<<'\n';
    });
    terminal.close();
    trace.close();
    auto branches=table(dir,"branches.tsv","edge_id\tretained\tprotected\tgap_raw\tstability\tsupport1\toppose1\tsupport2\toppose2\tsupport_both\toppose_any");
    for (int k=0;k<int(scan.edges.size());++k) {
        const auto& e=scan.edges[k];
        auto gap=e.gap();
        branches<<label('E',k)<<'\t'<<c.decisions[k].retained<<'\t'<<c.decisions[k].protect<<'\t'
                <<(gap?std::to_string(*gap):"NA")<<'\t';
        if (t.adj[e.u].size()!=3 || t.adj[e.v].size()!=3) {
            branches<<"polytomy\tNA\tNA\tNA\tNA\tNA\tNA\n";
            continue;
        }
        auto& v=votes[k];
        branches<<(*gap<0?"conflict":*gap==0?"tie":*gap==1?"one_site_sensitive":"stable_single_deletion");
        for (int i=0;i<2;++i) {
            if (v.plus[i]-v.minus[i]!=e.alternatives.at(i).delta)
                throw Error(4,"site votes differ from NNI score");
            branches<<'\t'<<v.plus[i]<<'\t'<<v.minus[i];
        }
        branches<<'\t'<<v.both<<'\t'<<v.against<<'\n';
    }
    branches.close();
    auto sites=table(dir,"sites.tsv","column\tposition\talleles\tACGT\tunknown\tmissing_rate\tsteps\tlower_bound\texcess\tconsistency_index\tflags");
    for (std::size_t j=0;j<d.sites.size();++j) {
        const auto& s=d.sites[j];
        int k=states(s.counts),missing=d.n()-called(s.counts),floor=std::max(k-1,0);
        int steps=audit.steps[j];
        if (steps<floor) throw Error(4,"site below lower bound");
        std::string flags;
        if (!k) flag(flags,"no_calls");
        if (Score(missing)*10>=d.n()) flag(flags,"high_missing");
        if (k>2) flag(flags,"multiallelic");
        if (steps>floor) { ++summary.recurrent; flag(flags,"excess_steps"); }
        sites<<j+1<<'\t'<<s.pos<<'\t'<<s.alleles<<'\t'<<counts(s.counts)<<'\t'<<missing<<'\t'
             <<rate(missing,d.n())<<'\t'<<steps<<'\t'<<floor<<'\t'<<steps-floor<<'\t'
             <<rate(floor,steps)<<'\t'<<(flags.empty()?"pass":flags)<<'\n';
    }
    sites.close();
    auto samples=table(dir,"samples.tsv","id\tinput_rank\tcalled\tunknown\tmissing_rate\tprivate_calls\trecurrent_terminal\texcess_drop\tunique_group_mismatches\tflags");
    std::vector<double> priv(d.n());
    // XOR the IDs of all consensus carriers. Only use the result when
    // exactly one exists. Missing runs cancel via prefix XOR.
    std::vector<int> excluded(d.sites.size()),missing(d.sites.size()+1);
    int all=0;
    for (int x=0;x<d.n();++x) {
        all^=x;
        for (auto [j,b]:d.tips[x].mutations) {
            priv[x]+=d.sites[j].counts[b]==1;
            excluded[j]^=x;
        }
        for (auto [l,r]:d.tips[x].missing) { missing[l]^=x; missing[r]^=x; }
    }
    for (std::size_t j=0;j<d.sites.size();++j) {
        all^=missing[j];
        auto& s=d.sites[j];
        if (s.counts[s.ref]==1 && called(s.counts)>1) ++priv.at(all^excluded[j]);
    }
    std::vector<double> unknown;
    for (const auto& sample:d.samples) unknown.push_back(double(sample.unknown));
    double missing_limit=cutoff(unknown);
    double private_limit=cutoff(priv),repeat_limit=cutoff(repeat);
    for (int x=0;x<d.n();++x) {
        auto& s=d.samples[x];
        std::string flags;
        if (!s.called) flag(flags,"no_calls");
        if (s.unknown*10>=Score(d.sites.size())) flag(flags,"high_missing");
        if (s.unknown>=3 && double(s.unknown)>missing_limit) flag(flags,"missing_outlier");
        if (priv[x]>=3 && priv[x]>private_limit) flag(flags,"private_outlier");
        if (repeat[x]>=3 && repeat[x]>repeat_limit) flag(flags,"recurrent_outlier");
        if (mismatch[x]) flag(flags,"group_mismatch");
        summary.flagged+=!flags.empty();
        samples<<s.id<<'\t'<<x+1<<'\t'<<s.called<<'\t'<<s.unknown<<'\t'<<rate(s.unknown,d.sites.size())
               <<'\t'<<int(priv[x])<<'\t'<<audit.terminal_repeats[x]<<'\t'<<int(repeat[x])<<'\t'<<mismatch[x]<<'\t'<<(flags.empty()?"pass":flags)<<'\n';
    }
    samples.close();
    return summary;
}
} // namespace ml::detail
