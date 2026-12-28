#include "mylineage/regional_graft.hpp"
#include "oracle.hpp"

namespace {
using namespace oracle;

using IDs=std::vector<int>;

Tree build(int n,const IDs& leaves,std::mt19937& rng) {
    Tree t(n);
    int hub=t.node();
    for (int i=0;i<3;++i) t.link(leaves[i],hub);
    for (int i=3;i<int(leaves.size());++i) {
        auto e=edges(t);
        auto [a,b]=e[rng()%e.size()];
        t.insert(leaves[i],a,b);
    }
    return t;
}

// Preserve leaf IDs but permute internal slots, add an inactive slot and
// reverse the adjacency order. Tie resolution must still choose the same edge.
Tree renumber(const Tree& t) {
    Tree other(t.n);
    other.adj.resize(t.size()+1);
    auto map=[&](int u){return u<t.n ? u : t.size()+t.n-u;};
    auto e=edges(t);
    for (auto it=e.rbegin();it!=e.rend();++it) other.link(map(it->second),map(it->first));
    return other;
}

Data compact(const Matrix& m) {
    Data d=encode(m);
    for (auto& tip:d.tips) {
        std::vector<Edge> runs;
        for (auto [a,b]:tip.missing) {
            if (!runs.empty() && runs.back().second==a) runs.back().second=b;
            else runs.emplace_back(a,b);
        }
        tip.missing=std::move(runs);
    }
    return d;
}

template<class F>
void reject(F f) {
    try { f(); }
    catch (const Error& e) { require(e.code==4,"wrong regional error code"); return; }
    throw std::runtime_error("bad regional input accepted");
}

// Mask leaves outside the requested projection and contract trivial or repeated
// splits. This is independent of the product's constraint and traversal code.
Splits project_subset(const Tree& t,unsigned include) {
    Splits result;
    for (auto [u,v]:edges(t)) {
        unsigned a=side(t,u,v)&include,b=include^a;
        if ((a&(a-1)) && (b&(b-1))) result.insert(std::min(a,b));
    }
    return result;
}

struct Coverage { int cuts{},moves{},stem{},accepted{},exterior{}; } coverage;

// Enumerate moves directly on the full tree, without any compressed columns,
// surrogate tips, or product traversal. Match a directed cut using its actual
// leaves. When it is the subdivided edge, choose the half leading toward in.
void spr_oracle(const RegionalGraft& ctx,const Tree& t,Edge attachment,int x,int parent,
                int in,int out,const IDs& ids,unsigned leaves,const Matrix& m,
                const Data& d,Score before) {
    auto f=ctx.assemble(t,attachment);
    unsigned subset=side(t,x,parent),target=0;
    for (int i=0;i<t.n;++i) if (subset&(1u<<i)) target|=1u<<ids[i];
    int u=-1,p=-1;
    for (int i=0;i<f.size();++i) if (i!=in)
        for (int j:f.adj[i]) if ((side(f,i,j)&leaves)==target) {
            require(p<0,"ambiguous oracle cut");
            u=i; p=j;
        }
    require(u>=0 && !f.leaf(p),"missing oracle cut");
    coverage.exterior+=bool(side(f,u,p)&~leaves);
    f.cut(u,p);
    int a=f.adj[p][0],b=f.adj[p][1];
    f.cut(p,a); f.cut(p,b); f.link(a,b);
    std::set<std::string> optimal;
    Score minimum=before;
    int moves=0;
    auto enumerate=[&](auto&& self,int v,int from)->void {
        if (v==out) return;
        for (int w:f.adj[v]) if (w!=from) {
            if (ordered(v,w)!=ordered(a,b)) {
                Tree g=f;
                g.cut(v,w); g.link(v,p); g.link(w,p); g.link(u,p);
                auto value=sankoff(g,m);
                if (value<minimum) {minimum=value; optimal.clear();}
                if (value==minimum) optimal.insert(newick(g,d));
                ++moves;
                coverage.stem+=w==out;
            }
            self(self,w,v);
        }
    };
    enumerate(enumerate,a==out?b:a,-1);
    ++coverage.cuts; coverage.moves+=moves;
    auto run=[&](Tree candidate,Edge attach,int child,int par) {
        auto initial=candidate;
        Edge start=attach;
        Score current=before;
        SprStats stats;
        bool improved=ctx.spr(candidate,attach,child,par,current,stats);
        require(improved==(minimum<before) && current==minimum,"wrong regional SPR minimum");
        require(stats.prunes==1 && stats.attempted==moves && stats.legal==moves &&
                stats.scored==moves && stats.accepted==int(improved),"regional SPR counts");
        if (!improved)
            require(candidate==initial && attach==start,"regional SPR mutated tied or worse tree");
        auto full=ctx.assemble(candidate,attach);
        auto result=newick(full,d);
        require(sankoff(full,m)==current,"regional SPR score disagrees after assembly");
        if (improved) require(optimal.count(result),"regional SPR not a best legal destination");
        return result;
    };
    auto result=run(t,attachment,x,parent);
    auto remap=[&](int v){return v<t.n?v:t.size()+t.n-v;};
    auto reversed=Edge{remap(attachment.second),remap(attachment.first)};
    require(result==run(renumber(t),reversed,remap(x),remap(parent)),
            "regional SPR result depends on internal IDs or adjacency order");
    coverage.accepted+=minimum<before;
}

int verify(Tree& t,int in,int out,const IDs& ids,const Matrix& m,
           std::mt19937& rng,int expected_patterns=-1,bool parallel=false) {
    int k=int(ids.size()),checked=0;
    unsigned leaves=0;
    for (int i:ids) leaves|=1u<<i;
    const unsigned others=((1u<<t.n)-1)^leaves;
    auto fixed=project_subset(t,others);
    auto baseline=sankoff(t,m);
    auto d=compact(m);
    Matrix subset(k);
    std::vector<int> sites;
    for (int s=0;s<int(m.front().size());++s) {
        std::set<char> seen;
        for (int i:ids) if (m[i][s]!='N') seen.insert(m[i][s]);
        if (seen.size()<2) continue;
        sites.push_back(s);
        for (int i=0;i<k;++i) subset[i]+=m[ids[i]][s];
    }
    auto local=compact(subset);
    for (int i=0;i<k;++i) local.samples[i].id=d.samples[ids[i]].id;
    auto copy=t;
    RegionalGraft ctx(t,d,in,out,ids,local,sites,baseline,1);
    if (expected_patterns>=0)
        require(ctx.patterns()==std::size_t(expected_patterns),"pattern compression count");
    const auto& orig=ctx.original();
    Tree prior=ctx.assemble(orig,ctx.original_edge());
    require(newick(prior,d)==newick(t,d),"original attachment changed topology");
    require(sankoff(prior,m)==baseline,"original attachment changed score");
    IDs local_ids(k); std::iota(local_ids.begin(),local_ids.end(),0);
    std::shuffle(local_ids.begin(),local_ids.end(),rng);
    auto proposal=build(k,local_ids,rng);
    for (const Tree& test:{orig,proposal}) {
        auto results=ctx.scores(test);
        require(int(results.size())==2*k-3,"wrong number of attachments");
        auto options=edges(test);
        std::set<Edge> unseen(options.begin(),options.end());
        Score minimum=INT64_MAX;
        for (auto [edge,s]:results) {
            require(unseen.erase(edge)==1,"nonexistent or duplicate edge");
            Tree full=ctx.assemble(test,edge);
            require(side(full,in,out)==leaves,"region membership changed");
            require(project_subset(full,others)==fixed,"exterior topology changed");
            require(sankoff(full,m)==s,"global score differs from independent Sankoff oracle");
            require(s>=ctx.bound(),"regional lower bound overestimated an alternative");
            if (edge==ctx.original_edge() && test==orig)
                require(s==baseline,"wrong calibrated baseline");
            minimum=std::min(minimum,s);
            ++checked;
        }
        require(unseen.empty(),"untested destination");
        Edge best,again;
        require(ctx.evaluate(test,best)==minimum,"wrong minimum");
        auto other=renumber(test);
        require(ctx.evaluate(other,again)==minimum,"renumbering changed score");
        auto chosen=ctx.assemble(test,best);
        require(sankoff(chosen,m)==minimum,"returned edge does not attain minimum");
        require(newick(chosen,d)==newick(ctx.assemble(other,again),d),"unstable optimal tie");
        auto attachment=test==orig?ctx.original_edge():best;
        auto before=test==orig?baseline:minimum;
        for (int p=k;p<test.size();++p) for (int x:test.adj[p]) {
            if (parallel && x!=0) continue; // Limit the wide-column cases.
            spr_oracle(ctx,test,attachment,x,p,in,out,ids,leaves,m,d,before);
        }
        if (parallel) {
            RegionalGraft threaded(t,d,in,out,ids,local,sites,baseline,4);
            require(threaded.scores(test)==results,"thread-dependent graft scores");
            int p=test.adj[0][0];
            Tree first=test,second=test;
            Score after=before;
            Edge edge=attachment;
            SprStats stats;
            ctx.spr(first,edge,0,p,after,stats);
            threaded.spr(second,attachment,0,p,before,stats);
            require(first==second && after==before && edge==attachment,
                    "thread-dependent regional SPR result");
        }
    }
    require(t==copy,"candidate evaluation mutated the input tree");
    reject([&]{(void)ctx.assemble(orig,{0,0});});
    auto dup=ids; dup[1]=dup[0];
    reject([&]{RegionalGraft bad(t,d,in,out,dup,local,sites,baseline,1);});
    auto stale=orig;
    auto placement=ctx.original_edge();
    auto current=baseline+1;
    SprStats stats;
    reject([&]{ctx.spr(stale,placement,0,orig.adj[0][0],current,stats);});
    ++t.version;
    reject([&]{(void)ctx.scores(orig);});
    reject([&]{(void)ctx.assemble(orig,ctx.original_edge());});
    reject([&]{ctx.spr(stale,placement,0,orig.adj[0][0],baseline,stats);});
    return checked;
}

int known() {
    std::mt19937 rng(19);
    Matrix m(8);
    auto add=[&](std::string s,int count) {
        for (int i=0;i<8;++i) m[i].append(count,s[i]);
    };
    add("AACCAAAA",13); // exterior A
    add("AACCCCCC",2);  // exterior C
    add("AACCAACC",9);  // tied exterior A|C
    add("AACCNNNN",5);  // exterior unconstrained
    add("AACCNNNA",4);  // equivalent to the first group
    add("AACCACNN",3);  // equivalent to the third group
    add("ANNNACGT",7);  // locally invariant
    add("ACGTNNNN",3);  // topology-independent on the global tree
    Tree t(8);
    int in=t.node(),out=t.node();
    t.link(in,out);
    for (int i:{0,2}) {
        int v=t.node(); t.link(in,v); t.link(v,i); t.link(v,i+1);
    }
    for (int i=4;i<8;++i) t.link(out,i);
    int n=verify(t,in,out,{0,1,2,3},m,rng,4);
    return n+verify(t,in,out,{0,1,2,3},Matrix(8,"NNNNAA"),rng,0);
}

int randomized(int seed) {
    std::mt19937 rng(527u+seed);
    int k=4+int(rng()%7),exterior=1+int(rng()%8),n=k+exterior;
    IDs all(n); std::iota(all.begin(),all.end(),0);
    std::shuffle(all.begin(),all.end(),rng);
    IDs ids(all.begin(),all.begin()+k);
    auto t=build(n,ids,rng);
    auto e=edges(t);
    auto [a,b]=e[rng()%e.size()];
    int in=t.node(), out=exterior==1 ? all[k] : t.node();
    t.cut(a,b); t.link(in,a); t.link(in,b); t.link(in,out);
    if (exterior>1) {
        t.link(out,all[k]); t.link(out,all[k+1]);
        for (int i=k+2;i<n;++i) {
            if (rng()%2) t.link(out,all[i]);
            else {
                int v=all[k+rng()%(i-k)];
                t.insert(all[i],v,t.adj[v].front());
            }
        }
    }
    std::sort(ids.begin(),ids.end());
    Matrix m(n);
    int length=seed==0 ? 8193 : seed<5 ? 270 : 2+int(rng()%32);
    const char* alphabet=seed%3==0?"ACGTNN":seed%3==1?"AAAACC":"NNTTGN";
    for (auto& seq:m) {
        for (int i=0;i<length;++i) seq+=alphabet[rng()%6];
        seq+=std::string(4,seq[0]);
        seq+="ANNN";
    }
    return verify(t,in,out,ids,m,rng,-1,seed<5);
}
} // namespace

int main() try {
    int checked=known();
    for (int seed=0;seed<160;++seed) try {
        checked+=randomized(seed);
    } catch (const std::exception& e) {
        throw std::runtime_error("seed="+std::to_string(seed)+": "+e.what());
    }
    require(coverage.stem && coverage.exterior && coverage.accepted,"partial SPR coverage");
    std::cout<<"PASS T11/T12 regional extraction, reassembly and "<<checked
             <<" whole-tree attachments, "<<coverage.cuts<<" SPR cuts and "<<coverage.moves
             <<" destinations ("<<coverage.stem<<" stem, "<<coverage.accepted
             <<" strict improvements) vs independent Sankoff\n";
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
