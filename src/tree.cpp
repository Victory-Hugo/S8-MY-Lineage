#include "mylineage/tree.hpp"
#include <charconv>
#include <cmath>
#include <fstream>
#include <limits>
#include <sstream>

namespace ml {
namespace {
void ensure(bool ok, const char* msg) { if (!ok) throw Error(4, msg); }

void replace(std::vector<int>& a, int x, int y) {
    auto it = std::find(a.begin(),a.end(),x);
    ensure(it!=a.end(), "branch absent from tree");
    *it=y;
}
std::string quote(const std::string& id) {
    // Readers may translate bare underscores into spaces in Newick.
    if (id.find_first_of("_ \t\r\n()[],:;'")==std::string::npos) return id;
    std::string out("'");
    for (char c : id) {
        out+=c;
        if (c=='\'') out+=c;
    }
    return out+"'";
}

class Reader {
    const std::string& s;
    const Data& data;
    std::size_t i{};
    [[noreturn]] void fail(const std::string& what, int code=2) const {
        throw Error(code, "Newick byte "+std::to_string(i+1)+": "+what);
    }
    char peek() {
        while (i<s.size()) {
            if (s[i]=='[') {
                int depth=1;
                for (++i; i<s.size() && depth; ++i)
                    depth+=(s[i]=='[')-(s[i]==']');
                if (depth) fail("unterminated bracketed comment");
            } else if (std::isspace(static_cast<unsigned char>(s[i]))) ++i;
            else return s[i];
        }
        return 0;
    }
    std::string token() {
        auto begin=i;
        while (i<s.size() && std::string_view("()[],:;' \t\n\r\f\v").find(s[i])==std::string_view::npos)
            ++i;
        return s.substr(begin,i-begin);
    }
    std::string name() {
        if (peek()!='\'') return token();
        std::string value;
        ++i;
        while (i<s.size()) {
            char c=s[i++];
            if (c=='\'') {
                if (i==s.size() || s[i]!='\'') return value;
                ++i;
            }
            value+=c;
        }
        fail("unfinished quote");
    }
    void suffix() {
        if (peek()!=':') return;
        ++i;
        peek();
        std::string v=token();
        if (v.starts_with("+") && !v.starts_with("+-")) v.erase(0,1);
        double d{};
        auto end=v.data()+v.size();
        auto [p,ec]=std::from_chars(v.data(),end,d);
        if (ec!=std::errc{} || p!=end || !std::isfinite(d)) fail("invalid branch length");
    }
public:
    Reader(const std::string& s, const Data& d):s(s),data(d) {}
    Tree parse() {
        if (s.find('\0')!=s.npos) fail("NUL in Newick");
        if (s.starts_with("\xef\xbb\xbf")) i=3;
        Tree t(data.n());
        std::vector<int> stack;
        int root=-1, leaves=0;
        bool subtree=true;
        while (true) {
            char c=peek();
            if (subtree) {
                if (c=='(') {
                    ++i;
                    int v=t.node();
                    if (!stack.empty()) t.link(stack.back(),v);
                    else root=v;
                    stack.push_back(v);
                    continue;
                }
                if (stack.empty()) fail("expected '('");
                auto id=name();
                if (id.empty()) fail("empty leaf name");
                auto where=data.by_id.find(id);
                if (where==data.by_id.end()) fail("backbone leaf absent from input: "+id,3);
                if (t.active(where->second)) fail("duplicate backbone leaf: "+id,3);
                t.link(stack.back(),where->second);
                ++leaves;
                subtree=false;
                suffix();
            } else if (stack.empty()) {
                if (c!=';') fail("missing terminal semicolon");
                ++i;
                if (peek()) fail("expected exactly one tree");
                break;
            } else if (c==',') {
                ++i;
                subtree=true;
            } else if (c==')') {
                int u=stack.back();
                stack.pop_back();
                if (t.adj[u].size() < (u==root ? 2u : 3u)) fail("unary internal vertex");
                ++i;
                name(); // internal label/support
                suffix();
            } else fail("expected ',' or ')'");
        }
        if (leaves<3) fail("need at least three backbone leaves");
        if (t.adj[root].size()==2) {
            int a=t.adj[root][0], b=t.adj[root][1];
            t.cut(root,a); t.cut(root,b); t.link(a,b);
            // Internal IDs have not escaped yet. Keep the imported range compact.
            int last=t.size()-1;
            if (last!=root) {
                t.adj[root]=std::move(t.adj[last]);
                for (int v : t.adj[root]) replace(t.adj[v],last,root);
            }
            t.adj.pop_back();
        }
        t.validate(false);
        return t;
    }
};
} // namespace

void Tree::link(int u,int v) {
    ensure(u!=v,"self edge");
    adj.at(u).push_back(v);
    adj.at(v).push_back(u);
    ++version;
}
void Tree::cut(int u,int v) {
    for (auto [x,y] : {Edge{u,v},Edge{v,u}}) {
        auto& a=adj.at(x);
        auto it=std::find(a.begin(),a.end(),y);
        ensure(it!=a.end(),"missing arc");
        a.erase(it);
    }
    ++version;
}
int Tree::insert(int tip,int u,int v) {
    ensure(leaf(tip) && !active(tip),"invalid insertion");
    int w=node();
    cut(u,v); link(u,w); link(v,w); link(tip,w);
    return w;
}
void Tree::swap_branches(int u,int v,int x,int y) {
    ensure(u!=y && v!=x && x!=y,"invalid NNI");
    replace(adj.at(u),x,y); replace(adj.at(x),u,v);
    replace(adj.at(v),y,x); replace(adj.at(y),v,u);
    ++version;
}
bool Tree::binary() const {
    for (int u=n; u<size(); ++u) if (active(u) && adj[u].size()!=3) return false;
    return true;
}
int Tree::inner_count() const {
    int count=0;
    for (int u=n; u<size(); ++u) count+=active(u);
    return count-1;
}
Orientation::Orientation(const Tree& t, int root) : parent(t.size(),-2), order{root} {
    parent.at(root)=-1;
    for (std::size_t i=0; i<order.size(); ++i) {
        int u=order[i], back=0;
        for (int v : t.adj[u]) {
            ensure(v>=0 && v<t.size(),"invalid arc");
            if (v==parent[u]) { ++back; continue; }
            ensure(parent[v]==-2,"cycle or duplicate arc");
            parent[v]=u; order.push_back(v);
        }
        ensure(back==(u!=root),"asymmetric arc");
    }
}
int Tree::validate(bool full) const {
    int leaves=0, vertices=0, root=-1;
    for (int u=0; u<size(); ++u) {
        if (!active(u)) {
            ensure(!full || !leaf(u),"missing active leaf");
            continue;
        }
        ++vertices;
        if (leaf(u)) {
            ++leaves;
            ensure(adj[u].size()==1,"invalid terminal degree");
        } else {
            root=u;
            ensure(adj[u].size()>=3,"unsuppressed internal vertex");
        }
    }
    ensure(leaves>=3 && root>=0,"tree needs at least three leaves");
    ensure(int(Orientation(*this,root).order.size())==vertices,"disconnected tree");
    return leaves;
}
Tree parse_newick(const std::string& s,const Data& d) { return Reader(s,d).parse(); }
Tree read_tree(const fs::path& path,const Data& d) {
    std::ifstream in(path,std::ios::binary);
    if (!in || !fs::is_regular_file(path)) throw Error(5,"cannot open tree "+path.string());
    std::ostringstream buf;
    buf << in.rdbuf();
    if (in.bad()) throw Error(5,"read failed for "+path.string());
    return parse_newick(buf.str(),d);
}

Canonical::Canonical(const Tree& t, const Data& d, int leaf)
  : anchor(leaf), rank(t.n), minimum(t.size(),-1), lo(t.size(),t.n+1), hi(t.size()), children(t.size()) {
    ensure(t.n==d.n(),"inconsistent sample dictionary");
    auto less=[&](int a,int b){return d.samples[a].id < d.samples[b].id;};
    if (anchor<0) for (int x=0; x<t.n; ++x)
        if (t.active(x) && (anchor<0 || less(x,anchor))) anchor=x;
    ensure(anchor>=0 && anchor<t.n && t.active(anchor),"missing orientation leaf");
    root=t.adj[anchor][0];
    Orientation o(t,root);
    parent=std::move(o.parent);
    for (auto it=o.order.rbegin(); it!=o.order.rend(); ++it) {
        int u=*it;
        if (t.leaf(u)) minimum[u]=u;
        else {
            auto& ch=children[u];
            for (int v : t.adj[u]) if (v!=parent[u]) ch.push_back(v);
            std::sort(ch.begin(),ch.end(),[&](int v,int w){return less(minimum[v],minimum[w]);});
            minimum[u]=minimum[ch.front()];
        }
    }
    std::vector<int> stack{root};
    int r=0;
    while (!stack.empty()) {
        int u=stack.back(); stack.pop_back();
        if (u<0) {
            u=~u;
            lo[u]=lo[children[u].front()]; hi[u]=hi[children[u].back()];
            if (u!=root) inner.push_back(u);
        } else if (t.leaf(u)) rank[u]=lo[u]=hi[u]=++r;
        else {
            stack.push_back(~u);
            stack.insert(stack.end(),children[u].rbegin(),children[u].rend());
        }
    }
}
std::string newick(const Tree& t,const Data& d,int outgroup) {
    Canonical c(t,d,outgroup);
    std::string s;
    if (outgroup!=-1) s="("+quote(d.samples[outgroup].id)+",";
    std::vector<int> stack{c.root};
    while (!stack.empty()) {
        int u=stack.back(); stack.pop_back();
        if (u==-1) s+=')';
        else if (u==-2) s+=',';
        else if (t.leaf(u)) s+=quote(d.samples[u].id);
        else {
            s+='(';
            stack.push_back(-1);
            bool first=true;
            for (auto i=c.children[u].rbegin(); i!=c.children[u].rend(); ++i) if (*i!=outgroup) {
                if (!first) stack.push_back(-2);
                first=false;
                stack.push_back(*i);
            }
        }
    }
    if (outgroup!=-1) s+=')';
    return s+";\n";
}
Tree refine_tree(Tree t,const Data& d) {
    Canonical c(t,d);
    // Pair adjacent children in deterministic rounds, keeping the anchor separate.
    // Descendants must be resolved before their parent replaces their
    // incoming arcs. Otherwise a nested polytomy can restore a stale parent.
    c.inner.push_back(c.root);
    for (int u:c.inner) {
        if (t.adj[u].size()<=3) continue;
        auto ch=c.children[u];
        int parent=c.parent[u];
        if (parent<0) { parent=ch.front(); ch.erase(ch.begin()); }
        t.adj[u]={parent};
        while (ch.size()>2) {
            std::vector<int> next;
            for (std::size_t i=0; i<ch.size(); i+=2) {
                if (i+1==ch.size()) { next.push_back(ch[i]); continue; }
                int w=t.node();
                t.adj[w]={u,ch[i],ch[i+1]};
                for (int v : {ch[i],ch[i+1]}) replace(t.adj[v],u,w);
                next.push_back(w); ++t.version;
            }
            ch.swap(next);
        }
        t.adj[u].insert(t.adj[u].end(),ch.begin(),ch.end());
    }
    t.validate(false);
    return t;
}
std::string label(char kind,int i) {
    std::string s=std::to_string(i+1);
    return std::string(1,kind)+std::string(s.size()<6 ? 6-s.size() : 0,'0')+s;
}
} // namespace ml
