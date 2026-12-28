#include "ui.hpp"
#include <charconv>
#include <set>
#include <system_error>
#ifdef __linux__
#include <sys/prctl.h>
#endif
namespace {
using namespace ml;
template<class T> T number(const std::string& s,const std::string& option) {
    T v{};
    const char* end=s.data()+s.size();
    auto [p,error]=std::from_chars(s.data(),end,v);
    if (error!=std::errc{} || p!=end || s.front()=='-') throw Error(2,"invalid value for "+option+": "+s);
    return v;
}
} // namespace
int main(int argc,char** argv) try {
#ifdef __linux__
    // Linux comm includes at most 15 bytes. Keep top's name independent
    // of the filename or symlink used to launch the program.
    static_assert(sizeof(MY_PROGRAM_NAME)<=16,"program name exceeds Linux comm capacity");
    (void)::prctl(PR_SET_NAME,MY_PROGRAM_NAME,0UL,0UL,0UL);
#endif
    Options opt;
    std::set<std::string> seen;
    for (int i=1;i<argc;++i) {
        std::string key=argv[i],value;
        auto eq=key.find('=');
        if (eq!=key.npos) { value=key.substr(eq+1); key.resize(eq); }
        if (key=="-i") key="--input";
        if (key=="-o") key="--out-dir";
        if (key=="-g") key="--backbone";
        if (key=="-t") key="--threads";
        if (key=="-h") key="--help";
        if (key=="-V") key="--version";
        if (key=="-q") key="--quiet";
        if (!seen.insert(key).second) throw Error(2,"repeated option: "+key);
        if (key=="--help" || key=="--version" || key=="--quiet" || key=="--no-progress" || key=="--diagnostics" || key=="--evidence") {
            if (eq!=key.npos) throw Error(2,"unexpected value for "+key);
            if (key=="--quiet") opt.quiet=true;
            if (key=="--no-progress") opt.no_progress=true;
            if (key=="--evidence") opt.evidence=true;
            if (key=="--diagnostics") opt.diagnostics=true;
            continue;
        }
        if (key!="--input" && key!="--out-dir" && key!="--backbone" && key!="--threads" &&
            key!="--seed" && key!="--outgroup" && key!="--backbone-mode" && key!="--search" && key!="--groups" && key!="--audit-tree")
            throw Error(2,"unknown option: "+key);
        if (eq==key.npos && ++i<argc) value=argv[i];
        // A missing value must not turn the next switch into a filename.
        // Use --option=-value for a literal that resembles a switch.
        if (value.empty() || (eq==key.npos && value.size()>1 && value.front()=='-'))
            throw Error(2,"missing value for "+key);
        if (key=="--audit-tree") opt.audit_tree=value;
        if (key=="--groups") opt.groups=value;
        if (key=="--input") opt.input=value;
        if (key=="--out-dir") opt.output=value;
        if (key=="--backbone") opt.backbone=value;
        if (key=="--threads") {
            opt.threads=number<int>(value,key);
            if (opt.threads<1) throw Error(2,"--threads must be positive");
        }
        if (key=="--search") {
            if (value=="adaptive") opt.mode=SearchMode::adaptive;
            else if (value=="thorough") opt.mode=SearchMode::thorough;
            else if (value=="fast") opt.mode=SearchMode::fast;
            else throw Error(2,"expected fast, adaptive or thorough");
        }
        if (key=="--seed") opt.seed=number<std::uint32_t>(value,key);
        if (key=="--outgroup") opt.outgroup=value;
        if (key=="--backbone-mode") {
            if (value!="refine" && value!="exact") throw Error(2,"expected refine or exact");
            opt.exact=value=="exact";
        }
    }
    if (argc==1 || seen.contains("--help")) { ui::help(); return 0; }
    if (seen.contains("--version")) { ui::version(); return 0; }
    if (opt.input.empty() || opt.output.empty()) throw Error(2,"need -i INPUT and -o DIRECTORY (see --help)");
    if (seen.contains("--backbone-mode") && opt.backbone.empty()) throw Error(2,"--backbone-mode requires -g");
    if (!opt.audit_tree.empty() && (!opt.backbone.empty() || seen.contains("--search") ||
        seen.contains("--seed") || opt.diagnostics))
        throw Error(2,"--audit-tree cannot be combined with -g, --search, --seed or --diagnostics");
    run(opt);
    return 0;
} catch (const ml::Error& e) {
    ml::ui::error(e.what()); return e.code;
} catch (const std::bad_alloc&) {
    ml::ui::error("insufficient memory"); return 5;
} catch (const std::system_error& e) {
    ml::ui::error(e.what()); return 5;
} catch (const std::exception& e) {
    ml::ui::error(e.what()); return 4;
}
