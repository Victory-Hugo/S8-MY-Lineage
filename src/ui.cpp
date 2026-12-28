#include "ui.hpp"
#include <charconv>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <sys/ioctl.h>
#include <unistd.h>

namespace ml::ui {
namespace {
using View=std::string_view;
using Count=Progress::Count;
constexpr auto interval=std::chrono::milliseconds(125);
constexpr View cyan="1;36", green="32", yellow="1;33", purple="35", grey="90";
View env(const char* name) noexcept {
    const char* s=std::getenv(name);
    return s?View(s):View{};
}
bool utf8() noexcept {
    for (auto key:{"LC_ALL","LC_CTYPE","LANG"}) {
        auto s=env(key);
        if (s.empty()) continue;
        for (std::size_t i=0;i+3<s.size();++i) {
            if ((s[i]=='u'||s[i]=='U') && (s[i+1]=='t'||s[i+1]=='T') &&
                (s[i+2]=='f'||s[i+2]=='F') && (s.substr(i+3,1)=="8" || s.substr(i+3,2)=="-8"))
                return true;
        }
        return false;
    }
    return false;
}
int columns(int fd) noexcept {
    winsize size{};
    if (ioctl(fd,TIOCGWINSZ,&size)==0 && size.ws_col) return std::min<int>(size.ws_col,160);
    auto s=env("COLUMNS");
    if (!s.empty()) {
        int n{};
        auto [end,ec]=std::from_chars(s.data(),s.data()+s.size(),n);
        if (ec==std::errc{} && end==s.data()+s.size() && n>0) return std::min(n,160);
    }
    return 80;
}
// Keep foreign data (paths, arguments and malformed input) out of ANSI control sequences.
std::string clean(View text) {
    std::string s(text);
    for(char& c:s) if(static_cast<unsigned char>(c)<32 || c==127) c='?';
    return s;
}
// Progress glyphs (box drawing, braille and ASCII) each occupy one cell.
int meter_cells(View text) {
    return std::count_if(text.begin(),text.end(),[](unsigned char c){return (c&0xc0)!=0x80;});
}
std::string grouped(Count value) {
    auto s=std::to_string(value);
    for(int i=int(s.size())-3;i>0;i-=3) s.insert(i,1,',');
    return s;
}
std::string pad(View text,int width,bool left=false) {
    std::string blanks(std::max(0,width-int(text.size())),' ');
    return left?std::string(text)+blanks:blanks+std::string(text);
}
std::string repeat(View unit,int n) {
    std::string result;
    for(int i=0;i<n;++i) result+=unit;
    return result;
}
std::string decimal(double x,int precision=1) {
    char buf[64]{};
    std::snprintf(buf,sizeof(buf),"%.*f",precision,x);
    return buf;
}
std::string duration(double seconds,bool finished) {
    if (finished && seconds<1) return seconds<0.0001?"<0.1 ms":decimal(seconds*1000)+" ms";
    if (finished && seconds<60) return decimal(seconds,2)+" s";
    auto n=static_cast<unsigned long long>(seconds);
    char buf[64]{};
    if (n>=3600) std::snprintf(buf,sizeof(buf),"%02llu:%02llu:%02llu",n/3600,n/60%60,n%60);
    else std::snprintf(buf,sizeof(buf),"%02llu:%02llu",n/60,n%60);
    return buf;
}
std::string bytes(double n) {
    if (n<1024) return decimal(n,0)+" B";
    for(auto unit:{" KiB"," MiB"," GiB"," TiB"," PiB"," EiB"}) {
        n/=1024;
        if(n<1024) return decimal(n)+unit;
    }
    return decimal(n)+" EiB";
}
struct Stage {
    int index;
    View label,unit;
};
Stage describe(Phase p) {
    switch(p) {
        case Phase::read: return {1,"READ","bytes"};
        case Phase::encode: return {1,"ENCODE","samples"};
        case Phase::digest: return {1,"SHA256","bytes"};
        case Phase::guide: return {2,"GUIDE","samples"};
        case Phase::restore: return {2,"RESTORE","sites"};
        case Phase::insert: return {2,"INSERT","new tips"};
        case Phase::reuse: return {2,"REUSE","samples"};
        case Phase::reorder: return {3,"REORDER","rounds"};
        case Phase::rebuild: return {3,"RESTORE","sites"};
        case Phase::reorder_pass: return {3,"REORDER","samples"};
        case Phase::spr: return {4,"SPR","attempts"};
        case Phase::prune: return {4,"SPR","prunes"};
        case Phase::nni: return {5,"NNI","passes"};
        case Phase::neighbors: return {5,"NNI","proposals"};
        case Phase::scan: return {5,"NNI","sites"};
        case Phase::refine: return {5,"LOCAL","regions"};
        case Phase::local_spr: return {5,"LOCAL","prunes"};
        case Phase::collapse: return {6,"COLLAPSE","edges"};
        case Phase::write: return {7,"WRITE","files"};
        case Phase::verify: return {7,"VERIFY","files"};
    }
    return {0,"",""};
}
// A descriptive unit is always present on counts, even in compact mode.
std::string units(View name,Count n) {
    if (n!=1 || name=="bytes") return std::string(name);
    if (name=="passes") return "pass";
    return std::string(name.substr(0,name.size()-1));
}
std::string bar(const Terminal& t,int len,const Meter& meter) {
    const View fill=t.unicode?"━":"=";
    const View track=t.unicode?(t.color?"━":"─"):"-";
    int first=0, length=len;
    if(!meter.finished) {
        if(meter.total) {
            length=std::min(len-1,int((static_cast<long double>(meter.count)*len)/meter.total));
        } else {
            // A traveling segment is activity only. It encodes no guessed percentage.
            length=std::max(2,len/4);
            const int span=len-length;
            first=span-std::abs(int(meter.seconds*8)%(2*span)-span);
        }
    }
    if (meter.skipped) length=0;
    return t.paint(grey,repeat(track,first))+
           t.paint(t.truecolor?"38;2;40;165;253":"38;5;39",repeat(fill,length))+
           t.paint(grey,repeat(track,len-first-length));
}
template<bool color> void interrupt(int signal) {
    // Only async-signal-safe syscalls. SA_RESETHAND restores the normal exit status.
    constexpr View message=color?"\r\033[0m\033[2K  STOP  Interrupted\n":"\n  STOP  Interrupted\n";
    auto ignored=::write(STDERR_FILENO,message.data(),message.size());
    (void)ignored;
    ::kill(::getpid(),signal);
}
void write_message(const Terminal& t,View style,View key,View message) {
    auto line=t.paint(style,pad(key,6))+"  "+std::string(message)+"\n";
    std::fwrite(line.data(),1,line.size(),stderr);
}
void diagnostic(const Terminal& t,View style,View key,View message) {
    write_message(t,style,key,clean(message));
}
std::string divider(const Terminal& term) {
    return term.paint(grey,term.unicode?"  │  ":"  |  ");
}
} // namespace

Terminal Terminal::detect(int fd) noexcept {
    bool tty=::isatty(fd) && env("TERM")!="dumb";
    return {tty,tty && env("NO_COLOR").empty(),utf8(),
            env("COLORTERM")=="truecolor" || env("COLORTERM")=="24bit"};
}
std::string Terminal::paint(View code,View value) const {
    if (!color || value.empty()) return std::string(value);
    return "\033["+std::string(code)+"m"+std::string(value)+"\033[0m";
}
std::string Terminal::text(View en,View zh) const {
    if (unicode && !zh.empty()) return std::string(en)+" / "+std::string(zh);
    return std::string(en);
}

std::string Meter::line(const Terminal& t,int width) const {
    auto [step,name,unit]=describe(phase);
    auto label=std::to_string(step)+"/7 "+pad(name,8,true);
    const bool known=total>0;
    const bool measuring_bytes=unit=="bytes";
    std::string status;
    if (skipped) status="skip";
    else if (finished) status=known?"100%":"done";
    else if (!known || count>=total) {
        static constexpr View dots[]{"⠋","⠙","⠹","⠸","⠼","⠴","⠦","⠧","⠇","⠏"};
        auto tick=static_cast<std::uint64_t>(seconds*8);
        status=t.unicode?std::string(dots[tick%10]):std::string(1,"|/-\\"[tick%4]);
    } else status=std::to_string(std::min(99,int(static_cast<long double>(count)*100/total)))+"%";
    auto badge=t.paint(skipped?grey:finished?"1;32":"1;35",
                       ((!known || count>=total) && !finished && !skipped)?"   "+status:pad(status,4));
    auto qty=[&](Count n){return measuring_bytes?bytes(n):t.interactive?grouped(n):std::to_string(n);};
    std::string amount="  "+qty(count);
    if(known) amount+="/"+qty(total);
    if(!measuring_bytes) amount+=" "+units(unit,known?total:count);
    std::string pass=round?"  #"+std::to_string(round):"";
    std::string speed,time="  "+duration(seconds,finished),eta;
    if(!skipped && count>0 && seconds>=0.1) {
        const double rate=count/seconds;
        auto rate_unit=phase==Phase::insert?"tips":unit;
        speed="  "+(measuring_bytes ? bytes(rate) : decimal(rate,rate<100?1:0)+" "+std::string(rate_unit))+"/s";
        // A few early events can be dominated by setup or decoder read-ahead.
        // Files have very different costs, so their count is not a time model.
        if(!finished && known && step!=7 && count<total && count>1 && seconds>=0.25 &&
           static_cast<long double>(count)*100>=total)
            eta="  ETA "+duration(std::ceil((total-count)/rate),false);
    }
    if (phase==Phase::refine && local_mp>=0) {
        speed="  MP "+qty(local_mp)+"  gain "+qty(improved);
        eta.clear();
    }
    if(skipped) {
        amount=phase==Phase::reorder?"  not needed":"  no internal edges";
        time.clear();
    }
    // All fields except the bar and spinner are ASCII. Reserve one cell at
    // the right margin so even auto-wrapping PTYs keep a single live line.
    if(width<18) {
        if(width<4) return {};
        if(width<9) return badge;
        return t.paint(cyan,label.substr(0,4))+badge;
    }
    auto fixed=[&]{return int(label.size()+6+pass.size()+amount.size()+speed.size()+time.size()+eta.size());};
    // Use a stable track length within each terminal width. When an ETA
    // appears, drop secondary fields before moving the percentage column.
    int bar_width=t.interactive && width>=28?std::min(width-18,std::clamp(width-77,14,32)+2):0;
    for(auto field:{&speed,&eta,&time,&amount,&pass}) {
        if(fixed()+bar_width<=width) break;
        field->clear();
    }
    std::string result=t.paint(cyan,label);
    if (bar_width) {
        result+="  "+bar(t,bar_width-2,*this);
        // Keep elapsed times in one column once a stage is committed.
        if(finished && !time.empty()) time.insert(0,std::max(0,std::min(width,106)-fixed()-bar_width),' ');
    }
    return result+"  "+badge+t.paint(yellow,pass)+amount+
           t.paint("36",speed)+t.paint(grey,time)+t.paint("33",eta);
}

Console::Console(const Options& o)
    : term(Terminal::detect(STDERR_FILENO)), quiet(o.quiet), show(!quiet && !o.no_progress) {
    if(quiet) return;
    std::string separator=divider(term);
    std::string mode=!o.audit_tree.empty()?term.text("Audit","复核已有树"):o.backbone.empty()?term.text("De novo","从头建树"):
        o.exact?term.text("Exact","严格增样"):term.text("Refine","约束增样");
    auto heading=term.paint(cyan,MY_PROGRAM_NAME)+" "+term.paint(purple,"v" MY_VERSION)+separator+mode;
    std::string threads=std::to_string(o.threads)+(o.threads==1?" thread":" threads");
    int width=columns(STDERR_FILENO);
    if(width>=60) heading+=separator+threads;
    if(width>=72 && o.audit_tree.empty()) heading+=separator+mode_name(o.mode);
    if(width>=96 && o.audit_tree.empty()) heading+=separator+"seed "+std::to_string(o.seed);
    std::cerr<<heading<<'\n';
    info("Input     "+o.input.string());
    if(!o.backbone.empty()) info("Backbone  "+o.backbone.string());
    if(show && term.interactive) {
        struct sigaction sa{};
        if(sigaction(SIGINT,nullptr,&old_interrupt)==0 && old_interrupt.sa_handler==SIG_DFL) {
            sa.sa_handler=term.color?interrupt<true>:interrupt<false>;
            sa.sa_flags=SA_RESETHAND;
            sigemptyset(&sa.sa_mask);
            interrupt_installed=sigaction(SIGINT,&sa,nullptr)==0;
        }
    }
}
Console::~Console() {
    clear();
    if(interrupt_installed) sigaction(SIGINT,&old_interrupt,nullptr);
}
void Console::clear() noexcept {
    if(!live) return;
    if(term.color) std::fputs("\r\033[2K",stderr);
    else std::fprintf(stderr,"\r%*s\r",std::min(last_width,columns(STDERR_FILENO)-1),"");
    live=false;
}
void Console::draw() {
    if(!term.interactive && !meter.finished) return;
    int width=term.interactive?columns(STDERR_FILENO)-1:120;
    auto text=meter.line(term,width);
    if(term.interactive) {
        // Clear only the line we own. Never hide the cursor or enable a local screen.
        if(term.color) text="\r\033[2K"+text;
        else {
            auto cells=meter_cells(text);
            if(live) {
                text.insert(0,1,'\r');
                text.append(std::max(0,std::min(last_width,width)-cells),' ');
            }
            last_width=cells;
        }
    }
    if(meter.finished) text+='\n';
    live=!meter.finished;
    std::fwrite(text.data(),1,text.size(),stderr);
}
void Console::begin(Phase phase,Count total,int round) noexcept {
    if(!show) return;
    phase_start=Clock::now();
    if(!active) start=phase_start;
    active=true;
    if(!term.interactive) return;
    meter={phase,0,total,round};
    if(live) return;
    next_frame=phase_start+interval;
    try {draw();} catch(...) {clear();show=false;}
}
void Console::refinement(Score score,Score gain) noexcept {
    meter.local_mp=score;
    meter.improved=gain;
}
void Console::update(Count completed) noexcept {
    if(!show || !term.interactive) return;
    auto now=Clock::now();
    if(now<next_frame) return;
    next_frame=now+interval;
    meter.seconds=std::chrono::duration<double>(now-phase_start).count();
    meter.count=completed;
    try {draw();} catch(...) {clear();show=false;}
}
void Console::finish(Phase phase,Count count) noexcept {
    if(!show) return;
    active=false;
    const bool open=phase==Phase::spr || phase==Phase::prune || phase==Phase::nni || phase==Phase::reorder;
    meter={phase,count,open?0:count,0,elapsed(start),true,false};
    try {draw();} catch(...) {clear();show=false;}
}
void Console::skip(Phase phase) noexcept {
    if(!show) return;
    active=false;
    meter={phase,0,0,0,0,true,true};
    try {draw();} catch(...) {clear();show=false;}
}
void Console::info(View msg) const {if(!quiet) diagnostic(term,green,"INFO",msg);}
void Console::warn(View msg) const {if(!quiet) diagnostic(term,yellow,"WARN",msg);}
void Console::input(const Data& d,int old) const {
    if(quiet) return;
    if(!term.interactive) {
        info("Input "+d.format+", leaves="+std::to_string(d.n())+", sites="+
             std::to_string(d.sites.size())+", old="+std::to_string(old));
        return;
    }
    auto sep=divider(term);
    std::string line=term.paint(cyan,d.format)+sep+term.paint("1",grouped(d.n()))+" samples"+
                     sep+term.paint("1",grouped(d.sites.size()))+" "+units("sites",d.sites.size());
    if(old) line+=sep+grouped(old)+" old + "+grouped(d.n()-old)+" new";
    write_message(term,green,"INFO",line);
}
void Console::scores(const Search& s) const {
    if(quiet) return;
    if(!term.interactive) {
        info("MP initial="+std::to_string(s.initial)+" pre_spr="+std::to_string(s.pre_spr)+
             " post_spr="+std::to_string(s.post_spr));
        return;
    }
    auto arrow=term.paint(grey,term.unicode?"  →  ":"  ->  ");
    write_message(term,green,"INFO","MP  "+term.paint("1",grouped(s.initial))+" initial"+arrow+
                  term.paint("1",grouped(s.pre_spr))+" pre-SPR"+arrow+
                  term.paint("1",grouped(s.post_spr))+" post-SPR");
}
void Console::done(const Options& o,Score final,int splits,int retained,double seconds,Score negative) const {
    if(quiet) return;
    if(term.interactive) {
        auto sep=divider(term);
        write_message(term,green,"INFO","Final MP "+term.paint(cyan,grouped(final))+sep+
                      term.paint("1",grouped(retained))+"/"+grouped(splits)+" "+units("splits",splits)+
                      " kept"+sep+grouped(negative)+" legal NNI gains");
    } else {
        info("MP final="+std::to_string(final)+" splits="+std::to_string(splits)+
             " retained="+std::to_string(retained)+" legal_negative="+std::to_string(negative));
    }
    write_message(term,"1;32","DONE","Output "+term.paint("1",clean(o.output.string()))+
                  term.paint(grey,"  ("+duration(seconds,true)+")"));
}
void error(View message) noexcept {
    try {diagnostic(Terminal::detect(STDERR_FILENO),"1;31","ERROR",MY_PROGRAM_NAME ": "+std::string(message));}
    catch(...) {std::fputs(MY_PROGRAM_NAME ": command failed\n",stderr);}
}
} // namespace ml::ui

namespace ml::ui {
namespace {
// The command's DNA emoji and the Chinese help characters occupy two cells.
int cells(View s) {
    int width=0;
    for (unsigned char c:s) if(c<128 || c>=192) width+=c<128?1:2;
    return width;
}
void option(const Terminal& t,int width,View flags,View placeholder,View en,View zh) {
    constexpr int column=29;
    auto key=t.paint(green,flags);
    int length=2+int(flags.size());
    if(!placeholder.empty()) {
        key+=" "+t.paint(purple,placeholder);
        length+=1+int(placeholder.size());
    }
    int indent=width>=column+std::max(27,cells(en))?column:4;
    std::cout<<"  "<<key;
    if(indent<column) std::cout<<"\n    ";
    else std::cout<<std::string(std::max(1,column-length),' ');
    std::cout<<en;
    if(t.unicode) {
        if(indent+cells(en)+cells(zh)+3<=width) std::cout<<t.paint(grey," / ");
        else std::cout<<'\n'<<std::string(indent,' ');
        std::cout<<zh;
    }
    std::cout<<'\n';
}
void example(const Terminal& t,int width,View en,View zh,std::initializer_list<View> parts) {
    std::cout<<"  "<<t.paint(yellow,t.text(en,zh))<<"\n    "<<t.paint(green,MY_PROGRAM_NAME);
    int length=4+cells(MY_PROGRAM_NAME);
    for(auto part:parts) {
        if(length+1+cells(part)+2>width) { std::cout<<" \\\n     "; length=5; }
        std::cout<<' '<<part;
        length+=1+cells(part);
    }
    std::cout<<'\n';
}
} // namespace

void version() {
    auto t=Terminal::detect(STDOUT_FILENO);
    // Keep the uncoloured version prefix available to an offline package
    // checker without having to execute an extracted binary.
    if (!t.color) {
        std::cout<<MY_PROGRAM_NAME " " MY_VERSION " (Delphy MP "<<revision<<")\n";
        return;
    }
    std::cout<<t.paint(cyan,MY_PROGRAM_NAME)<<" "<<t.paint(purple,MY_VERSION)
             <<" (Delphy MP "<<revision<<")\n";
}
void help() {
    auto t=Terminal::detect(STDOUT_FILENO);
    int width=t.interactive?columns(STDOUT_FILENO):110;
    auto section=[&](View en,View zh) {
        std::cout<<'\n'<<t.paint(cyan,t.text(en,zh))<<'\n';
    };
    auto note=[&](int indent,View en,View zh) {
        auto blanks=std::string(indent,' ');
        std::cout<<blanks<<t.paint(grey,en);
        if(t.unicode) {
            if(indent+cells(en)+3+cells(zh)<=width) std::cout<<t.paint(grey," / ");
            else std::cout<<'\n'<<blanks;
            std::cout<<t.paint(grey,zh);
        }
        std::cout<<'\n';
    };
    std::cout<<t.paint(cyan,MY_PROGRAM_NAME)<<" "<<t.paint(purple,"v" MY_VERSION);
    if(width>=67) std::cout<<t.paint(grey,t.unicode?"  │  ":"  |  ");
    else std::cout<<'\n';
    std::cout<<t.text("Maximum-parsimony trees","最大简约法建树")<<"\n\n";
    std::cout<<t.paint(yellow,t.text("Usage","用法"))<<(width<62?"\n  ":"  ")
             <<t.paint(green,MY_PROGRAM_NAME " -i")<<" "<<t.paint(purple,"<FILE>")<<" "
             <<t.paint(green,"-o")<<" "<<t.paint(purple,"<DIR>")<<(width<43?"\n  ":" ")<<"[options]\n";
    auto row=[&](View flags,View arg,View en,View zh){option(t,width,flags,arg,en,zh);};
    section("Input & output","输入与输出");
    row("-i, --input","<FILE>","Aligned FASTA or joint VCF","已比对序列或联合分型");
    row("-o, --out-dir","<DIR>","New or empty directory","新建或空目录");
    row("    --outgroup","<ID>","Display root on this leaf","外群仅用于显示");
    section("Add samples","增样");
    row("-g, --backbone","<FILE>","Old tree in Newick format","旧树");
    row("    --backbone-mode","<MODE>","refine (default) or exact","细化或严格保留");
    note(2,"With -g, include all old and new IDs.","增样输入须含全部新旧样本。");
    section("Run options","运行选项");
    row("-t, --threads","<N>","Worker limit (default 1)","线程上限，须为正整数");
    row("    --search","<MODE>","fast (default), adaptive, thorough","快速、自适应、深度");
    row("    --audit-tree","<FILE>","Score a fixed tree with evidence","复核已有树，不搜索");
    row("    --evidence","","Trace SNPs and flag outliers","追踪位点和分支证据，筛查异常样本");
    row("    --groups","TSV","Compare groups (implies evidence)","对照分组，自动输出证据");
    row("    --diagnostics","","Report signals and alternatives","输出诊断和备选树");
    row("    --seed","<N>","uint32 (default 20261226)","随机种子");
    row("    --no-progress","","Hide progress, keep summary","只隐藏进度条");
    row("-q, --quiet","","Show errors only","仅显示错误");
    row("-h, --help","","Show this help","显示帮助");
    row("-V, --version","","Version and core revision","版本与核心修订号");
    section("Examples","常用示例");
    example(t,width,"Build from scratch","从头建树",{"-i cohort.fa.gz","-o runs/new","-t 4"});
    example(t,width,"Extend a tree","保留旧划分",{"-i all.vcf.gz","-g old.nwk","-o runs/extended"});
    example(t,width,"Keep polytomies","严格保留旧多叉",{"-i all.fa","-g old.nwk","--backbone-mode exact","-o runs/strict"});
}
} // namespace ml::ui
