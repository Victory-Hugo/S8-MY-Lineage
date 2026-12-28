// Check the formatter at exact elapsed times, then exercise the installed-style
// CLI on real pseudo-terminals. No sleeps or assumptions about frame timing.
#include "ui.hpp"
#include <cerrno>
#include <clocale>
#include <csignal>
#include <cwchar>
#include <fcntl.h>
#include <fstream>
#include <iostream>
#include <pty.h>
#include <sys/wait.h>
#include <thread>
#include <unistd.h>
#include <zlib.h>

namespace {
using namespace ml;
using Text=std::string;
using Args=std::vector<Text>;
fs::path exe,fixtures,root;
void need(bool ok,const Text& why) {
    if(!ok) throw std::runtime_error(why);
}
Text load(const fs::path& file) {
    std::ifstream in(file);
    need(bool(in),"cannot open "+file.string());
    return {std::istreambuf_iterator<char>(in),{}};
}
bool has(const Text& t,std::string_view s) {return t.find(s)!=t.npos;}
Text plain(const Text& data) {
    Text result;
    for(std::size_t i=0;i<data.size();++i) {
        if(data[i]!='\033') {result+=data[i];continue;}
        need(data.at(++i)=='[',"invalid terminal escape");
        do {++i;} while(data.at(i)==';' || (data[i]>='0' && data[i]<='9'));
        need(data[i]=='m' || data[i]=='K',"unexpected terminal command");
    }
    return result;
}
int cells(const Text& s) {
    return std::count_if(s.begin(),s.end(),[](unsigned char c){return (c&0xc0)!=0x80;});
}
// Observe the computation independently of timing, throttling and rendering.
struct Counter final:Progress {
    struct Entry { Count total{},last{},result{}; };
    std::array<Entry,static_cast<unsigned>(Phase::verify)+1> phases{};
    std::thread::id owner=std::this_thread::get_id();
    Phase current{};
    bool valid=true;
    Entry& operator[](Phase p) noexcept { return phases[static_cast<unsigned>(p)]; }
    void begin(Phase p,Count total,int) noexcept override {
        valid&=std::this_thread::get_id()==owner;
        current=p;
        (*this)[p]={total,0,0};
    }
    void update(Count value) noexcept override {
        auto& e=(*this)[current];
        valid&=std::this_thread::get_id()==owner && value>=e.last && (!e.total || value<=e.total);
        e.last=value;
    }
    void finish(Phase p,Count value) noexcept override {
        valid&=std::this_thread::get_id()==owner;
        (*this)[p].result=value;
    }
    void skip(Phase) noexcept override {valid&=std::this_thread::get_id()==owner;}
};
void counters() {
    auto file=root/"columns.fa";
    {
        std::ofstream f(file);
        for(int i=0;i<8;++i) f<<'>'<<char('A'+i)<<'\n'<<Text(211,i%2?'A':'C')<<"AAAA\n";
    }
    Counter c;
    auto data=read_data(file,&c);
    need(c[Phase::read].result==fs::file_size(file) && c[Phase::digest].last==fs::file_size(file) &&
         c[Phase::encode].last==8,"raw bytes or FASTA sample counter");
    auto compressed=root/"columns.fa.gz";
    auto source=load(file);
    auto gz=gzopen(compressed.c_str(),"wb");
    need(gz && gzwrite(gz,source.data(),unsigned(source.size()))==int(source.size()) && gzclose(gz)==Z_OK,
         "write test gzip");
    auto unpacked=read_data(compressed,&c);
    need(c[Phase::read].result==fs::file_size(compressed) && c[Phase::read].last>0 &&
         c[Phase::digest].last==fs::file_size(compressed) && unpacked.tips==data.tips,
         "gzip input counted in uncompressed bytes");
    auto search=de_novo(data,12,4,&c);
    need(c[Phase::guide].last==8 && c[Phase::reorder_pass].last==8 &&
         c[Phase::spr].result==uint64_t(search.spr.attempted),"guide, reorder or SPR counter");
    auto opt=optimize(search.tree,data,nullptr,4,&c);
    auto small=collapse(search.tree,data,nullptr,opt.final,&c);
    need(c[Phase::scan].last==211 && c[Phase::scan].total==211 && workers_used()==4 &&
         c[Phase::collapse].result==5 && small.tree.inner_count()==1,"padding, constant sites or collapsed edges");
    Constraint b(parse_newick("((A,C),(B,D));",data),data,true);
    auto addition=constrained(data,b,12,4,&c);
    need(c[Phase::restore].last==215 && c[Phase::insert].total==4 && c[Phase::insert].last==4 &&
         c[Phase::prune].result==uint64_t(addition.spr.prunes),"backbone, new-leaf or prune counter");
    need(c.valid,"worker called the renderer or a phase counter moved backwards");
    std::cout<<"PASS real counters: input, restore, insert, reorder, SPR, 4 workers and partial last word\n";
}
void formatter() {
    using namespace ui;
    const Terminal rgb{true,true,true,true},ascii{true,false,false,false};
    auto line=Meter{Phase::guide,25,100,0,2.5}.line(rgb,110);
    need(has(line,"\033[38;2;40;165;253m") && has(line,"━") && has(line,"25%") &&
         has(line,"25/100 samples") && has(line,"10.0 samples/s") && has(line,"ETA 00:08"),line);
    need(has(Meter{Phase::guide,20,100}.line({true,true,true,false},100),"\033[38;5;39m"),
         "256-color track fallback");
    auto refine=Meter{Phase::refine,9,16,2,10.0,false,false,104,19}.line(rgb,120);
    need(has(refine,"LOCAL") && has(refine,"9/16 regions") && has(refine,"MP 104") &&
         has(refine,"gain 19") && !has(refine,"ETA"),refine);
    auto bytes=Meter{Phase::read,1048576,4194304,0,0.5}.line(ascii,106);
    need(has(bytes,"1.0 MiB/4.0 MiB") && has(bytes,"2.0 MiB/s") && has(bytes,"ETA 00:02"),bytes);
    auto unknown=Meter{Phase::spr,500,0,0,3601}.line(rgb,120);
    need(!has(unknown,"%") && !has(unknown,"ETA") && has(unknown,"500 attempts") &&
         has(unknown,"01:00:01"),unknown);
    for(auto m:{Meter{Phase::read,0,100},Meter{Phase::verify,6,6,0,2},
                Meter{Phase::insert,1,5000,0,1},Meter{Phase::write,3,6,0,2},
                Meter{Phase::scan,9,0,2,0.01},Meter{Phase::insert,0,0,0,0}}) {
        auto s=m.line(rgb,120);
        need(!has(s,"100%") && !has(s,"ETA") && !has(s,"nan") && !has(s,"inf"),s);
    }
    for(int w=0;w<=160;++w) for(auto t:{ascii,rgb,Terminal{true,false,true,false}}) {
        for(auto m:{Meter{Phase::read,1024,2147483648,0,0.5},Meter{Phase::reorder_pass,502,5000,2,1.2},
                    Meter{Phase::refine,9,16,2,10.0,false,false,104,19},Meter{Phase::local_spr,3,0,1,1.4},
                    Meter{Phase::neighbors,99999999,0,9,2.1},Meter{Phase::scan,128,128,5,4.0},
                    Meter{Phase::spr,15,0,0,300.8,true},Meter{Phase::reorder,0,0,0,0,true,true},
                    Meter{Phase::collapse,0,0,0,0,true,true},Meter{Phase::write,6,6,0,0.001,true}}) {
            auto s=m.line(t,w);
            need(cells(plain(s))<=w,"meter exceeds "+std::to_string(w)+" cells: "+s);
            if(!t.color) need(!has(s,"\033"),"escape in plain meter");
            if(!t.unicode) need(cells(s)==int(s.size()),"non-ASCII in ASCII meter");
        }
    }
    std::cout<<"PASS width 0..160, real quantities and ETA, unknown totals, pending checks and skips\n";
}

enum class Mode {tty, mono, ascii, dumb, redirect};
enum class Action {none, interrupt, resize_block};
struct Capture {Text out,err; int code;};
Capture capture(Args args,Mode mode=Mode::tty,int fd=2,Action action=Action::none,
                unsigned short width=100) {
    args.insert(args.begin(),exe.string());
    std::vector<char*> cmd;
    for(auto& s:args) cmd.push_back(s.data());
    cmd.push_back(nullptr);
    int master=-1,slave=-1;
    winsize size{36,width,0,0};
    if(mode!=Mode::redirect) {
        need(openpty(&master,&slave,nullptr,nullptr,&size)==0,"openpty");
        termios settings{};
        need(tcgetattr(slave,&settings)==0,"get terminal options");
        settings.c_oflag&=~OPOST;  // observe only the carriage returns sent by the program
        need(tcsetattr(slave,TCSANOW,&settings)==0,"set terminal options");
    }
    auto pid=fork();
    need(pid>=0,"fork");
    if(!pid) {
        if(master>=0) close(master);
        if(chdir(root.c_str())!=0) _exit(125);
        for(int n:{1,2}) {
            int dst=(n==fd && slave>=0)?slave:open(n==1?"stdout":"stderr",O_CREAT|O_TRUNC|O_WRONLY,0600);
            if(dst<0 || dup2(dst,n)<0) _exit(126);
            close(dst);
        }
        setenv("TERM",mode==Mode::dumb?"dumb":"xterm-256color",1);
        setenv("COLORTERM","truecolor",1);
        setenv("LC_ALL",mode==Mode::ascii?"C":"C.UTF-8",1);
        setenv("LANG","C.UTF-8",1);
        if(mode==Mode::mono) setenv("NO_COLOR","1",1);
        else unsetenv("NO_COLOR");
        signal(SIGINT,SIG_DFL);
        execv(cmd[0],cmd.data());
        _exit(127);
    }
    Text data;
    if(slave>=0) {
        close(slave);
        char buffer[4096];
        bool changed=false;
        for(;;) {
            auto n=read(master,buffer,sizeof(buffer));
            if(n<0 && errno==EINTR) continue;
            if(!n || (n<0 && errno==EIO)) break;
            need(n>0,"pty read");
            data.append(buffer,n);
            if(!changed && action!=Action::none && has(data,"1/7 READ")) {
#ifdef __linux__
                need(load(fs::path("/proc")/std::to_string(pid)/"comm")=="🧬MY-Lineage\n",
                     "unexpected process name in Linux comm");
#endif
                if(action==Action::interrupt) need(kill(pid,SIGINT)==0,"interrupt");
                else {
                    size.ws_col=38;
                    need(ioctl(master,TIOCSWINSZ,&size)==0,"resize");
                    fs::create_directory(root/"collision");
                    std::ofstream(root/"collision/original")<<"keep";
                }
                changed=true;
            }
        }
        close(master);
        need(changed || action==Action::none,"expected a live READ row");
    }
    int status{};
    need(waitpid(pid,&status,0)==pid,"waitpid");
    return {fd==1 && slave>=0?data:load(root/"stdout"),
            fd==2 && slave>=0?data:load(root/"stderr"),
            WIFEXITED(status)?WEXITSTATUS(status):-WTERMSIG(status)};
}

void commands() {
    const auto tiny=fixtures/"tiny",fa=tiny/"paired.fa",vcf=tiny/"paired.vcf",old=tiny/"quartet.nwk";
    auto help=capture({"--help"},Mode::tty,1);
    need(help.code==0 && help.err.empty() && has(help.out,"\033[1;33mUsage") &&
         plain(help.out).starts_with("🧬MY-Lineage v") && has(plain(help.out),"🧬MY-Lineage -i <FILE>") &&
         !has(help.out,"my-lineage") &&
         has(help.out,"--search") && has(help.out,"--diagnostics") && has(help.out,"adaptive") &&
         has(help.out,"输入与输出") && has(help.out,"--no-progress") &&
         has(help.out,"--backbone-mode exact"),"grouped bilingual help");
    auto empty=capture({},Mode::mono,1);
    need(empty.code==0 && empty.out==plain(help.out),"help without arguments or color");
    need(empty.out.ends_with("--backbone-mode exact -o runs/strict\n") &&
         !has(empty.out,"Results") && !has(empty.out,"primary.nwk") &&
         !has(empty.out,"Delphy MP") && !has(empty.out,"gzip and BGZF") &&
         !has(empty.out,"single contig"),"help should end at the final example");
    if(std::setlocale(LC_CTYPE,"C.UTF-8")) {
        for(auto width:{40,56,80,100}) {
            auto text=capture({"-h"},Mode::mono,1,Action::none,width).out;
            need(has(text,"--input") && has(text,"--backbone-mode"),"truncated help");
            int column=0;
            std::mbstate_t state{};
            for(std::size_t i=0;i<text.size();) {
                wchar_t glyph{};
                auto n=std::mbrtowc(&glyph,text.data()+i,text.size()-i,&state);
                need(n>0 && n<=text.size()-i,"invalid UTF-8 help");
                column=glyph=='\n'?0:column+wcwidth(glyph);
                need(column<=width,"help too wide for "+std::to_string(width)+" columns: "+
                     text.substr(0,i+n));
                i+=n;
            }
        }
    }
    auto v=capture({"-V"},Mode::redirect);
    need(v.code==0 && v.out.starts_with("🧬MY-Lineage " MY_VERSION " (Delphy MP ") &&
         v.err.empty(),"version redirect");
    auto ansi=capture({"-i",fa,"-o","color"});
    auto cleaned=plain(ansi.err);
    need(ansi.code==0 && ansi.out.empty() && cleaned.starts_with("🧬MY-Lineage v") && has(ansi.err,"\r\033[2K") &&
         has(ansi.err,"\033[38;2;40;165;253m") && has(cleaned,"1/7 READ") &&
         has(cleaned,"2/7 GUIDE") && has(cleaned,"6/6 files") && has(cleaned,"DONE"),ansi.err);
    auto plain_text=capture({"-i",fa,"-o","mono"},Mode::mono);
    need(plain_text.code==0 && !has(plain_text.err,"\033") && has(plain_text.err,"━") &&
         has(plain_text.err,"─") && has(plain_text.err,"\r"),"no-color redraw");
    auto c=capture({"-i",vcf,"-g",old,"-o","ascii"},Mode::ascii);
    // The executable name is literal UTF-8 even when the meter is ASCII.
    auto ascii=plain(c.err);
    need(ascii.starts_with("🧬MY-Lineage "),"wrong program name in C locale");
    ascii.erase(0,std::string_view("🧬MY-Lineage").size());
    need(c.code==0 && ascii.size()==std::size_t(cells(ascii)) && has(c.err,"===") &&
         has(c.err,"2/7 INSERT") && has(c.err,"2/2 new tips"),"ASCII locale or insertion");
    auto skipped=capture({"-i",tiny/"constant.fa","-g",old,"-o","skip"},Mode::dumb);
    need(skipped.code==0 && has(skipped.err,"skip  not needed") && has(skipped.err,"WARN") &&
         !has(skipped.err,"\033") && !has(skipped.err,"\r"),"skip/warning in TERM=dumb");
    auto log=capture({"-i",fa,"-o","log"},Mode::redirect);
    need(log.code==0 && !has(log.err,"\033") && !has(log.err,"\r") && !has(log.err,"━") &&
         has(log.err,"MP final=9") && has(log.err,"legal_negative=0"),log.err);
    for(int i=1;i<=7;++i) {
        auto prefix=std::to_string(i)+"/7 ";
        need(log.err.find(prefix)!=Text::npos && log.err.find(prefix)==log.err.rfind(prefix),
             "more or less than one plain row for "+prefix);
    }
    auto evidence=capture({"-i",fa,"-o","evidence","--evidence"},Mode::mono);
    need(evidence.code==0 && evidence.err.find("Tracing branch")<evidence.err.find("7/7 WRITE") &&
         evidence.err.rfind("7/7 WRITE")<evidence.err.find("Evidence: recurrent") &&
         has(evidence.err,"Evidence: recurrent"),"evidence messages overprinted live progress");
    auto summary=capture({"-i",fa,"-o","summary","--no-progress"});
    need(summary.code==0 && has(summary.err,"INFO") && has(summary.err,"DONE") &&
         !has(summary.err,"1/7 READ") && !has(summary.err,"\r"),"summary only");
    auto silent=capture({"-q","-o","quiet","-i",fa});
    need(silent.code==0 && silent.out.empty() && silent.err.empty(),"quiet");
    for(auto name:{"mono","log","summary","quiet"})
        for(auto file:{"primary.nwk","collapsed.nwk","edges.tsv","constraints.tsv","samples.tsv"})
            need(load(root/name/file)==load(root/"color"/file),"UI modified "+Text(file));
    auto bad=capture({"--quiet","-i",tiny/"bad-index.vcf","-o","bad"});
    need(bad.code==2 && has(plain(bad.err),"ERROR  🧬MY-Lineage:") && !has(bad.err,"INFO") &&
         !has(bad.err,"DONE") && !fs::exists(root/"bad"),"quiet error");
    auto failure=capture({"-i",tiny/"bad-index.vcf","-o","invalid"});
    need(failure.code==2 && has(failure.err,"\r\033[2K\033[1;31m") &&
         !has(failure.err,"100%") && !has(failure.err,"DONE"),failure.err);
    auto unsafe=capture({"--bad\033[31m\nline"},Mode::redirect);
    need(unsafe.code==2 && has(unsafe.err,"--bad?[31m?line"),"untrusted control characters");
    for(auto flag:{"--quiet=yes","--no-progress=false","-V=yes"}) {
        auto result=capture({flag},Mode::redirect);
        need(result.code==2 && has(result.err,"ERROR"),flag);
    }
    std::cout<<"PASS CLI help, TTY color/mono/ASCII, log/summary/quiet, errors and identical tree/table data\n";
}

void interrupted() {
    const auto original=exe;
    exe=root/"short-alias";
    fs::create_symlink(original,exe);
    for(auto mode:{Mode::tty,Mode::mono}) {
        auto run=capture({"-i",fixtures/"mixed/all.fa.gz","-o","break","--search","adaptive","--diagnostics"},mode,2,Action::interrupt);
        need(run.code==-SIGINT && has(run.err,"STOP  Interrupted\n") && !has(run.err,"DONE") &&
             !fs::exists(root/"break") && (mode!=Mode::mono || !has(run.err,"\033")),run.err);
    }
    exe=original;
    // Reserve the target after the private staging directory was created.
    {
        std::ofstream f(root/"slow.fa");
        for(int i=0;i<1024;++i) f<<">t"<<i<<'\n'<<Text(4096,'A')<<'\n';
    }
    auto race=capture({"-i","slow.fa","-o","collision","--search=adaptive","--diagnostics"},Mode::tty,2,Action::resize_block);
    auto message=plain(race.err);
    need(race.code==5 && has(message,"ERROR") && !has(message,"DONE") &&
         has(message,"7/7 WRITE") && !has(message.substr(message.find("7/7 WRITE")),"100%") &&
         !fs::exists(root/"collision/run.json") && load(root/"collision/original")=="keep",message);
    auto stage=message.find("2/7 GUIDE");
    need(stage!=Text::npos && cells(message.substr(stage,message.find_first_of("\n\r",stage)-stage))<38,
         "resize ignored");
    std::cout<<"PASS interrupt with and without color, live resize, no success on publication failure\n";
}
} // namespace

int main(int argc,char** argv) try {
    need(argc==4,"ui_test EXE FIXTURES SCRATCH");
    exe=fs::absolute(argv[1]);
    fixtures=fs::absolute(argv[2]);
    root=fs::absolute(argv[3]);
    fs::create_directories(root);
    std::string pattern=(root/"session-XXXXXX").string();
    need(mkdtemp(pattern.data())!=nullptr,"test scratch directory");
    root=pattern;
    formatter();
    counters();
    commands();
    interrupted();
    fs::remove_all(root);
    return 0;
} catch(const std::exception& e) {
    std::cerr<<"ui_test: "<<e.what()<<'\n';
    return 1;
}
