// Only work on private copies. Never edit the original fixture set.
#include <cstdlib>
#ifdef PACKAGE_PROBE
#include <cstdio>
#include <cstring>
int main(int argc,char** argv) {
    if(argc!=2 || std::strcmp(argv[1],"--version")) return 2;
    constexpr auto revision="0000000000000000000000000000000000000000)";
    if(std::getenv("MY_TEST_OLD_VERSION")) std::printf(MY_PROGRAM_NAME " 0.0.0 (Delphy MP %s\n",revision);
    else std::printf(MY_PROGRAM_NAME " " MY_VERSION " (Delphy MP %s\n",revision);
    return std::getenv("MY_TEST_VERSION_ERROR")?3:0;
}
#else
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <stdexcept>
#include <sys/wait.h>
#include <unistd.h>
namespace fs=std::filesystem;
int main(int argc,char** argv) try {
    if(argc!=5) throw std::runtime_error("package_test CHECKER SOURCE SCRATCH PROBE");
    fs::path root=argv[2];
    auto path=(fs::path(argv[3])/"release-check-XXXXXX").string();
    if(!mkdtemp(path.data())) throw std::runtime_error("cannot create package test scratch");
    fs::path temp=fs::absolute(path),src=temp/"source",bin=temp/"binary",share=bin/"share/my-lineage";
    auto bundle=src/"MY-Lineage-handoff",tiny=bundle/"tests/tiny";
    fs::create_directories(bundle/"vendor");
    fs::create_directories(share/"examples");
    fs::create_directories(bin/"bin");
    for(auto dir:{"include","src","tests","third_party","tools"})
        fs::copy(root/dir,src/dir,fs::copy_options::recursive|fs::copy_options::copy_symlinks);
    fs::copy(root/"MY-Lineage-handoff/tests",bundle/"tests",fs::copy_options::recursive);
    fs::copy_file(root/"MY-Lineage-handoff/vendor/delphy-mp-cpp.zip",bundle/"vendor/delphy-mp-cpp.zip");
    for(auto name:{"paired.fa","paired.vcf","quartet.nwk"})
        fs::copy_file(tiny/name,share/"examples"/name);
    for(auto base:{src,bin}) {
        fs::copy_file(root/"README.md",base/"README.md");
        fs::copy(root/"docs",base/"docs",fs::copy_options::recursive);
        fs::copy(root/"licenses",(base==src?src:share)/"licenses",fs::copy_options::recursive);
    }
    fs::copy_file(root/"CMakeLists.txt",src/"CMakeLists.txt");
    auto command=bin/"bin/🧬MY-Lineage";
    std::ofstream(command)<<"\177ELFtest-only entry point";
    fs::permissions(command,fs::perms::owner_exec,fs::perm_options::add);
    auto check=[&](int expected,const char* what) {
        pid_t child=fork();
        if(child<0) throw std::runtime_error("fork failed");
        if(!child) {
            execl(argv[1],argv[1],src.c_str(),bin.c_str(),nullptr);
            _exit(127);
        }
        int rc{};
        if(waitpid(child,&rc,0)!=child || !WIFEXITED(rc) || WEXITSTATUS(rc)!=expected)
            throw std::runtime_error(what);
    };
    check(1,"unversioned ELF file accepted");
    fs::copy_file(argv[4],command,fs::copy_options::overwrite_existing);
    check(0,"unmodified fixture set refused");
    for(auto path:{src/"tests/extra.csv",src/"docs/extra.FA",bin/"docs/leaves.txt",
                   src/"third_party/result.txt",src/"tools/backup.cpp",share/"licenses/extra.txt"}) {
        std::ofstream(path)<<"synthetic\n";
        check(1,"unapproved file outside fixture subtree accepted");
        fs::remove(path);
    }
    fs::permissions(command,fs::perms::owner_exec,fs::perm_options::remove);
    check(1,"non-executable command accepted");
    fs::permissions(command,fs::perms::owner_exec,fs::perm_options::add);
    std::ofstream(bin/"docs/input.md",std::ios::app)<<"extra\n";
    check(1,"unmatched binary documentation accepted");
    fs::copy_file(src/"docs/input.md",bin/"docs/input.md",fs::copy_options::overwrite_existing);
    auto vendor="third_party/delphy-mp/CMakeLists.txt";
    std::ofstream(src/vendor,std::ios::app)<<'\n';
    check(1,"modified vendored source accepted");
    fs::copy_file(root/vendor,src/vendor,fs::copy_options::overwrite_existing);
    fs::remove(src/"src/main.cpp");
    check(1,"incomplete source package accepted");
    fs::copy_file(root/"src/main.cpp",src/"src/main.cpp");
    std::ofstream(src/"tools/release-files.txt",std::ios::app)<<"tests/local.txt\n";
    std::ofstream(src/"tests/local.txt")<<"synthetic\n";
    check(1,"untrusted project inventory accepted");
    fs::remove(src/"tests/local.txt");
    fs::copy_file(root/"tools/release-files.txt",src/"tools/release-files.txt",fs::copy_options::overwrite_existing);
    check(0,"restored clean release refused");
    // Exercise the actual shell publisher on an extracted layout, including
    // a failed compressor. No temporary directory may pollute the source.
    auto stage=temp/"install", shipped=temp/"shipping", output=shipped/"release";
    fs::create_directories(stage/"share");
    fs::create_directory(shipped);
    fs::copy(bin/"bin",stage/"bin",fs::copy_options::recursive);
    fs::copy(share,stage/"share/my-lineage",fs::copy_options::recursive);
    fs::copy(bin/"docs",stage/"share/my-lineage/docs",fs::copy_options::recursive);
    fs::copy_file(bin/"README.md",stage/"share/my-lineage/README.md");
    auto shim=temp/"shim";
    fs::create_directory(shim);
    std::ofstream(shim/"gzip")<<"#!/bin/sh\nexit 9\n";
    fs::permissions(shim/"gzip",fs::perms::owner_exec,fs::perm_options::add);
    auto build=fs::absolute(argv[1]).parent_path();
    auto package=[&](bool fail_compression,int expected,const char* flag=nullptr) {
        pid_t child=fork();
        if(child<0) throw std::runtime_error("fork failed");
        if(!child) {
            if(chdir(src.c_str())) _exit(126);
            if(flag && setenv(flag,"1",1)) _exit(126);
            if(fail_compression && setenv("PATH",(shim.string()+":/usr/bin:/bin").c_str(),1)) _exit(126);
            execlp("bash","bash","tools/package.sh",build.c_str(),stage.c_str(),output.c_str(),nullptr);
            _exit(127);
        }
        int rc{};
        if(waitpid(child,&rc,0)!=child || !WIFEXITED(rc) || WEXITSTATUS(rc)!=expected)
            throw std::runtime_error("incorrect package exit status");
        check(0,"publisher left temporary files in extracted source");
    };
    package(false,1,"MY_TEST_OLD_VERSION");
    package(false,1,"MY_TEST_VERSION_ERROR");
    if(!fs::is_empty(shipped)) throw std::runtime_error("incorrect executable was published");
    package(true,9);
    if(!fs::is_empty(shipped)) throw std::runtime_error("failed package was published");
    package(false,0);
    std::ofstream(output/"sentinel")<<"present";
    package(false,1);
    if(!fs::exists(output/"sentinel") || !fs::exists(output/"SHA256SUMS") ||
       std::distance(fs::directory_iterator(shipped),fs::directory_iterator{})!=1)
        throw std::runtime_error("repack overwrote destination or left temporary files");
    std::cout<<"PASS wrong version, failed version probe, packaging interruption, clean source and no overwrite\n";
    std::ofstream(tiny/"input.fa")<<">synthetic\nACGT\n";
    check(1,"unapproved file accepted");
    fs::remove(tiny/"input.fa");
    fs::create_directory(tiny/"private");
    check(1,"unapproved fixture directory accepted");
    fs::remove(tiny/"private");
    auto original=tiny/"paired.fa",example=share/"examples/paired.fa";
    std::ofstream(example,std::ios::app)<<'\n';
    check(1,"modified binary example accepted");
    fs::copy_file(original,example,fs::copy_options::overwrite_existing);
    std::ofstream(original,std::ios::app)<<'\n';
    check(1,"modified fixture accepted");
    fs::remove(original);
    check(1,"incomplete fixture list accepted");
    fs::copy_file(example,original);
    fs::create_symlink("paired.fa",tiny/"extra");
    check(1,"symlink accepted");
    fs::remove(tiny/"extra");
    std::ofstream(src/"tools/release-fixtures.sha256",std::ios::app)<<'\n';
    check(1,"modified manifest accepted");
    fs::remove_all(temp);
    std::cout<<"PASS original fixture bytes, unknown files, altered and absent examples, symlink and manifest\n";
    std::cout<<"PASS release paths, vendor integrity, matching documents and executable permissions\n";
    return 0;
} catch(const std::exception& e) {std::cerr<<"package_test: "<<e.what()<<'\n';return 1;}
#endif
