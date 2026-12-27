// Black-box contract checks. This executable does not link the product.
#include <nlohmann/json.hpp>
#include <zlib.h>
#include <sys/wait.h>
#include <unistd.h>
#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <random>
#include <set>
#include <sstream>

namespace fs=std::filesystem;
using Json=nlohmann::json;
using Args=std::vector<std::string>;
namespace {
fs::path exe,checker,root,fixtures;
int runs=0;
void need(bool value,const std::string& msg) {
    if (!value) throw std::runtime_error(msg);
}
void save(const fs::path& path,const std::string& data) {
    std::ofstream f(path); f.exceptions(std::ios::failbit|std::ios::badbit);
    f<<data;
}
std::string read(const fs::path& path) {
    std::ifstream in(path);
    need(bool(in),path.string());
    return {std::istreambuf_iterator<char>(in),{}};
}
void invoke(const fs::path& bin,Args args,int expected=0,const fs::path& cwd={}) {
    args.insert(args.begin(),bin.string());
    std::vector<char*> cmd;
    for (auto& s:args) cmd.push_back(s.data());
    cmd.push_back(nullptr);
    auto pid=fork();
    need(pid>=0,"fork failed");
    if (!pid) {
        if (!freopen((root/"command.log").c_str(),"a",stderr) || dup2(2,1)<0) _exit(126);
        if (!cwd.empty() && chdir(cwd.c_str())<0) _exit(126);
        execv(cmd[0],cmd.data()); _exit(127);
    }
    int rc=-1;
    need(waitpid(pid,&rc,0)==pid,"waitpid failed");
    if (!WIFEXITED(rc) || WEXITSTATUS(rc)!=expected) {
        for (auto& s:args) std::cerr<<s<<' ';
        throw std::runtime_error("unexpected status "+std::to_string(rc)+" (see "+(root/"command.log").string()+")");
    }
}
Json process(const fs::path& in,const std::string& tag,Args extra={},int rc=0) {
    auto dir=root/tag;
    extra.insert(extra.end(),{"--input",in,"-o",dir});
    invoke(exe,extra,rc); ++runs;
    if (rc) {
        need(!fs::exists(dir/"run.json"),"success metadata after error");
        return nullptr;
    }
    for (auto* name:{"primary.nwk","collapsed.nwk","edges.tsv","constraints.tsv","samples.tsv","run.json"})
        need(fs::file_size(dir/name)>0,"missing output "+std::string(name));
    auto j=Json::parse(read(dir/"run.json"));
    auto& t=j.at("topology");
    auto& s=j.at("score");
    need(j["status"]=="ok" && j.at("program")=="🧬MY-Lineage" && j.at("version")==EXPECTED_VERSION &&
         t["leaf_set_ok"] && t["subset_ok"] &&
         j.at("nni").at("legal_negative_final")==0 && s.at("post_spr")<=s.at("pre_spr") &&
         s.at("final")<=s.at("post_spr") && t.at("primary_splits")==j.at("nni").at("evaluated_edges_final"),
         "bad metadata "+tag);
    return j;
}
void compare(const std::string& a,const std::string& b,bool trees=true) {
    for (auto* name:{"primary.nwk","collapsed.nwk","edges.tsv","constraints.tsv","samples.tsv"})
        if (trees || fs::path(name).extension()!=".nwk")
            need(read(root/a/name)==read(root/b/name),a+" differs from "+b+" in "+name);
    for (auto* member:{"score","topology","nni","spr"})
        need(Json::parse(read(root/a/"run.json")).at(member)==Json::parse(read(root/b/"run.json")).at(member),
             std::string(member)+" differs in "+b);
}
void independent(const std::string& name,const fs::path& ids,const fs::path& old={},std::string mode="exact") {
    auto dir=root/name;
    Args args{"--ids",ids,"--primary",dir/"primary.nwk","--collapsed",dir/"collapsed.nwk"};
    if (!old.empty()) args.insert(args.end(),{"--backbone",old,"--mode",mode});
    invoke(checker,args);
}
void option_values() {
    const auto cwd=root/"options",program=fs::absolute(exe);
    const auto file=fs::absolute(fixtures/"tiny/paired.fa");
    fs::create_directory(cwd);
    for (auto flag:{"-q","--quiet","--no-progress","--seed=3","--search=fast","--diagnostics","--unknown","--help","--"}) {
        invoke(program,{"-i",file,"-o",flag},2,cwd);
        invoke(program,{"--input",flag,"-o","result"},2,cwd);
    }
    invoke(program,{"-i",file,"--out-dir","-q"},2,cwd);
    invoke(program,{"-i",file,"-o","result","-g","--quiet"},2,cwd);
    need(fs::is_empty(cwd),"missing argument published an output directory");
    save(cwd/"--input",">-q\nA\n>B\nC\n>C\nG\n");
    invoke(program,{"-i=--input","--out-dir=--quiet","--outgroup=-q"},0,cwd);
    need(Json::parse(read(cwd/"--quiet/run.json")).at("outgroup")=="-q","lost dash-prefixed ID");
    invoke(program,{"-i","./--input","-o","./-q"},0,cwd);
    need(fs::exists(cwd/"-q/run.json"),"lost dash-prefixed path");
    std::cout<<"PASS missing option values, explicit dash-prefixed paths and IDs\n";
}
void small() {
    auto tiny=fixtures/"tiny";
    auto file=tiny/"paired.fa", q=tiny/"quartet.nwk";
    auto first=process(file,"paired");
    save(root/"underscore.fa",">X Y\nA\n>X_Y\nG\n>Z\nA\n");
    process(root/"underscore.fa","underscore");
    for (auto tree:{"primary.nwk","collapsed.nwk"}) {
        auto text=read(root/"underscore"/tree);
        need(text.find("'X Y'")!=text.npos && text.find("'X_Y'")!=text.npos,
             "distinct names merged by readers that decode bare underscores");
    }
    need(first.at("data").at("n_new").is_null() && first.at("topology").at("projection_ok").is_null(),
         "de novo backbone fields");
    for (auto name:{"paired.fa","ambiguous.fa","paired.vcf"}) {
        auto bytes=read(tiny/name);
        auto gz=root/(std::string(name)+".dat");
        gzFile f=gzopen(gz.c_str(),"wb");
        need(f && gzwrite(f,bytes.data(),unsigned(bytes.size()))==int(bytes.size()) && gzclose(f)==Z_OK,"gzip");
        for (bool compressed:{false,true}) {
            auto src=compressed?gz:tiny/name;
            std::string tag=std::string(name)+(compressed?"-z":"-txt");
            process(src,tag,{"--threads=4"});
            compare("paired",tag);
            process(src,"old-"+tag,{"--backbone",q});
            compare("old-paired.fa-txt","old-"+tag);
        }
    }
    auto star=tiny/"star.nwk";
    auto locked=process(tiny/"strict-data.fa","strict",{"-g",star,"--backbone-mode=exact"});
    need(locked["topology"]["primary_splits"]==2 && !locked["topology"]["primary_binary"],"exact star");
    independent("strict",tiny/"six.ids",star);
    // Only the fully resolved primary is expected to include the tied Y-D edge.
    invoke(checker,{"--ids",tiny/"six.ids","--primary",root/"strict/primary.nwk",
        "--collapsed",root/"strict/primary.nwk","--backbone",tiny/"strict.nwk","--mode","exact"});
    auto free=process(tiny/"strict-data.fa","refine",{"-g",star});
    need(free["topology"]["primary_added"]==1,"refine star");
    independent("refine",tiny/"six.ids",star,"refine");
    auto zero=process(tiny/"constant.fa","constant",{"-g",q});
    need(zero["score"]["final"]==0 && zero["topology"]["collapsed_splits"]==1,"constant");
    auto three=root/"three";
    save(three,"(A:1,[nest[ok]]B:-2.1e-4,C)'root label':0;\n");
    auto triv=process(file,"three-old",{"-g",three,"--backbone-mode","exact"});
    need(triv["topology"]["required"]==0 && !triv.at("notes").empty(),"three old leaves");
    process(file,"rooted",{"--outgroup","Y"});
    compare("paired","rooted",false);
    need(read(root/"rooted/primary.nwk").starts_with("(Y,"),"root display");
    for (auto input:{"bad-index.vcf","bad-contig.vcf"}) process(tiny/input,"bad",{},2);
    // A valid SNP after a damaged, filtered record must not allow publication.
    const std::string header="##fileformat=VCFv4.4\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n";
    const std::string valid="c\t2\t.\tG\tT\t+30\tPASS\tNOTE=two words\tGT\t|1|1\t0\t1\n";
    auto bad_record=[&](const std::string& text) {
        save(root/"record.vcf",text);
        process(root/"record.vcf","bad-record",{"--quiet"},2);
        need(!fs::exists(root/"bad-record"),"published a partial result for malformed VCF");
    };
    for(auto alleles:{"A,C\tT",".\tC","A\tT,.","G\tAC,ac","A\t<DEL","A\tA[ctg["})
        bad_record(header+"c\t1\t.\t"+alleles+"\t.\tlowQual\t.\tGT\t0\t1\t0\n"+valid);
    bad_record("##fileformat=VCFv4.3\n"+header+valid);
    save(root/"record.vcf",header+"c\t1\t.\tA\tA[ctg:10[\t.\tlowQual\t.\tGT\t0\t1\t0\n"+valid);
    const auto good=process(root/"record.vcf","good-record",{"--quiet"});
    need(good.at("data").at("sites_used")==1 && good.at("data").at("skipped_by_reason").at("filtered")==1,
         "valid record after a filtered breakend");
    std::cout<<"PASS VCF structural errors prevent publication, valid filtered breakend and SNP accepted\n";
    for (Args extra:std::vector<Args>{{"--marker","chrY"},{"-t","0"},{"--threads","-1"},{"--seed","-1"},
            {"--seed","4294967296"},{"--seed","0x01"},{"--backbone-mode","refine"},
            {"--outgroup","absent"},{"--backbone-mode","other","-g",q},{"--unknown"},{"--seed","1","--seed","2"}})
        process(file,"bad",extra,2);
    for (std::string invalid:{">A\nAA\n>A\nAA\n>C\nCC\n",">A\nA\n>B\nAA\n>C\nCC\n",
                ">A\n##\n>B\nAA\n>C\nCC\n",">A\nNN\n>B\nAA\n>C\nCC\n",
                "##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\nc\t1\t.\tG\tA\t.\t.\t.\tDP\t2\t2\t2\n"}) {
        save(root/"invalid",invalid); process(root/"invalid","bad",{},2);
    }
    for (std::string invalid:{"(A,B,C);(A,B,C);","(A,B,(C));","(A,B,C)","(A,B,C:NaN);","('A,B,C);","((A,B),C;","(A,,C);","(A,B[bug,C);"}) {
        save(root/"bad.nwk",invalid); process(file,"bad",{"-g",root/"bad.nwk"},2);
    }
    for (std::string invalid:{"(A,B,Z);","(A,B,A);"}) {
        save(root/"bad.nwk",invalid); process(file,"bad",{"-g",root/"bad.nwk"},3);
    }
    process(root/"missing.fa","bad",{},5);
    fs::create_directories(root/"existing");
    save(root/"existing/original","kept");
    process(file,"existing",{},5);
    need(read(root/"existing/original")=="kept","overwrote file");
    fs::create_directories(root/"empty");
    process(file,"empty",{"--seed","4294967295"});
    auto work=root/"work",data=root/"data";
    fs::create_directories(work);
    fs::create_directories(data/"batch");
    fs::create_directory_symlink(fs::absolute(data/"batch"),work/"link");
    invoke(exe,{"-i",file,"-o",work/"link/../result"});
    need(fs::exists(data/"result/run.json") && !fs::exists(work/"result"),"resolved .. before symlink");
    for(auto leaf:{"link","link/","link/."})
        invoke(exe,{"-i",file,"-o",work/leaf},5);
    need(fs::is_symlink(work/"link") && fs::is_empty(data/"batch"),"replaced symlink target");
    for(auto dest:{fs::path("."),fs::path("./"),fs::absolute(data/"batch")})
        invoke(fs::absolute(exe),{"-i",fs::absolute(file),"-o",dest},5,data/"batch");
    need(fs::is_empty(data/"batch"),"replaced working directory");
    std::cout<<"PASS T03–06 formats, compression, exact/refine, errors and publication safety\n";
}
void reordered() {
    std::vector<std::string> ids={"a,b","山 字","zz'X","Colon:","(D)","root[old]","x_Y","ID X"};
    std::string list;
    for (auto& id:ids) list+=id+"\n";
    auto old=root/"quoted-tree";
    save(root/"names",list);
    save(old,"[&R] (('a,b':0,'zz''X')'test'[a[b]],('山 字',x_Y,'(D)'));\n");
    save(root/"reoriented","(x_Y,'(D)','山 字',('zz''X','a,b'));");
    std::mt19937 rng(8);
    std::vector<int> order{0,1,2,3,4,5,6,7};
    std::vector<std::string> matrix(8);
    for (int s=0;s<16569;++s) for (int i:order) matrix[i]+=s%47 ? 'A' : "ACGTN"[rng()%5];
    for (int k=0;k<3;++k) {
        if (k==1) std::reverse(order.begin(),order.end());
        if (k==2) std::shuffle(order.begin(),order.end(),rng);
        std::string fa;
        for (int i:order) fa+="> "+ids[i]+" \n"+matrix[i]+"\n";
        save(root/"short",fa);
        for (bool locked:{false,true}) {
            std::string tag=(locked?"old":"new")+std::to_string(k);
            for (int rep=0;rep<4;++rep) {
                std::string name=tag+"-"+std::to_string(rep);
                Args options{"--outgroup","zz'X","-t",rep<2?"1":"4","--seed","0"};
                if (locked) options.insert(options.end(),{"-g",rep%2?old:root/"reoriented","--backbone-mode","exact"});
                auto j=process(root/"short",name,options);
                need(j["data"]["sites_used"]==16569 && j["workers_peak"]==(rep<2?1:4),"short threaded");
                independent(name,root/"names",locked?old:fs::path{});
                if (rep) compare(tag+"-0",name);
            }
        }
    }
    std::cout<<"PASS T08/T09 quoted UTF-8 names, outgroup, original/reversed/shuffled, 16569 synthetic columns, repeated 1/4 workers\n";
}
void ladder() {
    std::string fasta,list,tree;
    for (int i=0;i<10000;++i) {
        auto id="l"+std::to_string(i);
        fasta+=">"+id+"\nA\n"; list+=id+"\n";
        if (i<9999) tree+="("+id+",";
        else tree+=id;
    }
    tree+=std::string(9999,')')+";\n";
    save(root/"ladder.fa",fasta); save(root/"ladder.ids",list); save(root/"ladder.nwk",tree);
    auto active=process(fixtures/"tiny/paired.fa","diags",{"--search=adaptive","--diagnostics"});
    need(active["search"]["mode"]=="adaptive" && active["search"]["diagnostics"] &&
         fs::exists(root/"diags/sensitivity.tsv") && fs::is_directory(root/"diags/alternatives"),
         "adaptive diagnostic mode");
    auto j=process(root/"ladder.fa","ladder",{"-g",root/"ladder.nwk","--backbone-mode","exact","--outgroup","l9999"});
    need(j["topology"]["collapsed_splits"]==9997 && j["score"]["final"]==0,"ladder resolution");
    independent("ladder",root/"ladder.ids",root/"ladder.nwk");
    std::cout<<"PASS T08 10000-leaf ladder round trip with opposite display root\n";
}
} // namespace
int main(int argc,char** argv) try {
    need(argc==5,"cli_test product oracle fixtures temp");
    exe=argv[1]; checker=argv[2]; fixtures=argv[3]; root=fs::path(argv[4])/std::to_string(getpid());
    need(fs::create_directories(root),"fresh directory");
    invoke(exe,{"--help"}); invoke(exe,{"--version"});
    option_values(); small(); reordered(); ladder();
    for (auto& entry:fs::directory_iterator(root))
        need(!entry.path().filename().string().starts_with(".my-lineage."),"stale staging directory");
    std::cout<<"PASS CLI cases="<<runs<<" (independent process checks)\n";
    fs::remove_all(root);
    return 0;
} catch (const std::exception& e) {std::cerr<<"FAIL CLI "<<e.what()<<'\n';return 1;}
