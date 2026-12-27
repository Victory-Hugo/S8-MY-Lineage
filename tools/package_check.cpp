// Audit the staged release trees before packing and after extraction.
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <openssl/evp.h>
#include <sstream>
#include <stdexcept>
#include <string>

namespace fs=std::filesystem;
namespace {
constexpr char entry_point[]="bin/" MY_PROGRAM_NAME;
using Manifest=std::map<std::string,std::string>;
std::string read(const fs::path& path) {
    std::ifstream stream(path,std::ios::binary|std::ios::ate);
    auto length=stream.tellg();
    if(length<0) throw std::runtime_error("cannot read "+path.filename().string());
    std::string data(static_cast<std::size_t>(length),'\0');
    if(!stream.seekg(0).read(data.data(),length) || stream.peek()!=std::char_traits<char>::eof())
        throw std::runtime_error("incomplete read of "+path.filename().string());
    return data;
}
std::string sha256(const std::string& bytes) {
    unsigned char hash[EVP_MAX_MD_SIZE];
    unsigned int n{};
    if(EVP_Digest(bytes.data(),bytes.size(),hash,&n,EVP_sha256(),nullptr)!=1 || n!=32)
        throw std::runtime_error("cannot verify release data");
    constexpr auto hex="0123456789abcdef";
    std::string result;
    for(unsigned int i=0;i<n;++i) {
        result+=hex[hash[i]>>4];
        result+=hex[hash[i]&15];
    }
    return result;
}
// Neither allowlist may be regenerated from the tree being packaged.
std::istringstream verified(const fs::path& file,const char* fingerprint) {
    if(!fs::is_regular_file(fs::symlink_status(file)))
        throw std::runtime_error("missing or invalid manifest: "+file.filename().string());
    auto bytes=read(file);
    if(sha256(bytes)!=fingerprint)
        throw std::runtime_error("untrusted manifest: "+file.filename().string());
    return std::istringstream(std::move(bytes));
}
Manifest source_files(const fs::path& root) {
    auto files=verified(root/"tools/release-files.txt",
        "a6077086661a09859f9f2b5e9bbe5f1060174e0be3ac30ca1eff457e732b208d");
    auto fixtures=verified(root/"tools/release-fixtures.sha256",
        "e4a7a853047f48d3851ab7defda7d41c2c54350e5f75010251272240bc987df0");
    Manifest expected;
    std::string digest,name;
    // Project code evolves. Only its reviewed paths are fixed.
    while(std::getline(files,name)) expected.emplace(name,"");
    // Fixed subset of the original handoff SHA256SUMS, including Delphy.
    while(fixtures>>digest>>name) expected.emplace("MY-Lineage-handoff/"+name.substr(2),digest);
    return expected;
}
void check_vendor(const Manifest& vendor) {
    // SHA-256 of the bytewise path-sorted sha256sum listing of third_party/.
    // A single fingerprint covers 1,610 pinned files, including their names.
    std::string listing;
    for(const auto& [name,digest]:vendor) listing+=digest+"  "+name+"\n";
    if(sha256(listing)!="b845bd12e701eb41aab247af7f2c47337d0139c82e6d6f4bb3fc53324098cd06")
        throw std::runtime_error("unexpected file, changed contents or missing dependency in third_party");
}
void check_tree(const fs::path& root,Manifest expected,Manifest* binary_files) {
    const bool source=binary_files!=nullptr;
    Manifest vendor;
    std::size_t count=0;
    if(!fs::is_directory(fs::symlink_status(root))) throw std::runtime_error("invalid release root");
    for(const auto& entry:fs::recursive_directory_iterator(root)) {
        auto name=entry.path().lexically_relative(root).generic_string();
        auto reject=[&](){throw std::runtime_error("unexpected packaged file or contents: "+name);};
        if(entry.is_symlink()) reject();
        if(entry.is_directory()) {
            // Every approved directory has at least one approved descendant.
            if(fs::is_empty(entry.path())) reject();
            continue;
        }
        if(!entry.is_regular_file()) reject();
        auto file=expected.find(name);
        const bool dependency=source && name.starts_with("third_party/");
        if(!dependency && file==expected.end()) reject();
        auto contents=read(entry.path());
        if(dependency) {
            vendor.emplace(name,sha256(contents));
        } else {
            if(!file->second.empty() && sha256(contents)!=file->second) reject();
            expected.erase(file);
        }
        if(source) {
            if(name=="README.md" || name.starts_with("docs/"))
                binary_files->emplace(name,sha256(contents));
            if(name.starts_with("licenses/"))
                binary_files->emplace("share/my-lineage/"+name,sha256(contents));
        }
        for(std::string segment:{"home","Users","root"})
            if(contents.find("/"+segment+"/")!=std::string::npos) reject();
        const bool command=name==entry_point;
        if(command!=contents.starts_with("\177ELF")) reject();
        if(command && (entry.status().permissions()&fs::perms::owner_exec)==fs::perms::none) reject();
        if(command && contents.find(MY_PROGRAM_NAME " " MY_VERSION " (Delphy MP ")==std::string::npos)
            throw std::runtime_error("package binary does not match " MY_PROGRAM_NAME " " MY_VERSION);
        if(source && name=="CMakeLists.txt" &&
           contents.find("\nproject(MY-Lineage VERSION " MY_VERSION " LANGUAGES CXX)\n")==std::string::npos)
            throw std::runtime_error("package source does not match version " MY_VERSION);
        ++count;
    }
    if(!expected.empty()) throw std::runtime_error("missing release file: "+expected.begin()->first);
    if(source) check_vendor(vendor);
    std::cout<<"PASS "<<(source?"source":"binary")<<" files="<<count
             <<" staging whitelist, paths, data scopes, dependencies\n";
}
} // namespace
int main(int argc,char** argv) try {
    if(argc!=3) throw std::runtime_error("package_check SOURCE-DIR BINARY-DIR");
    auto source=source_files(argv[1]);
    Manifest binary{{entry_point,""}};
    for(std::string name:{"paired.fa","paired.vcf","quartet.nwk"})
        binary.emplace("share/my-lineage/examples/"+name,source.at("MY-Lineage-handoff/tests/tiny/"+name));
    check_tree(argv[1],std::move(source),&binary);
    check_tree(argv[2],std::move(binary),nullptr);
    return 0;
} catch (const std::exception& e) {std::cerr<<e.what()<<'\n'; return 1;}
