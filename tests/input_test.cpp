#include "mylineage/core.hpp"

#include <htslib/bgzf.h>
#include <zlib.h>

#include <cstdlib>
#include <fstream>
#include <iostream>
#include <iterator>
#include <random>
#include <sstream>
#include <string_view>

namespace {
using namespace ml;
using View = std::string_view;

void require(bool ok, const std::string& why) {
    if (!ok) throw std::runtime_error(why);
}

struct Temp {
    fs::path path;

    explicit Temp(const fs::path& root) {
        fs::create_directories(root);
        auto name = (root / "input-test.XXXXXX").string();
        require(mkdtemp(name.data()) != nullptr, "cannot create test directory");
        path = std::move(name);
    }
    ~Temp() {
        std::error_code ignored;
        fs::remove_all(path, ignored);
    }
};

std::string content(const fs::path& file) {
    std::ifstream input(file, std::ios::binary);
    require(static_cast<bool>(input), "cannot open " + file.string());
    return {std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>()};
}

enum class Compression { plain, gzip, bgzf };

void write(const fs::path& file, View text, Compression c = Compression::plain) {
    if (c == Compression::gzip) {
        auto* out = gzopen(file.c_str(), "wb");
        require(out != nullptr, "cannot create gzip test");
        const int n = gzwrite(out, text.data(), static_cast<unsigned>(text.size()));
        require(gzclose(out) == Z_OK && n == static_cast<int>(text.size()), "gzip write failed");
    } else if (c == Compression::bgzf) {
        auto* out = bgzf_open(file.c_str(), "w");
        require(out != nullptr, "cannot create BGZF test");
        const auto n = bgzf_write(out, text.data(), text.size());
        require(bgzf_close(out) == 0 && n == static_cast<ssize_t>(text.size()), "BGZF write failed");
    } else {
        std::ofstream out(file, std::ios::binary);
        out.exceptions(std::ios::failbit | std::ios::badbit);
        out << text;
        out.close();
    }
}

void expect_error(const fs::path& path, int code, View diagnostic) {
    try {
        (void)read_data(path);
    } catch (const Error& e) {
        require(e.code == code && View(e.what()).find(diagnostic) != View::npos,
                "expected code " + std::to_string(code) + " mentioning '" +
                std::string(diagnostic) + "', got " + std::to_string(e.code) + " " + e.what());
        return;
    }
    throw std::runtime_error("unexpected success for " + path.string() + ", expected " +
                             std::string(diagnostic));
}

void equivalent(const Data& a, const Data& b) {
    require(a.n() == b.n() && a.sites.size() == b.sites.size() && a.tips == b.tips &&
            a.n_haplotypes == b.n_haplotypes && a.unknown_calls == b.unknown_calls &&
            a.all_missing == b.all_missing && a.by_id == b.by_id, "unequal normalization");
    for (int i = 0; i < a.n(); ++i) {
        auto& x = a.samples[i];
        auto& y = b.samples[i];
        require(x.id == y.id && x.group == y.group && x.called == y.called && x.unknown == y.unknown,
                "unequal sample " + x.id);
    }
    for (std::size_t j = 0; j < a.sites.size(); ++j) {
        require(a.sites[j].ref == b.sites[j].ref && a.sites[j].counts == b.sites[j].counts,
                "unequal reference at index " + std::to_string(j));
    }
}

// Decode and independently compare every sparse event, reference count and
// haplotype group with an explicitly known tiny matrix.
void check_matrix(const Data& d, const std::vector<std::string>& rows) {
    constexpr View bases = "ACGT";
    require(d.n() == static_cast<int>(rows.size()) && d.tips.size() == rows.size() &&
            d.sites.size() == rows.front().size(), "wrong dimensions");
    int all_missing = 0, unknowns = 0;
    std::string ref;
    for (std::size_t j = 0; j < d.sites.size(); ++j) {
        std::array<int,4> counts{};
        for (const auto& row : rows) {
            if (row[j] != 'N') ++counts.at(bases.find(row[j]));
        }
        unsigned winner = 0;
        for (unsigned k = 1; k < 4; ++k) if (counts[k] > counts[winner]) winner = k;
        if (counts[winner] == 0) ++all_missing;
        require(d.sites[j].ref == winner && d.sites[j].counts == counts,
                "wrong reference, index " + std::to_string(j));
        ref += bases[winner];
    }
    std::map<std::string,int> groups;
    for (int i = 0; i < d.n(); ++i) {
        const auto& t = d.tips[i];
        auto row = ref;
        int last = -1;
        for (auto [pos, state] : t.mutations) {
            require(pos > last && state < 4 && ref.at(pos) != bases[state], "invalid mutation");
            row[pos] = bases[state];
            last = pos;
        }
        last = -1;
        for (auto [lo, hi] : t.missing) {
            require(lo > last && lo < hi, "overlap or unmerged missing run");
            for (int j = lo; j < hi; ++j) {
                require(row.at(j) == ref.at(j), "mutation inside missing run");
                row.at(j) = 'N';
            }
            last = hi;
        }
        const auto& sample = d.samples[i];
        const auto missing = std::count(row.begin(), row.end(), 'N');
        const auto group = groups.emplace(row, static_cast<int>(groups.size()) + 1).first->second;
        require(row == rows[i] && sample.unknown == missing &&
                sample.called + missing == static_cast<std::int64_t>(row.size()) &&
                sample.group == group && d.by_id.at(sample.id) == i,
                "wrong row or sample metadata " + sample.id);
        unknowns += static_cast<int>(missing);
    }
    require(d.all_missing == all_missing && d.unknown_calls == unknowns &&
            d.n_haplotypes == static_cast<int>(groups.size()), "wrong data summary");
}

const std::string header =
    "##fileformat=VCFv4.3\n"
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n";

void haploid_rows(const fs::path& file) {
    std::mt19937 g(9126);
    for (int n:{15,16,17,23,24,25,32,33,63,64,65,999}) {
        std::string hdr=header.substr(0,header.find("\tA\tB\tC\n"));
        for (int i=0;i<n;++i) hdr+="\tP"+std::to_string(i);
        hdr+='\n';
        auto fast=hdr,slow=hdr;
        std::vector<std::string> rows(n);
        for (int j=0;j<66;++j) {
            auto left="Y\t"+std::to_string(j+1)+"\t.\tT\tC\t.\tPASS\t.\t";
            fast+=left+"GT"; slow+=left+"GT:DP";
            for (int i=0;i<n;++i) {
                char value=j<3?"01."[j]:"0011."[g()%5];
                rows[i]+=value=='0'?'T':value=='1'?'C':'N';
                fast+='\t'; fast+=value;
                slow+='\t'; slow+=value; slow+=":8";
            }
            fast+='\n'; slow+='\n';
        }
        write(file,fast,Compression::gzip);
        auto a=read_data(file);
        check_matrix(a,rows);
        write(file,slow,Compression::bgzf);
        equivalent(a,read_data(file));
        if (n==33) {
            // Corrupt every character of the final row, vector lanes
            // and scalar tail alike, while keeping its byte length fixed.
            for (int i=0;i<2*n-1;++i) {
                auto bad=fast;
                bad[bad.size()-2-i]=i%2?' ':'2';
                write(file,bad);
                expect_error(file,2,i%2?"malformed sample columns":"sample P");
            }
        }
    }
}
void positive_cases(const fs::path& tiny, const fs::path& file) {
    const auto paired = read_data(tiny / "paired.fa");
    require(paired.sha256 == "987c1286ce6f4ebbf0e83eeb88f268f4744f3d90d2824148a0e3a98200917072",
            "wrong raw SHA-256");
    check_matrix(paired, {"ATTGACNT", "CCATACNT", "GNGGACNC", "GNCGACNC", "NNNNGCNC", "NTGNGCNC"});
    for (const auto* name : {"paired.fa", "paired.vcf", "ambiguous.fa"}) {
        const auto text = content(tiny / name);
        for (auto compression : {Compression::plain, Compression::gzip, Compression::bgzf}) {
            write(file, text, compression);
            auto d = read_data(file);
            equivalent(d, paired);
            require(d.format == (View(name).ends_with("vcf") ? "VCF" : "FASTA") &&
                    d.sites_read == 8 && d.sha256 == sha256_file(file) &&
                    (compression == Compression::plain || d.sha256 != sha256_file(tiny / name)),
                    "wrong format, site count or digest");
        }
    }
    const auto constant = read_data(tiny / "constant.fa");
    require(constant.n() == 6 && constant.n_haplotypes == 1, "constant input lost duplicates");

    write(file, "\r\n>  O'Brien 中文  a   \r\naCrYsW\r\nkMbDhVn?-\r\n"
                ">a\r\nACNNNNNNNNNNNNN\r\n>b\r\nACNNNNNNNNNNNNA");
    const auto spaced = read_data(file);
    require(spaced.samples[0].id == "O'Brien 中文  a", "header not preserved");
    check_matrix(spaced, {"ACNNNNNNNNNNNNN", "ACNNNNNNNNNNNNN", "ACNNNNNNNNNNNNA"});

    // Two distinct missing masks have no mutations, yet cannot be grouped.
    // Later rows provide the first observations of an all-old missing column.
    write(file, ">A\nAANN\n>B\nANNN\n>C\nA.NN\n>X\nACTG\n>Y\nACTG");
    const auto reactivated = read_data(file);
    check_matrix(reactivated, {"AANN", "ANNN", "ANNN", "ACTG", "ACTG"});
    require(reactivated.samples[0].group != reactivated.samples[1].group &&
            reactivated.sites[2].ref == 3 && reactivated.sites[3].ref == 2, "lost new observations");

    write(file, header +
          "u\t1\t.\tA\tT\t.\tq10\t.\tGT\t0\t0\t1\n"
          "u\t2\t.\tG\tC,GA\t.\tPASS\t.\tGT\t0\t0\t2\n"
          "u\t3\t.\tG\tT,*\t.\t.\t.\tGT\t1\t0\t2\n"
          "u\t4\t.\tA\t<DEL>\t.\tPASS\t.\tGT\t0\t0\t1\n"
          "u\t5\t.\tA\t.\t.\tPASS\t.\tGT\t0\t0\t0\n"
          "u\t6\t.\tA\tN\t.\tPASS\t.\tGT\t0\t0\t0\n"
          "u\t6\t.\ta\tt,c,g\t9.1\t.\t.\tDP:GT:GQ\t8:2|2:3\t2:1/1\t9:0/0/0:5\n"
          "u\t10000000005\t.\tT\tG\t.\t.\t.\tGT\t1/0\t1|.\t.\n"
          "u\t10000000007\t.\tC\tA\t.\t.\t.\tGT\t.\t0\t1\n");
    const auto filtered = read_data(file);
    check_matrix(filtered, {"CNN", "TNC", "ANA"});
    require(filtered.sites_read == 9 && filtered.sites[0].pos == 6 &&
            filtered.sites[0].alleles == "a,t,c,g" && filtered.sites[1].pos == 10000000005LL &&
            filtered.skipped.size() == 6, "coordinate, allele or skipped record loss");
    for (const auto reason : {"filtered", "indel_or_mnp", "star", "symbolic", "non_acgt", "no_alt"})
        require(filtered.skipped.at(reason) == 1, "incorrect skip counter");

    // A lone dot is a valid ALT even with missing calls. A dot attached
    // to a sequence denotes a single breakend, not a missing list entry.
    write(file, header +
          "c\t1\t.\tA\t.\t.\tPASS\t.\tGT\t.\t./.\t0\n"
          "c\t2\t.\tA\t<NON_REF>\t.\tPASS\t.\tGT\t0\t1\t0\n"
          "c\t3\t.\tA\t.A,A.\t.\tPASS\t.\tGT\t1\t2\t0\n"
          "c\t4\t.\tA\tA]chr.2:12],]chr.2:14]A\t.\t.\t.\tGT\t1\t2\t0\n"
          "c\t5\t.\tA\tA[<ctg>:3[,[c:0[A\t.\t.\t.\tGT\t1\t2\t0\n"
          "c\t6\t.\tN\tA\t.\t.\t.\tGT\t1\t0\t0\n"
          "c\t7\t.\tA\tN\t.\t.\t.\tGT\t1\t0\t0\n"
          "c\t8\t.\tAN\tA,AT\t.\tPASS\t.\tGT\t0\t2\t1\n"
          "c\t9\t.\tA\tG\t.\tPASS\t.\tGT\t.\t./.\t.|.\n"
          "c\t10\t.\tC\tA\t.\tPASS\t.\tGT\t1\t0\t1\n");
    const auto special = read_data(file);
    check_matrix(special, {"NA", "NC", "NA"});
    require(special.sites_read == 10 && special.skipped.size() == 4 &&
            special.skipped.at("no_alt") == 1 && special.skipped.at("symbolic") == 4 &&
            special.skipped.at("non_acgt") == 2 && special.skipped.at("indel_or_mnp") == 1,
            "special allele or missing GT handling changed");
    for (auto version:{"4.4","4.5","4.10"}) {
        auto phase_header=header;
        phase_header.replace(phase_header.find("4.3"),3,version);
        write(file,phase_header+"u\t1\t.\tG\tC\t+30\tPASS\tNOTE=two words;FLAG\tGT\t|1\t/0/0\t|1|1\n"
                                "u\t2\t.\tT\tA,AC\t.\tPASS\t.\tGT\t0\t1\t1\n"
                                "u\t3\t.\tC\tA\t+1.5e+1\t.\tF;NOTE=more words\tDP:GT\t3:|0\t4:/1\t0:|1|1\n");
        check_matrix(read_data(file), {"CC", "GA", "CA"});
    }
}

void generated_pair(const fs::path& file) {
    // Exercise blocks spanning several compressed chunks and changed allele
    // order. Build the expected rows before serializing either input.
    std::mt19937 rng(20261226);
    std::vector<std::string> matrix(3);
    std::ostringstream vcf, fasta;
    vcf << header;
    for (int j = 1; j <= 4000; ++j) {
        auto bases = std::string("ACGT");
        std::shuffle(bases.begin(), bases.end(), rng);
        vcf << "c\t" << j << "\t.\t" << bases[0] << '\t' << bases[1] << ',' << bases[2]
            << ',' << bases[3] << "\t.\tPASS\t.\tGT";
        for (auto& row : matrix) {
            auto k = rng() % 7;
            row += k < 4 ? bases[k] : 'N';
            if (k < 4) vcf << '\t' << k << ((j % 2 == 0) ? "/" : "|") << k;
            else vcf << (k == 4 ? "\t1/2" : k == 5 ? "\t." : "\t3|.");
        }
        vcf << '\n';
    }
    for (int i = 0; i < 3; ++i) {
        fasta << '>' << static_cast<char>('A' + i) << '\n';
        for (std::size_t j = 0; j < matrix[i].size(); j += 67)
            fasta << matrix[i].substr(j, 67) << '\n';
    }
    write(file, fasta.str(), Compression::gzip);
    auto fa = read_data(file);
    check_matrix(fa, matrix);
    for (auto c : {Compression::gzip, Compression::bgzf}) {
        write(file, vcf.str(), c);
        auto d = read_data(file);
        check_matrix(d, matrix);
        equivalent(fa, d);
    }
}

void negative_cases(const fs::path& tiny, const fs::path& file) {
    expect_error(tiny / "bad-index.vcf", 2, "sample D");
    expect_error(tiny / "bad-contig.vcf", 2, "CHROM");
    expect_error(file.parent_path() / "nonexistent", 5, "local regular file");
    expect_error(file.parent_path(), 5, "local regular file");
    auto bad = [&](const std::string& text, View diagnostic) {
        write(file, text);
        expect_error(file, 2, diagnostic);
    };
    bad("", "nonempty");
    bad("not an alignment", "FASTA");
    bad(">A\nAT\n>B\nAT\n", "at least 3");
    bad(">A\nAT\n> B \nAT\n>B\nAT\n", "duplicate");
    bad(">A\nAA\n>\nAG\n>C\nCC", "sample ID");
    bad(">a\tb\nAA\n>B\nAG\n>C\nCC", "sample ID");
    bad(">\xc0\xaf\nAA\n>B\nAG\n>C\nCC", "UTF-8");
    bad(">A\nAT\n>B\nXG\n>C\nA-", "sample B, column 1");
    bad(">A\nAT\n>B\nG\nZ\n>C\nA-", "sample B, column 2");
    bad(">A\nAT\n>B\nG\n>C\nA-", "sample B");
    bad(">A\nAT\n>B\nGGT\n>C\nA-", "sample B");
    bad(">A\n>B\nG\n>C\nA", "nonzero");
    bad(">A\nAT\n>B\nN-\n>C\n?M", "[B] [C]");
    bad("##fileformat=VCFv4.3\n", "#CHROM");
    bad(header.substr(0, header.size() - 2) + "B\n", "duplicate");
    bad(header, "no qualifying SNP");
    bad(header + "c\t1\t.\tA\tAA\t.\tPASS\t.\tGT\t0\t1\t1\n", "no qualifying SNP");
    const std::string prefix = "c\t2\t.\tC\tA\t.\tPASS\t.\t";
    const std::string record = prefix + "GT\t1\t0\t1\n";
    bad(header + record + record, "duplicate POS");
    bad(header + record + "c\t1\t.\tA\tG\t.\tPASS\t.\tGT\t0\t1\t1\n", "decreasing");
    bad(header + record + "d\t3\t.\tC\tA\t.\tbad\t.\tGT\t1\t0\t1\n", "CHROM");
    bad(header + "c\t0\t.\tC\tA\t.\tPASS\t.\tGT\t1\t0\t1\n", "invalid POS");
    bad(header + "c\t1\t.\tC\tA,\t.\tPASS\t.\tGT\t1\t0\t1\n", "empty VCF allele");
    bad(header + "c\t1\t.\tC\tA,A\t.\tPASS\t.\tGT\t1\t0\t1\n", "duplicate REF/ALT");
    for(auto alt:{"A,AC,A","AC,A,a","A,A,AC","A,AC,G"}) for(auto filter:{"PASS","lowQual"})
        bad(header + "c\t1\t.\tG\t"+alt+"\t.\t"+filter+"\t.\tGT\t1\t0\t1\n"+record,"duplicate REF/ALT");
    bad(header + "c\t1\t.\tG\tA,A\t.\tlowQual\t.\tGT\t1\t0\t1\n"+record,"duplicate REF/ALT");
    // Keep a good record after every malformed one. Quietly dropping a
    // damaged record would otherwise look like an empty-input rejection.
    for (auto filter : {"PASS", "lowQual"}) {
        auto bad_alleles = [&](const std::string& ref, const std::string& alt, View why) {
            bad(header + "c\t1\t.\t" + ref + "\t" + alt + "\t.\t" + filter +
                "\t.\tGT\t0\t1\t0\n" + record, "line 4: " + std::string(why));
        };
        for (auto ref : {".", "A,C", "*", "<DEL>"}) bad_alleles(ref, "T", "malformed REF");
        for (auto alt : {"T,.", ".,T", "T,.,A", "TA,.", "*,.", "<DEL>,."})
            bad_alleles("G", alt, "missing ALT");
        for (auto alt : {"<DEL", "DEL>", "<>", "T,<DEL", "A]c:1[", "A[c:1",
                         "A[abc[", "A[:12[", "[abc:[A", "]abc:a]A"})
            bad_alleles("G", alt, "malformed ALT");
        bad_alleles("G", "*,*", "duplicate REF/ALT");
        bad_alleles("G", "AT,at", "duplicate REF/ALT");
        bad_alleles("AC", "T,ac", "duplicate REF/ALT");
    }
    bad(header + "c\t1\t.\tG\t.\t.\t.\t.\tGT\t0\t1\t0\n" + record, "sample B");
    bad(header + "c\t1\t.\tC\tA\t.\tPASS\tNOTE=ok yes;bad key=x\tGT\t1\t0\t1\n","INFO key");
    bad(header + "c\t1\t.\tC\tA\t.\tlow qual\t.\tGT\t1\t0\t1\n","malformed");
    for(auto qual:{"+","++3","+-30","+nan","+Inf","+3x","+4e"})
        bad(header + "c\t1\t.\tC\tA\t"+qual+"\tPASS\t.\tGT\t1\t0\t1\n","QUAL");
    auto malformed=header;
    malformed.replace(malformed.find("4.3"),3,"4.4text");
    bad(malformed+record,"invalid VCF version");
    bad("##fileformat=VCFv4.3\n" + header + record, "line 2: duplicate VCF fileformat");
    auto conflict = header;
    conflict.insert(conflict.find('\n') + 1, "##fileformat=VCFv4.4\n");
    bad(conflict + prefix + "GT\t|0|0\t0\t1\n", "line 2: duplicate VCF fileformat");
    bad(header + prefix + "DP\t1\t0\t1\n", "FORMAT/GT");
    bad(header + prefix + "DP:GT\t2:1\t2\t2:0\n", "sample B");
    bad(header + prefix + "GT:GT\t1:1\t0:0\t1:1\n", "duplicate FORMAT");
    bad(header + prefix + "DP:GT:DP\t1:1\t0:0\t1:1\n", "duplicate FORMAT");
    bad(header + prefix + "GT\t1 0\t1\n", "malformed sample columns");
    bad(header + prefix + "GT\t1\t0\n", "missing sample column");
    bad(header + prefix + "GT\t1\t0\t0\t1\n", "too many");
    bad(header + prefix + "GT\t1\t.\t0\n", "[B]");
    for (auto* gt : {"", "1/", "|1|1", "/1", "1|/0", "-1", "2", "0/1/4", ".|9", "0/+1",
                     "1,,1", "1:2", "1x", "100000000000000000000000000000000"}) {
        bad(header + prefix + "GT\t0\t1\t" + gt + "\n", "sample C");
    }
    for (auto c : {Compression::gzip, Compression::bgzf}) {
        write(file, header + record, c);
        fs::resize_file(file, fs::file_size(file) - 2);
        expect_error(file, 2, "compressed stream");
    }
    write(file, header + record, Compression::bgzf);
    fs::resize_file(file, fs::file_size(file) - 28);
    expect_error(file, 2, "BGZF end marker");
}

// Optional I/O-only comparison, not a product mode. Both variants decode
// the input in 64 KiB blocks. The second pass reopens the source, or reads
// the uncompressed blocks written during pass one. Parsing, encoding, SHA
// and durability costs (fsync) are deliberately outside this measurement.
void io_cost(const fs::path& dir) {
    const auto file = dir / "alignment";
    const auto spool = dir / "spool";
    std::mt19937 rng(20261226);
    std::string fasta;
    for (int i = 0; i < 64; ++i) {
        fasta += ">sample" + std::to_string(i) + "\n";
        for (int j = 0; j < 16384; ++j) {
            fasta += rng() % 100 == 0 ? "CGTN"[rng() % 4] : 'A';
            if (j % 80 == 79) fasta += '\n';
        }
        fasta += '\n';
    }
    std::array<char, 65536> block;
    auto pass = [&](bool save) {
        std::ofstream out;
        if (save) {
            out.exceptions(std::ios::failbit | std::ios::badbit);
            out.open(spool, std::ios::binary);
        }
        auto* in = bgzf_open(file.c_str(), "r");
        require(in != nullptr, "could not open alignment");
        ssize_t n{};
        std::size_t bytes{};
        while ((n = bgzf_read(in, block.data(), block.size())) > 0) {
            if (save) out.write(block.data(), n);
            bytes += static_cast<std::size_t>(n);
        }
        if (save) out.close();
        require(bgzf_close(in) == 0 && n == 0 && bytes == fasta.size(), "alignment read failed");
    };
    auto measure = [&](bool save) {
        const auto begin = Clock::now();
        pass(save);
        if (!save) {
            pass(false);
        } else {
            std::ifstream in(spool, std::ios::binary);
            std::size_t bytes{};
            while (in.read(block.data(), block.size()) || in.gcount())
                bytes += static_cast<std::size_t>(in.gcount());
            require(in.eof() && bytes == fasta.size(), "spool read failed");
        }
        return 1000.0 * elapsed(begin);
    };
    std::cout << "compression\tbytes\tmethod\tspool_bytes\tmedian_ms\tmin_ms\tmax_ms\n";
    for (auto compression : {Compression::plain, Compression::gzip}) {
        write(file, fasta, compression);
        std::array<std::vector<double>,2> results;
        for (int run = 0; run <= 10; ++run) {
            for (int j = 0; j < 2; ++j) {
                const int save = (run + j) % 2;
                auto ms = measure(save != 0);
                if (run > 0) results[save].push_back(ms);
            }
        }
        require(content(spool) == fasta, "spool bytes changed");
        for (int save = 0; save < 2; ++save) {
            auto& v = results[save];
            std::sort(v.begin(), v.end());
            std::cout << (compression == Compression::plain ? "plain" : "gzip") << '\t'
                      << fs::file_size(file) << '\t' << (save ? "spool" : "reopen") << '\t'
                      << (save ? fs::file_size(spool) : 0) << '\t' << (v[4] + v[5]) / 2
                      << '\t' << v.front() << '\t' << v.back() << '\n';
        }
    }
}
} // namespace

int main(int argc, char** argv) try {
    require(argc == 3 || (argc == 4 && View(argv[3]) == "--io-cost"),
            "input_test <handoff/tests> <temp-dir> [--io-cost]");
    Temp temp(argv[2]);
    if (argc == 4) {
        io_cost(temp.path);
        return 0;
    }
    const auto tiny = fs::path(argv[1]) / "tiny";
    const auto path = temp.path / "intentionally-unrelated.extension";
    positive_cases(tiny, path);
    std::cout << "PASS T03 input: identical sequences retain distinct IDs, different masks, "
                 "reactivated columns, all-constant and all-missing columns\n";
    generated_pair(path);
    haploid_rows(path);
    std::cout << "PASS T04 input: paired, ambiguous, gzip, BGZF, non-first GT, multiple alleles, "
                 "4000 generated sites and independent matrix checks\n";
    negative_cases(tiny, path);
    std::cout << "PASS T05 input: malformed FASTA, VCF, gzip and BGZF, "
                 "diagnostics, missing input and exit codes\n";
    return 0;
} catch (const std::exception& e) {
    std::cerr << "FAIL input_test: " << e.what() << '\n';
    return 1;
}
