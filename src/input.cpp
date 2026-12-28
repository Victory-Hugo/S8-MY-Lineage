#include "mylineage/core.hpp"

#include <htslib/bgzf.h>
#include <htslib/hfile.h>
#include <htslib/kstring.h>
#include <openssl/evp.h>

#include <bit>
#if defined(__SSE2__)
#include <emmintrin.h>
#endif
#include <charconv>
#include <climits>
#include <cmath>
#include <fcntl.h>
#include <fstream>
#include <memory>
#include <string_view>
#include <sys/stat.h>
#include <unordered_set>
#include <unistd.h>

namespace ml {
namespace {
using View = std::string_view;
using Counts = std::array<int, 4>;
constexpr Base unknown = 4;
constexpr Base invalid = 5;
constexpr View bases = "ACGT";
constexpr auto decode = [] {
    std::array<Base, 256> table;
    table.fill(invalid);
    for (Base i = 0; i < 4; ++i) {
        table[bases[i]] = table[bases[i] + ('a' - 'A')] = i;
    }
    for (char c : View{"RYSWKMBDHVNryswkmbdhvn?-."}) table[c] = unknown;
    return table;
}();

Base base(char c) { return decode[static_cast<unsigned char>(c)]; }

[[noreturn]] void io_error(const fs::path& path, const std::string& why) {
    throw Error(5, path.string() + ": " + why);
}

struct stat file_info(const fs::path& path) {
    struct stat info {};
    if (::stat(path.c_str(), &info) != 0 || !S_ISREG(info.st_mode)) {
        io_error(path, "expected a readable local regular file");
    }
    return info;
}

bool same_file(const struct stat& a, const struct stat& b) {
    return a.st_ino == b.st_ino && a.st_dev == b.st_dev && a.st_size == b.st_size &&
           a.st_mtim.tv_sec == b.st_mtim.tv_sec && a.st_mtim.tv_nsec == b.st_mtim.tv_nsec &&
           a.st_ctim.tv_sec == b.st_ctim.tv_sec && a.st_ctim.tv_nsec == b.st_ctim.tv_nsec;
}

// Pass an open local descriptor into HTSlib. No URL handlers, index lookup,
// worker pools or external files are needed for sequential VCF decoding.
class Lines {
    const fs::path& path_;
    BGZF* file_;
    kstring_t line_{};
    Progress* progress_;
    off_t last_offset_{};

public:
    std::int64_t number{};

    explicit Lines(const fs::path& path, Progress* progress=nullptr)
        : path_(path), progress_(progress) {
        int fd = ::open(path.c_str(), O_RDONLY | O_CLOEXEC);
        if (fd < 0) io_error(path, "cannot open input");
        file_ = bgzf_dopen(fd, "r");
        if (!file_) {
            ::close(fd);
            io_error(path, "cannot open input stream");
        }
    }
    Lines(const Lines&) = delete;
    Lines& operator=(const Lines&) = delete;

    ~Lines() {
        ks_free(&line_);
        if (file_) bgzf_close(file_);
    }

    [[noreturn]] void bad(const std::string& why) const {
        throw Error(2, path_.string() + " line " + std::to_string(number) + ": " + why);
    }

    bool next(View& text) {
        int n = bgzf_getline(file_, '\n', &line_);
        if (n >= 0) {
            ++number;
            text = View{line_.s, line_.l};
            // Use the underlying stream position, not BGZF virtual offsets
            // or decoded line lengths. The decoder can read ahead of parsing.
            if (progress_) {
                const auto offset=htell(file_->fp);
                if(offset>last_offset_) {
                    progress_->update(offset);
                    last_offset_=offset;
                }
            }
            return true;
        }
        if (n < -1 || file_->errcode) {
            if (bgzf_compression(file_) == 0) io_error(path_, "read error");
            bad("damaged or truncated compressed stream");
        }
        if (bgzf_compression(file_) == 2) {
            const int eof = bgzf_check_EOF(file_);
            if (eof < 0) io_error(path_, "could not check BGZF end marker");
            if (eof == 0) bad("missing BGZF end marker, possible truncation");
        }
        if (bgzf_close(std::exchange(file_, nullptr)) != 0) io_error(path_, "input close failed");
        return false;
    }
};

} // namespace

// Reject invalid UTF-8, overlong forms, surrogate code points and C0/C1
// controls. Preserve all other bytes exactly, including internal spaces.
bool valid_id(View id) {
    if (id.find_first_not_of(' ') == View::npos) return false;
    while (!id.empty()) {
        auto c = static_cast<unsigned char>(id.front());
        id.remove_prefix(1);
        if (c < 0x20 || c == 0x7f) return false;
        if (c < 0x80) continue;
        if (c < 0xc2 || c > 0xf4) return false;
        const int extra = c < 0xe0 ? 1 : c < 0xf0 ? 2 : 3;
        std::uint32_t value = c & (0x7f >> (extra + 1));
        for (int j = 0; j < extra; ++j) {
            if (id.empty()) return false;
            const auto next = static_cast<unsigned char>(id.front());
            if ((next & 0xc0) != 0x80) return false;
            id.remove_prefix(1);
            value = (value << 6) | (next & 0x3f);
        }
        if (value < 0xa0 || (extra == 2 && value < 0x800) ||
            (extra == 3 && value < 0x10000) || (value >= 0xd800 && value <= 0xdfff) ||
            value > 0x10ffff) return false;
    }
    return true;
}

namespace {
void add_sample(Data& data, View name, const Lines& in) {
    if (!valid_id(name)) in.bad("empty, non-UTF-8 or control character in sample ID");
    if (data.n() >= INT_MAX / 2) throw Error(5, "sample count exceeds tree capacity");
    std::string id(name);
    if (!data.by_id.emplace(id, data.n()).second) in.bad("duplicate sample ID " + id);
    data.samples.push_back({std::move(id)});
}

void allocate_tips(Data& data) {
    if (data.n() < 3) throw Error(2, "expected at least 3 samples");
    data.tips.resize(data.n());
}

Base consensus(Data& data, const Counts& counts) {
    // max_element resolves ties to the first base in A,C,G,T order.
    const auto best = std::max_element(counts.begin(), counts.end());
    if (*best == 0) ++data.all_missing;
    return static_cast<Base>(best - counts.begin());
}

void append_difference(Tip& tip, int col, Base b) {
    if (b != unknown) {
        tip.mutations.emplace_back(col, b);
    } else if (!tip.missing.empty() && tip.missing.back().second == col) {
        ++tip.missing.back().second;
    } else {
        tip.missing.emplace_back(col, col + 1);
    }
}

View fasta_id(View line) {
    line.remove_prefix(1);
    while (line.starts_with(' ')) line.remove_prefix(1);
    while (line.ends_with(' ')) line.remove_suffix(1);
    return line;
}

template<bool encode>
void fasta_pass(Lines& in, View line, Data& data, std::vector<Counts>& counts,
                const std::vector<Base>& ref, Progress* progress=nullptr) {
    int row = -1;
    int length = 0;
    auto check_length = [&] {
        if (row < 0) return;
        if (!length || length != static_cast<int>(counts.size())) {
            in.bad("sample " + data.samples[row].id + " has length " + std::to_string(length) +
                   ", expected equal nonzero lengths (" + std::to_string(counts.size()) + ")");
        }
        if constexpr (encode) if(progress) progress->update(row+1);
    };
    do {
        if (line.empty()) continue;
        if (line.front() == '>') {
            check_length();
            length = 0;
            ++row;
            const View name = fasta_id(line);
            if constexpr (encode) {
                if (row >= data.n() || data.samples[row].id != name)
                    in.bad("FASTA changed between passes");
            } else {
                add_sample(data, name, in);
            }
            continue;
        }
        if (row < 0) in.bad("missing FASTA header");
        if (line.size() > static_cast<std::size_t>(INT_MAX - length))
            throw Error(5, "alignment exceeds site capacity");
        const int end = length + static_cast<int>(line.size());
        if (!encode && row == 0) {
            counts.resize(end);
        } else if (end > static_cast<int>(counts.size())) {
            in.bad("sample " + data.samples[row].id + " exceeds alignment length " +
                   std::to_string(counts.size()));
        }
        for (char c : line) {
            const Base b = base(c);
            if (b == invalid) {
                in.bad("sample " + data.samples[row].id + ", column " + std::to_string(length + 1) +
                       ": invalid FASTA character (byte " +
                       std::to_string(static_cast<unsigned char>(c)) + ")");
            }
            if constexpr (encode) {
                if (b != ref[length]) append_difference(data.tips[row], length, b);
            } else {
                if (b < unknown) ++counts[length][b];
            }
            ++length;
        }
    } while (in.next(line));
    check_length();
    if constexpr (encode) {
        if (row + 1 != data.n()) in.bad("FASTA changed between passes");
    }
}

void read_fasta(const fs::path& path, Lines& in, View first, Data& data, Progress* progress) {
    data.format = "FASTA";
    std::vector<Counts> counts;
    std::vector<Base> ref;
    fasta_pass<false>(in, first, data, counts, ref);
    allocate_tips(data);
    if(progress) progress->begin(Phase::encode,data.n());
    const auto start = Clock::now();
    data.sites_read = static_cast<std::int64_t>(counts.size());
    ref.reserve(counts.size());
    data.sites.reserve(counts.size());
    for (const auto& c : counts) {
        const Base b = consensus(data, c);
        ref.push_back(b);
        std::string alleles;
        for (int i = 0; i < 4; ++i) {
            if (c[i] == 0) continue;
            if (!alleles.empty()) alleles += ',';
            alleles += bases[i];
        }
        data.sites.push_back({static_cast<std::int64_t>(ref.size()), std::move(alleles), b, c});
    }
    Lines second(path);
    fasta_pass<true>(second, {}, data, counts, ref, progress);
    data.encode_s += elapsed(start);
}

// A cursor over delimited fields preserves empty trailing cells. They indicate
// malformed structure and must not silently become missing genotypes.
struct Fields {
    View rest;
    bool done{};
    View take(char sep) {
        const auto at = rest.find(sep);
        const View token = rest.substr(0, at);
        done = at == View::npos;
        if (!done) rest.remove_prefix(at + 1);
        return token;
    }
};

constexpr View header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t";

bool read_vcf_header(Lines& in, View line, Data& data) {
    bool phase_prefix = false, version_seen = false;
    while (line.starts_with("##")) {
        if (line.starts_with("##fileformat=")) {
            if (version_seen) in.bad("duplicate VCF fileformat declaration");
            version_seen = true;
            constexpr View prefix="##fileformat=VCFv";
            if (!line.starts_with(prefix)) in.bad("expected VCF fileformat");
            auto version=line.substr(prefix.size());
            unsigned major{},minor{};
            auto [dot,err]=std::from_chars(version.begin(),version.end(),major);
            if (err!=std::errc{} || dot==version.end() || *dot!='.') in.bad("invalid VCF version");
            auto [end,ec]=std::from_chars(dot+1,version.end(),minor);
            if (ec!=std::errc{} || end!=version.end()) in.bad("invalid VCF version");
            phase_prefix = major>4 || (major==4 && minor>=4);
        }
        if (line.find('=') == View::npos || line.find('\0') != View::npos)
            in.bad("malformed VCF metadata");
        if (!in.next(line)) in.bad("missing #CHROM header");
    }
    if (!line.starts_with(header)) in.bad("expected #CHROM and 9 fixed VCF columns with samples");
    Fields fields{line.substr(header.size())};
    while (!fields.done) add_sample(data, fields.take('\t'), in);
    allocate_tips(data);
    return phase_prefix;
}

struct Format {
    int count{}, gt{-1};
};

Format parse_format(View field, const Lines& in) {
    if (field == "GT") return {1, 0};
    Format fmt;
    Fields fields{field};
    std::vector<View> keys;
    while (!fields.done) {
        const View key = fields.take(':');
        if (key.empty() || key == ".") in.bad("malformed FORMAT");
        if (std::find(keys.begin(), keys.end(), key) != keys.end())
            in.bad("duplicate FORMAT/" + std::string(key));
        keys.push_back(key);
        if (key == "GT") fmt.gt = fmt.count;
        if (fmt.count == INT_MAX) throw Error(5, "too many FORMAT fields");
        ++fmt.count;
    }
    if (fmt.gt < 0) in.bad("missing FORMAT/GT");
    return fmt;
}

[[noreturn]] void bad_call(const Lines& in, const Sample& sample, View why) {
    in.bad("sample " + sample.id + ": " + std::string(why));
}

View extract_gt(View cell, Format fmt, const Lines& in, const Sample& sample) {
    if (cell == ".") return cell;
    if (fmt.count == 1) return cell;
    Fields values{cell};
    View gt;
    int j = 0;
    while (!values.done) {
        const auto value = values.take(':');
        if (j >= fmt.count || value.empty() || value.find_first_of(" \r\v\f") != View::npos)
            bad_call(in, sample, "malformed FORMAT fields");
        if (j++ == fmt.gt) gt = value;
    }
    if (gt.empty()) bad_call(in, sample, "missing GT field");
    return gt;
}

Base haploid(char c, const std::vector<Base>& alleles, const Lines& in, const Sample& sample) {
    if (c == '.') return unknown;
    const auto n = static_cast<unsigned>(c - '0');
    if (n >= 10) bad_call(in, sample, "malformed GT allele number");
    if (n >= alleles.size()) bad_call(in, sample, "GT allele index out of range");
    return alleles[n];
}

Base genotype(View gt, const std::vector<Base>& alleles, bool phase_prefix,
              const Lines& in, const Sample& sample) {
    // All allele numbers must be checked, including after the first missing
    // or heterozygous call. Never silently discard out-of-range indices.
    if (gt.size() == 1) return haploid(gt.front(), alleles, in, sample);
    if (phase_prefix && (gt.starts_with('|') || gt.starts_with('/'))) gt.remove_prefix(1);
    bool missing = false;
    std::size_t first = View::npos;
    for (;;) {
        if (gt.empty()) bad_call(in, sample, "malformed GT");
        if (gt.front() == '.') {
            gt.remove_prefix(1);
            missing = true;
        } else {
            std::size_t n{};
            const auto [p, error] = std::from_chars(gt.data(), gt.data() + gt.size(), n);
            if (error != std::errc{}) bad_call(in, sample, "malformed GT allele number");
            if (n >= alleles.size()) bad_call(in, sample, "GT allele index out of range");
            if (first == View::npos) first = n;
            if (first != n) missing = true;
            gt.remove_prefix(static_cast<std::size_t>(p - gt.data()));
        }
        if (gt.empty()) break;
        if (gt.front() != '|' && gt.front() != '/') bad_call(in, sample, "malformed GT separator");
        gt.remove_prefix(1);
    }
    return missing ? unknown : alleles[first];
}

// An absent ALT (the whole field is ".") is handled by parse_alleles.
// Check structural delimiters even if this record will be filtered out.
View non_snp_reason(View allele, bool reference, const Lines& in) {
    if (reference && allele.find_first_of(",.*<>[]") != View::npos)
        in.bad("malformed REF allele");
    if (allele == ".") in.bad("missing ALT must occupy the entire ALT field");
    if (allele == "*") return "star";

    // Paired breakends enclose a remote locus in two identical brackets.
    // The locus may itself contain dots or an angle-bracketed contig name.
    const auto first = allele.find_first_of("[]");
    if (first != View::npos) {
        const auto last = allele.find_first_of("[]", first + 1);
        if (last == View::npos || allele[first] != allele[last] || last == first + 1 ||
            allele.find_first_of("[]", last + 1) != View::npos ||
            (first == 0) == (last + 1 == allele.size()))
            in.bad("malformed ALT breakend");
        const auto locus = allele.substr(first + 1, last - first - 1);
        const auto colon = locus.rfind(':');
        if (colon == View::npos || colon == 0 || colon + 1 == locus.size() ||
            locus.find_first_not_of("0123456789", colon + 1) != View::npos)
            in.bad("malformed ALT breakend locus");
        return "symbolic";
    }
    if (allele.find_first_of("<>") != View::npos) {
        if (allele.size() < 3 || !allele.starts_with('<') || !allele.ends_with('>') ||
            allele.find_first_of("<>", 1) != allele.size() - 1)
            in.bad("malformed ALT symbolic allele");
        return "symbolic";
    }
    if (allele.find('.') != View::npos) {
        if ((!allele.starts_with('.') && !allele.ends_with('.')) ||
            allele.find('.') != allele.rfind('.')) in.bad("malformed ALT single breakend");
        return "symbolic";
    }
    if (allele.find('*') != View::npos) in.bad("malformed ALT star allele");
    return allele.size() == 1 ? "non_acgt" : "indel_or_mnp";
}

View parse_alleles(View ref, View alt, View filter, const Lines& in,
                   std::vector<Base>& alleles) {
    alleles.clear();
    View reason;
    if (filter != "PASS" && filter != ".") reason = "filtered";
    unsigned seen{};
    std::unordered_set<std::string> other_literals;
    auto add = [&](View allele) {
        if (allele.empty()) in.bad("empty VCF allele");
        const Base b = base(allele.front());
        // Structural validity is independent of the first reason for
        // skipping this site. An indel's first base is not a SNP allele.
        if (allele.size() == 1 && b < unknown) {
            if (seen & (1u << b)) in.bad("duplicate REF/ALT allele");
            seen |= 1u << b;
        } else {
            const auto kind = non_snp_reason(allele, alleles.empty(), in);
            // Compare whole literal sequences and bare stars. Symbolic
            // records can carry allele-specific information outside ALT.
            if (kind != "symbolic") {
                std::string sequence(allele);
                for (char& c : sequence) if (c >= 'a' && c <= 'z') c -= 'a' - 'A';
                if (!other_literals.emplace(std::move(sequence)).second)
                    in.bad("duplicate REF/ALT allele");
            }
            if (reason.empty()) reason = kind;
        }
        alleles.push_back(b);
    };
    add(ref);
    if (alt == ".") {
        if (reason.empty()) reason = "no_alt";
    } else {
        Fields alts{alt};
        while (!alts.done) add(alts.take(','));
    }
    return reason;
}

// Common sparse VCF: exactly one haploid GT byte per sample and two
// known SNP alleles. Validate every byte before publishing any counts or
// sparse calls. Other rows (including malformed ones) use the general
// decoder so its detailed sample-specific diagnostics are preserved.
bool binary_counts(View row,int n,const std::vector<Base>& alleles,Counts& counts) {
#if defined(__SSE2__)
    if (n<16 || alleles.size()!=2) return false;
    int ones=0,dots=0,i=0;
    // Leave a scalar tail. Even the last 16-byte load has a real trailing tab.
    for (;i+8<n;i+=8) {
        auto bytes=_mm_loadu_si128(reinterpret_cast<const __m128i*>(row.data()+2*i));
        auto mask=[&](char ch) {
            return unsigned(_mm_movemask_epi8(_mm_cmpeq_epi8(bytes,_mm_set1_epi8(ch))));
        };
        if (mask('\t')!=0xaaaa) return false;
        auto zero=mask('0');
        if (zero==0x5555) continue;
        auto one=mask('1'),dot=mask('.');
        if ((zero|one|dot)!=0x5555) return false;
        ones+=std::popcount(one);
        dots+=std::popcount(dot);
    }
    for (;i<n;++i) {
        if (i+1<n && row[2*i+1]!='\t') return false;
        char call=row[2*i];
        if (call=='1') ++ones;
        else if (call=='.') ++dots;
        else if (call!='0') return false;
    }
    counts[alleles[0]]=n-ones-dots;
    counts[alleles[1]]=ones;
    return true;
#else
    (void)row; (void)n; (void)alleles; (void)counts;
    return false;
#endif
}
void binary_differences(View row,const std::vector<Base>& alleles,Base ref,int column,Data& d) {
    char same=ref==alleles[0]?'0':'1';
    auto append=[&](int v) {
        char call=row[2*v];
        append_difference(d.tips[v],column,call=='.'?unknown:alleles[call-'0']);
    };
    int i=0;
#if defined(__SSE2__)
    auto common=_mm_set1_epi8(same);
    for (;i+8<d.n();i+=8) {
        auto bytes=_mm_loadu_si128(reinterpret_cast<const __m128i*>(row.data()+2*i));
        auto bits=0x5555u&~unsigned(_mm_movemask_epi8(_mm_cmpeq_epi8(bytes,common)));
        while (bits) {
            append(i+std::countr_zero(bits)/2);
            bits&=bits-1;
        }
    }
#endif
    for (;i<d.n();++i) if (row[2*i]!=same) append(i);
}

void read_vcf(Lines& in, View first, Data& data) {
    data.format = "VCF";
    const bool phase_prefix = read_vcf_header(in, first, data);
    std::string chrom;
    std::vector<Base> calls(data.n()), alleles;
    View line;
    while (in.next(line)) {
        const auto start = Clock::now();
        ++data.sites_read;
        if (line.empty() || line.front() == '#' || line.find('\0') != View::npos)
            in.bad("expected a VCF data record");
        Fields fields{line};
        std::array<View,9> fixed;
        for (std::size_t i=0;i<fixed.size();++i) {
            auto& column=fixed[i];
            column = fields.take('\t');
            if (column.empty() || fields.done || column.find_first_of(i==7?"\r\v\f":" \r\v\f") != View::npos)
                in.bad("empty, malformed or missing VCF field");
        }
        // INFO values can include spaces. Continue to reject spaces in keys
        // (including flags) and in all other fixed columns.
        if (fixed[7].find(' ')!=View::npos) {
            Fields info{fixed[7]};
            while (!info.done) {
                const auto item=info.take(';');
                if (item.substr(0,item.find('=')).find(' ')!=View::npos) in.bad("space in INFO key");
            }
        }
        if (fixed[0] == ".") in.bad("missing CHROM");
        if (chrom.empty()) chrom = fixed[0];
        if (fixed[0] != chrom) in.bad("multiple CHROM values, split the input by contig first");
        std::int64_t pos{};
        const auto [end, ec] = std::from_chars(fixed[1].begin(), fixed[1].end(), pos);
        if (ec != std::errc{} || end != fixed[1].end() || pos < 1) in.bad("invalid POS");
        if (fixed[5] != ".") {
            double quality{};
            auto qual=fixed[5];
            if (qual.starts_with('+')) {
                qual.remove_prefix(1);
                if (qual.starts_with('-')) in.bad("invalid QUAL");
            }
            const auto [p, error] = std::from_chars(qual.begin(), qual.end(), quality);
            if (error != std::errc{} || p != qual.end() || !std::isfinite(quality))
                in.bad("invalid QUAL");
        }
        const View reason = parse_alleles(fixed[3], fixed[4], fixed[6], in, alleles);
        const Format format = parse_format(fixed[8], in);
        Counts counts{};
        // Every nonempty cell requires at least one byte. At the minimum
        // possible row length we can check separators at known offsets.
        const bool single=format.count==1 && fields.rest.size()==2*calls.size()-1;
        const bool binary=single && reason.empty() && binary_counts(fields.rest,data.n(),alleles,counts);
        if (single && !binary) {
            for (std::size_t i = 0; i < calls.size(); ++i) {
                if (i && fields.rest[2*i - 1] != '\t') in.bad("malformed sample columns");
                const auto b = haploid(fields.rest[2*i], alleles, in, data.samples[i]);
                calls[i] = b;
                if (b < unknown) ++counts[b];
            }
        } else if (!single) {
            for (int i = 0; i < data.n(); ++i) {
                if (fields.done) bad_call(in, data.samples[i], "missing sample column");
                const View cell = fields.take('\t');
                const auto gt = extract_gt(cell, format, in, data.samples[i]);
                const Base b = genotype(gt, alleles, phase_prefix, in, data.samples[i]);
                calls[i] = b;
                if (b < unknown) ++counts[b];
            }
            if (!fields.done) in.bad("too many sample columns");
        }
        if (!reason.empty()) {
            ++data.skipped[std::string(reason)];
        } else {
            if (!data.sites.empty() && pos <= data.sites.back().pos)
                in.bad("decreasing or duplicate POS " + std::to_string(pos) +
                       ", sort and merge records into one multiallelic site per coordinate");
            if (data.sites.size() >= INT_MAX) throw Error(5, "input exceeds site capacity");
            const int index = static_cast<int>(data.sites.size());
            const Base ref = consensus(data, counts);
            data.sites.push_back({pos, std::string(fixed[3]) + "," + std::string(fixed[4]),
                                  ref, counts});
            if (binary) binary_differences(fields.rest,alleles,ref,index,data);
            else for (int i = 0; i < data.n(); ++i) {
                if (calls[i] != ref) append_difference(data.tips[i], index, calls[i]);
            }
        }
        data.encode_s += elapsed(start);
    }
    if (data.sites.empty()) throw Error(2, "VCF has no qualifying SNP records");
}

void finish(Data& data) {
    // Keys are indices into an immutable tip array. Hashing only finds
    // candidates, equality always checks both complete sparse vectors.
    const auto hash = [&](int i) {
        std::size_t h = 0;
        auto mix = [&](std::size_t x) { h ^= x + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2); };
        const Tip& tip = data.tips[i];
        mix(tip.mutations.size());
        for (auto [pos, b] : tip.mutations) { mix(pos); mix(b); }
        mix(tip.missing.size());
        for (auto [lo, hi] : tip.missing) { mix(lo); mix(hi); }
        return h;
    };
    const auto equal = [&](int a, int b) { return data.tips[a] == data.tips[b]; };
    std::unordered_map<int,int,decltype(hash),decltype(equal)> groups(data.n(), hash, equal);
    std::string empty;
    for (int i = 0; i < data.n(); ++i) {
        auto& s = data.samples[i];
        for (auto [lo, hi] : data.tips[i].missing) s.unknown += hi - lo;
        s.called = static_cast<std::int64_t>(data.sites.size()) - s.unknown;
        data.unknown_calls += s.unknown;
        if (!s.called) empty += " [" + s.id + "]";
        const auto [it, inserted] = groups.emplace(i, data.n_haplotypes + 1);
        if (inserted) ++data.n_haplotypes;
        s.group = it->second;
    }
    if (!empty.empty()) throw Error(2, "all calls unknown for sample(s), check input:" + empty);
}
} // namespace

std::string sha256_file(const fs::path& file, Progress* progress) {
    const auto before = file_info(file);
    std::ifstream input(file, std::ios::binary);
    if (!input) io_error(file, "cannot open file for digest");
    std::unique_ptr<EVP_MD_CTX, decltype(&EVP_MD_CTX_free)> ctx(EVP_MD_CTX_new(), EVP_MD_CTX_free);
    if (!ctx || EVP_DigestInit_ex(ctx.get(), EVP_sha256(), nullptr) != 1)
        io_error(file, "cannot initialize SHA-256");
    std::vector<char> buffer(1U << 20);
    std::uint64_t bytes=0;
    while (input.read(buffer.data(), buffer.size()) || input.gcount() > 0) {
        if (EVP_DigestUpdate(ctx.get(), buffer.data(), input.gcount()) != 1)
            io_error(file, "SHA-256 update failed");
        bytes+=input.gcount();
        if(progress) progress->update(bytes);
    }
    if (input.bad() || !input.eof()) io_error(file, "read error during SHA-256");
    std::array<unsigned char, EVP_MAX_MD_SIZE> digest;
    unsigned size{};
    if (EVP_DigestFinal_ex(ctx.get(), digest.data(), &size) != 1 || size != 32)
        io_error(file, "SHA-256 finalization failed");
    if (!same_file(before, file_info(file))) io_error(file, "file changed during SHA-256");
    constexpr char hex[] = "0123456789abcdef";
    std::string output;
    output.reserve(size * 2);
    for (unsigned i = 0; i < size; ++i) {
        output.push_back(hex[digest[i] >> 4]);
        output.push_back(hex[digest[i] & 15]);
    }
    return output;
}

Data read_data(const fs::path& path, Progress* progress) {
    const auto start = Clock::now();
    const auto before = file_info(path);
    if(progress) progress->begin(Phase::read,before.st_size);
    Lines in(path,progress);
    Data data;
    View first;
    while (in.next(first) && first.empty()) {}
    if (first.starts_with('>')) read_fasta(path, in, first, data, progress);
    else if (first.starts_with('#')) read_vcf(in, first, data);
    else throw Error(2, path.string() + ": expected nonempty FASTA or VCF input");
    const auto encoding = Clock::now();
    finish(data);
    data.encode_s += elapsed(encoding);
    if(progress) progress->begin(Phase::digest,before.st_size);
    data.sha256 = sha256_file(path,progress);
    if (!same_file(before, file_info(path))) io_error(path, "input changed while reading");
    data.read_s = elapsed(start) - data.encode_s;
    if(progress) progress->finish(Phase::read,before.st_size);
    return data;
}
} // namespace ml
