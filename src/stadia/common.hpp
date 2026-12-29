#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <string>
#include <utility>
#include <vector>

namespace stadia {

// Universal 2-piece convex affine scoring matrix (shared identically across all regimes)
static constexpr int SC_MATCH = 2;
static constexpr int SC_MISMATCH = 4; // subtracted
static constexpr int SC_O1 = 4;
static constexpr int SC_E1 = 2;
static constexpr int SC_O2 = 24;
static constexpr int SC_E2 = 1;
static constexpr double KA_LAMBDA_GAPPED = 0.45; // gapped Karlin-Altschul scale for (2, -4, 4, 2, 24, 1)

// Exact 17-mer (odd -> zero palindromes) reversible 34-bit mixer
static constexpr int KMER_K = 17;
static constexpr int MINIMIZER_W = 11;
static constexpr uint64_t MASK34 = (1ULL << 34) - 1ULL;

static inline uint64_t mix34(uint64_t x) noexcept {
    x &= MASK34;
    x = ((x ^ (x >> 17)) * 0x1B873593ULL) & MASK34;
    x = ((x ^ (x >> 17)) * 0x2545F4914F6CDD1DULL) & MASK34;
    x = (x ^ (x >> 17)) & MASK34;
    return x;
}

static inline uint64_t splitmix64(uint64_t x) noexcept {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

static constexpr uint8_t NT4_TABLE[256] = {
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
    4,0,4,1,4,4,4,2,4,4,4,4,4,4,4,4, 4,4,4,4,3,4,4,4,4,4,4,4,4,4,4,4,
    4,0,4,1,4,4,4,2,4,4,4,4,4,4,4,4, 4,4,4,4,3,4,4,4,4,4,4,4,4,4,4,4,
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4
};

static constexpr char BIT2NT[5] = {'A', 'C', 'G', 'T', 'N'};

static inline uint8_t base2bit(char c) noexcept {
    return NT4_TABLE[static_cast<uint8_t>(c)];
}

static inline char comp_nt(char c) noexcept {
    uint8_t b = base2bit(c);
    return (b < 4) ? BIT2NT[3 - b] : 'N';
}

static inline char upper_nt(char c) noexcept {
    return BIT2NT[base2bit(c)];
}

static inline std::string revcomp_seq(const std::string& s) {
    std::string r(s.size(), 'N');
    const size_t n = s.size();
    for (size_t i = 0; i < n; ++i) {
        r[i] = comp_nt(s[n - 1 - i]);
    }
    return r;
}

static inline std::string rev_str(const std::string& s) {
    return std::string(s.rbegin(), s.rend());
}

// RC-invariant 64-bit sequence hash
static inline uint64_t hash_seq_fwd(const char* s, size_t n) noexcept {
    uint64_t h = 0xcbf29ce484222325ULL ^ n;
    for (size_t i = 0; i < n; ++i) {
        h ^= static_cast<uint64_t>(base2bit(s[i])) + 1ULL;
        h *= 0x100000001b3ULL;
    }
    return splitmix64(h);
}

static inline uint64_t hash_seq_rc(const char* s, size_t n) noexcept {
    uint64_t h = 0xcbf29ce484222325ULL ^ n;
    for (size_t i = 0; i < n; ++i) {
        uint8_t b = base2bit(s[n - 1 - i]);
        uint8_t cb = (b < 4) ? (3 - b) : 4;
        h ^= static_cast<uint64_t>(cb) + 1ULL;
        h *= 0x100000001b3ULL;
    }
    return splitmix64(h);
}

static inline uint64_t canon_seq_hash(const char* s, size_t n) noexcept {
    uint64_t hf = hash_seq_fwd(s, n);
    uint64_t hr = hash_seq_rc(s, n);
    return (hf < hr) ? hf : hr;
}

static inline uint64_t canon_seq_hash(const std::string& s) noexcept {
    return canon_seq_hash(s.data(), s.size());
}

// Strictly symmetric pair hash (invariant under R1 <-> R2 swap and RC)
static inline uint64_t canon_pair_hash(const std::string& s1, const std::string& s2) noexcept {
    uint64_t h1 = canon_seq_hash(s1);
    uint64_t h2 = canon_seq_hash(s2);
    if (h1 > h2) std::swap(h1, h2);
    return splitmix64(h1 ^ splitmix64(h2 + 0x9e3779b97f4a7c15ULL));
}

// RC-invariant normalized dinucleotide Shannon entropy in [0, 1]
// Under RC, dinucleotide (a, b) maps bijectively to (3-b, 3-a), so counts are identical!
static inline double dinuc_complexity(const char* seq, size_t len) noexcept {
    if (len < 4) return 0.0;
    uint32_t cnt[16] = {0};
    uint32_t tot = 0;
    uint8_t prev = base2bit(seq[0]);
    for (size_t i = 1; i < len; ++i) {
        uint8_t cur = base2bit(seq[i]);
        if (prev < 4 && cur < 4) {
            cnt[(prev << 2) | cur]++;
            tot++;
        }
        prev = cur;
    }
    if (tot < 3) return 0.0;
    double H = 0.0;
    const double inv = 1.0 / static_cast<double>(tot);
    for (int i = 0; i < 16; ++i) {
        if (cnt[i] > 0) {
            double p = static_cast<double>(cnt[i]) * inv;
            H -= p * std::log2(p);
        }
    }
    // 4.0 bits is max dinuc entropy; real DNA is ~3.6-4.0 bits, homopolymer=0, dinuc repeat=1.0
    return std::min(1.0, std::max(0.0, H / 3.4));
}

// BAM CIGAR op encoding (SAMv1 spec)
enum CigarOp : uint8_t {
    CIG_M = 0,
    CIG_I = 1,
    CIG_D = 2,
    CIG_N = 3,
    CIG_S = 4,
    CIG_H = 5,
    CIG_P = 6,
    CIG_EQ = 7,
    CIG_X = 8
};

static constexpr char CIGAR_CHARS[9] = {'M', 'I', 'D', 'N', 'S', 'H', 'P', '=', 'X'};

static inline uint32_t make_cigar(uint32_t len, uint8_t op) noexcept {
    return (len << 4) | (op & 0xFU);
}

static inline uint32_t cigar_len(uint32_t c) noexcept { return c >> 4; }
static inline uint8_t cigar_op(uint32_t c) noexcept { return static_cast<uint8_t>(c & 0xFU); }

static inline void push_cigar(std::vector<uint32_t>& cig, uint32_t len, uint8_t op) {
    if (len == 0) return;
    if (!cig.empty() && cigar_op(cig.back()) == op) {
        cig.back() = make_cigar(cigar_len(cig.back()) + len, op);
    } else {
        cig.push_back(make_cigar(len, op));
    }
}

static inline std::string cigar_to_string(const std::vector<uint32_t>& cig) {
    if (cig.empty()) return "*";
    std::string out;
    out.reserve(cig.size() * 4);
    for (uint32_t c : cig) {
        out += std::to_string(cigar_len(c));
        out.push_back(CIGAR_CHARS[cigar_op(c)]);
    }
    return out;
}

static inline uint32_t cigar_ref_len(const std::vector<uint32_t>& cig) noexcept {
    uint32_t r = 0;
    for (uint32_t c : cig) {
        uint8_t op = cigar_op(c);
        if (op == CIG_M || op == CIG_D || op == CIG_N || op == CIG_EQ || op == CIG_X) {
            r += cigar_len(c);
        }
    }
    return r;
}

static inline uint32_t cigar_query_len(const std::vector<uint32_t>& cig) noexcept {
    uint32_t q = 0;
    for (uint32_t c : cig) {
        uint8_t op = cigar_op(c);
        if (op == CIG_M || op == CIG_I || op == CIG_S || op == CIG_EQ || op == CIG_X) {
            q += cigar_len(c);
        }
    }
    return q;
}

struct ReadRecord {
    std::string name;
    std::string seq;
    std::string qual; // empty for FASTA
};

struct Alignment {
    int32_t tid = -1;
    int32_t ref_start = 0; // 0-based inclusive
    int32_t ref_end = 0;   // 0-based exclusive
    int32_t q_start = 0;   // 0-based on forward oriented query (if strand=='-', on RC(query))
    int32_t q_end = 0;
    int32_t orig_q_start = 0; // 0-based on original input read
    int32_t orig_q_end = 0;
    bool rev = false;      // true => '-' strand
    bool is_primary = true;
    bool is_supp = false;
    bool is_unmapped = true;
    int32_t score = 0;     // AS
    int32_t nm = 0;        // NM
    uint8_t mapq = 0;
    double info_score = 0.0;
    uint64_t canon_tie_hash = 0;
    std::vector<uint32_t> cigar;
    std::string sa_tag;    // SA:Z:...
};

struct SamRecord {
    std::string qname;
    uint16_t flag = 4;
    int32_t tid = -1;      // -1 => '*'
    int32_t pos = -1;      // 0-based (-1 => unmapped '0' in SAM)
    uint8_t mapq = 0;
    std::vector<uint32_t> cigar;
    int32_t rnext = -1;    // -1 => '*'
    int32_t pnext = -1;    // 0-based (-1 => '0' in SAM)
    int32_t tlen = 0;
    std::string seq;
    std::string qual;      // empty => '*'
    int32_t as_score = 0;
    int32_t nm = 0;
    bool has_as = false;
    std::string sa_tag;
};

} // namespace stadia
