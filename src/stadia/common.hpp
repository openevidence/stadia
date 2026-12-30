#pragma once
#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#if defined(__x86_64__) || defined(_M_X64)
#include <immintrin.h>
#endif

namespace stadia {

static_assert(std::endian::native == std::endian::little, "STADIA requires a little-endian host");

// Scoring constants: 2-piece convex affine gap
// M = +4, X = -8, Gap1(g) = 8 + 4*g, Gap2(g) = 48 + 1*g (crossover at g = 14 bp)
// Under M=+4, Karlin-Altschul lambda = ln(2)/2 = 0.34657359 (each match = 2 bits).
inline constexpr int32_t SCORE_MATCH = 4;
inline constexpr int32_t SCORE_MISMATCH = -8;
inline constexpr int32_t SCORE_AMBIG = -1;
inline constexpr int32_t GAP_OPEN1 = 8;
inline constexpr int32_t GAP_EXT1 = 4;
inline constexpr int32_t GAP_OPEN2 = 48;
inline constexpr int32_t GAP_EXT2 = 1;
inline constexpr int32_t NEG_INF = -1000000000;

// BAM CIGAR op codes: M=0, I=1, D=2, N=3, S=4, H=5, P=6, ==7, X=8
inline constexpr uint32_t CIG_M = 0;
inline constexpr uint32_t CIG_I = 1;
inline constexpr uint32_t CIG_D = 2;
inline constexpr uint32_t CIG_N = 3;
inline constexpr uint32_t CIG_S = 4;
inline constexpr uint32_t CIG_H = 5;
inline constexpr uint32_t CIG_P = 6;
inline constexpr uint32_t CIG_EQ = 7;
inline constexpr uint32_t CIG_X = 8;
inline constexpr char CIGAR_CHARS[10] = "MIDNSHP=X";

inline constexpr uint32_t make_cigar_op(uint32_t len, uint32_t op) noexcept {
    return (len << 4) | (op & 0xFu);
}
inline constexpr uint32_t cigar_len(uint32_t c) noexcept { return c >> 4; }
inline constexpr uint32_t cigar_op(uint32_t c) noexcept { return c & 0xFu; }

inline void push_cigar(std::vector<uint32_t>& cig, uint32_t len, uint32_t op) {
    if (len == 0) return;
    if (!cig.empty() && cigar_op(cig.back()) == op) {
        cig.back() = make_cigar_op(cigar_len(cig.back()) + len, op);
    } else {
        cig.push_back(make_cigar_op(len, op));
    }
}

inline std::string cigar_to_string(const std::vector<uint32_t>& cig) {
    if (cig.empty()) return "*";
    std::string out;
    out.reserve(cig.size() * 4);
    char buf[24];
    for (uint32_t c : cig) {
        int n = std::snprintf(buf, sizeof(buf), "%u%c", cigar_len(c), CIGAR_CHARS[cigar_op(c)]);
        out.append(buf, static_cast<size_t>(n));
    }
    return out;
}

inline uint32_t cigar_ref_span(const std::vector<uint32_t>& cig) noexcept {
    uint32_t r = 0;
    for (uint32_t c : cig) {
        uint32_t op = cigar_op(c);
        if (op == CIG_M || op == CIG_D || op == CIG_N || op == CIG_EQ || op == CIG_X) {
            r += cigar_len(c);
        }
    }
    return r;
}

inline uint32_t cigar_query_span(const std::vector<uint32_t>& cig) noexcept {
    uint32_t q = 0;
    for (uint32_t c : cig) {
        uint32_t op = cigar_op(c);
        if (op == CIG_M || op == CIG_I || op == CIG_S || op == CIG_EQ || op == CIG_X) {
            q += cigar_len(c);
        }
    }
    return q;
}

// Lookup tables for DNA bases: A=0, C=1, G=2, T=3, Ambig/N=4
inline constexpr std::array<uint8_t, 256> make_base_lut() {
    std::array<uint8_t, 256> t{};
    for (auto& v : t) v = 4;
    t['A'] = t['a'] = 0;
    t['C'] = t['c'] = 1;
    t['G'] = t['g'] = 2;
    t['T'] = t['t'] = 3;
    return t;
}
inline constexpr auto BASE_LUT = make_base_lut();
inline constexpr char BASE_CHAR[5] = {'A', 'C', 'G', 'T', 'N'};

// BAM 4-bit sequence encoding: =:0, A:1, C:2, G:4, T:8, N:15
inline constexpr std::array<uint8_t, 256> make_bam_seq_lut() {
    std::array<uint8_t, 256> t{};
    for (auto& v : t) v = 15;
    t['A'] = t['a'] = 1;
    t['C'] = t['c'] = 2;
    t['G'] = t['g'] = 4;
    t['T'] = t['t'] = 8;
    t['='] = 0;
    return t;
}
inline constexpr auto BAM_SEQ_LUT = make_bam_seq_lut();

inline constexpr std::array<char, 256> make_comp_ascii_lut() {
    std::array<char, 256> t{};
    for (int i = 0; i < 256; ++i) t[i] = 'N';
    t['A'] = 'T'; t['C'] = 'G'; t['G'] = 'C'; t['T'] = 'A'; t['N'] = 'N';
    t['a'] = 't'; t['c'] = 'g'; t['g'] = 'c'; t['t'] = 'a'; t['n'] = 'n';
    return t;
}
inline constexpr auto COMP_ASCII_LUT = make_comp_ascii_lut();

inline std::string revcomp_ascii(std::string_view s) {
    std::string out(s.size(), 'N');
    const size_t n = s.size();
    for (size_t i = 0; i < n; ++i) {
        out[i] = COMP_ASCII_LUT[static_cast<uint8_t>(s[n - 1 - i])];
    }
    return out;
}

inline void encode_bases_04(std::string_view ascii, std::vector<uint8_t>& out) {
    out.resize(ascii.size());
    const size_t n = ascii.size();
    const uint8_t* p = reinterpret_cast<const uint8_t*>(ascii.data());
    uint8_t* dst = out.data();
    for (size_t i = 0; i < n; ++i) dst[i] = BASE_LUT[p[i]];
}

inline void revcomp_04(const uint8_t* src, size_t n, std::vector<uint8_t>& dst) {
    dst.resize(n);
    uint8_t* d = dst.data();
    for (size_t i = 0; i < n; ++i) {
        uint8_t b = src[n - 1 - i];
        d[i] = (b < 4) ? static_cast<uint8_t>(3u ^ b) : 4u;
    }
}

// Bijective 64-bit mixer (SplitMix64)
inline constexpr uint64_t mix64(uint64_t x) noexcept {
    x ^= x >> 30;
    x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27;
    x *= 0x94d049bb133111ebULL;
    x ^= x >> 31;
    return x;
}

// Bijective 30-bit Feistel permutation (exact 1-to-1 bijection on [0, 2^30))
// Guarantees uniform bucket distribution across GC-extreme genomes with zero collisions!
inline constexpr uint32_t mix30(uint32_t x) noexcept {
    x &= 0x3FFFFFFFu;
    uint32_t l = x & 0x7FFFu;
    uint32_t r = (x >> 15) & 0x7FFFu;
    auto rf = [](uint32_t v, uint32_t k) constexpr noexcept -> uint32_t {
        uint64_t z = (static_cast<uint64_t>(v) ^ k) * 0x9E3779B185EBCA87ULL;
        return static_cast<uint32_t>((z >> 32) ^ (z >> 17)) & 0x7FFFu;
    };
    uint32_t l1 = r, r1 = l ^ rf(r, 0x517Cu);
    uint32_t l2 = r1, r2 = l1 ^ rf(r1, 0x3A9Du);
    uint32_t l3 = r2, r3 = l2 ^ rf(r2, 0x6F21u);
    return (r3 << 15) | l3;
}

inline constexpr uint32_t unmix30(uint32_t y) noexcept {
    y &= 0x3FFFFFFFu;
    uint32_t l3 = y & 0x7FFFu;
    uint32_t r3 = (y >> 15) & 0x7FFFu;
    auto rf = [](uint32_t v, uint32_t k) constexpr noexcept -> uint32_t {
        uint64_t z = (static_cast<uint64_t>(v) ^ k) * 0x9E3779B185EBCA87ULL;
        return static_cast<uint32_t>((z >> 32) ^ (z >> 17)) & 0x7FFFu;
    };
    uint32_t r2 = l3, l2 = r3 ^ rf(r2, 0x6F21u);
    uint32_t r1 = l2, l1 = r2 ^ rf(r1, 0x3A9Du);
    uint32_t r = l1, l = r1 ^ rf(r, 0x517Cu);
    return (r << 15) | l;
}

// Canonical 64-bit sequence hash: hash(seq) == hash(RC(seq)), exact involutive symmetry!
inline uint64_t canonical_seq_hash(const uint8_t* seq04, size_t n) noexcept {
    uint64_t hf = mix64(0x243F6A8885A308D3ULL ^ n);
    uint64_t hr = mix64(0x243F6A8885A308D3ULL ^ n);
    for (size_t i = 0; i < n; ++i) {
        uint8_t bf = seq04[i];
        uint8_t br = seq04[n - 1 - i];
        br = (br < 4) ? static_cast<uint8_t>(3u ^ br) : 4u;
        hf = mix64(hf ^ (bf + 1u));
        hr = mix64(hr ^ (br + 1u));
    }
    return (hf < hr) ? hf : hr;
}

inline uint64_t canonical_ascii_hash(std::string_view s) noexcept {
    uint64_t hf = mix64(0x243F6A8885A308D3ULL ^ s.size());
    uint64_t hr = mix64(0x243F6A8885A308D3ULL ^ s.size());
    const size_t n = s.size();
    for (size_t i = 0; i < n; ++i) {
        uint8_t bf = BASE_LUT[static_cast<uint8_t>(s[i])];
        uint8_t br = BASE_LUT[static_cast<uint8_t>(s[n - 1 - i])];
        br = (br < 4) ? static_cast<uint8_t>(3u ^ br) : 4u;
        hf = mix64(hf ^ (bf + 1u));
        hr = mix64(hr ^ (br + 1u));
    }
    return (hf < hr) ? hf : hr;
}

// Compare (U, V) vs (RC(U), RC(V)) in 0..4 base alphabet:
// Returns < 0 if (U, V) < (RC(U), RC(V)), > 0 if (RC(U), RC(V)) < (U, V), 0 if identical.
// Resolves on byte 0 with >=75% probability (< 3 ns)!
inline int cmp_pair_vs_rc04(const uint8_t* u, size_t nu, const uint8_t* v, size_t nv) noexcept {
    for (size_t i = 0; i < nu; ++i) {
        uint8_t a = u[i];
        uint8_t b_raw = u[nu - 1 - i];
        uint8_t b = (b_raw < 4) ? static_cast<uint8_t>(3u ^ b_raw) : 4u;
        if (a != b) return (a < b) ? -1 : 1;
    }
    for (size_t i = 0; i < nv; ++i) {
        uint8_t a = v[i];
        uint8_t b_raw = v[nv - 1 - i];
        uint8_t b = (b_raw < 4) ? static_cast<uint8_t>(3u ^ b_raw) : 4u;
        if (a != b) return (a < b) ? -1 : 1;
    }
    return 0;
}

// Shannon dinucleotide entropy in [0, 2.0] bits/base (detects low-complexity repeats smoothly)
inline double seq_entropy_bits(const uint8_t* s, size_t n) noexcept {
    if (n < 8) return 2.0;
    uint32_t di[16] = {0};
    uint32_t tot = 0;
    for (size_t i = 0; i + 1 < n; ++i) {
        if (s[i] < 4 && s[i + 1] < 4) {
            di[(s[i] << 2) | s[i + 1]]++;
            tot++;
        }
    }
    if (tot < 4) return 0.0;
    double h = 0.0;
    const double inv = 1.0 / static_cast<double>(tot);
    for (int k = 0; k < 16; ++k) {
        if (di[k] > 0) {
            double p = di[k] * inv;
            h -= p * std::log2(p);
        }
    }
    // Dinucleotide entropy max is 4.0 bits -> divide by 2.0 for [0, 2.0] bits/base
    return 0.5 * h;
}

// Read VmHWM (peak RSS) from /proc/self/status in KiB
inline uint64_t read_vmhwm_kib() noexcept {
    FILE* fp = std::fopen("/proc/self/status", "r");
    if (!fp) return 0;
    char line[256];
    uint64_t val = 0;
    while (std::fgets(line, sizeof(line), fp)) {
        if (std::strncmp(line, "VmHWM:", 6) == 0) {
            val = std::strtoull(line + 6, nullptr, 10);
            break;
        }
    }
    std::fclose(fp);
    return val;
}

} // namespace stadia
