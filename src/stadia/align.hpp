// One read: seeds -> exact-match fragments -> chains -> base-level alignments of every competing place -> posterior
// over places.
//
// Frame. Everything is computed from (a) the read in its canonical orientation (the smaller of the read and its
// reverse complement), (b) the reference text in the direction of that read, and (c) contig names with offsets inside
// that text. None of these changes when the reference is reverse complemented, its contigs are reordered, the read is
// reverse complemented, or reads arrive in another order; so neither can any result.
//
// Unit. Bits. A matched base earns 2 (it is predicted by the reference instead of costing 2 bits), an unaligned base
// earns nothing.
#pragma once
#include "index.hpp"
#include "tandem.hpp"
#include "context.hpp"
#include "wfa.hpp"
#include "mosaic.hpp"
#include <span>
#ifdef __AVX2__
#include <immintrin.h>
#endif
namespace stadia {

inline const std::array<double, 256>& phred() {
    static const auto T = [] {
        std::array<double, 256> t{};
        for (int q = 0; q < 255; ++q) t[size_t(q)] = std::pow(10.0, -0.1 * q);
        return t;
    }();
    return T;
}  // error chance of a quality; 0 if there is none

struct Law {                                    // constants of the generative model
    static constexpr double GAP_NORM = 0.7181;  // log2(pi^2/6): gap lengths follow 1/g^2
    static constexpr double GERM =
        12.7;  // -log2 of insertions and deletions per base between two human genomes (1.5e-4)
    static constexpr double JUNCTION = 20.0;  // -log2 of junctions with an unrelated place per base (1e-6)
    static double gap(double open, double g) { return open + GAP_NORM + 2.0 * std::log2(g); }
};

// How sure is a place? Distances between a read and places are measured in units of what typically separates a person
// from the reference (0.8 substitutions per 1,000 bases). Two laws, both measured on reads of a person whose own
// genome is finished, neither with a cliff:
//  - Relatives. If two copies are at distances D1 < D2 from a read, their last exchange of sequence was about D2 ago,
//  and exchanges are as frequent as that. The
//    chance that one has happened within the last D1, so that the closer copy is not where the read comes from, is D1
//    / D2.
//  - Missing origin. One read in a hundred comes from sequence that the reference lacks, whose closest relative may
//  be at any distance; the distance of people
//    at one place falls off with its third power. Both are equally likely at 72 differences, about one very old
//    tract, and 14 more for every 1,000 bases of the read: the same law holds from pairs of 150 bases to reads of
//    100,000.
// Samples of other species, or of distant lines, differ from the reference everywhere. What counts is the distance
// beyond what all loci have in common (base), in units of how much they vary (unit); both are learned from the reads
// (see learn_scale). What is ordinary between two people is ordinary in every sample.
struct Scale {
    static constexpr double LEAST = 0.8e-3;
    double base = 0, unit = LEAST;
    double mis = 0.5, ind = 0.5;    // the share of the announced errors that are mismatches, and gaps
    double sub = 0.01, gap = 0.003;  // per base: mismatches that the qualities do not announce, and gaps. This is what to
                                     // expect of a read before it has shown any
    double strange = 0;  // bits: how many reads of the sample have no place here for each one that has. Where most are
                         // strangers, a few matches do not make a read belong here
    double at(double rate) const {
        return std::max(0.0, rate - base) / unit;
    }  // substitutions per base as a distance
    double spread(double n, double len) const {
        return n / (unit * std::max(1.0, len));
    }  // n substitutions that the rate does not show, on len bases
};
// The likelihood of one window of an alignment under each rate of difference on a grid of quarter octaves.
struct Rates1 {
    static constexpr int N = 60, WINDOW = 10000;
    std::array<float, N> like{};
    float len = 0, err = 0, sub = 0, gap = 0;  // bases, errors that their qualities announce, mismatches, small gaps
    static double rate(int j) {
        static const auto T = [] {
            std::array<double, N> t{};
            for (int i = 0; i < N; ++i) t[size_t(i)] = 1e-5 * std::exp2(0.25 * i);
            return t;
        }();
        return T[size_t(j)];
    }
};
// The scale of a sample: the rate of a locus is m + an exponential law with mean s (the age of a common ancestor),
// apart from reads whose origin the reference lacks. Those are more distant than others, and they are fewer: but the
// first reads of a sorted file can all come from one end of a chromosome, where half of them lie on relatives of their
// origin. Maximum likelihood on a grid; coarse steps, so that no other sample of the same reads gives another scale.
inline Scale learn_scale(const std::vector<Rates1>& w, Team& team, double* spread = nullptr) {
    Scale best;
    if (spread) *spread = 0;
    if (w.size() < 20) return best;
    double len = 0, err = 0, sub = 0, gap = 0;
    for (const Rates1& x : w) {
        len += double(x.len);
        err += double(x.err);
        sub += double(x.sub);
        gap += double(x.gap);
    }
    const auto law = [](double m, double s) {  // chance of each cell of the grid
        std::array<double, Rates1::N> p{};
        const auto F = [&](double r) { return r <= m ? 0.0 : 1 - std::exp(-(r - m) / s); };
        const double h = std::exp2(0.125);
        for (int j = 0; j < Rates1::N; ++j) p[size_t(j)] = F(Rates1::rate(j) * h) - (j ? F(Rates1::rate(j) / h) : 0);
        return p;
    };
    constexpr int A = 15, B = 22;
    const auto base = [](int a) { return a ? 1e-3 * std::exp2(0.5 * (a - 1)) : 0.0; };
    const auto mean = [](int b) { return 1e-3 * std::exp2(0.5 * (b - 8)); };
    std::array<double, A * B> fit{};
    team.each(fit.size(), [&](size_t i, int) {
        const double m = base(int(i) / B), s = mean(int(i) % B);
        const auto p = law(m, s);
        size_t far = 0;
        while (far + 1 < size_t(Rates1::N) && Rates1::rate(int(far)) < m + s) ++far;
        std::vector<std::pair<double, double>> of(w.size());  // likelihood under the law, and of an origin elsewhere: any rate from m + s on is as likely
        for (size_t k = 0; k < w.size(); ++k) {
            double u = 0, v = 0;
            for (size_t j = 0; j < size_t(Rates1::N); ++j) u += double(w[k].like[j]) * p[j];
            for (size_t j = far; j < size_t(Rates1::N); ++j) v += double(w[k].like[j]);
            of[k] = {u, v / double(size_t(Rates1::N) - far)};
        }
        double eps = 0.02;  // the share of those
        for (int turn = 0; turn < 12; ++turn) {
            double n = 0;
            for (const auto& [u, v] : of) n += eps * v / ((1 - eps) * u + eps * v + 1e-300);
            eps = std::clamp(n / double(w.size()), 1e-4, 0.5);
        }
        double sum = 0;
        for (const auto& [u, v] : of) sum += std::log((1 - eps) * u + eps * v + 1e-300);
        fit[i] = sum;
    });
    const int top = int(std::max_element(fit.begin(), fit.end()) - fit.begin());
    best.base = base(top / B);
    best.unit = std::max(Scale::LEAST, Scale::LEAST / 1e-3 * mean(top % B));
    if (spread) *spread = mean(top % B);
    if (err > 1) {  // what genomes differ by is no error
        const double far = best.base + best.unit;
        const auto coarse = [](double x) { return std::exp2(0.5 * std::round(2 * std::log2(x))); };
        best.mis = coarse(std::clamp((sub - far * len) / err, 1.0 / 64, 1.0));
        best.ind = coarse(std::clamp((gap - 0.1 * far * len) / err, 1.0 / 64, 1.0));
        best.sub = coarse(std::clamp((sub - err) / len, 1e-3, 0.1));
        best.gap = coarse(std::clamp(gap / len, 1e-5, 0.1));
    }
    return best;
}
struct Doubt {
    static constexpr double
        HALF = 0.5,
        BREAK = 36, BASE = 0.0125, VAIN = 19,
        FITS =
            3;  // BREAK: substitutions that a junction or an unexplained stretch counts for, BASE: each of its bases;
                // VAIN: odds beyond which it is in vain to compare places; FITS: a distance that is still ordinary
    static double ratio(double d1, double d2) { return (d1 + HALF) / (std::max(d1, d2) + HALF); }
    // The same from counts: n differences here and `more` at the other place, on `kb` thousand bases. Few differences
    // say little about the distance behind them.
    static double ratio(const Scale& s, double n, double more, double kb) {
        const double m = kb * 1000 * s.unit, d1 = std::max(0.0, n / m - s.base / s.unit), g = std::max(more, 0.3);
        double w = 0, b = 0;
        for (int j = -24; j < 40; ++j) {
            static const auto X = [] {
                std::array<double, 64> t{};
                for (int k = 0; k < 64; ++k) t[size_t(k)] = std::exp2(0.25 * (k - 24));
                return t;
            }();
            const double x = X[size_t(j + 24)] * g / m, p = std::exp(g * std::log(x * m / g) - x * m + g);
            w += p * (d1 + HALF) / (d1 + x + HALF);
            b += p;
        }
        return w / b;
    }
    // What an unexplained stretch says about a missing origin, by the error rate that its base qualities announce:
    // measured, it is worth 5.5 nats where they are good and nothing from 13 % on, where bursts of noise look the
    // same.
    static double clean(double error) { return std::max(0.0, 1 - error / 0.13); }
    // Odds of a missing origin after n substitutions on `kb` thousand bases, and `extra` units of distance of other
    // kinds: an average over all distances that could have led to this count.
    static double missing(const Scale& s, double n, double kb, double extra) {
        const double m = kb * 1000 * s.unit, least = s.base / s.unit;
        double w = 0, b = 0;
        for (int j = -16; j < 32; ++j) {
            static const auto X = [] {
                std::array<double, 48> t{};
                for (int k = 0; k < 48; ++k) t[size_t(k)] = std::exp2(0.5 * (k - 16));
                return t;
            }();
            const double x = X[size_t(j + 16)], p = std::exp(n * std::log(x * m / std::max(n, 1e-9)) - x * m + n) * x,
                         y = std::max(0.0, x - least) + extra + HALF;
            w += p / (y * y * y);
            b += p;
        }
        const double lost = 18 + 6 / std::max(kb, 1e-3);  // measured on pieces of 150 to 10,000 bases
        return w > 0 ? b / w / (lost * lost * lost) : 1e9;
    }
    static std::array<float, 256> real(const Scale& s) {
        std::array<float, 256> t{};
        const double r = s.base + 1.25 * s.unit;
        for (int q = 0; q < 256; ++q)
            t[size_t(q)] = float(1 / (1 + (q == 255 ? 1e-3 : std::pow(10.0, -0.1 * q)) / r));
        return t;
    }  // chance that a mismatch is a difference between genomes and not an error
};

struct Query {
    // A sequence whose bases as bytes would take more than a table of ordinary size is a contig: what is kept of it per base
    // is kept in less room.
    static bool contig(size_t n) { return n > most; }
    static inline size_t most = KEPT;
    static constexpr size_t LONGEST = (size_t(1) << 31) - 4096;  // places in a read are numbers of 32 bits
    i32 n = 0;
    bool flip = false, has_n = false;
    u64 hash = 0;
    // Bases in canonical orientation, 4 for an N. A read of ordinary size keeps them as bytes; a contig has only its packed words.
    struct Codes {
        const u8* at = nullptr;
        const u64 *w = nullptr, *gone = nullptr;
        i64 from = 0;
        u8 operator[](size_t i) const {
            if (at) [[likely]] return at[i];
            const size_t q = size_t(from) + i;
            const unsigned s = unsigned(q & 31) * 2;
            return gone && (gone[q >> 5] >> s & 1) ? u8(4) : u8(w[q >> 5] >> s & 3);
        }
        Codes operator+(i64 i) const { return at ? Codes{at + i, w, gone, from} : Codes{at, w, gone, from + i}; }
        Codes data() const { return *this; }
    } code;
    // Qualities, 255 where none are given: then one stands for all.
    struct Quals {
        static constexpr u8 NONE = 255;
        const u8* at = &NONE;
        size_t mask = 0, n = 0;
        u8 operator[](size_t i) const { return at[i & mask]; }
        bool none() const { return !mask; }
        bool operator<(const Quals& o) const {
            if (none() && o.none()) return n < o.n;
            if (!none() && !o.none()) return std::lexicographical_compare(at, at + n, o.at, o.at + o.n);
            for (size_t i = 0; i < std::min(n, o.n); ++i)
                if ((*this)[i] != o[i]) return (*this)[i] < o[i];
            return n < o.n;
        }
    } qual;
    std::vector<u8> codes, quals;
    std::vector<std::pair<u8, u32>> kinds;  // the qualities that occur, and how often
    std::vector<u64> F, R, NF;
    std::vector<std::pair<i32, i32>> gaps;  // the stretches of N, in order
    static constexpr int PADW = 2;
    const u64* f() const { return F.data() + PADW; }
    const u64* r() const { return R.data() + PADW; }
    i32 room_right(i32 q) const {
        if (!has_n) return n - q;
        const auto g = std::partition_point(gaps.begin(), gaps.end(), [&](const auto& x) { return x.second <= q; });
        return g == gaps.end() ? n - q : std::max(0, g->first - q);
    }  // bases before the next N or the end
    i32 room_left(i32 q) const {
        if (!has_n) return q;
        const auto g = std::partition_point(gaps.begin(), gaps.end(), [&](const auto& x) { return x.first < q; });
        return g == gaps.begin() ? q : std::max(0, q - std::prev(g)->second);
    }

    void set(std::string_view s, std::string_view ql) {
        if (s.size() > LONGEST) die("a sequence has more than " + std::to_string(LONGEST) + " bases: cut it into parts");
        n = i32(s.size());
        const bool packed = contig(s.size()), given = !(ql.empty() || ql == "*");
        if (packed) {
            NF.clear();
            gaps.clear();
        } else codes.resize(size_t(n) + 64);
        if (given) quals.resize(size_t(n));
        u8 *const cb = codes.data(), *const Ql = quals.data();
        has_n = false;
        flip = false;
        const auto& T = code_table();
        for (i32 i = 0; i < n; ++i) {
            const u8 a = T[u8(s[size_t(i)])], z = T[u8(s[size_t(n - 1 - i)])], b = z > 3 ? 4 : u8(3 - z);
            if (a != b) {
                flip = b < a;
                break;
            }
        }
        const size_t W = size_t(n) / 32 + 2 + 2 * PADW;
        F.assign(W, 0);
        R.assign(W, 0);
        u64* const w = F.data() + PADW;
        i32 i = 0;
#ifdef __AVX2__
        const __m256i three = _mm256_set1_epi8(3), up = _mm256_set1_epi8(char(0xDF)), one = _mm256_set1_epi8(1);
        const __m256i turn =
            _mm256_broadcastsi128_si256(_mm_setr_epi8(15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0));
        u32 odd = 0;
        for (; i + 32 <= n;
             i += 32) {  // letter -> (letter >> 1) & 3 gives A0 C1 T2 G3; x ^ (x >> 1) puts them in order
            __m256i c = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(s.data() + (flip ? n - 32 - i : i)));
            if (flip) c = _mm256_permute2x128_si256(_mm256_shuffle_epi8(c, turn), _mm256_shuffle_epi8(c, turn), 1);
            const __m256i C = _mm256_and_si256(c, up);
            __m256i x = _mm256_and_si256(_mm256_srli_epi16(C, 1), three);
            x = _mm256_xor_si256(x, _mm256_and_si256(_mm256_srli_epi16(x, 1), one));
            const __m256i ok =
                _mm256_or_si256(_mm256_or_si256(_mm256_cmpeq_epi8(C, _mm256_set1_epi8('A')),
                                                _mm256_cmpeq_epi8(C, _mm256_set1_epi8('C'))),
                                _mm256_or_si256(_mm256_cmpeq_epi8(C, _mm256_set1_epi8('G')),
                                                _mm256_or_si256(_mm256_cmpeq_epi8(C, _mm256_set1_epi8('T')),
                                                                _mm256_cmpeq_epi8(C, _mm256_set1_epi8('U')))));
            if (flip) x = _mm256_xor_si256(x, three);
            const u32 bad = ~u32(_mm256_movemask_epi8(ok));
            odd |= bad;
            if (bad) x = _mm256_blendv_epi8(_mm256_set1_epi8(4), x, ok);
            if (!packed) [[likely]] _mm256_storeu_si256(reinterpret_cast<__m256i*>(cb + i), x);
            else if (bad) {
                if (NF.empty()) NF.assign(W, 0);
                NF[size_t(i >> 5) + PADW] = _pdep_u64(bad, ODD);
            }
            if (bad) x = _mm256_and_si256(x, ok);
            w[i >> 5] = _pdep_u64(u32(_mm256_movemask_epi8(_mm256_slli_epi16(x, 7))), ODD) |
                        _pdep_u64(u32(_mm256_movemask_epi8(_mm256_slli_epi16(x, 6))), ODD << 1);
        }
        has_n = odd != 0;
#endif
        for (; i < n; ++i) {
            const u8 a = T[u8(s[size_t(flip ? n - 1 - i : i)])], b = a > 3 ? 4 : flip ? u8(3 - a) : a;
            if (!packed) [[likely]] cb[i] = b;
            else if (b > 3) {
                if (NF.empty()) NF.assign(W, 0);
                NF[size_t(i >> 5) + PADW] |= 1ULL << (2 * (i & 31));
            }
            has_n |= b > 3;
            w[i >> 5] |= u64(b & 3) << (2 * (i & 31));
        }
        if (!packed) std::fill(codes.begin() + n, codes.end(), u8(4));
        qual = given ? Quals{Ql, ~size_t(0), size_t(n)} : Quals{&Quals::NONE, 0, size_t(n)};
        kinds.clear();
        if (!given) {
            if (n) kinds.push_back({u8(255), u32(n)});
        } else {
            i = 0;
#ifdef __AVX2__
            const __m256i base = _mm256_set1_epi8(33);
            for (; i + 32 <= n; i += 32) {
                __m256i c = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(ql.data() + (flip ? n - 32 - i : i)));
                if (flip)
                    c = _mm256_permute2x128_si256(_mm256_shuffle_epi8(c, turn), _mm256_shuffle_epi8(c, turn), 1);
                _mm256_storeu_si256(reinterpret_cast<__m256i*>(Ql + i), _mm256_sub_epi8(c, base));
            }
#endif
            for (; i < n; ++i) Ql[i] = u8(ql[size_t(flip ? n - 1 - i : i)] - 33);
            std::array<std::array<u32, 256>, 4> seen{};  // by turns, since the same quality often comes twice in a row
            for (i = 0; i + 4 <= n; i += 4)
                for (size_t k = 0; k < 4; ++k) ++seen[k][Ql[size_t(i) + k]];
            for (; i < n; ++i) ++seen[0][Ql[i]];
            for (size_t q = 0; q < 256; ++q)
                if (const u32 c = seen[0][q] + seen[1][q] + seen[2][q] + seen[3][q]) kinds.push_back({u8(q), c});
        }
        if (!packed) NF.clear();
        hash = 0x5EED;
        for (i = 0; i < n; i += 32) {
            hash = mix64(hash ^ w[i >> 5]);
            u64 x = rc32(get32(w, i64(n) - 32 - i));
            if (n - i < 32) x &= low_bases(n - i);
            R[size_t(i >> 5) + PADW] = x;
        }
        hash = mix64(hash ^ u64(n));
        if (has_n && packed) {
            const u64* const N = NF.data() + PADW;
            for (i = 0; i < n; ++i) {
                if (!(i & 31) && !N[i >> 5]) {
                    i += 31;
                    continue;
                }
                if (!(N[i >> 5] >> (2 * (i & 31)) & 1)) continue;
                if (gaps.empty() || gaps.back().second != i) gaps.push_back({i, i});
                gaps.back().second = i + 1;
            }
        } else if (has_n) {  // an N is an A in the words and is masked wherever it could count
            NF.assign(W, 0);
            gaps.clear();
            for (i = 0; i < n; ++i) {
                if (cb[i] <= 3) continue;
                NF[size_t(i >> 5) + PADW] |= 1ULL << (2 * (i & 31));
                if (gaps.empty() || gaps.back().second != i) gaps.push_back({i, i});
                gaps.back().second = i + 1;
            }
        }
        code = packed ? Codes{nullptr, F.data() + PADW, has_n ? NF.data() + PADW : nullptr, 0} : Codes{cb, nullptr, nullptr, 0};
    }
};

// The path of an alignment follows one law for all reads: differences between a read and the reference are mostly
// differences between two genomes, and reads that carry the same difference must show it in the same way. A mismatch
// costs 10 bits, a gap 12 bits and 2 per base, or 40 bits and 1 per base. Short gaps are as cheap as they are frequent
// between two genomes; a second long one is dear enough that a long event is not cut in two.
// In a tandem repeat the bases of a gap are copies of what stands beside them: an inserted one is nothing new, and for a deleted
// one another one remains. There the events count, and the differences between the copies. In quarters of a bit, a mismatch
// costs 40, a gap 78 and 6 per base, or 162 and 2 per base. These are the prices at which minimap2 compares whole genomes (asm5).
#ifdef STADIA_TUNE
inline Pen tuned(const char* name, Pen p) {
    if (const char* e = std::getenv(name)) std::sscanf(e, "%d,%d,%d,%d,%d,%d", &p.x, &p.o1, &p.e1, &p.o2, &p.e2, &p.unit);
    return p;
}
inline const Pen PATH = tuned("STADIA_PATH", {10, 12, 3, 40, 2}), COPY = tuned("STADIA_COPY", {40, 78, 7, 162, 3, 2});
#else
constexpr Pen PATH{10, 12, 3, 40, 2}, COPY{40, 78, 7, 162, 3, 2};
#endif

struct Rates {  // what the read says about itself, on top of half a difference in as many bases as hold that in this sample;
                // used to weigh places, not to choose paths. Without the sample, the few bases that a short read shares
                // with a place by chance would vouch for each other: gaps among them would make gaps cheap.
    double sub = 0.01, gap = 0.003;
    int clip = 0;
    std::array<double, 256> hit{}, miss{};  // filled for the qualities that the read has, and for 255
    std::array<double, 64> shut{};
    std::array<double, 65> run{};  // what so many bases without qualities are worth together
    double run_of = 0;             // hit[255] for which `run` holds
    void sum_up() {                // in the order of Aligner::worth
        const double h = hit[255];
        if (h == run_of) return;
        run_of = h;
        double x = 0;
        for (size_t m = 0; m <= 64; m += 4, x += h) {
            double y = x;
            for (size_t k = 0; k < 4 && m + k <= 64; ++k, y += h) run[m + k] = (y + x) + (x + x);
        }
    }
    // called: mismatches that the base qualities announce; unit: what separates two genomes at an average locus, for a
    // read without differences at one says little about the next; kinds: the qualities in the read
    void set(double nsub, double ngap, double n, double called, const Scale& s, const std::vector<std::pair<u8, u32>>& kinds) {
        sub = std::min(0.3, std::max(s.unit, (std::max(0.0, nsub - called) + 0.5) / (n + 0.5 / s.sub)));
        const auto fill = [&](u8 q) {
            const double mu = std::min(0.75, sub + phred()[q]);
            hit[q] = 2 + std::log2(1 - mu);
            miss[q] = std::log2(4 * mu / 3);
        };
        for (const auto& x : kinds) fill(x.first);
        fill(255);  // a base without an error
        if (!kinds.empty() && kinds[0].first == 255) sum_up();
        const double g1 = std::min(0.2, (ngap + 0.5) / (n + 0.5 / s.gap));
        if (g1 == gap && shut[1] > 0) return;
        gap = g1;
        static const auto RARE = [] {  // chance of a gap between two genomes, and of an error of this length
            std::array<std::pair<double, double>, 64> t{};
            for (size_t g = 1; g < t.size(); ++g)
                t[g] = {std::exp2(-Law::gap(Law::GERM, double(g))), std::pow(0.25, double(g) - 1)};
            return t;
        }();
        for (size_t g = 1; g < shut.size(); ++g) shut[g] = -std::log2(gap * 0.75 * RARE[g].second + RARE[g].first);
    }
    double gap_cost(double g) const {
        return g < 64 ? shut[size_t(g)] : Law::gap(Law::GERM, g);
    }  // sequencing errors are short, differences between genomes follow 1/g^2
};

struct Frag {
    i32 q, n;
    i64 o;
    u32 txt;
    i32 up;
    double f;
    bool used;
};  // read [q,q+n) = text txt [o,o+n); txt = 2 * contig + reverse
struct Aln {
    u32 txt = 0;
    i32 q0 = 0, q1 = 0;
    i64 o0 = 0, o1 = 0;
    Ops ops;
    double S = 0;
    int nm = 0;
    u32 line = 0;  // line: chain and number of the piece in it
    // A stretch that does not follow the rates of the read: a noisy copy worth llr bits, or (llr = 0) unrelated. The
    // true origin of a read differs from it as little as its other parts do, so a noisy copy is shown as an alignment
    // but says nothing about where the read comes from.
    struct Odd {
        i32 qa, qb;
        i64 oa, ob;
        double llr;
    };
    double similar() const {
        double t = 0;
        for (const auto& e : odd) t += std::max(0.0, e.llr);
        return t;
    }
    std::vector<Odd> odd;
    std::vector<Ev> ev;
    std::vector<std::pair<i32, i64>>
        run;  // differences with their price, starts of the matched stretches; filled by score()
    double prior =
        0;  // bits against this being the origin: how much better `a distant relative` explains the whole of it
    std::vector<Frag> core;  // of a place that has only been counted: the matches that it is known by (see glimpse)
    bool counted() const { return ops.empty() && !core.empty(); }
    i64 at(i32 q) const {
        auto z = std::upper_bound(run.begin(), run.end(), q, [](i32 x, const auto& r) { return x < r.first; });
        if (z != run.begin()) --z;
        return z->second + (q - z->first);
    }  // text position of a read base
};
// Why a place might be wrong. kin: odds that it is a relative of the origin; gone: odds that the origin is missing
// from the reference; gap: how much further away the next place is; far: how far this one (distances, see Doubt);
// elsewhere: chance of another place if the read comes from this very reference; hidden: of one that no seed has listed.
struct Rival {
    double t = 1e9, more = 1e3, kb = 1, less = 0, own = 0, kb0 = 1;
};  // of a pair: see Pairer::rival
struct Trust {
    double kin = 0, gone = 0, gap = 1e3, far = 0, span = 1, elsewhere = 0, hidden = 0;
    Rival pair;
    double odds() const { return kin + gone; }
    // The odds behind MAPQ. Callers weigh haplotypes by it, and all reads of a haplotype share their fate: MAPQ says of the
    // haplotype whether it belongs here, not of one read how likely an error is. What counts is what the differences say
    // about the locus. Two people are apart by PASS on average at one place, by an exponential law (the age of their common
    // ancestor), so n differences over a length of `span` mean an expected distance of (n + 1) / (span + 1 / PASS). A copy
    // that the reference lacks is a relative of those that it has, so a place is doubtful if its distance is large in
    // relation to that of the next one. On the benchmarks of two people with three technologies the share of false bases
    // follows here^3 / next^2 alone, whatever the two distances are: up to DOUBT few are false, from ASTRAY on nine of ten.
    // Where the reference has no relative of the true place, only the distance to this one can tell, and it says little:
    // reads of a sequence that the reference lacks begin at odds of 50, the old haplotypes of the MHC reach 400. So from LOST
    // on a place is as doubtful as it can be without losing weight, and the other reads decide (see room.hpp).
    static constexpr double PASS = 1.36, NEAR = 0.36, ALONE = 7, DOUBT = 5, ASTRAY = 10, LOST = 100, SURE = 1000;
    static constexpr double SEEN = 0.4625, ONE = 3.9, NONE = 1e9;  // MAPQ 5, 1 and 0
    double away() const {  // does it come from sequence that the reference lacks?
        const double n = far * span + 1, m = n + std::clamp(gap, 0.0, 1e3) * span;
        return std::max(n * n * n / (m * m * (span + 1 / PASS)), std::min(DOUBT, std::pow(gone / LOST, 8)));
    }
    // The odds if the haplotype belongs here. MAPQ says how much further away the next place is (NEAR), and that a single
    // difference may be private or an error (ALONE, in bits). It is never higher than what the places of this reference allow,
    // and what is like nothing in the reference has none.
    double here() const {
        const double g = std::clamp(gap, 0.0, 1e3), other = std::max(elsewhere, hidden);
        return std::max({std::min(SEEN, std::exp(-g / NEAR) + std::exp2(-ALONE * g * span)), gone > SURE ? ONE : 0.0, other >= 1 ? NONE : other / (1 - other)});
    }
    double mapq_odds() const {  // what is only doubtful stays in view of all callers
        const double a = away();
        return std::max(a > ASTRAY ? ONE : a > DOUBT ? SEEN : 0.0, here());
    }
};
struct Segment {
    Aln a;
    double err = 1, odds = 1e9;
    double second = 0;
    bool main = false, doubt = false, joined = false;
    Trust trust;
};  // err: chance that it lies at the wrong place; odds: what MAPQ is made of

// What is known of every base of a read without a place (see Aligner::novelty). A read of ordinary size keeps one number per
// base. Of a contig only the state of the predictors at the start of every stretch is kept, and where one of them takes up
// a copy. The numbers in between follow from that in the same way when they are asked for; what has been asked is remembered.
class Novelty {
public:
    static constexpr int K = 11;
    static constexpr size_t H = 1 << 12;
    std::vector<float> v;  // of a read of ordinary size

    static const std::array<float, 256>& chance() {
        static const auto T = [] {
            std::array<float, 256> t{};
            for (int i = 0; i < 256; ++i) t[size_t(i)] = float(std::exp2(-double(i) / Context::UNIT));
            return t;
        }();
        return T;
    }
    // The sum of n numbers, in the order that every sum of them takes.
    static float sum(const float* x, i32 n) {
        float f[8] = {};
        i32 i = 0;
        for (; i + 8 <= n; i += 8)
            for (int k = 0; k < 8; ++k) f[k] += x[i + k];
        for (; i < n; ++i) f[0] += x[i];
        return ((f[0] + f[1]) + (f[2] + f[3])) + ((f[4] + f[5]) + (f[6] + f[7]));
    }
    bool empty() const { return v.empty() && (!n_ || hidden_); }
    bool sparse() const { return n_ > 0; }
    void clear() {
        v.clear();
        n_ = 0;
        hidden_ = false;
    }
    void hide(bool h) {
        if (n_) hidden_ = h;
        else v.swap(aside_);
    }
    void slim() {
        give_back(v, aside_, mark_, copy_, whole_, slot_, memo_);
        n_ = 0;
        hidden_ = false;
    }

    // The predictors on their way through the read.
    struct State {
        float w0 = .25f, w1 = .25f, w2 = .25f, w3 = .25f;
        float seen[21][4] = {}, all[21] = {};  // what has followed nothing, one base, two bases
        u32 last = 0;
        i32 run = 0, from = -1;
        int good = 0, bad = 0;
        u32 next = 0;  // in copy_
    };
    // Bases of a stretch: its state takes an eighth of what its numbers would.
    static constexpr int SHIFT = std::bit_width(8 * sizeof(State) / sizeof(float) - 1);
    static constexpr i32 STEP = i32(1) << SHIFT;

    // Goes through the read once.
    void build(const Query& Q, const Context& cx, const std::array<std::array<float, 2>, 256>& law,
               const std::array<double, 256>& hit, Slate<i32>& seen) {
        q_ = &Q;
        cx_ = &cx;
        law_ = law;
        for (size_t c = 0; c < 256; ++c) top_[c] = float(hit[c]);
        copy_.clear();
        seen.clear(H);
        State s;
        u64 w = 0;
        const auto take = [&](State& z, i32 i, u8 b) {
            w = (w << 2 | b) & ((1ULL << (2 * K)) - 1);
            if (++z.run < K) return;
            const size_t h = (w * 0x9E3779B97F4A7C15ULL) >> 52;
            const i32 e = seen.get(h);
            seen.set(h, i + 1);
            if (z.from < 0 && e >= K) {
                if (!((get32(Q.f(), e - K) ^ get32(Q.f(), i + 1 - K)) & low_bases(K))) {
                    z.from = e;
                    z.good = z.bad = 0;
                    copy_.push_back({i, e});
                    ++z.next;
                }
            }
        };
        if (!Query::contig(size_t(Q.n))) {
            v.resize(size_t(Q.n));
            return walk(s, 0, Q.n, v.data(), take);
        }
        n_ = Q.n;
        hidden_ = false;
        mark_.clear();
        mark_.reserve(size_t((n_ - 1) >> SHIFT) + 1);
        whole_.resize(size_t(n_) / 64 + 1);
        forget();
        for (i32 a = 0; a < n_; a += STEP) {
            mark_.push_back(s);
            const i32 b = a + std::min(STEP, n_ - a);
            walk(s, a, b, buf_.data(), take);
            sums(a, b, buf_.data());
        }
    }
    // No number above what its base is worth.
    void cap(const std::array<double, 256>& hit) {
        bool lower = false;
        for (const auto& [c, m] : q_->kinds)
            if (float(hit[c]) < top_[c]) {
                top_[c] = float(hit[c]);
                lower = true;
            }
        if (!lower) return;
        forget();
        for (size_t k = 0; k < mark_.size(); ++k) {
            State s = mark_[k];
            const i32 a = i32(k) << SHIFT, b = a + std::min(STEP, n_ - a);
            again(s, a, b, buf_.data());
            sums(a, b, buf_.data());
        }
    }
    float whole(i32 a) const { return whole_[size_t(a >> 6)]; }  // sum over the 64 bases from a on
    float operator[](size_t i) const { return v.empty() ? *at(i32(i), i32(i) + 1) : v[i]; }
    // Sum over [a,b), which lie in one of the blocks of 64 bases. The ends of pieces are asked for again and again.
    float of(i32 a, i32 b) const {
        if (memo_.empty()) memo_.assign(std::bit_ceil(size_t(n_) >> SHIFT << 2), Memo{});
        const u64 key = u64(u32(a)) << 8 | u64(b - a);
        Memo& m = memo_[size_t(mix64(key)) & (memo_.size() - 1)];
        if (m.key != key) m = {key, sum(at(a, b), b - a)};
        return m.x;
    }

private:
    struct Copy {
        i32 i, e;
    };
    struct Memo {
        u64 key = 0;
        float x = 0;
    };
    struct Slot {  // a stretch computed again up to `to`
        State s;
        i32 seg = -1, to = 0;
        float x[STEP];
    };
    static constexpr size_t SLOTS = 64;

    const Query* q_ = nullptr;
    const Context* cx_ = nullptr;
    i32 n_ = 0;
    bool hidden_ = false;
    std::vector<float> aside_;
    std::array<std::array<float, 2>, 256> law_{};
    std::array<float, 256> top_{};
    std::vector<State> mark_;
    std::vector<Copy> copy_;
    std::vector<float> whole_;
    std::array<float, STEP> buf_{};
    mutable std::vector<Slot> slot_;
    mutable std::vector<Memo> memo_;

    void forget() {
        memo_.clear();
        for (Slot& s : slot_) s.seg = -1;
    }
    void sums(i32 a, i32 b, const float* x) {
        for (i32 i = a; i < b; i += 64) whole_[size_t(i >> 6)] = sum(x + (i - a), std::min(64, b - i));
    }
    void again(State& s, i32 a, i32 b, float* out) const {
        walk(s, a, b, out, [&](State& z, i32 i, u8) {
            ++z.run;
            if (z.next < copy_.size() && copy_[z.next].i == i) {
                z.from = copy_[z.next++].e;
                z.good = z.bad = 0;
            }
        });
    }
    // The numbers from a on, at least up to b, within one stretch.
    const float* at(i32 a, i32 b) const {
        const i32 seg = a >> SHIFT, a0 = seg << SHIFT;
        if (slot_.empty()) slot_.resize(SLOTS);
        Slot& s = slot_[size_t(seg) % SLOTS];
        if (s.seg != seg) {
            s.s = mark_[size_t(seg)];
            s.seg = seg;
            s.to = a0;
        }
        if (s.to < b) {
            const i32 end = a0 + std::min(STEP, n_ - a0), to = std::min(end, (b + 63) & ~63);
            again(s.s, s.to, to, s.x + (s.to - a0));
            s.to = to;
        }
        return s.x + (a - a0);
    }

    template <class Take>
    void walk(State& s, i32 a, i32 z, float* out, Take&& take) const {
        constexpr float SHARE = 1.f / 64;
        const auto& CHANCE = chance();
        const Query& Q = *q_;
        const int k = cx_->k;
        const u8* const info = cx_->info.data();
        const u64* const F = Q.f();
        const u64 mask = low_bases(k + 1);
        const bool plain = Q.qual.none();
        const float right0 = law_[255][0], wrong0 = law_[255][1], top0 = top_[255];
        float w0 = s.w0, w1 = s.w1, w2 = s.w2, w3 = s.w3;
        auto& seen = s.seen;
        auto& all = s.all;
        const u64* const NF = Q.has_n ? Q.NF.data() + Query::PADW : nullptr;
        const auto gone = [&](i32 i) { return NF && (NF[i >> 5] >> (2 * (i & 31)) & 1); };
        u64 here = 0, ahead = 0;  // the context of base i, and of a base further on
        for (i32 i = a; i < z; ++i) {
            if (!((i - a) & 15)) here = get32(F, i64(i) - k), ahead = get32(F, i64(i) + 28 - k);
            else here >>= 2, ahead >>= 2;
            __builtin_prefetch(info + (ahead & mask));
            if (gone(i)) [[unlikely]] {
                s.run = 0;
                s.from = -1;
                out[i - a] = plain ? -1.f : std::min(0.f, top_[Q.qual[size_t(i)]]);
                continue;
            }
            const u8 b = u8(here >> (2 * k) & 3);
            const float p1 = s.run >= k ? CHANCE[info[here & mask]] : .25f;
            float p2 = .25f;
            if (s.from >= 0) {
                const float hit = (float(s.good) + 1.f) / (float(s.good) + 1.5f);
                if ((F[s.from >> 5] >> (2 * (s.from & 31)) & 3) == b && !gone(s.from)) {
                    p2 = hit;
                    s.good = std::min(s.good + 1, 64);
                    s.bad = std::max(0, s.bad - 1);
                } else {
                    p2 = (1 - hit) / 3;
                    s.good /= 4;
                    s.bad += 8;
                }
                s.from = s.bad > 16 ? -1 : s.from + 1;
            }
            float p3 = .25f;
            for (const u32 c : {0u, 1 + (s.last & 3), 5 + (s.last & 15)}) {
                p3 = (seen[c][b] + 2 * p3) / (all[c] + 2);
                seen[c][b] += 1;
                if ((all[c] += 1) > 64) {
                    all[c] = 0;
                    for (float& n : seen[c]) all[c] += n *= .5f;
                }
            }
            s.last = s.last << 2 | b;
            const float m = w0 * .25f + w1 * p1 + w2 * p2 + w3 * p3;
            float right = right0, wrong = wrong0, top = top0;
            if (!plain) {
                const u8 c = Q.qual[size_t(i)];
                right = law_[c][0];
                wrong = law_[c][1];
                top = top_[c];
            }
            const float x = m * right + (1 - m) * wrong;
            out[i - a] = plain ? x : std::min(2 + std::log2(x), top);
            w0 = (1 - SHARE) * w0 * .25f / m + SHARE / 4;
            w1 = (1 - SHARE) * w1 * p1 / m + SHARE / 4;
            w2 = (1 - SHARE) * w2 * p2 / m + SHARE / 4;
            w3 = 1 - w0 - w1 - w2;
            take(s, i, b);
        }
        if (plain)  // the predictors do not depend on it
            for (i32 i = 0; i < z - a; ++i) out[i] = std::min(out[i] < 0 ? 0.f : 2 + std::log2(out[i]), top0);
        s.w0 = w0, s.w1 = w1, s.w2 = w2, s.w3 = w3;
    }
};

class Aligner {
public:
    static constexpr int BAND = 10;
    static constexpr i64 MAXGAP = 1 << BAND,
                         LONGGAP =
                             100000;  // gaps inside a chain (longer ones are junctions between segments, decided by
                                      // the bases); gaps, and stretches replaced by other sequence, inside a record
    static constexpr int LOOK = 32, CAP = 32, DEEP = 512;
    static constexpr size_t MANY = 96;  // fragments in a neighbourhood that are not all compared with each other
    Aligner(const Genome& g, const Index& ix, const Tandem& td, const Context& cx)
        : g_(g), ix_(ix), td_(td), cx_(cx), place_(std::log2(2.0 * double(std::max<u64>(g.known, 1)))), far_(Law::JUNCTION + place_) {
        slots_.resize(1024);
        set_scale(scale_);
    }

    const Query& query() const { return Q_; }
    void slim() {
        grid_.slim();
        reach_out_.slim();
        mos_.slim();
        plain_.slim();
        known_.slim();
        give_back(step_, doubt_, exact_, loose_, array_, weak_, Q_.codes, Q_.quals, Q_.F, Q_.R, Q_.NF, Q_.gaps, seed_, hit_, cert_, level_, slots_, band_, group_, prev_, frag_, frag2_, chain_, pick_, qw_, tw_, tm_, qm_,
                  tmp_, near_, next_, met_, diag_.table(), taken_, aside_, start_, value_, cover_, rival_, base_, earn_, edge_, near_raw_, near_sum_, chain_fr_,
                  seen_.table(), tip_, key_, key2_, eight_, upto_, past_, solid_, lies_, lost_, whole_, near_by_, answer_, solve_memo_, mend_memo_,
                  kq_, kqe_, ko_, koe_, kup_, ksrc_, kprev_, kclaim_, kfine_, kf_, kstamp_, kkey_, kkey2_, kdk_, kcnt_, kband_, ktip_, ksel_, kdrop_, kext_, kord_, kone_, khist_);
    }
    double place_bits() const { return place_; }
    // A read that belongs here but ends to fit at some base has a junction there. The score of a place pays for the choice
    // of the base only; against "this read belongs nowhere" the junction itself has to be paid for, too. Otherwise the
    // matches of 25 bases that chance provides would be believed, with the rest of the read left unexplained.
    double broken(i32 q0, i32 q1) const { return ((q0 > 0) + (q1 < Q_.n)) * std::max(0.0, Law::JUNCTION - rate_.clip); }
    void set_scale(const Scale& s) {
        scale_ = s;
        real_ = Doubt::real(s);
        const double far = s.base + s.unit + 1e-5;
        for (int w = 0; w < 256; ++w) {
            const double e = phred()[size_t(w)], M = std::min(0.7, far + s.mis * e), O = std::min(0.05, 0.1 * far + s.ind * e);
            ends_worth_[size_t(w)] = {2 + std::log2(1 - M - O), std::log2(4 * M / 3), -std::log2(O), far / M, 0.1 * far / O};
        }
    }
    const Scale& scale() const { return scale_; }
    double real(const Aln& a) const {
        double c = 0;
        for (const Ev& e : a.ev) c += e.sub ? double(real_[Q_.qual[size_t(e.q)]]) : 1;
        return c;
    }  // differences that are no sequencing errors
    // What a placed read says about the distance between the sample and the reference: for every window of its main
    // segment, the log likelihood of each rate of a grid.
    void observe(const std::vector<Segment>& seg, std::vector<Rates1>& out) const {
        for (const Segment& s : seg) {
            if (!s.main || s.trust.elsewhere > 1e-3) continue;
            Aln a = s.a;
            differences(a);
            const i32 n = std::max(1, (a.q1 - a.q0 + Rates1::WINDOW / 2) / Rates1::WINDOW);
            size_t e = 0, o = 0;
            for (i32 w = 0; w < n; ++w) {
                const i32 x = a.q0 + i32(i64(a.q1 - a.q0) * w / n), y = a.q0 + i32(i64(a.q1 - a.q0) * (w + 1) / n);
                Rates1 r;
                double len = y - x;
                std::array<double, Rates1::N> l{};
                for (; o < a.odd.size() && a.odd[o].qa < y; ++o)
                    len -= std::min(y, a.odd[o].qb) - std::max(x, a.odd[o].qa);
                for (; e < a.ev.size() && a.ev[e].q < y; ++e)
                    if (const Ev& v = a.ev[e]; !v.sub) r.gap += v.bits <= 40;
                    else if (std::none_of(a.odd.begin(), a.odd.end(),
                                              [&](const Aln::Odd& z) { return v.q >= z.qa && v.q < z.qb; })) {
                        const double err = phred()[Q_.qual[size_t(v.q)]];
                        for (int j = 0; j < Rates1::N; ++j) l[size_t(j)] += std::log(Rates1::rate(j) + err);
                        ++r.sub;
                    }
                if (len < 50) continue;
                r.len = float(len);
                double sum = 0;
                for (i32 q = x; q < y; ++q) sum += phred()[Q_.qual[size_t(q)]];
                r.err = float(sum);
                for (int j = 0; j < Rates1::N; ++j) l[size_t(j)] -= Rates1::rate(j) * len;
                const double top = *std::max_element(l.begin(), l.end());
                for (int j = 0; j < Rates1::N; ++j) r.like[size_t(j)] = float(std::exp(l[size_t(j)] - top));
                out.push_back(r);
            }
        }
    }
    u64 text_begin(u32 txt) const {
        const Contig& c = g_.ctg[txt >> 1];
        return txt & 1 ? 2 * g_.G - c.off - c.len : c.off;
    }
    i64 text_len(u32 txt) const { return i64(g_.ctg[txt >> 1].len); }
    // Of equal paths the one with its gaps further left is taken. Left is where the smaller of the two strands of a contig
    // begins, so that a contig and its reverse complement give the same alignments. In the end every gap goes to the left end
    // of its repeat on the contig as it is written, as VCF and SAM want it.
    bool against(u32 txt) const { return g_.ctg[txt >> 1].flip != bool(txt & 1); }

    // Places without a list: the bits that one of them can have at most and is likely to have, and their number. fit: how many
    // can be expected to have as many bits as possible (as a logarithm); top: the bits of the best listed place. A read that
    // fits its best place badly need not come from a better one that no list holds: one in a thousand comes from sequence that
    // the reference lacks and is as far from its closest relative.
    struct Unlisted {
        static constexpr double LACKING = 10;
        double most, like, count, fit = -1e9, top = -1e9;
        double log2() const {
            return count > 0 ? Mosaic::add(std::min(most, like) + std::log2(count), std::min(most, top + LACKING) + fit) : -1e9;
        }
    };

    // The segments of the read in read order (canonical frame); empty if the read is better explained without the
    // reference. all: also stretches whose place is uncertain.
    std::vector<Segment> single(std::string_view seq, std::string_view qual, bool all = true) {
        read(seq, qual);
        single_ = true;
        double before = -1e300;
        for (int cap = CAP;;) {
            auto p = places(cap);
            if (p.empty()) return {};
            if (alone_) {
                std::vector<Segment> s(1);
                s[0].a = std::move(p[0]);
                s[0].main = true;
                differences(s[0].a);
                s[0].trust = misplaced(s[0].a, 0, {}, true);
                s[0].err = s[0].trust.odds() / (1 + s[0].trust.odds());
                s[0].odds = s[0].trust.mapq_odds();
                finish(s);
                return s;
            }
            const bool open = unseen(p[0].q0, p[0].q1, p).log2() - p[0].S > -20;  // could an unlisted place matter?
            if (cap < DEEP && p[0].S > before + 1 && poor(p)) {  // where it comes from may not have been listed, and longer lists have not been in vain
                before = p[0].S;
                cap *= 4;
            } else if (cap < DEEP && open && deeper(DEEP)) cap = DEEP;
            else {
                auto out = resolve(p);
                if (all) complete(p, out);
                finish(out);
                return out;
            }
        }
    }
    // Which places are shown has been decided. Now each of them gets the path that is shown.
    void finish(std::vector<Segment>& out) {
        for (size_t i = 0; i < out.size(); ++i) {
            Aln& a = out[i].a;
            mend(a, i ? std::clamp(out[i - 1].a.q1, 0, a.q0) : 0, i + 1 < out.size() ? std::clamp(out[i + 1].a.q0, a.q1, Q_.n) : Q_.n);
            polish(a);
            if (!exact_.empty()) give_up_ends(a, out[i].main);
            a.nm = edits(a);
            exact_.clear();  // it speaks of this place only
        }
        std::erase_if(out, [&](const Segment& s) { return !s.main && s.a.q1 - s.a.q0 < ix_.k; });  // the rest of what has been cut
    }
    // A seed lists the place where the read comes from if no error of the sequencer lies within the bases that a listed place
    // has to share. In a unique stretch that is the length of a seed, in a repeat far more, and in a noisy read most seeds
    // then miss it. If that is so, and the best place falls short of what the qualities promise by more than chance and the
    // differences between people explain, the origin may well be missing and longer lists are needed: they ask for shorter
    // matches. Where most seeds are free of errors, longer lists would only add places that fit worse.
    bool poor(const std::vector<Aln>& p) {
        if (soft_ <= NOISY) return false;  // in other reads enough seeds are free of errors
        const Unlisted u = unseen(0, Q_.n, p);  // sorts cert_ by the end of the stretch
        if (u.count <= 0 || u.most <= p[0].S) return false;
        double fit = 0, errors = 0;
        std::vector<double> sum(size_t(Q_.n) + 1, 0.0);
        for (i32 q = 0; q < Q_.n; ++q) {
            const u8 x = Q_.qual[size_t(q)];
            const double e = x == 255 ? 0.0 : phred()[x];
            fit += (1 - e) * rate_.hit[x] + e * rate_.miss[x] - (known_.empty() ? 0.0 : double(known_[size_t(q)]));
            errors += e;
            sum[size_t(q) + 1] = errors;
        }
        if (p[0].S >= fit - (rate_.hit[255] - rate_.miss[255]) * (std::sqrt(errors) + 1 + (scale_.base + scale_.unit) * Q_.n)) return false;
        double good = 0;  // seeds that no error has hit
        i32 last = 0;
        int all = 0;
        for (const Cert& c : cert_)  // stretches that do not overlap
            if (c.a >= last) {
                good += std::exp(sum[size_t(c.a)] - sum[size_t(c.b)]);
                last = c.b;
                ++all;
            }
        return 2 * good < all;
    }
    void read(std::string_view seq, std::string_view qual) {
        Q_.set(seq, qual);
        begin();
    }
    void swap(Aligner& o) {  // the reads
        std::swap(Q_, o.Q_);
        begin();
        o.begin();
    }
    // Every place of every stretch of the read that is worth considering, best first; each seed lists its `cap`
    // longest matches. A place that a seed has not listed differs from the read inside that seed, so a sample of
    // seeds, somewhat more of them than the read has differences, proves that nothing better was missed. If no place
    // stands out, the sample is made four times denser, until all seeds have been looked up.
    std::vector<Aln> places(int cap) {
        listed_ = cap;
        alone_ = false;
        std::vector<Aln> p;
        i32 step = sample(0, Q_.n);
#ifdef STADIA_TUNE
        static const bool FULL = std::getenv("STADIA_DENSE") != nullptr;
        if (FULL) step = 1;
#endif
        for (;; step /= 4) {
            dense_ = step < 24;
            reach_ = dense_ ? MAXGAP : 1 << 20;
            aside_.clear();
            seeds(0, Q_.n, dense_ ? 1 : step, cap, true, dense_ ? nullptr : &aside_);
            for (int turn = 0; turn < 2;
                 ++turn) {  // seeds with many places are looked at only if the others do not suffice
                if (turn) {
                    if (aside_.empty()) break;
                    for (const Seed& x : aside_) resolve_seed(x, cap);
                }
                if (!dense_ && cert_.size() < 4) continue;
                rated_ = false;
                fragments();
                chains();
                p = compete();
                if (alone_) return p;
                if (!rated_) set_rates(0, 0, Q_.n);
                order(p);
                if (dense_ || (sample_ > 60 + place_ && !p.empty())) return p;
            }
        }
    }
    // Distance between the seeds of a sample of read [a,b). An origin shows itself in every seed that no error has
    // hit; the sample is large enough to expect 32 such seeds, by what the base qualities announce, and never leaves
    // more than WIDE bases without a seed.
    static constexpr i32 WIDE = 400, SAMPLE = 32;
    i32 sample(i32 a, i32 b) {
        double errors = 0.002 * (b - a);
        for (i32 q = a + 8; q < b; q += 16)
            errors += Q_.qual[size_t(q)] == 255 ? 0.05 : 16 * phred()[Q_.qual[size_t(q)]];
        intact_ = std::exp(-ix_.k * std::min(0.2, errors / std::max(1, b - a)));
        return i32(std::min(double(WIDE), (b - a) * intact_ / SAMPLE));
    }
    // Places inside a window of one text. The window is small, so shorter seeds are already specific: their length
    // follows from the same rule.
    // Only places of `floor` bits and more are of interest: disjoint stretches of the read that occur nowhere in the window
    // hold a difference each, which mostly says at once that there is none.
    std::vector<Aln> nearby(u32 txt, i64 a, i64 b, double floor) {
        STADIA_CLOCK(nearby);
        a = std::max<i64>(a, 0);
        b = std::min(b, text_len(txt));
        std::vector<Aln> out;
        const int k = Index::seed_length(2.0 * double(std::max<i64>(b - a, 1)));
        if (b - a < k || Q_.n < k) return out;
        const u64 T = text_begin(txt), mask = low_bases(k);
        constexpr size_t HB = 11;
        near_.resize(size_t(1) << HB);
        u64 there[(size_t(1) << HB) / 64]{};  // which lists have an entry: most words of the window meet none
        next_.resize(size_t(Q_.n));
        for (i32 q = Q_.n - k; q >= 0; --q)
            if (Q_.room_right(q) >= k) {
                const size_t h = mix64(get32(Q_.f(), q) & mask) >> (64 - HB);
                next_[size_t(q)] = there[h >> 6] >> (h & 63) & 1 ? near_[h] : -1;
                near_[h] = q;
                there[h >> 6] |= 1ULL << (h & 63);
            }
        met_.assign(size_t(Q_.n), 0);
        near_raw_.clear();
        for (i64 o = a; o + k <= b; o += 32) {
            const u64 w0 = g_.text32(i64(T) + o), w1 = g_.text32(i64(T) + o + 32);
            for (int j = 0; j < 32 && o + j + k <= b; ++j) {
                const u64 w = (j ? (w0 >> (2 * j)) | (w1 << (64 - 2 * j)) : w0) & mask;
                const size_t hh = mix64(w) >> (64 - HB);
                if (!(there[hh >> 6] >> (hh & 63) & 1)) continue;
                for (i32 q = near_[hh]; q >= 0; q = next_[size_t(q)]) {
                    if ((get32(Q_.f(), q) & mask) != w) continue;
                    met_[size_t(q)] = 1;
                    near_raw_.push_back({q, o + j});
                }
            }
        }
        if (near_raw_.empty()) return out;
        double most = fall(0, Q_.n);
        for (i32 q = 0; q + k <= Q_.n && most >= floor;)
            if (met_[size_t(q)] || Q_.room_right(q) < k) ++q;
            else {
                double least = std::min(rate_.shut[1], fall(q, q + k));
                for (i32 i = q; i < q + k; ++i) least = std::min(least, rate_.hit[Q_.qual[size_t(i)]] - rate_.miss[Q_.qual[size_t(i)]]);
                most -= std::max(0.0, least);
                q += k;
            }
        if (most < floor) return out;
        frag_.clear();
        diag_.clear(size_t(b - a) + size_t(Q_.n) + 1);  // end of the last fragment on each diagonal
        for (const auto& [q, x] : near_raw_) {
            const size_t di = size_t(x - a + Q_.n - q);
            if (diag_.get(di) >= x + k) continue;
            if (!g_.in_segment(T + u64(x))) continue;
            const auto P = g_.locate(T + u64(x));
            if (T + u64(x) + u64(k) > P.end) continue;
            const i32 r = same_right(q + k, T + u64(x) + u64(k), P.end), l = same_left(q, T + u64(x), P.beg);
            frag_.push_back({q - l, k + l + r, x - l, txt, -1, 0, false});
            diag_.set(di, x + k + r);
        }
        if (frag_.empty()) return out;
        if (frag_.size() > MANY) {  // short matches that no other match on about the same diagonal supports lead nowhere
            constexpr i64 SIDE = 4;
            auto& sum = near_sum_;
            sum.assign(size_t(b - a) + size_t(Q_.n) + 1 + 2 * SIDE, 0);
            const auto at = [&](const Frag& f) { return size_t(f.o - f.q - a + Q_.n + SIDE); };
            for (const Frag& f : frag_) sum[at(f)] += f.n;
            std::erase_if(frag_, [&](const Frag& f) {
                i64 t = -f.n;
                for (size_t d = at(f) - SIDE; d <= at(f) + SIDE; ++d) t += sum[d];
                return f.n < 16 && t < 16;
            });
        }
        order_fragments();
        look_back_ = 8;
        chains();
        look_back_ = LOOK;
        return beside(floor);
    }
    // Odds that the read comes from a place that no seed has listed. Such an origin has a difference in each of the
    // separate stretches that the seeds have listed completely; this place, if it is the origin, has all of its own. How
    // likely either is follows from the base qualities and the distance between the sample and the reference.
    double hidden(const Aln& a, const std::vector<Aln>& p) {
        if (unseen(a.q0, a.q1, p).count <= 0) return 0;  // sorts cert_ by the end of the stretch
        auto expected = [&](i32 x, i32 y) {
            double t = (scale_.base + scale_.unit) * (y - x);
            if (!Q_.qual.none())
                for (i32 q = x; q < y; ++q) t += Q_.qual[size_t(q)] == 255 ? 0.0 : phred()[Q_.qual[size_t(q)]];
            return t;
        };
        double escaped = 1;
        i32 last = a.q0;
        for (const Cert& c : cert_)
            if (c.a >= last && c.b <= a.q1) {
                escaped *= -std::expm1(-expected(c.a, c.b));
                last = c.b;
            }
        const double m = expected(a.q0, a.q1);  // chance of as many differences as here, or more
        double term = std::exp(-m), tail = 1;
        for (size_t i = 0; i < a.ev.size() && tail > 1e-12; ++i) {
            tail -= term;
            term *= m / double(i + 1);
        }
        return escaped / std::max(tail, 1e-12);
    }
    Unlisted unlisted(const std::vector<Aln>& p) { return unseen(0, Q_.n, p); }
    // Aligns what so far has only been counted: the chosen place, those that may come before or behind it, and the best of the others.
    void flesh_out(std::vector<Aln>& p, i32 chosen) {
        const auto align = [&](Aln& a) {
            if (!a.counted()) return;
            frag_ = a.core;
            chain_fr_.resize(frag_.size());
            std::iota(chain_fr_.begin(), chain_fr_.end(), 0);
            Chain c;
            c.fr_len = u32(frag_.size());
            c.txt = a.txt;
            rival_.clear();
            base_.clear();
            std::vector<Aln> piece, pool;
            base_align(c, 0, Q_.n, piece);
            for (Aln& x : piece) x.line = a.line;
            pieces(piece, pool, [](Aln&) {});
            i32 most = 0;
            size_t best = 0;
            for (size_t i = 0; i < pool.size(); ++i)
                if (const i32 n = std::min(pool[i].q1, a.q1) - std::max(pool[i].q0, a.q0); n > most) {
                    most = n;
                    best = i;
                }
            if (most) {
                a = std::move(pool[best]);
                return;
            }
#ifdef STADIA_TUNE
            std::fprintf(stderr, "NOTHING at %u %lld-%lld q %d-%d S %.1f pieces %zu\n", a.txt, (long long)a.o0, (long long)a.o1, a.q0, a.q1, a.S, piece.size());
#endif
            const Frag f = *std::max_element(a.core.begin(), a.core.end(), [](const Frag& x, const Frag& y) { return x.n < y.n; });
            a.core.clear();
            a.q0 = f.q;
            a.q1 = f.q + f.n;
            a.o0 = f.o;
            a.o1 = f.o + f.n;
            push(a.ops, 'M', f.n);
            score(a);
        };
        align(p[size_t(chosen)]);
        const Aln& a = p[size_t(chosen)];
        const double lost = fall(0, Q_.n) - a.S;
        i32 next = -1;
        for (size_t i = 0; i < p.size(); ++i) {
            const Aln& x = p[i];
            if (i32(i) == chosen) continue;
            if (2 * i64(std::min(a.q1, x.q1) - std::max(a.q0, x.q0)) > a.q1 - a.q0 && (next < 0 || x.S > p[size_t(next)].S) &&
                !(x.txt == a.txt && std::abs((x.o0 - x.q0) - (a.o0 - a.q0)) <= 8))
                next = i32(i);
            if (lost >= Law::GERM && (x.q0 + OWN <= a.q0 || x.q1 >= a.q1 + OWN)) align(p[i]);
        }
        if (next >= 0) align(p[size_t(next)]);
    }
    // Listing this many places per seed would leave some seed with nothing unlisted that matches in full. In a long
    // read the seeds check each other.
    bool deeper(int cap) const { return few_ <= u64(cap) && cert_.size() * size_t(cap) <= 1 << 15; }
    const Rates& rates() const { return rate_; }
    double difference() const { return rate_.hit[255] - rate_.miss[255]; }  // bits of a difference that no base quality excuses
    i64 path_score(
        const Aln& A) const {  // the path law; beyond 64 bases a gap costs only what its length is surprising
        i64 s = 0, gaps = 0;
        for (const auto& e : A.ops)
            if (e.c == 'M') s += 2 * i64(e.n);
            else {
                s -= e.n <= 64 ? gap_pen(PATH, e.n) - i64(e.n) : gap_pen(PATH, 64) - 64 + i64(2 * lg(i64(e.n)) - 12);
                gaps += e.n;
            }
        return s - PATH.x * (A.nm - gaps);
    }
    mutable u64 seg_beg_ = 1, seg_end_ = 0;
    bool inside(u64 a, u64 b) const {
        if (a >= b) return true;
        if (a >= seg_beg_ && b <= seg_end_) return true;
        if (!g_.in_segment(a)) return false;
        const auto P = g_.locate(a);
        seg_beg_ = P.beg;
        seg_end_ = P.end;
        return b <= P.end;
    }
    double far_bits() const { return far_; }

private:
    void begin() {
        soften();
        known_.clear();
        look_.clear();
        solve_memo_.clear();
        mend_memo_.clear();
        win_q_ptr_ = win_t_ptr_ = nullptr;
        single_ = generous_ = ready_ = false;
        asked_ = 0;
    }
    using Span = std::pair<i32, i32>;
    const Genome& g_;
    const Index& ix_;
    const Tandem& td_;
    const Context& cx_;
    const double place_, far_;
    Scale scale_;
    std::array<float, 256> real_ = Doubt::real(Scale{});
    Query Q_;
    Reach reach_out_;
    Grid grid_;
    Rates rate_;
    struct Seed {
        i32 q, room;
        bool rc;
        u64 w, lo, hi;
    };
    struct Hit {
        i32 q;
        u64 t;
    };
    struct Cert {
        i32 a, b;
        u64 left;
        i32 q;
        u64 m0 = ~0ULL, m1 = ~0ULL, y0 = ~0ULL, y1 = ~0ULL;
    };  // a place not listed for the seed at q differs from the read somewhere in [a,b)
    struct Slot {
        i64 d = 0;
        i32 f = 0;
        u32 epoch = 0;
    };
    struct Chain {
        u32 fr_off = 0, fr_len = 0, ord_idx = 0;
        double f = 0;
        i32 q0 = 0, q1 = 0;
        u32 txt = 0;
        i64 o0 = 0, o1 = 0;
        i32 got = 0, of = 0;
    };
    // got, of: seeds of the sample that it explains and spans; its fragments lie one after another in chain_fr_
    std::span<const i32> fr_of(const Chain& c) const { return {chain_fr_.data() + c.fr_off, c.fr_len}; }
    struct Kin {  // a place that seeds point to: the seeds that it explains, each with its diagonal
        u32 txt;
        i32 q0, q1;
        double fare;
        std::vector<i32> at;
        std::vector<i64> line;
        i64 near(i32 q) const {
            if (at.empty()) return line[0];
            const size_t i = size_t(std::lower_bound(at.begin(), at.end(), q) - at.begin());
            return line[i == at.size() || (i && q - at[i - 1] < at[i] - q) ? i - 1 : i];
        }  // the diagonal around read position q: on a chromosome it drifts by thousands of bases
        bool same(u32 t, i64 d, i32 q) const { return t == txt && std::abs(near(q) - d) < 1000; }
    };
    struct Look {
        std::vector<i32> seed;
        std::vector<float> wide;
        double left = 0, errors = 0;
        std::vector<Kin> kin;
    };
    std::vector<Look>
        look_;  // one search: its seeds, within how many bases the places that a seed does not list leave the read,
                // how many these typically are, expected sequencing errors per base, what was found
    std::vector<Seed> seed_;
    std::vector<Hit> hit_;
    std::vector<Cert> cert_;
    struct Level {
        i32 q, room;
        u64 left;
    };
    std::vector<Level> level_;  // seeds that have more places, equally good, than are listed
    u64 few_ = 0, over_ = 0;
    std::vector<Slot> slots_;
    u32 epoch_ = 0;
    struct Band {
        u64 key = 0;
        i32 last = -1, top = -1;
        u32 epoch = 0;
    };
    std::vector<Band> band_;
    struct Member {
        u32 txt;
        i32 i;
        i64 d;
    };
    std::vector<Member> group_;  // fragments by neighbourhood
    std::vector<i32> prev_;
    bool prev_ready_ = false;
    u32 bepoch_ = 0;
    std::vector<Frag> frag_;
    std::vector<Chain> chain_;
    std::vector<u64> pick_, qw_, tw_, tm_, qm_;
    Ops tmp_;
    std::vector<i32> near_, next_;
    std::vector<u8> met_;
    Slate<i64> diag_;
    std::vector<u8> taken_;
    bool dense_ = true, alone_ = false, single_ = false;
    i64 reach_ = MAXGAP;
    std::vector<Seed> aside_;
    std::vector<i32> start_;
    std::vector<double> value_;
    double sample_ = 0;
    std::vector<double> cover_;
    i32 cover_from_ = 0;  // the first entry of cover_, in units of 16 bases
    int listed_ = CAP;
    Mosaic mos_;
    using Losses = std::vector<std::pair<i32, double>>;
    Losses rival_, base_;
    double intact_ = 1, spent_ = 0;
    i32 seen_from_ = 0, seen_to_ = 0;
    bool dropped_ = false, inner_ = false, outside_ = false, enough_ = false, cut_ = false, stray_ = false;
    size_t crowd_ = 0;
    bool generous_ = false; /* noisy stretches count for what they are worth */
    std::vector<double> earn_;
    std::vector<std::pair<double, double>> edge_;
    std::vector<std::pair<i32, i64>> near_raw_;
    std::vector<i64> near_sum_;
    std::vector<i32> chain_fr_;
    Novelty known_;
    Slate<i32> seen_;
    bool rated_ = false;

    // ---------------------------------------------------------------- seeds
    Seed seed_at(i32 q, bool rc) const {
        const int k = ix_.k;
        Seed s{q, rc ? Q_.room_left(q + k) : Q_.room_right(q), rc, 0, 0, 0};
        u64 w = rc ? get32(Q_.r(), Q_.n - k - q) : get32(Q_.f(), q);
        if (s.room < 32) w &= low_bases(s.room);
        s.w = rev2(w);
        return s;
    }
    // Looks up seeds of read [lo,hi): the first sampled k-mer of every `stride` bases, or all of them if the stride
    // is 1. Each lists its `cap` longest matches. Seeds with many places cost much and tell little; with `later` they
    // are put aside.
    void seeds(i32 lo, i32 hi, i32 stride, int cap, bool fresh, std::vector<Seed>* later = nullptr) {
        STADIA_CLOCK(seeds);
        if (fresh) {
            hit_.clear();
            cert_.clear();
            level_.clear();
            few_ = ~0ULL;
            over_ = 0;
        }
        seed_.clear();
        const int k = ix_.k;
        if (hi - lo < k) return;
        auto add = [&](i64 q, bool rc) {
            seed_.push_back(seed_at(i32(q), rc));
            return false;
        };
        if (stride <= 1)
            scan_syncmers(Q_.code.data() + lo, hi - lo, k, ix_.s, [&](i64 q, bool rc) { return add(lo + q, rc); });
        else
            for (i64 at = lo; at + k <= hi;) {
                bool rc = false;
                const i64 to = std::min<i64>(at + stride, hi - k + 1),
                          q = first_syncmer(Q_.code.data(), hi, at, to, k, ix_.s, rc);
                if (q < to) add(q, rc);
                at = to;
            }
        constexpr size_t B = 64;
        const int sh = 64 - 2 * ix_.p, p = ix_.p, kb = ix_.kb, tb = ix_.tb, low = 2 * (kb - (k - p));
        const u64* const E = ix_.ent.data();
        for (size_t i = 0; i < std::min<size_t>(seed_.size(), B); ++i)
            __builtin_prefetch(&ix_.off[seed_[i].w >> sh]);
        for (size_t a = 0; a < seed_.size(); a += B) {
            const size_t b = std::min(seed_.size(), a + B), nb = b - a;
            if (b < seed_.size()) {
                const size_t c_pf = std::min(seed_.size(), b + B);
                for (size_t i = b; i < c_pf; ++i) __builtin_prefetch(&ix_.off[seed_[i].w >> sh]);
            }
            u64 a0[B], a1[B], lo0[B], hi0[B], lo1[B], hi1[B];
            u8 act[B];
            size_t n_act = 0;
            for (size_t j = 0; j < nb; ++j) {
                auto& s = seed_[a + j];
                const u64 x = s.w >> sh;
                s.lo = ix_.start(x);
                s.hi = ix_.start(x + 1);
                if (later && s.hi - s.lo > 512) continue;
                const u64 ctx = (s.w << (2 * p)) >> (64 - 2 * kb);
                a0[j] = (ctx >> low) << low;
                a1[j] = a0[j] + (1ULL << low);
                if (s.hi - s.lo <= 16) {
                    if (s.lo < s.hi) __builtin_prefetch(&E[s.lo]);
                } else {
                    lo0[j] = lo1[j] = s.lo;
                    hi0[j] = hi1[j] = s.hi;
                    act[n_act++] = u8(j);
                    __builtin_prefetch(&E[(s.lo + s.hi) >> 1]);
                }
            }
            while (n_act) {
                size_t w_act = 0;
                for (size_t u = 0; u < n_act; ++u) {
                    const u8 j = act[u];
                    if (lo0[j] < hi0[j]) {
                        const u64 m0 = (lo0[j] + hi0[j]) >> 1;
                        if ((E[m0] >> tb) < a0[j]) lo0[j] = m0 + 1;
                        else hi0[j] = m0;
                    }
                    if (lo1[j] < hi1[j]) {
                        const u64 m1 = (lo1[j] + hi1[j]) >> 1;
                        if ((E[m1] >> tb) < a1[j]) lo1[j] = m1 + 1;
                        else hi1[j] = m1;
                    }
                    const bool d0 = lo0[j] < hi0[j], d1 = lo1[j] < hi1[j];
                    if (d0) __builtin_prefetch(&E[(lo0[j] + hi0[j]) >> 1]);
                    if (d1 && ((lo1[j] + hi1[j]) >> 1) != ((lo0[j] + hi0[j]) >> 1))
                        __builtin_prefetch(&E[(lo1[j] + hi1[j]) >> 1]);
                    if (d0 || d1) act[w_act++] = j;
                }
                n_act = w_act;
            }
            for (size_t j = 0; j < nb; ++j) {
                const auto& s = seed_[a + j];
                if (later && s.hi - s.lo > 512) {
                    later->push_back(s);
                    continue;
                }
                u64 x0 = s.lo, x1 = s.lo;
                if (s.hi - s.lo <= 16) {
                    for (u64 idx = s.lo; idx < s.hi; ++idx) {
                        const u64 v = E[idx] >> tb;
                        x0 += v < a0[j];
                        x1 += v < a1[j];
                    }
                } else {
                    x0 = lo0[j];
                    x1 = lo1[j];
                }
                resolve_seed_known(s, x0, x1, cap, later);
            }
        }
    }
    mutable Place loc_cache_{0, 0, false, 1, 0, 0, 0};
    const Place& locate_cached(u64 t) const {
        if (t >= loc_cache_.beg && t < loc_cache_.end) return loc_cache_;
        return loc_cache_ = g_.locate(t);
    }
    bool brief() const { return u64(Q_.n) <= Genome::MARGIN; }
    i32 match_text(const Seed& s, u64 t,
                   i32 from) const {  // length of the match of the read's text from the seed on with the text at t
        const i32 lim = brief() && g_.inside(t) ? s.room : i32(std::min<i64>(s.room, i64(locate_cached(t).end - t)));
        const u64* a = s.rc ? Q_.r() : Q_.f();
        const i32 q = s.rc ? Q_.n - ix_.k - s.q : s.q;
        for (i32 d = from; d < lim; d += 32) {
            const u64 x = get32(a, q + d) ^ g_.text32(i64(t) + d);
            if (x) return std::min(lim, d + (std::countr_zero(x) >> 1));
        }
        return lim;
    }
    void resolve_seed(const Seed& s, int cap, std::vector<Seed>* later = nullptr) {
        const int k = ix_.k, p = ix_.p, kb = ix_.kb, tb = ix_.tb, low = 2 * (kb - (k - p));
        const u64 ctx = (s.w << (2 * p)) >> (64 - 2 * kb), a0 = (ctx >> low) << low, a1 = a0 + (1ULL << low);
        const u64* E = ix_.ent.data();
        u64 x0 = s.lo, x1 = s.lo;
        if (s.hi - s.lo <= 16) {
            for (u64 i = s.lo; i < s.hi; ++i) {
                const u64 v = E[i] >> tb;
                x0 += v < a0;
                x1 += v < a1;
            }
        } else {
            auto cut = [&](u64 lo, u64 hi, auto&& pred) {
                while (lo < hi) {
                    const u64 m = (lo + hi) / 2;
                    if (pred(m)) lo = m + 1;
                    else hi = m;
                }
                return lo;
            };
            x0 = cut(s.lo, s.hi, [&](u64 i) { return (E[i] >> tb) < a0; });
            x1 = cut(x0, s.hi, [&](u64 i) { return (E[i] >> tb) < a1; });
        }
        resolve_seed_known(s, x0, x1, cap, later);
    }
    void resolve_seed_known(const Seed& s, u64 x0, u64 x1, int cap, std::vector<Seed>* later = nullptr) {
        STADIA_CLOCK(resolve_seed);
        const int k = ix_.k, p = ix_.p, kb = ix_.kb, tb = ix_.tb;
        const u64 ctx = (s.w << (2 * p)) >> (64 - 2 * kb);
        const u64* E = ix_.ent.data();
        auto cut = [&](u64 lo, u64 hi, auto&& pred) {
            while (lo < hi) {
                const u64 m = (lo + hi) / 2;
                if (pred(m)) lo = m + 1;
                else hi = m;
            }
            return lo;
        };
        const u64 c = x1 - x0;
        if (later && c > 12) {
            later->push_back(s);
            return;
        }
        auto take = [&](u64 i) {
            const u64 t = ix_.coord(E[i]);
            hit_.push_back({s.q, s.rc ? 2 * g_.G - u64(k) - t : t});
        };
        u64 y0_cert = ~0ULL, y1_cert = ~0ULL;
        auto err = [&](i32 depth,
                       u64 left) {  // unlisted places leave the read within `depth` bases of the seed's start
            if (depth > s.room) {  // they fit as well as the listed ones, up to the end of the read
                level_.push_back({s.q, s.room, left});
                return;
            }
            cert_.push_back(s.rc ? Cert{s.q + k - depth, s.q + k, left, s.q, x0, x1, y0_cert, y1_cert}
                                 : Cert{s.q, s.q + depth, left, s.q, x0, x1, y0_cert, y1_cert});
        };
        if (c <= u64(cap)) {
            for (u64 i = x0; i < x1; ++i) take(i);
            err(k, 0);
            few_ = 0;
            return;
        }
        auto lcp = [&](u64 i) -> i32 {
            const u64 x = (E[i] >> tb) ^ ctx;
            const i32 d = x ? p + ((std::countl_zero(x) - (64 - 2 * kb)) >> 1) : p + kb;
            const u64 t = ix_.coord(E[i]);
            if (x) {
                if (g_.inside(t)) return std::min(d, s.room);
                return std::min({d, s.room, i32(std::min<u64>(1u << 30, g_.locate(t).end - t))});
            }
            return match_text(s, t, std::min(d, s.room));
        };
        u64 y0 = cut(x0, x1, [&](u64 i) { return (E[i] >> tb) < ctx; });
        const u64 y1 = cut(y0, x1, [&](u64 i) { return (E[i] >> tb) <= ctx; });
        y0_cert = y0;
        y1_cert = y1;
        y0 = cut(y0, y1, [&](u64 i) {  // the text at i precedes the read's text
            const u64 t = ix_.coord(E[i]);
            const i32 d = match_text(s, t, std::min(p + kb, s.room));
            if (d == s.room) return false;
            if (!(brief() && g_.inside(t)) && d == i32(std::min<u64>(1u << 30, g_.locate(t).end - t))) return true;
            const int qb = int((s.rc ? get32(Q_.r(), Q_.n - k - s.q + d) : get32(Q_.f(), s.q + d)) & 3);
            return g_.base(t + u64(d)) < qb;
        });
        pick_.clear();
        u64 up = y0, dn = y0;
        i32 lu = up > x0 ? lcp(up - 1) : -1, ld = dn < x1 ? lcp(dn) : -1, cls = -1;
        i32 unseen = 0;
        u64 full = 0;
        while (std::max(lu, ld) >= 0) {  // all places that match equally far are listed, or none of them
            const i32 L = std::max(lu, ld);
            const u64 room = u64(cap) - pick_.size(), half = room / 2;
            if (!room) {
                unseen = L;
                break;
            }
            if (L != cls) {
                cls = L;
                if ((dn + half < x1 && lcp(dn + half) == L) || (up > x0 + half && lcp(up - 1 - half) == L)) {  // many: their ends by halving
                    const bool best = pick_.empty();
                    const u64 a = cut(best || up - x0 <= room ? x0 : up - room - 1, up, [&](u64 i) { return lcp(i) < L; }),
                              b = cut(dn, best || x1 - dn <= room ? x1 : dn + room + 1, [&](u64 i) { return lcp(i) >= L; });
                    if ((up - a) + (b - dn) > room) {
                        unseen = L;
                        if (best) {  // more equally good places than can be listed: a sample fixed by the read, in the order of the text around them
                            full = b - a;
                            for (int i = 0; i < cap; ++i) pick_.push_back(a + (Q_.hash + u64(i)) % full);
                        }
                        break;
                    }
                    while (dn < b) pick_.push_back(dn++);
                    while (up > a) pick_.push_back(--up);
                    ld = dn < x1 ? lcp(dn) : -1;
                    lu = up > x0 ? lcp(up - 1) : -1;
                    continue;
                }
            }
            if (ld >= lu) {
                pick_.push_back(dn++);
                ld = dn < x1 ? lcp(dn) : -1;
            } else {
                pick_.push_back(--up);
                lu = up > x0 ? lcp(up - 1) : -1;
            }
        }
        for (u64 i : pick_) take(i);
        few_ = std::min(few_, full);
        err(unseen + 1, c - pick_.size());
        if (unseen + 1 > s.room) over_ = std::max(over_, full);
    }

    // ---------------------------------------------------------------- exact-match fragments
    void fragments() {
        STADIA_CLOCK(fragments);
        frag_.clear();
        size_t want = std::bit_ceil(2 * hit_.size() + 16);
        if (slots_.size() < want) slots_.assign(want, {});
        const size_t mask = want - 1;
        ++epoch_;
        const int k = ix_.k;
        constexpr size_t AHEAD = 24;
        const auto fetch = [&](const Hit& x) {
            const u64 g = x.t < g_.G ? x.t : 2 * g_.G - 1 - x.t, w = (g + Genome::PAD) >> 5;
            __builtin_prefetch(&g_.pac[w]);
            __builtin_prefetch(&g_.pac[w - 1]);
            __builtin_prefetch(brief() ? &g_.inner[g >> Genome::BLK] : &g_.blk[g >> Genome::BLK]);
            __builtin_prefetch(&slots_[mix64(x.t - u64(x.q)) & mask]);
        };
        for (size_t h = 0; h < std::min(AHEAD, hit_.size()); ++h) fetch(hit_[h]);
        for (size_t h = 0; h < hit_.size(); ++h) {
            if (h + AHEAD < hit_.size()) fetch(hit_[h + AHEAD]);
            const i32 q = hit_[h].q;
            const u64 t = hit_[h].t;
            const i64 d = i64(t) - q;
            size_t s = mix64(u64(d)) & mask;
            while (slots_[s].epoch == epoch_ && slots_[s].d != d) s = (s + 1) & mask;
            if (slots_[s].epoch == epoch_) {
                const Frag& F = frag_[size_t(slots_[s].f)];
                if (F.q <= q && F.q + F.n >= q + k) continue;
            }
            const Place& P = brief() ? g_.around(t) : locate_cached(t);
            const i32 r = same_right(q + k, t + u64(k), P.end), l = same_left(q, t, P.beg);
            slots_[s] = {d, i32(frag_.size()), epoch_};
            frag_.push_back({q - l, k + l + r, i64(t - P.cbeg) - l, P.ctg * 2 + (P.rev ? 1u : 0u), -1, 0, false});
        }
        give_back(slots_);
        order_fragments();
    }
    i32 same_right(i32 q, u64 t, u64 end) const {  // matching bases from read q and text t on
        const i32 lim = i32(std::min<i64>(Q_.room_right(q), i64(end) - i64(t)));
        i32 r = 0;
        while (r < lim) {
            const u64 x = get32(Q_.f(), q + r) ^ g_.text32(i64(t) + r);
            if (x) {
                r += std::countr_zero(x) >> 1;
                break;
            }
            r += 32;
        }
        return std::min(r, lim);
    }
    i32 same_left(i32 q, u64 t, u64 beg) const {  // matching bases before read q and text t
        const i32 lim = i32(std::min<i64>(Q_.room_left(q), i64(t) - i64(beg)));
        i32 l = 0;
        while (l < lim) {
            const u64 x = get32(Q_.f(), i64(q) - l - 32) ^ g_.text32(i64(t) - l - 32);
            if (x) {
                l += std::countl_zero(x) >> 1;
                break;
            }
            l += 32;
        }
        return std::min(l, lim);
    }
    bool before(const Frag& a, const Frag& b) const {
        if (a.q != b.q) return a.q < b.q;
        if (a.n != b.n) return a.n < b.n;
        const u32 ra = g_.ctg[a.txt >> 1].rank, rb = g_.ctg[b.txt >> 1].rank;
        return ra != rb ? ra < rb : a.o != b.o ? a.o < b.o : a.txt < b.txt;
    }
    void order_fragments() {
        if (!few_chains()) by_place();
    }
    void by_place() {  // the fragments in the order of `before`
        const size_t N = frag_.size();
        if (N < 2) return;
        key_.resize(N);
        for (size_t i = 0; i < N; ++i) key_[i] = {u64(frag_[i].q) << 32 | u64(frag_[i].n), i32(i)};
        sort_keys(key_, key2_);
        frag2_.clear();
        frag2_.reserve(N);
        for (const auto& x : key_) frag2_.push_back(frag_[size_t(x.second)]);
        frag_.swap(frag2_);
        give_back(frag2_);
        for (size_t a = 0; a < N;) {
            size_t b = a + 1;
            while (b < N && key_[b].first == key_[a].first) ++b;
            if (b - a > 1) std::sort(frag_.begin() + i64(a), frag_.begin() + i64(b), [&](const Frag& x, const Frag& y) { return before(x, y); });
            a = b;
        }
    }

    // ---------------------------------------------------------------- chains
    static double lg(i64 g) {
        static const auto T = [] {
            std::array<double, 4096> t{};
            for (size_t i = 1; i < t.size(); ++i) t[i] = std::log2(double(i));
            return t;
        }();
        return g < 4096 ? T[size_t(g)] : std::log2(double(g));
    }
    double link(const Frag& a, const Frag& b) const {
        constexpr double
            X = 8.2,
            C = 9.1;  // a mismatch and a gap at a divergence of 1 %: fragments only propose places, bases decide
        const i64 dq = i64(b.q) - (a.q + a.n), dt = b.o - (a.o + a.n);
        const i64 ov = std::max<i64>(0, -std::min(dq, dt)), len = b.n - ov, g = std::abs(dq - dt),
                  c = std::min(dq, dt) + ov;
        if (len <= 0 || b.q <= a.q || b.o <= a.o || g > MAXGAP || c > reach_) return -1e18;
        double v = 2.0 * double(len);
        if (g) v -= C + 2 * lg(g);
        if (c) {
            const double m = double(std::min<i64>(c, 64)),
                         e = std::max(2 * m - X * (1 + (m - 1) / 24) - 0.75 * double(std::max<i64>(0, c - 512)),
                                      -(2 * C + 4 * lg(c)));
            v += g > 64 ? std::min(e, 0.0) : e;
        }
        return v;
    }
    // The best predecessor of each fragment: among all of a small neighbourhood; in a large one among the most recent
    // fragments within +-MAXGAP diagonals, the best-scoring one so far and the last one on the same diagonal. The latter
    // two keep a chain together through repeats that shower the neighbourhood with fragments.
    void chain_group(const Member* const g, const size_t N) {
        double m1 = 0, m2 = 0;
        i32 i1 = -1;  // the best fragment so far and the score of the second best
        size_t mask = 0;
        bool table = false;
        auto find = [&](u64 key) -> Band& {
            size_t s = mix64(key) & mask;
            while (band_[s].epoch == bepoch_ && band_[s].key != key) s = (s + 1) & mask;
            if (band_[s].epoch != bepoch_) band_[s] = {key, -1, -1, bepoch_};
            return band_[s];
        };
        auto wide = [&](i64 b) { return u64(b) << 1; };
        auto fine = [&](i64 d) { return u64(d) << 1 | 1; };
        auto file = [&](i32 j) {
            const Frag& b = frag_[size_t(j)];
            const i64 db = b.o - b.q + Q_.n;
            Band& B = find(wide((db >> BAND) + 1));
            prev_[size_t(j)] = B.last;
            B.last = j;
            if (B.top < 0 || b.f >= frag_[size_t(B.top)].f) B.top = j;
            find(fine(db)).last = j;
        };
        for (size_t z = 0; z < N; ++z) {
            const i32 j = g[z].i;
            Frag& b = frag_[size_t(j)];
            b.f = 2.0 * b.n;
            b.up = -1;
            b.used = false;
            int seen = 0;
            const i64 db = b.o - b.q + Q_.n;
            auto test = [&](i32 i) {
                if (i < 0) return;
                const Frag& a = frag_[size_t(i)];
                if (std::abs((a.o - a.q + Q_.n) - db) > MAXGAP) return;
                ++seen;
                const double v = a.f + link(a, b);
                if (v > b.f || (v == b.f && i > b.up)) {
                    b.f = v;
                    b.up = i;
                }
            };
            test(i1);
            if (b.up != i1 || i1 < 0 || b.f < m2 + 2.0 * b.n) {  // some other fragment could still be the better predecessor
                if (N <= MANY) {
                    for (size_t y = z; y-- > 0;)
                        if (const i32 i = g[y].i; i != i1 && frag_[size_t(i)].f + 2.0 * b.n > b.f) test(i);
                } else {
                    if (!table) {
                        table = true;
                        if (!prev_ready_) {
                            prev_.assign(frag_.size(), -1);
                            prev_ready_ = true;
                        }
                        const size_t H = std::bit_ceil(4 * N);
                        if (band_.size() < H) band_.assign(H, {});
                        mask = H - 1;
                        ++bepoch_;
                        for (size_t y = 0; y < z; ++y) file(g[y].i);
                    }
                    const i64 m = (db >> BAND) + 1;
                    i32 h[3], top[3];
                    for (int e = 0; e < 3; ++e) {
                        const Band& B = find(wide(m - 1 + e));
                        h[e] = B.last;
                        top[e] = B.top;
                    }
                    test(find(fine(db)).last);
                    for (int e = 0; e < 3; ++e) test(top[e]);
                    for (seen = 0; seen < look_back_;) {
                        int e = 0;
                        if (h[1] > h[e]) e = 1;
                        if (h[2] > h[e]) e = 2;
                        if (h[e] < 0) break;
                        test(h[e]);
                        h[e] = prev_[size_t(h[e])];
                    }
                }
            }
            if (table) file(j);
            if (b.f >= m1) {
                m2 = m1;
                m1 = b.f;
                i1 = j;
            } else m2 = std::max(m2, b.f);
        }
    }
    // The mates of a pair can have thousands of places. All that is asked for is the best MOST chains and how many others are half as good or better: only those are put together.
    // Same chains and same order as below.
    static constexpr size_t MOST = 64;
    bool few_chains() const { return dense_ && !single_; }
    struct Tip {
        double f, end;
        i32 e, stop;
    };  // a chain by its last fragment and the one before its first
    std::vector<Tip> tip_;
    std::vector<std::pair<u64, i32>> key_, key2_;
    std::vector<Frag> frag2_;
    size_t hidden_ = 0;
    static void sort_keys(std::vector<std::pair<u64, i32>>& v, std::vector<std::pair<u64, i32>>& w) {
        const size_t N = v.size();
        if (N < 256) return std::sort(v.begin(), v.end());
        u64 vary = 0;
        for (const auto& x : v) vary |= x.first ^ v[0].first;
        w.resize(N);
        for (int b = 0; b < 64; b += 8) {
            if (!(vary >> b & 255)) continue;
            std::array<u32, 257> at{};
            for (const auto& x : v) ++at[(x.first >> b & 255) + 1];
            for (size_t i = 1; i < 257; ++i) at[i] += at[i - 1];
            for (const auto& x : v) w[at[x.first >> b & 255]++] = x;
            v.swap(w);
        }
    }
    // ---------------------------------------------------------------- the same chains for short reads, faster
    // What top_chains finds, for reads of at most 1024 bases: the same chains in the same order, and the same hidden_.
    struct KLaw {
        static constexpr int N = 1040;
        alignas(64) double gap[N];
        alignas(64) double mid[2 * N];
    };
    static const KLaw& klaw() {
        static const std::unique_ptr<KLaw> T = [] {
            auto t = std::make_unique<KLaw>();
            constexpr double X = 8.2, C = 9.1;
            for (int g = 1; g < KLaw::N; ++g) t->gap[g] = C + 2 * lg(g);
            for (i64 c = 1; c < KLaw::N; ++c) {
                const double m = double(std::min<i64>(c, 64)),
                             e = std::max(2 * m - X * (1 + (m - 1) / 24) - 0.75 * double(std::max<i64>(0, c - 512)), -(2 * C + 4 * lg(c)));
                t->mid[c] = e;
                t->mid[KLaw::N + c] = std::min(e, 0.0);
            }
            return t;
        }();
        return *T;
    }
    // The fragments of one neighbourhood, each field in an array of its own.
    std::vector<i32> kq_, kqe_, ko_, koe_, kup_, ksrc_, kprev_, kclaim_, kfine_;
    std::vector<double> kf_;
    std::vector<u32> kstamp_;
    std::vector<u64> kkey_, kkey2_, kdk_;
    std::vector<i32> kcnt_;
    u32 kround_ = 0;
    struct KBand { i32 last, top; };
    std::vector<KBand> kband_;
    struct KTip { double f, end; i32 e, stop; };
    std::vector<KTip> ktip_;
    i32 *kqp_ = nullptr, *kqep_ = nullptr, *kop_ = nullptr, *koep_ = nullptr, *kupp_ = nullptr, *ksrcp_ = nullptr;
    double* kfp_ = nullptr;
    static constexpr int KPAD = 16;

    void kroom(size_t n) {
        if (kf_.size() < n + 2 * KPAD || kkey2_.size() < n) {
            const size_t s = n + 2 * KPAD + 256;
            for (auto* v : {&kq_, &kqe_, &ko_, &koe_, &kup_, &ksrc_, &kprev_, &kclaim_}) v->assign(s, 0);
            kf_.assign(s, 0);
            kkey_.resize(s);
            kkey2_.resize(s);
        }
        kqp_ = kq_.data() + KPAD; kqep_ = kqe_.data() + KPAD; kop_ = ko_.data() + KPAD; koep_ = koe_.data() + KPAD;
        kupp_ = kup_.data() + KPAD; ksrcp_ = ksrc_.data() + KPAD; kfp_ = kf_.data() + KPAD;
    }
    inline double kval(const KLaw& T, i32 i, i32 bq, i32 bo, i32 bn) const {
        const i32 dq = bq - kqep_[i], dt = bo - koep_[i], lo = std::min(dq, dt), ov = std::max(0, -lo), len = bn - ov,
                  g = std::abs(dq - dt), c = lo + ov;
        if (len <= 0 || bq <= kqp_[i] || bo <= kop_[i] || g > MAXGAP) return kfp_[i] + -1e18;
        return kfp_[i] + (2.0 * double(len) - T.gap[g] + T.mid[(g > 64 ? KLaw::N : 0) + c]);
    }

#if defined(__AVX2__) && !defined(STADIA_PORTABLE)
    // kval for the predecessors i to i + 3
    inline __m256d kval4(const KLaw& T, i32 i, __m128i vq, __m128i vo, __m128i vn) const {
        const __m128i zero = _mm_setzero_si128();
        const __m128i aq = _mm_loadu_si128((const __m128i*)(kqp_ + i)), ao = _mm_loadu_si128((const __m128i*)(kop_ + i));
        const __m128i dq = _mm_sub_epi32(vq, _mm_loadu_si128((const __m128i*)(kqep_ + i)));
        const __m128i dt = _mm_sub_epi32(vo, _mm_loadu_si128((const __m128i*)(koep_ + i)));
        const __m128i lo = _mm_min_epi32(dq, dt);
        const __m128i ov = _mm_max_epi32(zero, _mm_sub_epi32(zero, lo));
        const __m128i len = _mm_sub_epi32(vn, ov);
        const __m128i g = _mm_abs_epi32(_mm_sub_epi32(dq, dt));
        const __m128i c = _mm_sub_epi32(lo, _mm_min_epi32(zero, lo));
        __m128i ok = _mm_and_si128(_mm_cmpgt_epi32(len, zero), _mm_cmpgt_epi32(vq, aq));
        ok = _mm_and_si128(ok, _mm_and_si128(_mm_cmpgt_epi32(vo, ao), _mm_cmpgt_epi32(_mm_set1_epi32(i32(MAXGAP) + 1), g)));
        const __m128i gi = _mm_and_si128(g, ok);
        const __m128i ci = _mm_and_si128(_mm_add_epi32(c, _mm_and_si128(_mm_cmpgt_epi32(g, _mm_set1_epi32(64)), _mm_set1_epi32(KLaw::N))), ok);
        const u64 g01 = u64(_mm_cvtsi128_si64(gi)), g23 = u64(_mm_extract_epi64(gi, 1));
        const u64 c01 = u64(_mm_cvtsi128_si64(ci)), c23 = u64(_mm_extract_epi64(ci, 1));
        const __m256d gp = _mm256_setr_pd(T.gap[u32(g01)], T.gap[g01 >> 32], T.gap[u32(g23)], T.gap[g23 >> 32]);
        const __m256d md = _mm256_setr_pd(T.mid[u32(c01)], T.mid[c01 >> 32], T.mid[u32(c23)], T.mid[c23 >> 32]);
        __m256d v = _mm256_cvtepi32_pd(_mm_add_epi32(len, len));
        v = _mm256_add_pd(_mm256_sub_pd(v, gp), md);
        v = _mm256_add_pd(_mm256_loadu_pd(kfp_ + i), v);
        const __m256d okd = _mm256_castsi256_pd(_mm256_cvtepi32_epi64(ok));
        return _mm256_blendv_pd(_mm256_set1_pd(-1e18), v, okd);
    }
#endif
    void ksmall(const i32 N) {
        const KLaw& T = klaw();
        double m1 = 0, m2 = 0;
        i32 i1 = -1;
        for (i32 j = 0; j < N; ++j) {
            const i32 bq = kqp_[j], bo = kop_[j], bn = kqep_[j] - bq;
            const double two = 2.0 * bn;
            double f = two;
            i32 up = -1;
            if (i1 >= 0) {
                const double v = kval(T, i1, bq, bo, bn);
                if (v >= f) { f = v; up = i1; }
            }
            if (up != i1 || i1 < 0 || f < m2 + two) {
#if defined(__AVX2__) && !defined(STADIA_PORTABLE)
                const __m128i vq = _mm_set1_epi32(bq), vo = _mm_set1_epi32(bo), vn = _mm_set1_epi32(bn);
                const __m256d vtwo = _mm256_set1_pd(two);
                alignas(32) double V[4];
                // only the lanes before j
                int lim = (1 << (j & 3)) - 1;
                if (!lim) lim = 15;
                for (i32 y = (j - 1) & ~3; y >= 0; y -= 4, lim = 15) {
                    const __m256d vf = _mm256_set1_pd(f);
                    const int m0 = lim & _mm256_movemask_pd(_mm256_cmp_pd(_mm256_add_pd(_mm256_loadu_pd(kfp_ + y), vtwo), vf, _CMP_GT_OQ));
                    if (!m0) continue;
                    const __m256d v = kval4(T, y, vq, vo, vn);
                    u32 msk = u32(m0 & _mm256_movemask_pd(_mm256_cmp_pd(v, vf, _CMP_GE_OQ)));
                    if (!msk) continue;
                    _mm256_store_pd(V, v);
                    while (msk) {
                        const int k = 31 - std::countl_zero(msk);
                        msk ^= 1u << k;
                        const i32 i = y + k;
                        if (i == i1 || !(kfp_[i] + two > f)) continue;
                        const double w = V[k];
                        if (w > f || (w == f && i > up)) { f = w; up = i; }
                    }
                }
#else
                for (i32 i = j; i-- > 0;)
                    if (i != i1 && kfp_[i] + two > f) {
                        const double v = kval(T, i, bq, bo, bn);
                        if (v > f || (v == f && i > up)) { f = v; up = i; }
                    }
#endif
            }
            kfp_[j] = f;
            kupp_[j] = up;
            if (f >= m1) { m2 = m1; m1 = f; i1 = j; }
            else m2 = std::max(m2, f);
        }
    }

    void klarge(const i32 N, const i64 shift, const i32 span) {
        const KLaw& T = klaw();
        double m1 = 0, m2 = 0;
        i32 i1 = -1;
        const i64 b0 = (shift >> BAND) - 1;
        const size_t nb = size_t(((i64(span) + shift) >> BAND) - b0 + 2);
        kband_.assign(nb, KBand{-1, -1});
        if (kfine_.size() < size_t(span) + 1) {
            kfine_.resize(size_t(span) + 1025);
            kstamp_.resize(kfine_.size(), 0);
        }
        if (!++kround_) {
            std::fill(kstamp_.begin(), kstamp_.end(), 0u);
            kround_ = 1;
        }
        i32* const prev = kprev_.data();
        i32* const KD = kclaim_.data();
        i32* const fine = kfine_.data();
        u32* const stamp = kstamp_.data();
        KBand* const B = kband_.data();
        const u32 round = kround_;
        const int look = look_back_;
        const bool allnear = span <= MAXGAP;
        const i32 off = i32(shift - (b0 << BAND));
        for (i32 j = 0; j < N; ++j) {
            const i32 bq = kqp_[j], bo = kop_[j], bn = kqep_[j] - bq, db = bo - bq;
            const i32 m = (db + off) >> BAND;
            KD[j] = db;
            const double two = 2.0 * bn;
            double f = two;
            i32 up = -1;
            const auto test = [&](i32 i) {
                const double v = kval(T, i, bq, bo, bn);
                if (v > f || (v == f && i > up)) { f = v; up = i; }
            };
            if (i1 >= 0) test(i1);
            if (up != i1 || i1 < 0 || f < m2 + two) {
                if (stamp[db] == round) test(fine[db]);
                for (int e = -1; e <= 1; ++e)
                    if (const i32 t = B[m + e].top; t >= 0) test(t);
                bool fast = allnear;
                if (!fast && j >= look && i64(N) * 4 >= i64(span)) {
                    fast = true;
                    for (i32 i = j - look; i < j; ++i)
                        if (u32(KD[i] - db + i32(MAXGAP)) > u32(2 * MAXGAP)) { fast = false; break; }
                }
                if (fast) {
                    const i32 y0 = std::max(0, j - look);
#if defined(__AVX2__) && !defined(STADIA_PORTABLE)
                    if (y0 == j - look && !(look & 3)) {
                        const __m128i vq = _mm_set1_epi32(bq), vo = _mm_set1_epi32(bo), vn = _mm_set1_epi32(bn);
                        __m256d best = _mm256_set1_pd(f);
                        __m256i bi = _mm256_set1_epi64x(up);
                        __m256i idx = _mm256_setr_epi64x(y0, y0 + 1, y0 + 2, y0 + 3);
                        const __m256i four = _mm256_set1_epi64x(4);
                        for (i32 y = y0; y < j; y += 4) {
                            const __m256d v = kval4(T, y, vq, vo, vn);
                            // of equals the later one wins
                            const __m256d ge = _mm256_cmp_pd(v, best, _CMP_GE_OQ);
                            best = _mm256_blendv_pd(best, v, ge);
                            bi = _mm256_castpd_si256(_mm256_blendv_pd(_mm256_castsi256_pd(bi), _mm256_castsi256_pd(idx), ge));
                            idx = _mm256_add_epi64(idx, four);
                        }
                        alignas(32) double bv[4];
                        alignas(32) i64 bx[4];
                        _mm256_store_pd(bv, best);
                        _mm256_store_si256((__m256i*)bx, bi);
                        for (int k = 0; k < 4; ++k)
                            if (bv[k] > f || (bv[k] == f && bx[k] > up)) { f = bv[k]; up = i32(bx[k]); }
                    } else
#endif
                        for (i32 i = j; i-- > y0;) test(i);
                } else {
                    i32 h0 = B[m - 1].last, h1 = B[m].last, h2 = B[m + 1].last;
                    for (int seen = 0; seen < look;) {
                        i32 i;
                        if (h0 >= h1 && h0 >= h2) { if ((i = h0) < 0) break; h0 = prev[i]; }
                        else if (h1 >= h2) { i = h1; h1 = prev[i]; }
                        else { i = h2; h2 = prev[i]; }
                        if (u32(KD[i] - db + i32(MAXGAP)) <= u32(2 * MAXGAP)) { ++seen; test(i); }
                    }
                }
            }
            kfp_[j] = f;
            kupp_[j] = up;
            KBand& X = B[m];
            prev[j] = X.last;
            X.last = j;
            if (X.top < 0 || f >= kfp_[X.top]) X.top = j;
            fine[db] = j;
            stamp[db] = round;
            if (f >= m1) { m2 = m1; m1 = f; i1 = j; }
            else m2 = std::max(m2, f);
        }
    }

    // Chains that cannot be among the best MOST are only counted.
    double kfloor_ = -1, ktop_ = 0;
    size_t knext_ = 0;
    std::vector<double> ksel_, kdrop_;
    void ksieve() {
        const size_t n = ktip_.size();
        ksel_.resize(n);
        double top = ktop_;
        for (size_t i = 0; i < n; ++i) { ksel_[i] = ktip_[i].f; top = std::max(top, ktip_[i].f); }
        ktop_ = top;
        std::nth_element(ksel_.begin(), ksel_.begin() + i64(MOST - 1), ksel_.end(), std::greater<double>());
        const double c64 = ksel_[MOST - 1];
        size_t w = 0;
        for (size_t i = 0; i < n; ++i) {
            if (ktip_[i].f >= c64) ktip_[w++] = ktip_[i];
            else if (2 * ktip_[i].f >= top) kdrop_.push_back(ktip_[i].f);
        }
        ktip_.resize(w);
        kfloor_ = c64;
        knext_ = std::max(w + 4 * MOST, 2 * w);
    }
    inline bool kwant(double f) {
        if (f >= kfloor_) return true;
        if (2 * f >= ktop_) kdrop_.push_back(f);
        return false;
    }
    inline void kpush(double f, double end, i32 e, i32 stop) {
        ktip_.push_back({f, end, e, stop});
        if (ktip_.size() >= knext_) ksieve();
    }
    void ktips(const i32 N, const double least) {
        i32* const cl = kclaim_.data();
        for (i32 i = 0; i < N; ++i) cl[i] = i;
        for (i32 i = N; i-- > 0;) {
            const i32 p = kupp_[i];
            if (p < 0) continue;
            const i32 x = cl[i], y = cl[p];
            if (kfp_[x] > kfp_[y] || (kfp_[x] == kfp_[y] && x < y)) cl[p] = x;
        }
        Frag* const G = frag_.data();
        for (i32 e = 0; e < N; ++e) {
            if (cl[e] != e || kfp_[e] < least) continue;
            i32 i = kupp_[e];
            while (i >= 0 && cl[i] == e) i = kupp_[i];
            const double cf = kfp_[e] - (i >= 0 ? kfp_[i] : 0.0);
            if (cf >= least && kwant(cf)) {
                for (i32 z = e; z != i; z = kupp_[z]) G[ksrcp_[z]].up = kupp_[z] >= 0 ? ksrcp_[kupp_[z]] : -1;
                kpush(cf, kfp_[e], ksrcp_[e], i >= 0 ? ksrcp_[i] : -1);
            }
        }
    }
    static void ksort(u64* k, size_t n) {
        if (n <= 24) {
            for (size_t i = 1; i < n; ++i) {
                const u64 x = k[i];
                size_t j = i;
                for (; j && k[j - 1] > x; --j) k[j] = k[j - 1];
                k[j] = x;
            }
        } else std::sort(k, k + n);
    }
    // The order of `before` within one text: q in 11 bits, n in 11, o in 22, then the index in 20.
    template <class Idx>
    void kgroup(Idx idx, const i32 n, const i64 lo, const i64 hi, const double least) {
        kroom(size_t(n));
        u64* kk = kkey_.data();
        const Frag* const G = frag_.data();
        for (i32 k = 0; k < n; ++k) {
            const i32 s = idx(k);
            const Frag& x = G[s];
            kk[k] = u64(x.q) << 53 | u64(x.n) << 42 | u64(x.o - lo) << 20 | u64(s);
        }
        if (n > 200) {
            const size_t R = size_t(Q_.n) + 2;
            if (kcnt_.size() < R) kcnt_.resize(R);
            i32* const cnt = kcnt_.data();
            std::memset(cnt, 0, R * sizeof(i32));
            for (i32 k = 0; k < n; ++k) ++cnt[(kk[k] >> 53) + 1];
            for (i32 q = 0; q < Q_.n; ++q) cnt[q + 1] += cnt[q];
            u64* const out = kkey2_.data();
            for (i32 k = 0; k < n; ++k) out[cnt[kk[k] >> 53]++] = kk[k];
            for (i32 a = 0; a < n;) {
                i32 b = a + 1;
                while (b < n && (out[b] >> 53) == (out[a] >> 53)) ++b;
                if (b - a > 1) ksort(out + a, size_t(b - a));
                a = b;
            }
            kk = out;
        } else ksort(kk, size_t(n));
        for (i32 k = 0; k < n; ++k) {
            const u64 x = kk[k];
            const i32 q = i32(x >> 53), l = i32(x >> 42 & 2047), o = i32(x >> 20 & 0x3FFFFF);
            kqp_[k] = q; kqep_[k] = q + l; kop_[k] = o; koep_[k] = o + l; ksrcp_[k] = i32(x & 0xFFFFF);
        }
        if (size_t(n) <= MANY) ksmall(n);
        else klarge(n, lo + Q_.n, i32(hi - lo));
        ktips(n, least);
    }
    std::vector<i32> kext_;
    struct KO { u64 a, b, c; i32 i; };
    std::vector<KO> kord_;

    std::vector<i32> kone_;
    void kradix(u64* k, size_t n) {
        if (n < 128) { ksort(k, n); return; }
        if (kkey2_.size() < n) kkey2_.resize(n);
        u64 vary = 0;
        for (size_t i = 1; i < n; ++i) vary |= k[i] ^ k[0];
        vary >>= 20;
        u64 *a = k, *b = kkey2_.data();
        u32 cnt[4][2049];
        int sh[4], np = 0;
        for (int s = 0; s < 44; s += 11)
            if ((vary >> s) & 2047) sh[np++] = 20 + s;
        for (int p = 0; p < np; ++p) std::memset(cnt[p], 0, sizeof cnt[p]);
        for (size_t i = 0; i < n; ++i)
            for (int p = 0; p < np; ++p) ++cnt[p][((a[i] >> sh[p]) & 2047) + 1];
        for (int p = 0; p < np; ++p) {
            u32* at = cnt[p];
            for (int i = 1; i < 2048; ++i) at[i] += at[i - 1];
            const int s = sh[p];
            for (size_t i = 0; i < n; ++i) b[at[(a[i] >> s) & 2047]++] = a[i];
            std::swap(a, b);
        }
        if (a != k) std::memcpy(k, a, n * sizeof(u64));
    }
    inline double klink2(const KLaw& T, const Frag& a, const Frag& b) const {
        const i64 dq = i64(b.q) - (a.q + a.n), dt = b.o - (a.o + a.n), lo = std::min(dq, dt), ov = std::max<i64>(0, -lo),
                  len = b.n - ov, g = std::abs(dq - dt), c = lo + ov;
        if (len <= 0 || b.q <= a.q || b.o <= a.o || g > MAXGAP) return -1e18;
        return 2.0 * double(len) - T.gap[g] + T.mid[(g > 64 ? KLaw::N : 0) + c];
    }
    void ktwo(const KLaw& T, i32 s0, i32 s1, double least) {
        Frag* const G = frag_.data();
        if (before(G[s1], G[s0])) std::swap(s0, s1);
        const double f0 = 2.0 * G[s0].n;
        double f1 = 2.0 * G[s1].n;
        const double v = f0 + klink2(T, G[s0], G[s1]);
        if (v >= f1) {
            f1 = v;
            if (f1 > f0) {
                if (f1 >= least && kwant(f1)) { G[s0].up = -1; G[s1].up = s0; kpush(f1, f1, s1, -1); }
            } else {
                kone_.push_back(s0);
                if (f1 - f0 >= least && kwant(f1 - f0)) { G[s1].up = s0; kpush(f1 - f0, f1, s1, s0); }
            }
        } else {
            kone_.push_back(s0);
            kone_.push_back(s1);
        }
    }
    bool kgroups(const u64* dk, size_t n, double least) {
        const KLaw& T = klaw();
        for (size_t a = 0; a < n;) {
            size_t b = a + 1;
            while (b < n && (dk[b] >> 20) - (dk[b - 1] >> 20) <= u64(MAXGAP)) ++b;
            const size_t len = b - a;
            if (len == 1) kone_.push_back(i32(dk[a] & 0xFFFFF));
            else if (len == 2) ktwo(T, i32(dk[a] & 0xFFFFF), i32(dk[a + 1] & 0xFFFFF), least);
            else {
                const i64 lo = frag_[dk[a] & 0xFFFFF].o - frag_[dk[a] & 0xFFFFF].q;
                const i64 hi = lo + i64((dk[b - 1] >> 20) - (dk[a] >> 20));
                if (hi - lo + Q_.n >= (i64(1) << 22)) return false;
                kgroup([dk, a](i32 k) { return i32(dk[a + size_t(k)] & 0xFFFFF); }, i32(len), lo, hi, least);
            }
            a = b;
        }
        return true;
    }
    std::vector<i32> khist_;
    friend struct Inside;  // the tests
    bool quick_chains() {
        const size_t N = frag_.size();
        if (N < 3 || N >= (1 << 20) || Q_.n > 1024 || reach_ != MAXGAP) return false;
        Frag* const G = frag_.data();
        const double least = 2.0 * ix_.k;
        ktip_.clear(); kdrop_.clear(); kone_.clear();
        ktop_ = 0; kfloor_ = -1; knext_ = 4 * MOST;
        if (kone_.capacity() < N) kone_.reserve(N);
        i64 lo = G[0].o - G[0].q, hi = lo;
        size_t i = 1;
        for (; i < N && G[i].txt == G[0].txt; ++i) {
            const i64 d = G[i].o - G[i].q;
            lo = std::min(lo, d);
            hi = std::max(hi, d);
        }
        bool whole = i == N && hi - lo <= MAXGAP;
        if (!whole && i == N && hi - lo < (i64(1) << 20)) {
            const size_t nb = size_t((hi - lo) >> BAND) + 1;
            kext_.resize(2 * nb);
            i32* const X = kext_.data();
            for (size_t k = 0; k < nb; ++k) { X[2 * k] = 1 << 30; X[2 * k + 1] = -1; }
            for (size_t k = 0; k < N; ++k) {
                const i32 d = i32(G[k].o - G[k].q - lo);
                i32* x = X + 2 * (d >> BAND);
                x[0] = std::min(x[0], d); x[1] = std::max(x[1], d);
            }
            whole = true;
            for (size_t k = 1; k < nb && whole; ++k) whole = X[2 * k + 1] >= 0 && X[2 * k] - X[2 * k - 1] <= MAXGAP;
        }
        if (whole) {
            kgroup([](i32 k) { return k; }, i32(N), lo, hi, least);
        } else {
            kdk_.resize(N);
            u64* const dk = kdk_.data();
            u64 mx = 0;
            u32 mt = 0;
            for (size_t k = 0; k < N; ++k) {
                const u64 d = u64(G[k].o - G[k].q + Q_.n);
                mx |= d; mt |= G[k].txt;
                dk[k] = u64(G[k].txt) << 49 | d << 20 | k;
            }
            if ((mx >> 28) || (mt >> 15)) return false;
            size_t nd = N;
            kradix(dk, nd);
            if (!kgroups(dk, nd, least)) return false;
        }
        // Chains of one fragment.
        hidden_ = 0;
        const size_t S1 = kone_.size();
        size_t extra = 0;
        bool cut = false;
        if (S1 + ktip_.size() > MOST + 32 && S1 > 64) {
            khist_.assign(size_t(Q_.n) + 2, 0);
            i32* const hist = khist_.data();
            for (i32 s : kone_) ++hist[G[s].n];
            double top = ktop_;
            for (const KTip& t : ktip_) top = std::max(top, t.f);
            i32 L = Q_.n;
            while (L > 0 && !hist[L]) --L;
            top = std::max(top, 2.0 * L);
            // the length from which on there are MOST chains at least
            size_t acc = 0;
            i32 thr = L;
            for (; thr > 0; --thr) { acc += size_t(hist[thr]); if (acc >= MOST) break; }
            if (acc >= MOST && thr >= ix_.k) {
                std::vector<double>& gs = ksel_;
                gs.clear();
                for (const KTip& t : ktip_) if (t.f > 2.0 * thr) gs.push_back(t.f);
                if (!gs.empty()) {
                    std::sort(gs.begin(), gs.end(), std::greater<double>());
                    size_t a2 = 0, gi = 0;
                    for (i32 t2 = L; t2 > thr; --t2) {
                        a2 += size_t(hist[t2]);
                        while (gi < gs.size() && gs[gi] >= 2.0 * t2) ++gi;
                        if (a2 + gi >= MOST) { thr = t2; break; }
                    }
                }
                for (i32 l = thr - 1; l >= ix_.k && 4.0 * l >= top; --l) extra += size_t(hist[l]);
                for (i32 s : kone_) if (G[s].n >= thr && 2.0 * G[s].n >= least) { G[s].up = -1; ktip_.push_back({2.0 * G[s].n, 2.0 * G[s].n, s, -1}); }
                cut = true;
            }
        }
        if (!cut)
            for (i32 s : kone_) {
                const double f = 2.0 * G[s].n;
                if (f >= least && kwant(f)) { G[s].up = -1; kpush(f, f, s, -1); }
            }
        chain_.clear();
        chain_fr_.clear();
        prev_ready_ = false;
        size_t nt = ktip_.size();
        KTip* const tp = ktip_.data();
        if (kord_.size() < nt) kord_.resize(nt);
        KO* const od = kord_.data();
        size_t no = 0;
        double top = 0, c = -1e300;
        const bool many = nt > MOST || cut || !kdrop_.empty();
        if (many) {
            for (size_t k = 0; k < nt; ++k) top = std::max(top, tp[k].f);
            for (double f : kdrop_) hidden_ += 2 * f >= top;
            hidden_ += extra;
            if (nt > 2 * MOST) {
                ksel_.resize(nt);
                for (size_t k = 0; k < nt; ++k) ksel_[k] = tp[k].f;
                std::nth_element(ksel_.begin(), ksel_.begin() + i64(MOST - 1), ksel_.end(), std::greater<double>());
                c = ksel_[MOST - 1];
            }
        }
        for (size_t k = 0; k < nt; ++k) {
            const KTip& t = tp[k];
            if (t.f < c) { hidden_ += 2 * t.f >= top; continue; }
            const Frag& a = G[t.e];
            od[no++] = {~std::bit_cast<u64>(t.f), ~std::bit_cast<u64>(t.end), u64(a.q) << 48 | u64(a.n) << 32 | g_.ctg[a.txt >> 1].rank, i32(k)};
        }
        const auto lt = [&](const KO& x, const KO& y) {
            if (x.a != y.a) return x.a < y.a;
            if (x.b != y.b) return x.b < y.b;
            if (x.c != y.c) return x.c < y.c;
            return before(G[tp[x.i].e], G[tp[y.i].e]);
        };
        if (no > MOST) {
            std::nth_element(od, od + MOST, od + no, lt);
            for (size_t k = MOST; k < no; ++k) hidden_ += 2 * tp[od[k].i].f >= top;
            no = MOST;
        }
        std::sort(od, od + no, lt);
        chain_.reserve(ktip_.size());
        for (size_t k = 0; k < no; ++k) {
            const KTip& t = tp[od[k].i];
            Chain c;
            c.fr_off = u32(chain_fr_.size());
            for (i32 z = t.e; z != t.stop; z = G[z].up) chain_fr_.push_back(z);
            c.fr_len = u32(chain_fr_.size()) - c.fr_off;
            if (c.fr_len > 1) std::reverse(chain_fr_.begin() + i64(c.fr_off), chain_fr_.end());
            c.f = t.f;
            const Frag &x = G[chain_fr_[c.fr_off]], &y = G[t.e];
            c.q0 = x.q; c.o0 = x.o; c.q1 = y.q + y.n; c.o1 = y.o + y.n; c.txt = x.txt;
            chain_.push_back(c);
        }
        return true;
    }
    void top_chains() {
        STADIA_CLOCK(chains);
        if (!quick_chains()) any_chains();
    }
    void any_chains() {
        chain_.clear();
        chain_fr_.clear();
        tip_.clear();
        hidden_ = 0;
        const size_t N = frag_.size();
        if (!N) return;
        if (N == 1) {
            Frag& f = frag_[0];
            f.f = 2.0 * f.n;
            f.up = -1;
            f.used = false;
            prev_ready_ = false;
            if (f.f >= 2.0 * ix_.k) {
                chain_fr_.push_back(0);
                Chain c;
                c.fr_off = 0;
                c.fr_len = 1;
                c.f = f.f;
                c.q0 = f.q;
                c.o0 = f.o;
                c.q1 = f.q + f.n;
                c.o1 = f.o + f.n;
                c.txt = f.txt;
                chain_.push_back(c);
            }
            return;
        }
        key_.resize(N);
        for (size_t i = 0; i < N; ++i) key_[i] = {u64(frag_[i].txt) << 40 | u64(frag_[i].o - frag_[i].q + Q_.n), i32(i)};
        sort_keys(key_, key2_);
        frag2_.clear();
        frag2_.reserve(N);
        for (const auto& x : key_) frag2_.push_back(frag_[size_t(x.second)]);
        frag_.swap(frag2_);
        give_back(frag2_);
        prev_ready_ = false;
        const double least = 2.0 * ix_.k;
        for (size_t a = 0; a < N;) {
            size_t b = a + 1;
            while (b < N && frag_[b].txt == frag_[a].txt && key_[b].first - key_[b - 1].first <= u64(MAXGAP)) ++b;
            if (b - a == 1) {
                Frag& f = frag_[a];
                f.f = 2.0 * f.n;
                f.up = -1;
                f.used = false;
                if (f.f >= least) tip_.push_back({f.f, f.f, i32(a), -1});
            } else {
                std::sort(frag_.begin() + i64(a), frag_.begin() + i64(b), [&](const Frag& x, const Frag& y) { return before(x, y); });
                group_.resize(b - a);
                for (size_t i = a; i < b; ++i) group_[i - a] = {frag_[i].txt, i32(i), frag_[i].o - frag_[i].q};
                chain_group(group_.data(), b - a);
                std::sort(group_.begin(), group_.end(), [&](const Member& x, const Member& y) {
                    const double u = frag_[size_t(x.i)].f, v = frag_[size_t(y.i)].f;
                    return u != v ? u > v : x.i < y.i;
                });
                for (const Member& m : group_) {
                    if (frag_[size_t(m.i)].used) continue;
                    double base = 0;
                    i32 i = m.i;
                    for (; i >= 0; i = frag_[size_t(i)].up) {
                        if (frag_[size_t(i)].used) {
                            base = frag_[size_t(i)].f;
                            break;
                        }
                        frag_[size_t(i)].used = true;
                    }
                    const double f = frag_[size_t(m.i)].f;
                    if (f - base >= least) tip_.push_back({f - base, f, m.i, i});
                }
            }
            a = b;
        }
        const auto better = [&](const Tip& x, const Tip& y) {
            return x.f != y.f ? x.f > y.f : x.end != y.end ? x.end > y.end : before(frag_[size_t(x.e)], frag_[size_t(y.e)]);
        };
        if (tip_.size() > MOST) {
            std::nth_element(tip_.begin(), tip_.begin() + i64(MOST), tip_.end(), better);
            double top = 0;
            for (size_t i = 0; i < MOST; ++i) top = std::max(top, tip_[i].f);
            for (size_t i = MOST; i < tip_.size(); ++i) hidden_ += 2 * tip_[i].f >= top;
            tip_.resize(MOST);
        }
        std::sort(tip_.begin(), tip_.end(), better);
        for (const Tip& t : tip_) {
            Chain c;
            c.fr_off = u32(chain_fr_.size());
            for (i32 i = t.e; i != t.stop; i = frag_[size_t(i)].up) chain_fr_.push_back(i);
            c.fr_len = u32(chain_fr_.size()) - c.fr_off;
            std::reverse(chain_fr_.begin() + i64(c.fr_off), chain_fr_.end());
            c.f = t.f;
            const Frag &x = frag_[size_t(chain_fr_[c.fr_off])], &y = frag_[size_t(t.e)];
            c.q0 = x.q;
            c.o0 = x.o;
            c.q1 = y.q + y.n;
            c.o1 = y.o + y.n;
            c.txt = x.txt;
            chain_.push_back(c);
        }
        give_back(group_, band_, prev_, key_, key2_, tip_);
    }
    void chains(bool weigh = false) {
        if (few_chains() && !weigh) return top_chains();
        STADIA_CLOCK(chains);
        chain_.clear();
        chain_fr_.clear();
        hidden_ = 0;
        const size_t N = frag_.size();
        if (!N) return;
        if (few_chains()) by_place();
        prev_ready_ = false;
        // Fragments whose diagonals are far apart, or that lie on different texts, have nothing to do with each other: each
        // neighbourhood is chained by itself.
        group_.resize(N);
        key_.resize(N);
        for (size_t i = 0; i < N; ++i) key_[i] = {u64(frag_[i].txt) << 40 | u64(frag_[i].o - frag_[i].q + Q_.n), i32(i)};
        sort_keys(key_, key2_);
        for (size_t i = 0; i < N; ++i) {
            const Frag& f = frag_[size_t(key_[i].second)];
            group_[i] = {f.txt, key_[i].second, f.o - f.q};
        }
        for (size_t a = 0; a < N;) {
            size_t b = a + 1;
            while (b < N && group_[b].txt == group_[a].txt && group_[b].d - group_[b - 1].d <= MAXGAP) ++b;
            if (b - a == 1) {
                Frag& f = frag_[size_t(group_[a].i)];
                f.f = 2.0 * f.n;
                f.up = -1;
                f.used = false;
            } else {
                std::sort(group_.begin() + i64(a), group_.begin() + i64(b), [](const Member& x, const Member& y) { return x.i < y.i; });
                chain_group(group_.data() + a, b - a);
            }
            a = b;
        }
        for (size_t i = 0; i < N; ++i) key_[i] = {~std::bit_cast<u64>(frag_[i].f), i32(i)};  // the best first; none is negative
        sort_keys(key_, key2_);
        for (const auto& [f, e] : key_) {
            if (frag_[size_t(e)].used) continue;
            const u32 off0 = u32(chain_fr_.size());
            double base = 0;
            for (i32 i = e; i >= 0; i = frag_[size_t(i)].up) {
                if (frag_[size_t(i)].used) {
                    base = frag_[size_t(i)].f;
                    break;
                }
                frag_[size_t(i)].used = true;
                chain_fr_.push_back(i);
            }
            const double cf = frag_[size_t(e)].f - base;
            if (cf < 2.0 * ix_.k) {
                chain_fr_.resize(off0);
                continue;
            }
            std::reverse(chain_fr_.begin() + i64(off0), chain_fr_.end());
            const u32 flen = u32(chain_fr_.size()) - off0;
            const Frag &x = frag_[size_t(chain_fr_[off0])], &y = frag_[size_t(e)];
            Chain c;
            c.fr_off = off0;
            c.fr_len = flen;
            c.ord_idx = u32(chain_.size());
            c.f = cf;
            c.q0 = x.q;
            c.o0 = x.o;
            c.q1 = y.q + y.n;
            c.o1 = y.o + y.n;
            c.txt = x.txt;
            chain_.push_back(c);
        }
        if (!dense_) {
            count_seeds(weigh);
            for (u32 idx = 0; idx < chain_.size(); ++idx) chain_[idx].ord_idx = idx;
        }
        give_back(group_, band_, prev_, key_, key2_);
        std::sort(chain_.begin(), chain_.end(), [](const Chain& a, const Chain& b) {
            return a.f != b.f ? a.f > b.f : a.ord_idx < b.ord_idx;
        });
    }

    // With a sample of seeds, a place counts for the seeds that it explains. If it is the origin of the read, every
    // seed without a sequencing error is found there; each seed that another place explains and this one does not is
    // worth a difference, 10 bits, against it.
    void count_seeds(bool weigh) {
        std::sort(cert_.begin(), cert_.end(), [](const Cert& x, const Cert& y) { return x.q < y.q; });
        start_.clear();
        for (const auto& c : cert_) start_.push_back(c.q);
        const i32 k = ix_.k;
        value_.resize(start_.size());
        for (size_t z = 0; z < start_.size(); ++z) value_[z] = weigh ? 10.0 * share(start_[z]) : 10.0;
        const size_t ns = start_.size();
        const i32* const sp = start_.data();
        const double* const vp = value_.data();
        for (Chain& c : chain_) {
            i32 done = -1;
            c.f = 0;
            c.got = 0;
            const size_t s_lo = size_t(std::lower_bound(sp, sp + ns, c.q0) - sp);
            const size_t s_hi = size_t(std::upper_bound(sp + s_lo, sp + ns, c.q1 - k) - sp);
            c.of = i32(s_hi - s_lo);
            size_t si = s_lo;
            for (i32 z : fr_of(c)) {
                const Frag& f = frag_[size_t(z)];
                const i32 lo_q = std::max(f.q, done), hi_q = f.q + f.n - k;
                while (si < s_hi && sp[si] < lo_q) ++si;
                for (; si < s_hi && sp[si] <= hi_q; ++si) {
                    ++c.got;
                    done = sp[si] + 1;
                    c.f += vp[si];
                }
            }
        }
        std::erase_if(chain_, [](const Chain& c) { return c.f <= 0; });
    }
    double share(i32 q) const {
        return std::clamp(fall(q, q + ix_.k) / (2.0 * ix_.k), 0.0, 1.0);
    }  // how much of its bits a seed is really worth
    double message(const Chain& c) const {
        double t = 0;
        i32 at = 0;
        for (i32 z : fr_of(c)) {
            const Frag& f = frag_[size_t(z)];
            const i32 a = std::max(at, f.q);
            if (f.q + f.n > a) {
                t += fall(a, f.q + f.n);
                at = f.q + f.n;
            }
        }
        return t;
    }  // bits of the exact matches of a chain

    // ---------------------------------------------------------------- bases
    // windows of the read and of a text, forward or read backwards from the end
    void window(i32 q, i32 x, u32 txt, i64 o, i32 y, bool back, View& v) {
        auto put = [&](std::vector<u64>& w, i32 len, auto&& word) {
            w.resize(size_t(len) / 32 + 2);
            for (size_t i = 0; i < w.size(); ++i) w[i] = i64(i) * 32 < len ? word(i64(i) * 32) : 0;
        };
        const u64 T = text_begin(txt);
        const i64 L = text_len(txt);
        if (!back) {
            put(qw_, x, [&](i64 i) { return get32(Q_.f(), q + i); });
            put(tw_, y, [&](i64 i) { return g_.text32(i64(T) + o + i); });
        } else {
            const i64 q_end = i64(q) + x, qr_base = i64(Q_.n) - q_end;
            put(qw_, x, [&](i64 i) {
                return (q_end - i >= 32 && qr_base + i + 32 <= Q_.n)
                           ? ~get32(Q_.r(), qr_base + i)
                           : rev2(get32(Q_.f(), q_end - i - 32));
            });
            const i64 t_end = i64(T) + o + y;
            put(tw_, y, [&](i64 i) {
                const i64 pos = t_end - i - 32;
                return pos >= i64(g_.G) ? ~g_.fwd32(2 * i64(g_.G) - pos - 32) : rev2(g_.text32(pos));
            });
        }
        v = {qw_.data(), x, tw_.data(), y};
        if (Q_.has_n) {
            const u64* N = Q_.NF.data() + Query::PADW;
            if (!back) put(qm_, x, [&](i64 i) { return get32(N, q + i); });
            else put(qm_, x, [&](i64 i) { return rev2(get32(N, i64(q) + x - i - 32)); });
            v.qn = qm_.data();
        }
        if (!inside(T + u64(o), T + u64(o) + u64(y))) {
            if (!back) put(tm_, y, [&](i64 i) { return g_.nmask32(i64(T) + o + i, T, T + u64(L)); });
            else put(tm_, y, [&](i64 i) { return rev2(g_.nmask32(i64(T) + o + y - i - 32, T, T + u64(L))); });
            v.tn = tm_.data();
        }
        win_q_ptr_ = v.q;
        win_t_ptr_ = v.t;
        win_key_ = {txt, q, x, y, o, back};
    }
    // What the last window was cut from. The rounds of the search ask for the same windows again: a path that has been found, or the
    // limit below which there is none, is kept until the next read.
    struct WinKey {
        u32 txt = 0;
        i32 q = 0, x = 0, y = 0;
        i64 o = 0;
        bool back = false;
    } win_key_;
    const u64 *win_q_ptr_ = nullptr, *win_t_ptr_ = nullptr;
    struct SolveMemo {
        u32 txt;
        i32 q, x, y;
        i64 o;
        bool back;
        Pen law;
        int tried_bound, opt_cost, most;
        bool uncapped_cells;
        Ops ops;
        bool bound_exact_match(int b, int m) const { return tried_bound == b && most == m; }
    };
    std::vector<SolveMemo> solve_memo_;
    struct MendMemo {  // the same for a stretch of a repeat and the path it had
        u32 txt;
        i32 qa, x;
        i64 oa, y;
        bool chosen, better;
        u32 in_size;
        u64 in_hash;
        Ops in_ops, res_ops;
    };
    std::vector<MendMemo> mend_memo_;
    // The largest loss of score along a path before it is made good.
    static int drop(const View& v, const Ops& ops) {
        i64 S = 0, best = 0, most = 0;
        i32 i = 0, j = 0;
        auto lose = [&](i64 x) {
            best = std::max(best, S);
            S -= x;
            most = std::max(most, best - S);
        };
        for (const auto& e : ops) {
            if (e.c != 'M') {
                lose(gap_pen(PATH, e.n) - i64(e.n));
                (e.c == 'I' ? i : j) += i32(e.n);
                continue;
            }
            i32 at = 0;
            for (i32 b = 0; b < i32(e.n); b += 32)
                for (u64 d = diff(v, i + b, j + b) & low_bases(std::min(32, i32(e.n) - b)); d; d &= d - 1) {
                    const i32 z = b + (std::countr_zero(d) >> 1);
                    S += 2 * i64(z - at);
                    lose(PATH.x - 2);
                    at = z + 1;
                }
            S += 2 * i64(i32(e.n) - at);
            i += i32(e.n);
            j += i32(e.n);
        }
        return int(std::min<i64>(most, 1 << 30));
    }
    // Cheapest path between two fixed ends into tmp_, if it costs less than `bound` and nowhere loses more than
    // `most`.
    bool solve(const View& v, int bound, int most, const Pen& law = PATH) {
        STADIA_CLOCK(solve);
        tmp_.clear();
        if (bound <= 0) return false;
        const bool memo_ok = i64(v.n) * v.m >= 16384 && v.q == win_q_ptr_ && v.t == win_t_ptr_ &&
                             v.n == win_key_.x && v.m == win_key_.y;
        if (memo_ok) {
            const bool cur_uncapped = Grid::cells(v, law, bound) <= Grid::MOST;
            for (const SolveMemo& k : solve_memo_) {
                if (k.txt != win_key_.txt || k.q != win_key_.q || k.o != win_key_.o || k.x != win_key_.x ||
                    k.y != win_key_.y || k.back != win_key_.back || k.law.x != law.x || k.law.o1 != law.o1 ||
                    k.law.e1 != law.e1 || k.law.o2 != law.o2 || k.law.e2 != law.e2 || k.law.unit != law.unit)
                    continue;
                if (k.bound_exact_match(bound, most)) {
                    if (k.opt_cost >= 0) {
                        tmp_ = k.ops;
                        return true;
                    }
                    return false;
                }
                if (most >= (1 << 28) && k.most >= (1 << 28) && cur_uncapped && k.uncapped_cells) {
                    if (k.opt_cost >= 0) {
                        if (bound <= k.opt_cost) return false;
                        tmp_ = k.ops;
                        return true;
                    } else if (bound <= k.tried_bound) {
                        return false;
                    }
                }
            }
            const bool uncapped = cur_uncapped;
            const int c = grid_.global(v, law, bound, tmp_);
            const bool ok = c < bound && (most >= (1 << 28) || drop(v, tmp_) <= most);
            if (solve_memo_.size() < 512) {
                solve_memo_.push_back({win_key_.txt, win_key_.q, win_key_.x, win_key_.y, win_key_.o, win_key_.back,
                                       law, bound, ok ? c : -1, most, uncapped && most >= (1 << 28), ok ? tmp_ : Ops{}});
            }
            return ok;
        }
        return grid_.global(v, law, bound, tmp_) < bound && (most >= 1 << 28 || drop(v, tmp_) <= most);
    }
    // Cheapest path of v from its first corner to the end of the read, wherever on the text that is, into tmp_, if it
    // loses less than `bound` against a read without differences.
    bool solve_open(const View& v, int bound, i32& used) {
        STADIA_CLOCK(solve);
        tmp_.clear();
        return bound > 0 && grid_.open_end(v, law_, bound, tmp_, used) < bound;
    }
    // How far a gap could move: the bases beside it that fit on the diagonal of its other side about as well; from (q, o) on, or
    // in front of it (back).
    i32 likes(u32 txt, i32 q, i64 o, bool back) const {
        constexpr i32 REACH = 4096;
        const i64 all = text_len(txt);
        i32 s = 0, top = 0, at = 0;
        for (i32 k = 0; k < REACH && s > top - 20; k += 32) {
            const i32 a = back ? q - k - 32 : q + k;
            const i64 b = back ? o - k - 32 : o + k;
            const i32 n = i32(std::min<i64>(32, back ? std::min<i64>(q - k, o - k) : std::min<i64>(Q_.n - q - k, all - o - k)));
            if (n <= 0) break;
            u64 d = differ(txt, a, b);
            if (!back) d &= low_bases(n);
            i32 done = 0;
            const auto match = [&](i32 to) {  // from done to there
                s += to - done;
                if (s > top) top = s, at = k + to;
            };
            for (; d; d &= back ? ~(u64(1) << (63 - std::countl_zero(d))) : d - 1) {
                const i32 to = (back ? std::countl_zero(d) : std::countr_zero(d)) / 2;
                if (to >= n) break;
                match(to);
                s -= 2;
                done = to + 1;
            }
            match(n);
        }
        return at;
    }
    static u64 diff(const View& v, i32 i, i32 j) {
        u64 x = mism_bits(get32(v.q, i) ^ get32(v.t, j));
        if (v.qn) x |= get32(v.qn, i) & ODD;
        if (v.tn) x |= get32(v.tn, j) & ODD;
        return x;
    }
    // What an alignment of two stretches is worth as evidence that they are related: every gap costs what its length
    // is surprising between two genomes. The path law chooses the path; this decides whether to believe it, against
    // -gap(x) - gap(y) for two unrelated stretches.
    double evidence(const View& v, const Ops& ops) const {
        double s = 0;
        i32 i = 0, j = 0;
        for (const auto& e : ops)
            if (e.c == 'M') {
                s += 2.0 * e.n - ends_.x * hamming(v, i, j, i32(e.n));
                i += i32(e.n);
                j += i32(e.n);
            } else {
                s -= std::min(Law::gap(Law::GERM, double(e.n)),
                              soft_ > NOISY ? double(ends_.o1 + ends_.e1 * i64(e.n)) : 1e9);
                (e.c == 'I' ? i : j) += i32(e.n);
            }
        return s;
    }
    static int hamming(const View& v, i32 i, i32 j, i32 n) {
        int m = 0;
        for (; n > 0; i += 32, j += 32, n -= 32) m += std::popcount(diff(v, i, j) & low_bases(std::min(n, 32)));
        return m;
    }

public:
    static int gap_pen(const Pen& P, i64 g) {
        return g ? int(std::min<i64>({P.o1 + P.e1 * g, P.o2 + P.e2 * g, 1 << 29})) : 0;
    }

private:
    // Walks from (q,o) towards (q2,o2), forwards or backwards. Along exact matches nothing has to be decided: leaving
    // a diagonal earlier than at its first difference is never cheaper. At a difference the walk looks for the next
    // milestone, an exact run of 20 bases on a diagonal close by that is not a plain repeat, so that no other
    // diagonal could show it as well; what lies in between goes to the exact kernel. Stops before (q2,o2), or where
    // there is no milestone within reach, and returns that point. Operations are appended in the order of the walk.
    static constexpr i32 RUN = 20, DRIFT = 8;
    struct Point {
        i32 q;
        i64 o;
    };
    static bool plain(u64 w) {  // 20 bases that nearly repeat with a period of up to 6
        w &= low_bases(RUN);
        for (int p = 1; p <= 6; ++p)
            if (std::popcount(mism_bits(w ^ (w >> (2 * p))) & low_bases(RUN - p)) < 4) return true;
        return false;
    }
    static u32 squeeze(u64 d) {  // one bit per base
#ifdef __BMI2__
        return u32(_pext_u64(d, ODD));
#else
        d &= ODD;
        d = (d | (d >> 1)) & 0x3333333333333333ULL;
        d = (d | (d >> 2)) & 0x0F0F0F0F0F0F0F0FULL;
        d = (d | (d >> 4)) & 0x00FF00FF00FF00FFULL;
        d = (d | (d >> 8)) & 0x0000FFFF0000FFFFULL;
        return u32(d | (d >> 16));
#endif
    }
    template <bool BACK>
    Point walk(Aln& A, Ops& out, i32 q, i64 o, i32 q2, i64 o2) {
        STADIA_CLOCK(walk);
        const u64 T = text_begin(A.txt);
        const i64 L = text_len(A.txt);
        constexpr int S = BACK ? -1 : 1;
        auto differ32 = [&](i64 a, i64 b) {  // mismatches of the next 32 bases in the direction of the walk, the
                                             // first one in the lowest bits
            const i64 x = BACK ? a - 32 : a, y = BACK ? b - 32 : b;
            u64 d = mism_bits(get32(Q_.f(), x) ^ g_.text32(i64(T) + y));
            if (Q_.has_n) d |= get32(Q_.NF.data() + Query::PADW, x) & ODD;
            if (y < 0) d |= low_bases(int(std::min<i64>(32, -y))) & ODD;
            if (y + 32 > L) d |= ~low_bases(int(std::clamp<i64>(L - y, 0, 32))) & ODD;
            return BACK ? rev2(d) : d;
        };
        const bool clean = g_.locate(T + u64(std::clamp<i64>(o - BACK, 0, L - 1))).beg <=
                               T + u64(std::max<i64>(0, std::min(o, o2))) &&
                           inside(T + u64(std::max<i64>(0, std::min(o, o2))), T + u64(std::min(L, std::max(o, o2))));
        if (!clean) return {q, o};  // N in the way
        for (;;) {
            const i64 room = std::min<i64>(std::abs(i64(q2) - q), std::abs(o2 - o));
            i64 r = 0;
            if (!Q_.has_n) {
                while (r + 64 <= room) {
                    if constexpr (!BACK) {
                        const u64 x0 = get32(Q_.f(), q + r) ^ g_.text32(i64(T) + o + r);
                        if (x0) { r += std::countr_zero(mism_bits(x0)) >> 1; goto walk_ext_done; }
                        const u64 x1 = get32(Q_.f(), q + r + 32) ^ g_.text32(i64(T) + o + r + 32);
                        if (x1) { r += 32 + (std::countr_zero(mism_bits(x1)) >> 1); goto walk_ext_done; }
                    } else {
                        const u64 x0 = get32(Q_.f(), q - r - 32) ^ g_.text32(i64(T) + o - r - 32);
                        if (x0) { r += std::countl_zero(mism_bits(x0)) >> 1; goto walk_ext_done; }
                        const u64 x1 = get32(Q_.f(), q - r - 64) ^ g_.text32(i64(T) + o - r - 64);
                        if (x1) { r += 32 + (std::countl_zero(mism_bits(x1)) >> 1); goto walk_ext_done; }
                    }
                    r += 64;
                }
            }
            while (r < room) {
                const u64 d = differ32(q + S * r, o + S * r);
                if (d) {
                    r += std::countr_zero(d) >> 1;
                    break;
                }
                r += 32;
            }
        walk_ext_done:
            r = std::min(r, room);
            push(out, 'M', r);
            q += i32(S * r);
            o += S * r;
            const i64 left = std::min<i64>(std::abs(i64(q2) - q), std::abs(o2 - o));
            if (left < 2 * RUN) return {q, o};
            i32 at = -1, by = 0;  // the nearest milestone: `at` read bases ahead, on diagonal `by`
            for (i32 base = 0; base <= 200 && at < 0 && base + 2 * RUN <= left; base += 64 - RUN + 1) {
                // Away from the ends, 64 bases of the read and the 96 of the text that all diagonals need are loaded once.
                const i64 y_lo = BACK ? (o - base - 64 - DRIFT) : (o + base - DRIFT);
                const i64 y_hi = BACK ? (o - base + DRIFT) : (o + base + 64 + DRIFT);
                const bool fast_win = !Q_.has_n && y_lo >= 0 && y_hi <= L && q - (BACK ? base + 64 : -base) >= 0 &&
                                      q + (BACK ? -base : base + 64) <= Q_.n;
                u64 qw0 = 0, qw1 = 0, tw0 = 0, tw1 = 0, tw2 = 0;
                if (fast_win) {
                    if constexpr (!BACK) {
                        qw0 = get32(Q_.f(), q + base);
                        qw1 = get32(Q_.f(), q + base + 32);
                        tw0 = g_.text32(i64(T) + o + base - DRIFT);
                        tw1 = g_.text32(i64(T) + o + base - DRIFT + 32);
                        tw2 = g_.text32(i64(T) + o + base - DRIFT + 64);
                    } else {
                        qw0 = rev2(get32(Q_.f(), q - base - 32));
                        qw1 = rev2(get32(Q_.f(), q - base - 64));
                        tw0 = rev2(g_.text32(i64(T) + o - base + DRIFT - 32));
                        tw1 = rev2(g_.text32(i64(T) + o - base + DRIFT - 64));
                        tw2 = rev2(g_.text32(i64(T) + o - base + DRIFT - 96));
                    }
                }
                auto fast_t = [&](int sh, u64& out0, u64& out1) {
                    // the 64 bases of the text from base sh on
                    if (sh == 0) { out0 = tw0; out1 = tw1; }
                    else if (sh == 32) { out0 = tw1; out1 = tw2; }
                    else {
                        const int bits = 2 * sh;
                        out0 = (tw0 >> bits) | (tw1 << (64 - bits));
                        out1 = (tw1 >> bits) | (tw2 << (64 - bits));
                    }
                };
                for (int e = 0; e <= 2 * DRIFT; ++e) {
                    if (at == 0) break;  // no other diagonal has a nearer one
                    const i32 g = e & 1 ? -((e + 1) >> 1) : e >> 1;  // 0, -1, 1, -2, 2, ...: negative is an insertion
                    if (at == 1 && base == 0) {
                        // only one that starts at once is nearer, and after an insertion there is none
                        if (g <= 0 || RUN + g > left) continue;
                        u64 d0;
                        if (fast_win) {
                            u64 t0, t1;
                            fast_t(g + DRIFT, t0, t1);
                            d0 = mism_bits(qw0 ^ t0);
                        } else {
                            d0 = differ32(q, o + S * i64(g));
                        }
                        if ((d0 & low_bases(RUN)) == 0 &&
                            !plain(BACK ? get32(Q_.f(), q - RUN) : get32(Q_.f(), q))) {
                            at = 0;
                            by = g;
                            break;
                        }
                        continue;
                    }
                    u64 m;
                    if (fast_win) {
                        u64 t0, t1;
                        fast_t(g + DRIFT, t0, t1);
                        m = u64(squeeze(mism_bits(qw0 ^ t0))) | (u64(squeeze(mism_bits(qw1 ^ t1))) << 32);
                    } else {
                        m = u64(squeeze(differ32(q + S * i64(base), o + S * i64(base + g)))) |
                            u64(squeeze(differ32(q + S * i64(base + 32), o + S * i64(base + 32 + g)))) << 32;
                    }
                    if (base + g < 0) m |= (1ULL << std::min(63, -g - base)) - 1;
                    u64 y = ~m;
                    y &= y >> 1;
                    y &= y >> 2;
                    y &= y >> 4;
                    y &= y >> 8;
                    y &= y >> 4;  // starts of 20 matches in a row
                    while (y) {
                        const i32 z = base + std::countr_zero(y);
                        if ((at >= 0 && z >= at) || z + RUN + std::max(0, g) > left) break;
                        i32 n = std::countr_zero(~(y >> (z - base)));
                        if (z - base + n + RUN - 1 >= 64)
                            n += 40;  // starts in this run; it may go on behind the window
                        bool good = false;
                        for (i32 k = 0; k < n && !good && z + k + RUN <= left; k += 5) {
                            if (k + z - base + RUN > 64) {
                                const u64 d = differ32(q + S * i64(z + k), o + S * i64(z + k + g));
                                if (d & low_bases(RUN)) break;
                            }
                            const i64 a = q + S * i64(z + k);
                            good = !plain(BACK ? get32(Q_.f(), a - RUN) : get32(Q_.f(), a));
                        }
                        if (good) {
                            at = z;
                            by = g;
                            break;
                        }
                        const int skip = z - base + std::countr_zero(~(y >> (z - base)));
                        y = skip >= 64 ? 0 : y & (~0ULL << skip);
                    }
                }
            }
            if (at < 0) return {q, o};
            if (!rival_.empty() && hopeless(BACK ? q - 1 : q, BACK)) return {q, o};
            const i32 nq = q + S * at;
            const i64 no = o + S * i64(at + by);
            Aln t;
            t.txt = A.txt;
            if (BACK) {
                bridge(t, nq, no, q, o);
                append(out, t.ops, true);
                A.odd.insert(A.odd.begin(), t.odd.begin(), t.odd.end());
            } else {
                bridge(t, q, o, nq, no);
                append(out, t.ops, false);
                A.odd.insert(A.odd.end(), t.odd.begin(), t.odd.end());
            }
            q = nq;
            o = no;
        }
    }
    // The best explanation of the read so far, whole or in part, tells what each stretch of the read costs. Another
    // place is of interest where it costs less. It is given up when it is RIVAL bits behind over the bases that both
    // have seen, plus what it could still make good: the losses of the best explanation ahead, as far as they are
    // denser there than here. An extension beyond the seeds of a place ends where it is RIVAL bits behind.
    static constexpr double RIVAL = 150;
    double paid(i32 q) const {  // what the best explanation has lost up to a base
        auto z = std::upper_bound(rival_.begin(), rival_.end(), q, [](i32 a, const auto& r) { return a < r.first; });
        return z == rival_.begin() ? 0.0 : (z - 1)->second;
    }
    bool hopeless(i32 q, bool back) {
        if (inner_)
            return false;  // between two seeds the walk comes from both sides; what it finds there is not counted
        if (q >= seen_from_ && q <= seen_to_)
            return outside_ ? enough_ : dropped_;  // a walk that lost its way starts again further back: every
                                                   // difference counts once
        const u8 w = Q_.qual[size_t(q)];
        spent_ += std::min(rate_.hit[w] - rate_.miss[w], rate_.shut[1]);
        (back ? seen_from_ : seen_to_) = q;
        const double seen = paid(seen_to_ + 64) - paid(seen_from_ - 64);
        if (outside_) return enough_ = spent_ - seen > RIVAL;
        if (spent_ - seen <= RIVAL) return false;
        const double all = rival_.back().second, part = double(seen_to_ - seen_from_ + 128) / Q_.n;
        return dropped_ = spent_ - seen > RIVAL + std::max(0.0, all - seen - seen * std::max(0.0, 1 - part) / part);
    }
    void bare(Losses& c, i32 a, i32 b) const {
        for (i32 x = a; x < b; x += 64) c.push_back({x, fall(x, std::min(b, x + 64))});
    }
    void losses(Losses& c, const Aln& A, i32 a, i32 b) const {
        for (const Ev& e : A.ev)
            if (e.q >= a && e.q < b) {
                if (e.e - e.q < 64) c.push_back({e.q, std::max(e.bits, rate_.shut[1])});
                else {
                    const i32 n = (e.e - e.q + 63) / 64;
                    for (i32 k = 0; k < n; ++k) c.push_back({e.q + 64 * k, e.bits / n});
                }
            }  // at least what another place is charged for the same difference
    }
    void set_rival(const Aln& A) {  // A in its part of the read, the best explanation of the last round elsewhere
        if (base_.empty()) bare(base_, 0, Q_.n);
        rival_.assign(1, {-1 << 30, 0.0});
        rival_.reserve(base_.size() + A.ev.size() + 1);
        for (const auto& x : base_)
            if (x.first < A.q0) rival_.push_back(x);
        losses(rival_, A, A.q0, A.q1);
        for (const auto& x : base_)
            if (x.first >= A.q1) rival_.push_back(x);
        double t = 0;
        for (auto& x : rival_) x.second = t += x.second;
    }
    // Walks towards an end of the read. Where the walk loses its way, the exact kernel looks at the next 256 bases;
    // if a good part of them belongs here, the walk goes on.
    template <bool BACK>
    Point stride(Aln& A, Ops& out, i32 q, i64 o, i32 end) {
        constexpr i32 LOOK_AT = 256;
        const i64 L = text_len(A.txt);
        for (;;) {
            const i32 left = BACK ? q - end : end - q;
            if (left <= 3 * RUN) return {q, o};
            const Point p =
                walk<BACK>(A, out, q, o, end, BACK ? std::max<i64>(0, o - left - 512) : std::min(L, o + left + 512));
            q = p.q;
            o = p.o;
            const i32 rest = BACK ? q - end : end - q;
            if (rest <= LOOK_AT || dropped_ || enough_) return {q, o};
            Ops t;
            i32 dq;
            i64 dt;
            tail(BACK ? q - LOOK_AT : q, LOOK_AT, A.txt, BACK ? 0 : o, BACK ? o : L - o, BACK, 0, t, dq, dt);
            if (dq < 3 * RUN) return {q, o};
            append(out, t, false);
            q += BACK ? -dq : dq;
            o += BACK ? -dt : dt;
        }
    }
    // Aligns read [q,q2) with text [o,o2), both ends fixed. If the ends lie on different diagonals, the walk comes
    // from both of them, and the gap goes where the two walks together are worth most: a walk from one side alone
    // would run past it into the neighbouring copy of a repeat.
    void fill(Aln& A, i32 q, i64 o, i32 q2, i64 o2) {
        if (q2 - q <= 3 * RUN || o2 - o <= 3 * RUN) {
            bridge(A, q, o, q2, o2);
            return;
        }
        if (std::abs((o2 - o) - (q2 - q)) <= DRIFT) {
            const Point p = walk<false>(A, A.ops, q, o, q2, o2);
            bridge(A, p.q, p.o, q2, o2);
            return;
        }
        Aln x, y;
        x.txt = y.txt = A.txt;
        Ops r;
        inner_ = true;
        const Point p = walk<false>(x, x.ops, q, o, q2, o2), z = walk<true>(y, r, q2, o2, q, o);
        inner_ = false;
        x.q0 = q;
        x.o0 = o;
        x.q1 = p.q;
        x.o1 = p.o;
        y.q0 = z.q;
        y.o0 = z.o;
        y.q1 = q2;
        y.o1 = o2;
        for (size_t i = r.size(); i--;) push(y.ops, r[i].c, r[i].n);
        meet(x, y);
        if (x.ops.empty()) {
            x.q0 = x.q1 = q;
            x.o0 = x.o1 = o;
        }
        if (y.ops.empty()) {
            y.q0 = y.q1 = q2;
            y.o0 = y.o1 = o2;
        }
        push(A.ops, 'I', x.q0 - q);
        push(A.ops, 'D', x.o0 - o);  // a part starts and ends with matches
        for (const auto& e : x.ops) push(A.ops, e.c, e.n);
        for (const auto& e : x.odd) A.odd.push_back(e);
        bridge(A, x.q1, x.o1, y.q0, y.o0);
        for (const auto& e : y.ops) push(A.ops, e.c, e.n);
        for (const auto& e : y.odd) A.odd.push_back(e);
        push(A.ops, 'I', q2 - y.q1);
        push(A.ops, 'D', o2 - y.o1);
    }
    // Exact runs of 20 bases that occur once in either of two windows, in the same order in both: the best path
    // passes them. In the direction of the contig.
    struct Mark {
        i32 q;
        i64 o;
        i32 n;
    };
    std::vector<Mark> marks(u32 txt, i32 q, i64 o, i32 q2, i64 o2) const {
        STADIA_CLOCK(marks);
        const i32 x = q2 - q;
        const i64 y = o2 - o;
        std::vector<Mark> run;
        if (x < RUN || y < RUN || y > 1 << 17) return run;
        struct Slot {
            u64 w = ~0ULL;
            i32 o = -1, q = -1;
        };
        static thread_local std::vector<Slot> tab;
        const size_t H = std::bit_ceil(size_t(2 * y)), mask = H - 1;
        tab.assign(H, {});  // -2: more than once
        const u64 T = text_begin(txt);
        constexpr u64 LOW = (1ULL << (2 * RUN)) - 1;
        if (!inside(T + u64(o), T + u64(o2)) || Q_.has_n) return run;
        auto find = [&](u64 w) -> Slot& {
            size_t s = mix64(w) & mask;
            while (tab[s].w != w && tab[s].w != ~0ULL) s = (s + 1) & mask;
            return tab[s];
        };
        for (i64 j = 0; j + RUN <= y; j += 12) {
            u64 w = g_.text32(i64(T) + o + j);
            for (i64 k = j; k < j + 12 && k + RUN <= y; ++k, w >>= 2) {
                Slot& z = find(w & LOW);
                z.o = z.w == ~0ULL ? i32(k) : -2;
                z.w = w & LOW;
            }
        }
        for (int turn = 0; turn < 2; ++turn)
            for (i32 i = 0; i + RUN <= x; i += 12) {
                u64 w = get32(Q_.f(), q + i);
                for (i32 k = i; k < i + 12 && k + RUN <= x; ++k, w >>= 2) {
                    Slot& z = find(w & LOW);
                    if (z.o < 0) continue;
                    if (!turn) {
                        z.q = z.q == -1 ? k : -2;
                        continue;
                    }
                    if (z.q != k) continue;
                    if (!run.empty() && run.back().q + run.back().n == k + RUN - 1 &&
                        run.back().o + run.back().n == z.o + RUN - 1)
                        ++run.back().n;
                    else run.push_back({k, z.o, RUN});
                }
            }
        const size_t N = run.size();
        if (!N || N > 2000) return {};
        if (against(txt)) {
            for (Mark& r : run) {
                r.q = x - r.q - r.n;
                r.o = y - r.o - r.n;
            }
            std::reverse(run.begin(), run.end());
        }
        std::vector<i32> best(N), up(N, -1);
        size_t top = 0;  // the heaviest chain of runs that keep their order
        for (size_t j = 0; j < N; ++j) {
            const Mark& r = run[j];
            i32 most = r.n, from = -1;
            for (size_t i = j > 64 ? j - 64 : 0; i < j; ++i) {
                const Mark& s = run[i];
                if (s.o >= r.o) continue;
                const i64 ov = std::max<i64>({0, i64(s.q) + s.n - r.q, i64(s.o) + s.n - r.o});
                if (ov + RUN > r.n) continue;
                const i32 sum = best[i] + r.n - i32(ov);
                if (sum <= most) continue;
                most = sum;
                from = i32(i);
            }
            best[j] = most;
            up[j] = from;
            if (best[j] > best[top]) top = j;
        }
        std::vector<Mark> out;
        for (i32 i = i32(top); i >= 0; i = up[size_t(i)]) out.push_back(run[size_t(i)]);
        std::reverse(out.begin(), out.end());
        if (against(txt)) {
            for (Mark& r : out) {
                r.q = x - r.q - r.n;
                r.o = y - r.o - r.n;
            }
            std::reverse(out.begin(), out.end());
        }
        for (Mark& r : out) {
            r.q += q;
            r.o += o;
        }
        return out;
    }
    static constexpr u32 LARGE = 40;  // bases of a gap that is an event of its own
    // Cuts a large stretch at its milestones and aligns what lies between them; false if there are none.
    bool pass(Aln& A, i32 q, i64 o, i32 q2, i64 o2) {
        if (cut_ || std::min<i64>(q2 - q, o2 - o) < 3 * RUN) return false;
        const auto M = marks(A.txt, q, o, q2, o2);
        if (M.empty()) return false;
        Aln B;
        B.txt = A.txt;
        cut_ = true;
        for (const Mark& r : M) {
            const i32 skip = i32(std::max<i64>({0, q - r.q, o - r.o}));
            if (skip >= r.n) continue;
            bridge(B, q, o, r.q + skip, r.o + skip);
            push(B.ops, 'M', r.n - skip);
            q = r.q + r.n;
            o = r.o + r.n;
        }
        bridge(B, q, o, q2, o2);
        cut_ = false;
        // (Three sums in one loop of conditions come out wrong with GCC 14 and vectors of 512 bits.)
        const auto sum = [&](char c, u32 least) {
            i64 n = 0;
            for (const auto& e : B.ops) n += e.c == c && e.n >= least ? i64(e.n) : 0;
            return n;
        };
        const i64 same = sum('M', 0), more = sum('I', LARGE), less = sum('D', LARGE);
        if (std::min(less, more) > same) return false;  // more is replaced than shared
        for (const auto& e : B.ops) push(A.ops, e.c, e.n);
        A.odd.insert(A.odd.end(), B.odd.begin(), B.odd.end());
        return true;
    }
    // The most that a path loses before it is made good, in bits, weighed by the qualities of the bases. A difference is
    // one between two genomes or an error of the sequencer, whichever is less surprising.
    struct Worth {
        double hit, miss;
    };
    static const std::array<Worth, 256>& worths() {
        static const auto T = [] {
            std::array<Worth, 256> t{};
            for (int w = 0; w < 256; ++w) {
                const double mu = std::min(0.75, 0.75 * std::exp2(2.0 - PATH.x) + phred()[size_t(w)]);
                t[size_t(w)] = {2 + std::log2(1 - mu), std::log2(4 * mu / 3)};
            }
            return t;
        }();
        return T;
    }
    static double gap_loss(double err, u32 n) { return std::min(Law::gap(Law::GERM, double(n)), 1 - std::log2(std::clamp(err, 1e-9, 0.75)) + 1.32 * (n - 1)); }
    double loss(const View& v, const Ops& ops, i32 q, i32 x, bool back) const {
        const auto& T = worths();
        const auto qual = [&](i32 i) { return Q_.qual[size_t(std::clamp(back ? q + x - 1 - i : q + i, 0, Q_.n - 1))]; };
        double S = 0, best = 0, most = 0;
        i32 i = 0, j = 0;
        const auto lose = [&](double c) {
            best = std::max(best, S);
            S -= c;
            most = std::max(most, best - S);
        };
        for (const auto& e : ops) {
            if (e.c == 'M') {
                for (i32 b = 0; b < i32(e.n); b += 32) {
                    const u64 d = diff(v, i + b, j + b);
                    for (i32 k = 0; k < 32 && b + k < i32(e.n); ++k) {
                        const Worth& t = T[qual(i + b + k)];
                        if (d >> (2 * k) & 1) lose(-t.miss);
                        else S += t.hit;
                    }
                }
                i += i32(e.n);
                j += i32(e.n);
                continue;
            }
            double err = std::max(phred()[qual(i - 1)], phred()[qual(e.c == 'I' ? i + i32(e.n) : i)]);
            if (e.c == 'I')
                for (i32 k = 0; k < i32(e.n); ++k) err = std::max(err, phred()[qual(i + k)]);
            lose(gap_loss(err, e.n));
            (e.c == 'I' ? i : j) += i32(e.n);
        }
        return most;
    }
    // Base qualities announce where the sequencer lost its way. A path through such a burst of errors costs more than two
    // unrelated stretches would, and still the read follows this place. So the announced errors raise the price up to
    // which a path is looked for, and it is believed if by the qualities it nowhere loses more than two gaps would be
    // surprising.
    bool burst(u32 txt, i32 q, i32 x, i64 o, i64 y) {
        double e = 0;
        for (i32 i = q; i < q + x; ++i) e += phred()[Q_.qual[size_t(i)]];
        const double given = Law::gap(Law::GERM, double(x)) + Law::gap(Law::GERM, double(y));
        if (e < 1) return false;
        STADIA_CLOCK(burst);
        const bool back = against(txt);
        View v;
        window(q, x, txt, o, i32(y), back, v);
        const i64 g = std::abs(i64(x) - y);
        return solve(v, int(std::min<double>(1 << 28, given + double(x) + double(y) + gap_pen(PATH, g) + 2 * gap_pen(PATH, 1) * e)), 1 << 28) &&
               loss(v, tmp_, q, x, back) <= given;
    }
    // The path law has the differences of genomes in mind and leaps over a bad burst with an insertion and a deletion. This
    // is the path through it that expects errors everywhere.
    bool through(u32 txt, i32 q, i32 x, i64 o, i64 y, Ops& out) {
        double e = 0;
        for (i32 i = q; i < q + x; ++i) e += phred()[Q_.qual[size_t(i)]];
        if (e < 1 || x > LONGGAP || y > LONGGAP) return false;
        const bool back = against(txt);
        View v;
        window(q, x, txt, o, i32(y), back, v);
        out.clear();
        // By the qualities more than twice the announced errors, and as many as two large gaps are worth, are too many.
        const double most = 2 * (e * gap_pen(NOISE, 1) + Law::gap(Law::GERM, double(x)) + Law::gap(Law::GERM, double(y)));
        const int bound = int(std::min<double>(1 << 28, most + double(gap_pen(NOISE, std::abs(i64(x) - y))))) + 1;
        if (grid_.global(v, NOISE, bound, out) >= bound) return false;
        if (back) std::reverse(out.begin(), out.end());
        return true;
    }
    // A bit for each of 32 bases, at the even positions, that differ between the read and a text from here on. Unknown bases
    // differ from everything, and so does what lies outside of the contig.
    u64 differ(u32 txt, i32 q, i64 o) const {
        const i64 t = i64(text_begin(txt)) + o;
        u64 d = mism_bits(get32(Q_.f(), q) ^ g_.text32(t));
        if (Q_.has_n) d |= get32(Q_.NF.data() + Query::PADW, q) & ODD;
        if (t < clear0_ || t + 32 > clear1_) d |= unknown(txt, t);
        return d;
    }
    mutable i64 clear0_ = 0, clear1_ = 0;  // the stretch without N in which the last comparison lay
    u64 unknown(u32 txt, i64 t) const {
        const i64 T = i64(text_begin(txt)), E = T + text_len(txt);
        if (t >= T && t < E)
            if (const Place p = g_.locate(u64(t)); i64(p.beg) <= t) {
                clear0_ = i64(p.beg);
                clear1_ = i64(p.end);
                if (t + 32 <= clear1_) return 0;
            }
        return g_.nmask32(t, u64(T), u64(E));
    }
    // The largest announced error rate at a gap: of the inserted bases and of both neighbours.
    double worst(i32 q, i32 x) const {
        double r = 0;
        for (i32 i = std::max(0, q - 1); i < std::min(Q_.n, q + x + 1); ++i) r = std::max(r, phred()[Q_.qual[size_t(i)]]);
        return r;
    }
    // What a path is worth if the qualities tell how likely an error is at each base.
    double honest(u32 txt, i32 q, i64 o, const Op* a, const Op* z) const {
        const auto& T = worths();
        double S = 0;
        for (; a < z; ++a) {
            const i32 n = i32(a->n);
            if (a->c == 'M') {
                for (i32 b = 0; b < n; b += 32) {
                    const u64 d = differ(txt, q + b, o + b);
                    for (i32 k = 0; k < 32 && b + k < n; ++k) {
                        const Worth& t = T[Q_.qual[size_t(q + b + k)]];
                        S += d >> (2 * k) & 1 ? t.miss : t.hit;
                    }
                }
            } else S -= gap_loss(worst(q, a->c == 'I' ? n : 0), a->n);
            if (a->c != 'D') q += n;
            if (a->c != 'I') o += n;
        }
        return S;
    }
    // Whether the announced errors alone cost more under the path law than the matches are worth.
    bool noisy(i32 q0, i32 q1) const {
        double e = 0;
        for (i32 i = q0; i < q1; ++i) e += phred()[Q_.qual[size_t(i)]];
        return e * (PATH.x + gap_pen(PATH, 1)) / 2 > 2 * (q1 - q0 - e);
    }

    void bridge(Aln& A, i32 q, i64 o, i32 q2, i64 o2) {
        STADIA_CLOCK(bridge);
        const i32 x = q2 - q;
        const i64 y = o2 - o;
        const Pen& P = PATH;
        if (!x || !y) {
            push(A.ops, 'I', x);
            push(A.ops, 'D', y);
            return;
        }
        if (x == y && P.x * x <= 2 * gap_pen(P, 1)) {  // no path with two gaps is cheaper
            push(A.ops, 'M', x);
            return;
        }
        const i64 g = std::abs(i64(x) - y);
        const i32 m = i32(std::min<i64>(x, y));
        const bool back = against(A.txt);
        // penalty at which the stretch is better explained as two gaps, one in each sequence; the one gap that it
        // needs anyway is priced alike on both sides
        const int blk =
            std::max<i64>(x, y) < 40
                ? 1 << 28
                : int(std::min<i64>(1 << 28, i64(Law::gap(Law::GERM, double(x)) + Law::gap(Law::GERM, double(y))) +
                                                 x + y +
                                                 (g ? gap_pen(P, g) - i64(Law::gap(Law::GERM, double(g))) - g : 0)));
        // A read that differs in many places may cost more than that and still belong here, if the evidence says so.
        auto noisy_path = [&] {
            if (soft_ <= NOISY || m < 40) return false;
            View v;  // made here: what was tried before may have used the same buffers
            window(q, x, A.txt, o, i32(y), back, v);
            return solve(v, int(std::min<double>(1 << 28, soft_ * blk)), 1 << 28) &&
                   evidence(v, tmp_) > -Law::gap(Law::GERM, double(x)) - Law::gap(Law::GERM, double(y));
        };
        if (g > 64 && m > 400) {
            if (double(x) * double(y) > 4e6 && pass(A, q, o, q2, o2)) return;
            View v;
            window(q, x, A.txt, o, i32(y), back, v);
            if (solve(v, blk, 1 << 28) &&
                evidence(v, tmp_) > -Law::gap(Law::GERM, double(x)) - Law::gap(Law::GERM, double(y))) {
                append(A.ops, tmp_, back);
                return;
            }
            if (burst(A.txt, q, x, o, y)) append(A.ops, tmp_, back);
            else if (!pass(A, q, o, q2, o2)) odd(A, q, o, q2, o2);
            return;
        }
        i32 cut = m;
        int cost = blk;
        View v{};
        bool have_v = false;
        auto ensure_v = [&] {
            if (!have_v) {
                window(q, x, A.txt, o, i32(y), back, v);
                have_v = true;
            }
        };
        if (g <= 4096) {
            const u64 T = text_begin(A.txt);
            const i64 L = text_len(A.txt);
            const bool clean_reg = !Q_.has_n && o >= 0 && o + y <= L && inside(T + u64(o), T + u64(o + y));
            if (clean_reg) {
                if (!g) {
                    int mm = 0;
                    for (i32 b = 0; b < x; b += 32)
                        mm += std::popcount(mism_bits(get32(Q_.f(), q + b) ^ g_.text32(i64(T) + o + b)) &
                                            low_bases(std::min(32, x - b)));
                    cost = P.x * mm;
                } else {
                    const i32 dq = i64(x) > y ? i32(g) : 0, dt = i64(x) > y ? 0 : i32(g);
                    int mm0 = 0, rel = 0, best_rel = 0;
                    i32 cut_fwd = 0;
                    for (i32 b = 0; b < m; b += 32) {
                        const int w = std::min(32, m - b);
                        const u32 wmask = w == 32 ? ~0u : ((1u << w) - 1u);
                        const u32 A_b = squeeze(mism_bits(get32(Q_.f(), q + b) ^ g_.text32(i64(T) + o + b))) & wmask;
                        const u32 B_b = squeeze(mism_bits(get32(Q_.f(), q + dq + b) ^ g_.text32(i64(T) + o + dt + b))) & wmask;
                        mm0 += std::popcount(B_b);
                        if (A_b == B_b) {
                            if (back && rel == best_rel) cut_fwd = b + w;
                            continue;
                        }
                        for (int j = 0; j < w; ++j) {
                            rel += int((A_b >> j) & 1u) - int((B_b >> j) & 1u);
                            if (back ? (rel <= best_rel) : (rel < best_rel)) {
                                best_rel = rel;
                                cut_fwd = b + j + 1;
                            }
                        }
                    }
                    cut = back ? (m - cut_fwd) : cut_fwd;
                    cost = P.x * (mm0 + best_rel) + gap_pen(P, g);
                }
            } else {
                ensure_v();
                if (!g) cost = P.x * hamming(v, 0, 0, x);
                else {
                    const i32 sq = i64(x) > y ? i32(g) : 0, st = i64(x) > y ? 0 : i32(g);
                    int mm = hamming(v, sq, st, m), best = mm;
                    cut = 0;
                    for (i32 i = 0; i < m; ++i) {
                        mm += int(diff(v, i, i) & 1) - int(diff(v, i + sq, i + st) & 1);
                        if (mm < best) {
                            best = mm;
                            cut = i + 1;
                        }
                    }
                    cost = P.x * best + gap_pen(P, g);
                }
            }
            const int two = std::min(g > 1 ? gap_pen(P, 1) + gap_pen(P, g - 1) : 1 << 28,
                                     gap_pen(P, 1) + gap_pen(P, g + 1));  // anything else has at least two gaps
            if (cost > (g ? two : 2 * gap_pen(P, 1))) {
                if (g <= 64 || std::max<i64>(x, y) <= 2 * (m + ARM) + BAR) {
                    ensure_v();
                    const int most =
                        std::max(x, i32(y)) < 50
                            ? 1 << 28
                            : int(soft_ * (int(far_) + 2 * rate_.clip)) + P.o2 +
                                  (P.e2 - 1) * int(g);  // what one path may lose in one place: beyond that it is
                                                        // cheaper to go elsewhere and to come back
                    if (solve(v, std::min(cost, blk), most)) {
                        append(A.ops, tmp_, back);
                        return;
                    }
                    if (cost < blk && cost > most) {
                        tmp_.clear();
                        push(tmp_, 'M', cut);
                        push(tmp_, i64(x) > y ? 'I' : 'D', g);
                        push(tmp_, 'M', m - cut);
                        if (drop(v, tmp_) > most) cost = blk;
                    }
                } else if (squeezed(A, q, o, x, y, std::min(cost, blk), back)) return;
            }
        } else if (squeezed(A, q, o, x, y, blk, back)) return;
        if (cost >= blk) {
            if (g <= 4096 && (burst(A.txt, q, x, o, y) || noisy_path())) {
                append(A.ops, tmp_, back);
                return;
            }
            if (!pass(A, q, o, q2, o2)) odd(A, q, o, q2, o2);
            return;
        }
        tmp_.clear();
        push(tmp_, 'M', cut);
        push(tmp_, i64(x) > y ? 'I' : 'D', g);
        push(tmp_, 'M', m - cut);
        append(A.ops, tmp_, back);
    }
    static void append(Ops& to, const Ops& from, bool back) {
        if (back)
            for (size_t i = from.size(); i--;) push(to, from[i].c, from[i].n);
        else
            for (auto& e : from) push(to, e.c, e.n);
    }
    // One long gap between two short stretches: the middle of the longer sequence is taken out and replaced by a
    // barrier, the ends are aligned exactly.
    static constexpr i32 ARM = 40, BAR = 8;
    bool squeezed(Aln& A, i32 q, i64 o, i32 x, i64 y, int cost, bool back) {
        STADIA_CLOCK(squeezed);
        const bool del = y > x;
        const i32 m = i32(std::min<i64>(x, y)), arm = m + ARM;
        const i64 Lg = std::max<i64>(x, y);
        if (Lg <= 2 * arm + BAR) return false;
        std::vector<u64> w(size_t(2 * arm + BAR) / 32 + 2, 0), n(w.size(), 0), s, sn;
        View a, b;
        auto lay = [&](const u64* src, const u64* msk, i32 len, i32 at) {
            for (i32 i = 0; i < len; ++i) {
                const u64 c = (src[i >> 5] >> (2 * (i & 31))) & 3, z = msk ? (msk[i >> 5] >> (2 * (i & 31))) & 1 : 0;
                w[size_t(at + i) >> 5] |= c << (2 * ((at + i) & 31));
                n[size_t(at + i) >> 5] |= z << (2 * ((at + i) & 31));
            }
        };
        for (i32 i = 0; i < BAR; ++i) n[size_t(arm + i) >> 5] |= 1ULL << (2 * ((arm + i) & 31));
        const i32 L2 = 2 * arm + BAR;  // the window seen in the direction of the contig: its near end and its far end
        if (del) {
            window(q, x, A.txt, back ? o + y - arm : o, arm, back, a);
            lay(a.t, a.tn, arm, 0);
            s = qw_;
            if (a.qn) sn = qm_;
            window(q, x, A.txt, back ? o : o + y - arm, arm, back, b);
            lay(b.t, b.tn, arm, arm + BAR);
        } else {
            window(back ? q + x - arm : q, arm, A.txt, o, i32(y), back, a);
            lay(a.q, a.qn, arm, 0);
            s = tw_;
            if (a.tn) sn = tm_;
            window(back ? q : q + x - arm, arm, A.txt, o, i32(y), back, b);
            lay(b.q, b.qn, arm, arm + BAR);
        }
        const View v = del ? View{s.data(), x, w.data(), L2, sn.empty() ? nullptr : sn.data(), n.data()}
                           : View{w.data(), L2, s.data(), i32(y), n.data(), sn.empty() ? nullptr : sn.data()};
        const int gone = PATH.e2 * int(Lg - L2);
        if (!solve(v, std::min(cost - gone, gap_pen(PATH, L2) + PATH.x * m + 1),
                   int(far_) + 2 * rate_.clip + PATH.o2 + (PATH.e2 - 1) * L2))
            return false;
        i64 pos = 0;
        bool done = false;
        const char G = del ? 'D' : 'I';
        for (auto& e : tmp_) {
            const bool on = e.c == 'M' || e.c == G;
            if (!done && on && pos < arm + BAR && pos + e.n > arm) {
                if (e.c != G || pos > arm || pos + e.n < arm + BAR) return false;
                e.n += u32(Lg - L2);
                done = true;
                pos += e.n;
                continue;
            }
            if (on) pos += e.n;
        }
        if (!done) return false;
        append(A.ops, tmp_, back);
        return true;
    }
    // A stretch that does not follow the rates of the read: extend from both sides as far as it pays; what remains is
    // a noisy copy or unrelated.
    void odd(Aln& A, i32 q, i64 o, i32 q2, i64 o2) {
        STADIA_CLOCK(odd);
        Ops l, r;
        i32 ql = 0, qr = 0;
        i64 ol = 0, orr = 0;
        tail(q, i32(q2 - q), A.txt, o, o2 - o, false, 0, l, ql, ol);
        tail(q + ql, q2 - q - ql, A.txt, o + ol, o2 - o - ol, true, 0, r, qr, orr);
        for (auto& e : l) push(A.ops, e.c, e.n);
        const i32 qa = q + ql, qb = q2 - qr;
        const i64 oa = o + ol, ob = o2 - orr;
        if (qb > qa && ob > oa) {
            const double given = -Law::gap(Law::GERM, double(qb - qa)) - Law::gap(Law::GERM, double(ob - oa));
            Ops n;
            const double llr = noisy(A.txt, qa, oa, qb, ob, n);
            if (llr - Law::gap(Law::GERM, double(std::max<i64>(qb - qa, ob - oa))) > given && llr > 0) {
                for (auto& e : n) push(A.ops, e.c, e.n);
                A.odd.push_back({qa, qb, oa, ob, llr});
            } else {
                push(A.ops, 'I', qb - qa);
                push(A.ops, 'D', ob - oa);
                A.odd.push_back({qa, qb, oa, ob, 0});
            }
        } else {
            push(A.ops, 'I', qb - qa);
            push(A.ops, 'D', ob - oa);
        }
        for (size_t i = r.size(); i--;) push(A.ops, r[i].c, r[i].n);
    }
    static constexpr Pen NOISE{4, 4, 2, 1 << 26, 2};
    static constexpr double NOISE_BOUND = 0.83;
    // Best path of a pair hidden Markov model with 12 % substitutions and 10 % gap openings, against two unrelated
    // sequences. The model is normalised, so unrelated stretches reach n bits with a chance below 2^-n.
    double noisy(u32 txt, i32 q, i64 o, i32 q2, i64 o2, Ops& out) {
        const i32 x = q2 - q;
        const i64 y = o2 - o;
        constexpr double HIT = 1.66, MISS = -2.80, OPEN = -4.9, MORE = -1.32;
        if (x > 5000 || y > 5000 || std::abs(i64(x) - y) > (x + y) / 6 + 8) return -1;
        const bool back = against(txt);
        View v;
        window(q, x, txt, o, i32(y), back, v);
        const int bound = int(NOISE_BOUND * double(x + y)) + 1;
        if (grid_.global(v, NOISE, bound, out) >= bound) return -1;
        double s = 0;
        i32 i = 0, j = 0;
        for (auto& e : out) {
            if (e.c == 'M') {
                const int mm = hamming(v, i, j, i32(e.n));
                s += HIT * double(e.n - u32(mm)) + MISS * mm;
                i += i32(e.n);
                j += i32(e.n);
            } else {
                s += OPEN + MORE * double(e.n - 1);
                (e.c == 'I' ? i : j) += i32(e.n);
            }
        }
        if (back) std::reverse(out.begin(), out.end());
        return s;
    }
    // Extension over at most x read bases and y text bases away from a fixed point; back: towards smaller
    // coordinates. Operations run away from the point. Returns the score of the extension under the path law.
    i64 tail(i32 q, i32 x, u32 txt, i64 o, i64 y, bool back, int clip, Ops& out, i32& dq, i64& dt) {
        constexpr i32 STAGE = 4096;
        i64 sum = 0;
        dq = 0;
        dt = 0;  // far from the end of the read it goes window by window, as long as all of a window belongs here
        for (;;) {
            const i32 left = x - dq;
            i32 a;
            i64 b;
            const bool last = left <= STAGE;
            const i32 w = last ? left : STAGE;
            sum += tail_near(back ? q + left - w : q + dq, w, txt, back ? o : o + dt, y - dt, back, last ? clip : 0,
                             out, a, b);
            dq += a;
            dt += b;
            if (last || a < w) return sum;
        }
    }
    i64 tail_near(i32 q, i32 x, u32 txt, i64 o, i64 y, bool back, int clip, Ops& out, i32& dq, i64& dt) {
        STADIA_CLOCK(tail);
        dq = 0;
        dt = 0;
        if (x <= 0 || y <= 0) return 0;
        const Pen& P = ends_;
        const i32 ty = i32(std::min<i64>(y, i64(x) + std::min(x, 256) + 8)), L = i32(std::min<i64>(x, ty));
        const i64 o0_fast = back ? o + y - ty : o;
        const u64 T_fast = text_begin(txt);
        if (!Q_.has_n && o0_fast >= 0 && inside(T_fast + u64(o0_fast), T_fast + u64(o0_fast + ty))) {
            i64 top = 0, sc = 0;
            i32 at = 0, mm = 0;
            bool broke = false;
            for (i32 i = 0; i < L; i += 32) {
                const u64 rx = !back ? (get32(Q_.f(), q + i) ^ g_.text32(i64(T_fast) + o0_fast + i))
                                     : rev2(get32(Q_.f(), i64(q) + x - i - 32) ^ g_.text32(i64(T_fast) + o0_fast + ty - i - 32));
                for (u64 d = mism_bits(rx) & low_bases(std::min(32, L - i)); d; d &= d - 1) {
                    const i32 z = i + (std::countr_zero(d) >> 1);
                    sc = 2 * i64(z) - i64(P.x) * mm;
                    if (sc > top) { top = sc; at = z; }
                    ++mm;
                }
                if (2 * i64(i) - i64(P.x) * mm < top - i64(far_) - 64) { broke = true; break; }
            }
            i32 total_mm = mm;
            if (broke) {
                total_mm = 0;
                for (i32 i = 0; i < L; i += 32) {
                    const u64 rx = !back ? (get32(Q_.f(), q + i) ^ g_.text32(i64(T_fast) + o0_fast + i))
                                         : rev2(get32(Q_.f(), i64(q) + x - i - 32) ^ g_.text32(i64(T_fast) + o0_fast + ty - i - 32));
                    total_mm += std::popcount(mism_bits(rx) & low_bases(std::min(32, L - i)));
                }
            }
            const i64 all = 2 * i64(L) - i64(P.x) * total_mm;
            if (all > top) { top = all; at = L; }
            const bool end = L == x && all >= top - clip;
            const i64 have = end ? all : top - clip;
            if (have < 2 * i64(x) - (P.o1 + P.e1 - 1)) {
                View v;
                window(q, x, txt, o0_fast, ty, back, v);
                const size_t keep = out.size();
                const auto e = reach_out_.extend(v, P, clip, int(far_), have, out);
                if ((e.end ? e.score : e.score - clip) > have) {
                    dq = e.v;
                    dt = e.h;
                    return e.score;
                }
                out.resize(keep);
            }
            dq = end ? L : at;
            dt = dq;
            push(out, 'M', dq);
            return end ? all : top;
        }
        View v;
        window(q, x, txt, back ? o + y - ty : o, ty, back, v);
        i64 top = 0, sc = 0;
        i32 at = 0, mm = 0;
        for (i32 i = 0; i < L; i += 32) {
            for (u64 d = diff(v, i, i) & low_bases(std::min(32, L - i)); d; d &= d - 1) {
                const i32 z = i + (std::countr_zero(d) >> 1);
                sc = 2 * i64(z) - i64(P.x) * mm;
                if (sc > top) {
                    top = sc;
                    at = z;
                }
                ++mm;
            }
            if (2 * i64(i) - i64(P.x) * mm < top - i64(far_) - 64) break;
        }
        const i64 all = 2 * i64(L) - i64(P.x) * hamming(v, 0, 0, L);
        if (all > top) {
            top = all;
            at = L;
        }
        const bool end = L == x && all >= top - clip;
        const i64 have = end ? all : top - clip;
        if (have < 2 * i64(x) - (P.o1 + P.e1 - 1)) {
            const size_t keep = out.size();
            const auto e = reach_out_.extend(v, P, clip, int(far_), have, out);
            if ((e.end ? e.score : e.score - clip) > have) {
                dq = e.v;
                dt = e.h;
                return e.score;
            }
            out.resize(keep);
        }
        dq = end ? L : at;
        dt = dq;
        push(out, 'M', dq);
        return end ? all : top;
    }

    // What operations cost under the path law.
    i64 path_cost(u32 txt, i32 q, i64 o, const Op* a, const Op* z) const {
        i64 s = 0;
        for (; a < z; ++a) {
            const i32 n = i32(a->n);
            if (a->c == 'M') {
                int mm = 0;
                for (i32 b = 0; b < n; b += 32) mm += std::popcount(differ(txt, q + b, o + b) & low_bases(std::min(32, n - b)));
                s += i64(PATH.x) * mm;
            } else s += gap_pen(PATH, n);
            if (a->c != 'D') q += n;
            if (a->c != 'I') o += n;
        }
        return s;
    }
    // What operations are worth under the law for ends.
    i64 reach_worth(u32 txt, i32 q, i64 o, const Op* a, const Op* z) const {
        i64 s = 0;
        for (; a < z; ++a) {
            const i32 n = i32(a->n);
            if (a->c == 'M') {
                int mm = 0;
                for (i32 b = 0; b < n; b += 32) mm += std::popcount(differ(txt, q + b, o + b) & low_bases(std::min(32, n - b)));
                s += 2 * i64(n) - i64(ends_.x) * mm;
            } else s -= gap_pen(ends_, n) - n;
            if (a->c != 'D') q += n;
            if (a->c != 'I') o += n;
        }
        return s;
    }
    // Whether two stretches resemble one another at all, wherever: two in five of the 8-mers of the read are in the text, as
    // with one difference in nine bases.
    bool resemble(u32 txt, i32 q0, i32 q1, i64 o0, i64 o1) {
        constexpr int K = 8;
        eight_.assign(size_t(1) << (2 * K - 6), 0);
        const i64 T = i64(text_begin(txt));
        const bool clean = inside(u64(T + o0), u64(T + o1));
        const auto each = [&](i64 a, i64 b, auto&& get, auto&& unknown, auto&& f) {
            for (; a + K <= b; a += 32 - K + 1) {
                u64 w = get(a), n = unknown(a);
                for (i64 k = std::min<i64>(b - a - K + 1, 32 - K + 1); k--; w >>= 2, n >>= 2)
                    if (!(n & low_bases(K))) f(u32(w & low_bases(K)));
            }
        };
        i32 same = 0;
        each(o0, o1, [&](i64 a) { return g_.text32(T + a); }, [&](i64 a) { return clean ? 0 : g_.nmask32(T + a, u64(T), u64(T + text_len(txt))); },
             [&](u32 x) { eight_[x >> 6] |= 1ULL << (x & 63); });
        each(q0, q1, [&](i64 a) { return get32(Q_.f(), a); }, [&](i64 a) { return Q_.has_n ? get32(Q_.NF.data() + Query::PADW, a) & ODD : 0; },
             [&](u32 x) { same += eight_[x >> 6] >> (x & 63) & 1; });
        return 5 * i64(same) >= 2 * i64(q1 - q0 - K + 1);
    }
    std::vector<u64> eight_;
    // A path as runs of matches and the differences behind them.
    struct Step {
        i32 q, run;
        i64 o;
        char c = 0;  // X: a mismatch, 0: the end
        i32 n = 0;
    };
    void steps(const Aln& A, std::vector<Step>& out) const {
        out.clear();
        Step at{A.q0, 0, A.o0};
        const auto close = [&](char c, i32 n) {
            at.c = c;
            at.n = n;
            out.push_back(at);
            at = {at.q + at.run + (c == 'D' ? 0 : n), 0, at.o + at.run + (c == 'I' ? 0 : n)};
        };
        for (const Op& e : A.ops) {
            if (e.c != 'M') {
                close(e.c, i32(e.n));
                continue;
            }
            const u64 T_st = text_begin(A.txt);
            const bool clean_st = !Q_.has_n && A.o0 >= 0 && inside(T_st + u64(A.o0), T_st + u64(A.o1));
            for (i32 left = i32(e.n); left > 0;) {
                const u64 d = clean_st ? mism_bits(get32(Q_.f(), at.q + at.run) ^ g_.text32(i64(T_st) + at.o + at.run))
                                       : differ(A.txt, at.q + at.run, at.o + at.run);
                const i32 r = std::min(left, d ? std::countr_zero(d) >> 1 : 32);
                at.run += r;
                left -= r;
                if (r < 32 && left > 0) {
                    close('X', 1);
                    --left;
                }
            }
        }
        close(0, 0);
    }
    // The matches of a chain are exact, but not every one of them lies on the cheapest path. In a repeat of a few long
    // units, mismatches cut the direct way into pieces shorter than a seed, and what the chain holds are matches of
    // another register, at the price of two large gaps. So around every gap of more than a few bases the exact kernel
    // decides: as far as it takes one difference in 20 bases to cost as much as the gap, and on to a run of matches that no
    // other path would leave, or to where the read ends. Places that this cannot save are left as they are.
    double floor_ = -1e300;  // bits below which a place of the whole read is of no interest
    void straighten(Aln& A, i32 lo, i32 hi) {
        constexpr i32 LEAST = 8, MOST = 256, REST = 512;
        if (std::none_of(A.ops.begin(), A.ops.end(), [&](const Op& e) { return e.c != 'M' && i32(e.n) >= LEAST; })) return;
        STADIA_CLOCK(straighten);
        const u32 txt = A.txt;
        const bool back = against(txt);
        std::vector<Step> step;
        struct Window {
            size_t x, y;      // the differences from x on, before y
            bool head, tail;  // with the run in front of them, with the one behind them: both are at an end
        };
        std::vector<Window> w;
        const auto survey = [&] {
            steps(A, step);
            w.clear();
            const size_t N = step.size();
            for (size_t i = 0; i + 1 < N; ++i) {
                const Step& e = step[i];
                if (e.c == 'X' || e.n > MOST || e.n < LEAST) continue;
                const i32 reach = 2 * gap_pen(PATH, e.n);
                const auto firm = [&](size_t k, i32 passed) { return step[k].run >= SOLID || (passed >= reach && step[k].run >= RUN); };
                Window z{i, i + 1, false, false};
                for (i32 passed = 0; !firm(z.x, passed); --z.x) {
                    if ((z.head = !z.x)) break;
                    passed += step[z.x].run + step[z.x - 1].n;
                }
                for (i32 passed = 0; !firm(z.y, passed); ++z.y) {
                    if ((z.tail = z.y + 1 == N)) break;
                    passed += step[z.y].run + step[z.y].n;
                }
                for (; !w.empty() && w.back().y > z.x; w.pop_back()) {
                    const Window& b = w.back();
                    z = {std::min(z.x, b.x), std::max(z.y, b.y), z.head || b.head, z.tail || b.tail};
                }
                w.push_back(z);
            }
        };
        survey();
        if (w.empty()) return;
        if (floor_ > -1e299 || !rival_.empty()) {
            const auto bits = [&](const Step& e) {
                const u8 v = e.c == 'X' ? Q_.qual[size_t(e.q + e.run)] : 0;
                return e.c == 'X' ? std::min(rate_.hit[v] - rate_.miss[v], rate_.shut[1]) : e.c ? rate_.gap_cost(double(e.n)) + (e.c == 'I' ? fall(e.q + e.run, e.q + e.run + e.n) : 0.0) : 0.0;
            };
            double lost = 0, spare = 0;
            for (const Step& e : step) lost += bits(e);
            for (const Window& z : w)
                for (size_t k = z.x; k < z.y; ++k) spare += bits(step[k]);
            if (!rival_.empty() ? lost - spare > paid(A.q1) - paid(A.q0) + 60
                                : fall(lo, hi) - lost + spare < floor_) return;
        }
        const i64 all = text_len(txt);
        const int clip = rate_.clip;
        for (int turn = 0; turn < 4; ++turn) {  // to the ends of the read
            const auto worth = [&](const Aln& x) {
                return reach_worth(txt, x.q0, x.o0, x.ops.data(), x.ops.data() + x.ops.size()) - (x.q0 > lo ? clip : 0) - (x.q1 < hi ? clip : 0);
            };
            const i64 now = worth(A);
            i64 most = now;
            Aln best;
            const auto look = [&](Aln& B) {  // of equal ones the first in the direction of the reference
                const i64 v = worth(B);
                if (v > most || (back && v == most && v > now)) {
                    most = v;
                    best = std::move(B);
                }
            };
            // It pays if reading on without the gap shows fewer differences than what is there now.
            const auto cost = [&](const Step& e) { return e.c == 'X' ? PATH.x : gap_pen(PATH, e.n); };
            const auto straight = [&](i32 q0, i64 o0, i32 n) {
                if (o0 < 0 || o0 + n > all) return std::numeric_limits<i64>::max();
                const Op m{'M', u32(n)};
                return path_cost(txt, q0, o0, &m, &m + 1);
            };
            i64 before = 0, total = 0;
            for (const Step& e : step) total += cost(e);
            i32 dq;
            i64 dt;
            for (const Step& e : step) {
                const i32 q = e.q + e.run, qe = q + (e.c == 'I' ? e.n : 0);
                const i64 o = e.o + e.run, oe = o + (e.c == 'D' ? e.n : 0);
                if (e.c && e.c != 'X' && e.n >= LEAST) {
                    if (hi - q <= REST && straight(q, o, hi - q) < total - before + (A.q1 < hi ? clip : 0)) {
                        Aln B = part(A, A.q0, q, A.o0, o);
                        tail(q, hi - q, txt, o, all - o, false, clip, B.ops, dq, dt);
                        B.q1 = q + dq;
                        B.o1 = o + dt;
                        look(B);
                    }
                    if (qe - lo <= REST && straight(lo, oe - (qe - lo), qe - lo) < before + cost(e) + (A.q0 > lo ? clip : 0)) {
                        const Aln R = part(A, qe, A.q1, oe, A.o1);
                        Aln B;
                        Ops head;
                        B.txt = txt;
                        tail(lo, qe - lo, txt, 0, oe, true, clip, head, dq, dt);
                        B.q0 = qe - dq;
                        B.o0 = oe - dt;
                        for (size_t k = head.size(); k--;) push(B.ops, head[k].c, head[k].n);
                        for (const Op& x : R.ops) push(B.ops, x.c, x.n);
                        B.q1 = R.q1;
                        B.o1 = R.o1;
                        B.odd = R.odd;
                        look(B);
                    }
                }
                before += cost(e);
            }
            if (best.ops.empty()) break;
            best.line = A.line;
            A = std::move(best);
            survey();
        }
        const size_t N = step.size();
        bool any = false;
        Ops made;
        size_t next = 0;
        const auto copy = [&](size_t to) {  // steps as they are, up to the run of this one
            for (; next < to; ++next) {
                push(made, 'M', step[next].run + (step[next].c == 'X'));
                if (step[next].c != 'X') push(made, step[next].c, step[next].n);
            }
        };
        for (const auto& [x, y, head, tail] : w) {
            const Step &f = step[x], &l = step[y];
            const i32 q0 = f.q + (head ? 0 : f.run), q1 = l.q + (tail ? l.run : 0);
            const i64 o0 = f.o + (head ? 0 : f.run), o1 = l.o + (tail ? l.run : 0);
            int cost = 0;
            for (size_t k = x; k < y; ++k) cost += step[k].c == 'X' ? PATH.x : gap_pen(PATH, step[k].n);
            if (cost <= gap_pen(PATH, std::abs((o1 - o0) - (q1 - q0))) || q1 - q0 > 4096 || o1 - o0 > 4096) continue;
            if (std::any_of(A.odd.begin(), A.odd.end(), [&](const Aln::Odd& e) { return e.qa < q1 && e.qb > q0; })) continue;
            View v;
            window(q0, q1 - q0, txt, o0, i32(o1 - o0), back, v);
            // what costs more than half a bit per base is no path that shows a relation
            if (!resemble(txt, q0, q1, o0, o1) || !solve(v, int(std::min<i64>(cost, (q1 - q0 + o1 - o0) / 2)), 1 << 28)) continue;
            copy(x);
            if (!head) push(made, 'M', f.run);
            if (back) std::reverse(tmp_.begin(), tmp_.end());
            for (const Op& e : tmp_) push(made, e.c, e.n);
            next = tail ? N : y;
            any = true;
        }
        if (!any) return;
        if (next < N) {
            copy(N - 1);
            push(made, 'M', step[N - 1].run);
        }
        A.ops.swap(made);
    }

    // The alignments along a chain; extension stays within read [lo,hi). A long gap belongs into an alignment if both
    // sides are worth more than what the gap costs by the path law and than simply reading on; otherwise the chain is
    // two pieces, each as long as the path law carries it, and whether they are joined is decided with all other
    // places in view.
    void base_align(const Chain& c, i32 lo, i32 hi, std::vector<Aln>& out) {
        STADIA_CLOCK(base_align);
        out.clear();
        std::vector<Frag> s;
        const auto cfr = fr_of(c);
        for (size_t i = 0; i < cfr.size(); ++i) {  // a short fragment off the diagonal of its neighbours is a guess
            const Frag& f = frag_[size_t(cfr[i])];
            if (i && i + 1 < cfr.size() && f.n < ix_.k + 6) {
                const Frag &a = frag_[size_t(cfr[i - 1])], &b = frag_[size_t(cfr[i + 1])];
                const i64 d = f.o - f.q;
                if (d != a.o - a.q && d != b.o - b.q && b.q > a.q + a.n && b.o > a.o + a.n) continue;
            }
            s.push_back(f);
        }
        Aln A;
        i32 q = 0, dq;
        i64 o = 0, dt;
        double done = 0;  // done: bits of the fragments of this piece so far
        auto start = [&](i32 q2, i64 o2) {
            const double kept = spent_;
            const i32 from = seen_from_, to = seen_to_;
            outside_ = true;
            enough_ = false;
            spent_ = 0;
            seen_from_ = seen_to_ = q2;
            A = {};
            A.txt = s[0].txt;
            Ops head;
            const Point first = stride<true>(A, head, q2, o2, lo);
            dq = 0;
            dt = 0;
            if (!enough_) tail(lo, first.q - lo, A.txt, 0, first.o, true, rate_.clip, head, dq, dt);
            outside_ = enough_ = false;
            spent_ = kept;
            seen_from_ = from;
            seen_to_ = to;
            A.q0 = first.q - dq;
            A.o0 = first.o - dt;
            for (size_t i = head.size(); i--;) push(A.ops, head[i].c, head[i].n);
            q = q2;
            o = o2;
            done = 0;
        };
        auto finish = [&] {
            const double kept = spent_;
            const i32 from = seen_from_, to = seen_to_;
            outside_ = true;
            enough_ = false;
            spent_ = 0;
            seen_from_ = seen_to_ = q;
            const Point p = stride<false>(A, A.ops, q, o, hi);
            q = p.q;
            o = p.o;
            dq = 0;
            dt = 0;
            if (!enough_) tail(q, hi - q, A.txt, o, text_len(A.txt) - o, false, rate_.clip, A.ops, dq, dt);
            outside_ = enough_ = false;
            spent_ = kept;
            seen_from_ = from;
            seen_to_ = to;
            A.q1 = q + dq;
            A.o1 = o + dt;
            straighten(A, lo, hi);
            polish(A);
            give_up_ends(A);
            if (!A.ops.empty()) out.push_back(std::move(A));
        };
        spent_ = 0;
        dropped_ = false;
        seen_from_ = seen_to_ = s[0].q;
        start(s[0].q, s[0].o);
        for (size_t i = 0; i < s.size() && !dropped_; ++i) {
            {  // fragments on about the same diagonal are milestones: the walk passes them
                size_t j = i;
                while (j + 1 < s.size() && std::abs((s[j + 1].o - s[j + 1].q) - (s[j].o - s[j].q)) <= 4 &&
                       s[j + 1].q > s[j].q)
                    ++j;
                if (j > i && std::abs((s[i].o - s[i].q) - (o - q)) <= 4) {
                    const Frag& z = s[j];
                    const Point p = walk<false>(A, A.ops, q, o, z.q + z.n, z.o + z.n);
                    done += 2.0 * (p.q - q);
                    q = p.q;
                    o = p.o;
                    if (dropped_) break;
                    if (q >= z.q && o - q == z.o - z.q) {
                        i = j;
                        continue;
                    }
                    while (i < j && (s[i].q < q || s[i].o < o)) ++i;  // lost: on from the first fragment ahead
                }
            }
            const Frag& b = s[i];
            const i64 ov = std::max<i64>(0, std::max(q - i64(b.q), o - b.o));
            if (ov >= b.n) continue;
            const i32 q2 = b.q + i32(ov);
            const i64 o2 = b.o + ov, g = std::abs((o2 - o) - (q2 - q));
            bool leap = false;
            if (g > 64) {
                const double price = double(gap_pen(PATH, g) - g);
                double rest = 2.0 * double(b.n - ov);
                for (size_t k = i + 1; k < s.size(); ++k)
                    rest += 2.0 * std::min(s[k].n, std::max(0, s[k].q + s[k].n - s[k - 1].q - s[k - 1].n));
                leap = rest <= price || done <= price;
                if (!leap) {
                    Ops t;
                    leap = rest - price <=
                           double(tail(q, hi - q, A.txt, o, text_len(A.txt) - o, false, rate_.clip, t, dq, dt));
                }
                if (!leap) {
                    Ops t;
                    leap = done - price <= double(tail(lo, q2 - lo, A.txt, 0, o2, true, rate_.clip, t, dq, dt));
                }
            }
            if (leap) {
                finish();
                if (!dropped_) start(q2, o2);
                if (dropped_) break;
            } else {
                fill(A, q, o, q2, o2);
                if (dropped_) break;
            }
            push(A.ops, 'M', b.n - ov);
            q = b.q + b.n;
            o = b.o + b.n;
            done += 2.0 * double(b.n - ov);
        }
        if (!dropped_) finish();
        if (dropped_) out.clear();
    }
    std::pair<i64, i64> repeat_of(const Aln& A) const {  // the tandem repeat that holds all of the text of an
                                                         // alignment, in its coordinates; empty if there is none
        const u64 T = text_begin(A.txt);
        const bool rev = A.txt & 1;
        constexpr u64 SIDE = 30;
        const u64 a = rev ? 2 * g_.G - (T + u64(A.o1)) : T + u64(A.o0),
                  b = rev ? 2 * g_.G - (T + u64(A.o0)) : T + u64(A.o1);
        const size_t i = td_.first(a);
        if (i >= td_.iv.size() || td_.iv[i].beg > a + SIDE || td_.iv[i].end + SIDE < b) return {0, 0};
        const auto& v = td_.iv[i];
        return rev ? std::pair{i64(2 * g_.G - v.end - T), i64(2 * g_.G - v.beg - T)}
                   : std::pair{i64(v.beg - T), i64(v.end - T)};
    }
    // How far an end reaches is decided base by base. A difference in bases of good quality is one between two genomes, and
    // how rare those are is known for this sample: what lies behind more of them than its matches make good is other
    // sequence.
    struct Bits {
        double hit, miss, gap;
        double real, real_gap;  // the chance that a mismatch or a gap is none of the sequencer
    };
    std::array<Bits, 256> ends_worth_{};  // see set_scale
    // Behind a cut lies other sequence: one end in a hundred has that, at any of its bases. A single difference at the last base
    // is a difference.
    static constexpr double CUT = 7;
    void give_up_ends(Aln& A, bool main = false) {
        constexpr double DEEP_IN = 200;  // bits: so much behind an end, it is not looked at again
        i32 cut[2] = {A.q0, A.q1};
        for (int side = 0; side < 2 && !A.ops.empty(); ++side) {
            i32 q = side ? A.q1 : A.q0;
            i64 o = side ? A.o1 : A.o0;
            double sum = 0, least = 0;
            for (size_t i = 0; i < A.ops.size() && sum < least + DEEP_IN; ++i) {
                const Op& e = A.ops[side ? A.ops.size() - 1 - i : i];
                if (e.c != 'M') {
                    const u8 w = Q_.qual[size_t(std::clamp(side ? q - 1 : q, 0, Q_.n - 1))];
                    sum -= std::min(Law::gap(Law::GERM, double(e.n)), ends_worth_[w].gap + 2.0 * (e.n - 1));
                    if (e.c == 'I') q += side ? -i32(e.n) : i32(e.n);
                    else o += side ? -i64(e.n) : i64(e.n);
                    continue;
                }
                for (i32 b = 0; b < i32(e.n) && sum < least + DEEP_IN; b += 32) {
                    const i32 n = std::min(32, i32(e.n) - b);
                    const u64 d = side ? differ(A.txt, q - n, o - n) : differ(A.txt, q, o);
                    for (i32 k = 0; k < n; ++k) {
                        const i32 at = side ? q - 1 - k : q + k, bit = side ? n - 1 - k : k;
                        const Bits& x = ends_worth_[Q_.qual[size_t(at)]];
                        const bool bad = d >> (2 * bit) & 1;
                        sum += bad ? x.miss : x.hit;
                        if (bad && sum < least) {
                            least = sum;
                            cut[side] = side ? at : at + 1;
                        }
                    }
                    q += side ? -n : n;
                    o += side ? -n : n;
                }
            }
            if (least + (side ? A.q1 == Q_.n : !A.q0) * (rate_.clip + CUT) >= 0) cut[side] = side ? A.q1 : A.q0;
        }
        if (cut[0] == A.q0 && cut[1] == A.q1) return;
        if (main && cut[0] >= cut[1]) return;  // nothing would be left: the place has been chosen, so the read is shown there as it is
        const u32 line = A.line;
        A = cut[0] < cut[1] ? part(A, cut[0], cut[1]) : Aln{};
        A.line = line;
    }
    void polish(Aln& A) {  // matches at both ends, gaps in their place
        while (!A.ops.empty() && A.ops.back().c != 'M') {
            if (A.ops.back().c == 'I') A.q1 -= i32(A.ops.back().n);
            else A.o1 -= A.ops.back().n;
            A.ops.pop_back();
        }
        size_t z = 0;
        while (z < A.ops.size() && A.ops[z].c != 'M') {
            if (A.ops[z].c == 'I') A.q0 += i32(A.ops[z].n);
            else A.o0 += A.ops[z].n;
            ++z;
        }
        A.ops.erase(A.ops.begin(), A.ops.begin() + i64(z));
        settle(A);
        replaced_too(A);
    }
    // Sequence in the place of other sequence is unrelated, whoever found it. Matches between large insertions and
    // deletions separate them only if they are more than chance provides: the best run that two unrelated sequences of
    // n and m bases share is worth about log2(nm) bits. What a run is worth depends on the qualities of its bases.
    void replaced_too(Aln& A) {
        const auto big = [](const Op& e) { return e.c != 'M' && e.n >= LARGE; };
        bool more = false, less = false;
        for (const Op& e : A.ops)
            if (big(e)) (e.c == 'I' ? more : less) = true;
        if (!more || !less) return;
        struct Group {
            size_t a, b;     // from this operation to that one
            i32 qa, qb;
            i64 oa, ob;
            double in, out;  // inserted and deleted bases
            double run;      // the best run of matches behind it
            bool odd = false;  // sequence in the place of other sequence
        };
        std::vector<Group> z;
        const auto& T = worths();
        constexpr double SURE = 64;  // beyond any chance
        i32 q = A.q0;
        i64 o = A.o0;
        double S = 0;
        for (size_t i = 0; i < A.ops.size(); ++i) {
            const Op e = A.ops[i];
            const i32 x = e.c == 'D' ? 0 : i32(e.n);
            const i64 y = e.c == 'I' ? 0 : i64(e.n);
            if (big(e)) {
                z.push_back({i, i, q, q + x, o, o + y, double(x), double(y), 0});
                S = 0;
            } else if (!z.empty() && z.back().run < SURE) {
                double& best = z.back().run;
                if (e.c == 'M') {
                    for (i32 b = 0; b < x && best < SURE; b += 32) {
                        const u64 d = differ(A.txt, q + b, o + b);
                        for (i32 k = 0; k < 32 && b + k < x; ++k) {
                            const Worth& t = T[Q_.qual[size_t(q + b + k)]];
                            S = std::max(0.0, S + (d >> (2 * k) & 1 ? t.miss : t.hit));
                            best = std::max(best, S);
                        }
                    }
                } else S = std::max(0.0, S - gap_loss(worst(q, x), e.n));
            }
            q += x;
            o += y;
        }
        for (bool any = true; any;) {
            any = false;
            for (size_t k = 0; k + 1 < z.size(); ++k) {
                Group &a = z[k], &b = z[k + 1];
                if (a.run > std::log2(std::max(1.0, a.in + b.in) * std::max(1.0, a.out + b.out))) continue;
                b = {a.a, b.b, a.qa, b.qb, a.oa, b.ob, a.in + b.in, a.out + b.out, b.run};
                z.erase(z.begin() + i64(k));
                any = true;
            }
        }
        for (Group& g : z) {
            if (!(g.in > 0 && g.out > 0)) continue;
            const i64 by = i64(g.in + g.out);  // unless the new bases are copies of what stands beside them
            g.odd = !resemble(A.txt, g.qa, g.qb, std::max<i64>(0, g.oa - by), std::min(text_len(A.txt), g.ob + by));
        }
        Ops P;  // the path with unrelated stretches as one insertion and one deletion
        size_t i = 0;
        for (Group& g : z) {
            for (; i < g.a; ++i) P.push_back(A.ops[i]);
            const size_t a = P.size();
            if (g.odd) {
                P.push_back({'I', u32(g.qb - g.qa)});
                P.push_back({'D', u32(g.ob - g.oa)});
                i = g.b + 1;
            } else
                for (; i <= g.b; ++i) P.push_back(A.ops[i]);
            g.a = a;
            g.b = P.size() - 1;
        }
        for (; i < A.ops.size(); ++i) P.push_back(A.ops[i]);
        // Where the qualities announce more errors than the path law can bear, large insertions and deletions that make up
        // for each other may be nothing but noise. By the qualities the path that expects errors everywhere is then the
        // better one, and it is shown.
        const size_t N = z.size();
        std::vector<Ops> line(N);     // instead of the groups from this one ...
        std::vector<size_t> upto(N);  // ... to that one, if it is not empty
        // what is gained by the other path from group a to group b
        const auto gain = [&](size_t a, size_t b, Ops& ops) {
            bool in = false, out = false;
            for (size_t k = a; k <= b; ++k) {
                in |= z[k].in > 0;
                out |= z[k].out > 0;
                if (exact(z[k].qa, z[k].qb)) return 0.0;
            }
            if (!in || !out || !through(A.txt, z[a].qa, z[b].qb - z[a].qa, z[a].oa, z[b].ob - z[a].oa, ops)) return 0.0;
            return honest(A.txt, z[a].qa, z[a].oa, ops.data(), ops.data() + ops.size()) -
                   honest(A.txt, z[a].qa, z[a].oa, P.data() + z[a].a, P.data() + z[b].b + 1);
        };
        for (size_t a = 0, b; a < N; a = b + 1) {
            for (b = a; b + 1 < N && noisy(z[b].qb, z[b + 1].qa);) ++b;  // only noise separates them
            if (Ops ops; gain(a, b, ops) > 0) {
                line[a] = std::move(ops);
                upto[a] = b;
                continue;
            }
            if (b - a < 1) continue;
            // not all of it is noise: single groups and pairs of neighbours, those that gain most together
            const size_t M = b - a + 1;
            std::vector<double> best(M + 1, 0.0);
            std::vector<Ops> one(M), two(M);
            std::vector<u8> how(M + 1, 0);  // how many groups the last line covers
            for (size_t k = 0; k < M; ++k) {
                best[k + 1] = best[k];
                if (const double g = gain(a + k, a + k, one[k]); g > 0) {
                    best[k + 1] = best[k] + g;
                    how[k + 1] = 1;
                }
                if (!k || M == 2) continue;
                if (const double g = gain(a + k - 1, a + k, two[k]); g > 0 && best[k - 1] + g > best[k + 1]) {
                    best[k + 1] = best[k - 1] + g;
                    how[k + 1] = 2;
                }
            }
            for (size_t k = M; k; k -= std::max<size_t>(1, how[k])) {
                if (!how[k]) continue;
                line[a + k - how[k]] = std::move(how[k] == 2 ? two[k - 1] : one[k - 1]);
                upto[a + k - how[k]] = a + k - 1;
            }
        }
        Ops out;
        i = 0;
        for (size_t k = 0; k < N; ++k) {
            const Group& g = z[k];
            if (!line[k].empty()) {
                for (; i < g.a; ++i) push(out, P[i].c, P[i].n);
                for (const Op& f : line[k]) push(out, f.c, f.n);
                k = upto[k];
                std::erase_if(A.odd, [&](const Aln::Odd& w) { return w.llr == 0 && w.qa >= g.qa && w.qb <= z[k].qb; });
                i = z[k].b + 1;
            } else if (g.odd && std::none_of(A.odd.begin(), A.odd.end(), [&](const Aln::Odd& w) { return w.qa < g.qb && w.qb > g.qa; })) {
                A.odd.push_back({g.qa, g.qb, g.oa, g.ob, 0});
                std::sort(A.odd.begin(), A.odd.end(), [](const Aln::Odd& a, const Aln::Odd& b) { return a.qa < b.qa; });
            }
        }
        for (; i < P.size(); ++i) push(out, P[i].c, P[i].n);
        A.ops.swap(out);
    }
    // The best path at a place. A stretch is certain if no other path would leave it: outside of tandem
    // repeats and of gaps that could as well lie elsewhere, as soon as its matches weigh SOLID bits, and up to the next difference
    // between the two genomes, for there another path may fit better. An error of the sequencer only costs what its quality says.
    // What lies between two certain stretches is aligned as a whole, if matches prove nothing in a part of it and another path could
    // cost less: at a place that is yet to be compared with others by the law by which they are compared, and between its ends; at a
    // place that has been chosen by the law of repeats (COPY), ends included.
    static constexpr double SOLID = 96;
    struct Doubtful {
        i64 a, b;          // on the text
        bool front, open;  // the read begins or ends in it
        bool copy;         // and does so where matches prove nothing
    };
    std::vector<Step> step_;
    std::vector<Doubtful> doubt_;
    std::vector<Span> exact_;                                // of the read: here the path is the best one
    std::vector<std::pair<i64, i64>> loose_, array_, weak_;  // stretches of the text in which matches prove nothing, those too long to be solved, both
    static bool within(const std::vector<std::pair<i64, i64>>& s, i64 o) {  // s: disjoint, in order
        const auto v = std::upper_bound(s.begin(), s.end(), o, [](i64 x, const auto& y) { return x < y.first; });
        return v != s.begin() && o < v[-1].second;
    }
    bool exact(i32 a, i32 b) const {
        const auto s = std::upper_bound(exact_.begin(), exact_.end(), a, [](i32 x, const Span& s) { return x < s.first; });
        return s != exact_.begin() && s[-1].second >= b;
    }
    void doubts(const Aln& A, i32 lo, i32 hi) {
        constexpr i64 SIDE = 12, MOST = 12000;
        constexpr i32 LEAST = 20;  // bases of a gap that could move
        doubt_.clear();
        const u64 T = text_begin(A.txt);
        const bool rev = A.txt & 1;
        const u64 f0 = rev ? 2 * g_.G - (T + u64(A.o1)) : T + u64(A.o0), f1 = rev ? 2 * g_.G - (T + u64(A.o0)) : T + u64(A.o1);
        loose_.clear();
        array_.clear();
        for (size_t i = td_.first(f0); i < td_.iv.size() && td_.iv[i].beg < f1; ++i) {
            const auto& v = td_.iv[i];
            (v.end - v.beg <= u64(MOST) ? loose_ : array_).push_back({i64(rev ? 2 * g_.G - v.end - T : v.beg - T), i64(rev ? 2 * g_.G - v.beg - T : v.end - T)});
        }
        if (loose_.empty()) {
            bool any_cand = false;
            for (const Op& e : A.ops)
                if ((e.c == 'I' || e.c == 'D') && i32(e.n) >= LEAST) { any_cand = true; break; }
            for (size_t k = 0; !any_cand && k < A.odd.size(); ++k)
                if (A.odd[k].llr == 0) any_cand = true;
            if (!any_cand) return;
        }
        steps(A, step_);
        if (step_.size() == 1 && A.q0 - lo < i32(LARGE) && hi - A.q1 < i32(LARGE)) return;
        const auto unite = [](std::vector<std::pair<i64, i64>>& s) {
            std::sort(s.begin(), s.end());
            size_t n = 0;
            for (const auto& v : s)
                if (n && v.first <= s[n - 1].second) s[n - 1].second = std::max(s[n - 1].second, v.second);
                else s[n++] = v;
            s.resize(n);
        };
        unite(array_);
        for (const Step& e : step_)
            if ((e.c == 'I' || e.c == 'D') && e.n >= LEAST) {
                const i32 q = e.q + e.run, x = e.c == 'I' ? e.n : 0;
                const i64 o = e.o + e.run, y = e.c == 'D' ? e.n : 0;
                const i32 before = likes(A.txt, q + x, o + y, true), behind = likes(A.txt, q, o, false);
                if (before + behind > 0 && !within(array_, std::min(o, o + y - 1)) && !within(array_, std::max(o, o + y - 1))) loose_.push_back({o - before, o + y + behind});
            }
        for (const auto& e : A.odd)
            if (e.llr == 0) loose_.push_back({e.oa, e.ob});
        unite(loose_);
        weak_ = loose_;
        weak_.insert(weak_.end(), array_.begin(), array_.end());
        unite(weak_);

        // The walk begins at the left end of the contig (see against), so that both strands show the same stretches.
        const bool back = against(A.txt);
        const i64 Q = i64(A.q0) + A.q1;
        const i64 O = A.o0 + A.o1;
        if (back) {
            std::reverse(step_.begin(), step_.end());
            for (size_t i = 0; i < step_.size(); ++i) {
                Step& e = step_[i];
                const bool more = i + 1 < step_.size();
                e = {i32(Q - e.q - e.run), e.run, O - e.o - e.run, more ? step_[i + 1].c : char(0), more ? step_[i + 1].n : 0};
            }
            std::reverse(loose_.begin(), loose_.end());
            for (auto& v : loose_) v = {O - v.second, O - v.first};
        }
        struct Sum {  // of the differences: what they cost, and inserted bases less deleted ones
            int cost = 0;
            i64 net = 0;
        } sum, cut;  // since the last certain base, and up to the next one
        Doubtful w{A.o0, 0, true, false, false};
        double bits = 0;  // of the matches on the present diagonal, at most SOLID
        bool sure = false;
        i64 first = -1, next = -1;  // where they begin, and the first base behind that is certain if they come to weigh enough
        size_t at = 0;
        const auto close = [&](i64 end, bool open, const Sum& s) {
            w.b = end;
            w.open = open;
            w.copy = (w.front && within(loose_, A.o0)) || (open && within(loose_, A.o1 - 1));
            const bool more = w.copy && (w.front != back ? A.q0 - lo : hi - A.q1) >= i32(LARGE);
            const int least = w.copy ? 0 : w.front || open ? gap_pen(COPY, 1) : s.net ? gap_pen(COPY, std::abs(s.net)) : 2 * gap_pen(COPY, 1);  // of any other path
            while (at < loose_.size() && loose_[at].second <= w.a + (w.front ? 0 : SIDE)) ++at;
            if ((s.cost > least || more) && at < loose_.size() && loose_[at].first < w.b - (open ? 0 : SIDE)) doubt_.push_back(w);
        };
        const auto lose = [&] {
            bits = 0;
            sure = false;
            first = next = -1;
        };
        const auto match = [&](i64 from, i64 to) {
            if (!sure && first < 0) first = from;
            if (!sure && next < 0 && to > first + SIDE) {
                next = std::max(from, first + SIDE);
                cut = sum;
            }
            bits = std::min(SOLID, bits + 2.0 * double(to - from));
            if (bits < SOLID) return;
            if (!sure) close(next, false, cut);
            sure = true;
            w = {std::max(from, to - SIDE), 0, false, false, false};
            sum = {};
        };
        const auto pay = [&](const Step& e) {
            const auto qual = [&](i32 q) { return Q_.qual[size_t(std::clamp<i64>(back ? Q - 1 - q : q, 0, Q_.n - 1))]; };
            const i32 q = e.q + e.run;
            const Bits& b = ends_worth_[e.c == 'X' ? qual(q) : e.c == 'I' ? std::min(qual(q), qual(q + e.n - 1)) : std::min(qual(q - 1), qual(q))];
            sum.cost += e.c == 'X' ? COPY.x : gap_pen(COPY, e.n);
            sum.net += e.c == 'I' ? e.n : e.c == 'D' ? -e.n : 0;
            bits -= e.c == 'X' ? SOLID * b.real - b.miss : SOLID * b.real_gap + std::min(Law::gap(Law::GERM, double(e.n)), b.gap + 2.0 * (e.n - 1));
            if (bits <= 0) lose();
        };
        size_t z = 0;
        for (const Step& e : step_) {
            const i64 end = e.o + e.run;
            i64 from = e.o;
            for (; z < loose_.size() && loose_[z].second <= from; ++z) {}
            for (size_t k = z; from < end; ++k) {
                const i64 to = k < loose_.size() ? std::min(end, loose_[k].first) : end;
                if (from < to) match(from, to);
                if (to == end) break;
                lose();
                from = loose_[k].second;
            }
            if (!e.c) break;
            if (within(loose_, end)) lose();
            pay(e);
        }
        if (bits < SOLID) close(A.o1, true, sum);
        if (!back) return;
        std::reverse(doubt_.begin(), doubt_.end());
        for (Doubtful& d : doubt_) d = {O - d.b, O - d.a, d.open, d.front, d.copy};
    }
    // The law of repeats for a stretch of the read: a difference costs what it costs between two copies, unless the bases are so
    // bad that an error is more likely. The worse they are, the more of the gaps are errors of single bases and no copies, so step
    // by step the law of all other paths takes over, wholly where the evidence of a base is halved. In steps of a factor of
    // sqrt(2), so that reads of the same kind show the same path.
    static constexpr double BIT = 4;
    Pen law_ = COPY;
    void set_law(i32 a, i32 b) {
        double s = 0;
        for (i32 q = a; q < b; ++q) {
            const Bits& e = ends_worth_[Q_.qual[size_t(q)]];
            s += std::min(1.0, BIT * (e.hit - e.miss) / COPY.x);
        }
        const double less = a < b && s > 0 ? std::exp2(0.5 * std::clamp(std::round(2 * std::log2(s / (b - a))), -6.0, 0.0)) : 1.0;
        const double w = std::min(1.0, 2 * (1 - less));
        const auto both = [&](double copy, double path) { return (1 - w) * copy + w * less * BIT * path; };
        // the kernels count in twos: a further base of a gap costs an odd number, all else an even one
        const auto even = [](double x) { return 2 * int(std::lround(0.5 * x)); };
        const auto odd = [&](double x) { return std::max(1, even(x - 1) + 1); };
        law_ = COPY;
        law_.x = even(both(less * COPY.x, PATH.x));
        law_.e1 = odd(both(COPY.e1, PATH.e1));
        law_.o1 = even(both(less * gap_pen(COPY, 1), PATH.o1 + PATH.e1) - law_.e1);
        law_.o2 = even(both(COPY.o2, PATH.o2));
        law_.e2 = odd(both(COPY.e2, PATH.e2));
    }
    int cost(const View& v, const Ops& p, const Pen& law) const {
        int s = 0;
        i32 i = 0, j = 0;
        for (const Op& e : p) {
            s += e.c == 'M' ? law.x * hamming(v, i, j, i32(e.n)) : gap_pen(law, e.n);
            if (e.c != 'D') i += i32(e.n);
            if (e.c != 'I') j += i32(e.n);
        }
        return s;
    }
    void mend(Aln& A, i32 lo, i32 hi, bool chosen = true, int turns = 2) {
        STADIA_CLOCK(mend);
        exact_.clear();
        doubts(A, lo, hi);
        if (doubt_.empty()) return;
        const bool back = against(A.txt);
        Ops out, in;
        i32 q = A.q0;
        i64 o = A.o0;
        size_t i = 0;
        u32 used = 0;
        const auto take = [&](i64 to, Ops& into) {  // the path as it is, up to there
            while (i < A.ops.size() && o < to) {
                const Op& e = A.ops[i];
                const u32 k = e.c == 'M' ? u32(std::min<i64>(e.n - used, to - o)) : e.n;
                push(into, e.c, k);
                if (e.c != 'D') q += i32(k);
                if (e.c != 'I') o += k;
                if (e.c != 'M' || (used += k) == e.n) ++i, used = 0;
            }
        };
        bool grown = false;
        for (const Doubtful& w : doubt_) {
            take(w.a, out);
            const i32 qa = q;
            const i64 oa = o;
            in.clear();
            take(w.b, in);
            i32 x = q - qa;
            i64 y = o - oa;
            if ((w.front && w.open) || ((w.front || w.open) && !chosen)) {  // neither side is certain
                append(out, in, false);
            } else if (w.front) {
                Ops p;
                append(p, in, true);
                if (last_stretch(A.txt, q, o, true, w.copy, qa - lo, p, x, y)) exact_.push_back({q - x, q});
                A.q0 = q - x;
                A.o0 = o - y;
                grown |= A.q0 < qa;
                append(out, p, true);
            } else if (w.open) {
                if (last_stretch(A.txt, qa, oa, false, w.copy, hi - q, in, x, y)) exact_.push_back({qa, qa + x});
                grown |= qa + x > q;
                q = qa + x;
                o = oa + y;
                append(out, in, false);
            } else {
                const bool strange = std::any_of(A.odd.begin(), A.odd.end(), [&](const Aln::Odd& e) { return e.llr == 0 && e.qa >= qa && e.qb <= q && e.oa >= oa && e.ob <= o; });
                if (chosen) set_law(qa, q);
                else law_ = PATH;
                if (!strange && x > 0 && y > 0 && !Q_.has_n && oa >= 0 &&
                    law_.x >= 1 && law_.o1 >= 1 && (law_.o2 >= 1)) {
                    const u64 T_m = text_begin(A.txt);
                    if (inside(T_m + u64(oa), T_m + u64(oa + y))) {
                        const i64 g_m = std::abs(i64(x) - y);
                        const i32 m_min = i32(std::min<i64>(x, y));
                        i32 pre = 0;
                        while (pre < m_min) {
                            const i32 chunk = std::min(32, m_min - pre);
                            const u64 d = mism_bits(get32(Q_.f(), qa + pre) ^ g_.text32(i64(T_m) + oa + pre)) & low_bases(chunk);
                            if (d) {
                                pre += std::countr_zero(d) >> 1;
                                break;
                            }
                            pre += chunk;
                        }
                        i32 suf = 0;
                        while (suf < m_min) {
                            const i32 chunk = std::min(32, m_min - suf);
                            u64 d = mism_bits(get32(Q_.f(), i64(qa) + x - suf - 32) ^ g_.text32(i64(T_m) + oa + y - suf - 32));
                            if (chunk < 32) d &= ~low_bases(32 - chunk);
                            if (d) {
                                suf += std::countl_zero(d) >> 1;
                                break;
                            }
                            suf += chunk;
                        }
                        if (pre + suf >= m_min) {  // everything fits with one gap: no path is cheaper than that gap alone
                            const int opt_c = gap_pen(law_, g_m);
                            const View v_dim{nullptr, x, nullptr, i32(y)};
                            if (Grid::cells(v_dim, law_, opt_c + 1) <= Grid::MOST) {
                                const double ub_cap = chosen ? double(1 << 28)
                                                             : (gap_pen(PATH, int(g_m)) + Law::gap(Law::GERM, double(x)) +
                                                                Law::gap(Law::GERM, double(y)) + soft_ * double(m_min));
                                if (int(ub_cap) > opt_c) {
                                    exact_.push_back({qa, q});
                                    if (g_m == 0) {
                                        push(out, 'M', u32(x));
                                    } else {
                                        const i32 lead_fwd = back ? pre : (m_min - suf);
                                        push(out, 'M', u32(lead_fwd));
                                        push(out, i64(x) > y ? 'I' : 'D', u32(g_m));
                                        push(out, 'M', u32(m_min - lead_fwd));
                                    }
                                } else {
                                    append(out, in, false);
                                }
                                continue;
                            }
                        }
                        if (g_m == 0 && in.size() == 1 && in[0].c == 'M') {
                            int m_mm = 0;
                            for (i32 b = pre; b < x - suf; b += 32)
                                m_mm += std::popcount(mism_bits(get32(Q_.f(), qa + b) ^ g_.text32(i64(T_m) + oa + b)) &
                                                      low_bases(std::min(32, (x - suf) - b)));
                            const int was_cost = law_.x * m_mm;
                            if (was_cost < 2 * gap_pen(law_, 1)) {
                                double most_m = double(was_cost + 1);
                                if (!chosen) most_m = std::min(most_m, gap_pen(PATH, 0) + Law::gap(Law::GERM, double(x)) + Law::gap(Law::GERM, double(y)) + soft_ * double(x));
                                if (int(most_m) > was_cost) exact_.push_back({qa, q});
                                append(out, in, false);
                                continue;
                            }
                        }
                    }
                }
                const bool use_mm = !strange && (x >= 64 || y >= 64);
                u64 in_hash = 0;
                if (use_mm) {
                    in_hash = 14695981039346656037ULL ^ in.size();
                    for (const Op& op : in) {
                        in_hash = (in_hash ^ u64(u8(op.c))) * 1099511628211ULL;
                        in_hash = (in_hash ^ u64(op.n)) * 1099511628211ULL;
                    }
                    for (const MendMemo& mm : mend_memo_) {
                        if (mm.txt == A.txt && mm.qa == qa && mm.x == x && mm.oa == oa && mm.y == y &&
                            mm.chosen == chosen && mm.in_size == u32(in.size()) && mm.in_hash == in_hash && mm.in_ops == in) {
                            if (mm.better) {
                                exact_.push_back({qa, q});
                                append(out, mm.res_ops, back);
                            } else {
                                append(out, in, false);
                            }
                            goto mend_next;
                        }
                    }
                }
                {
                    Ops was;
                    append(was, in, back);
                    View v;
                    window(qa, x, A.txt, oa, i32(y), back, v);
                    double most = strange ? 1 << 24 : cost(v, was, law_) + 1;
                    // Where a read costs more than half of what its bases are worth, on top of its own errors, it does not belong here, and
                    // no other path will change that.
                    if (!chosen) most = std::min(most, gap_pen(PATH, int(std::abs(i64(x) - y))) + Law::gap(Law::GERM, double(x)) + Law::gap(Law::GERM, double(y)) + soft_ * double(std::min<i64>(x, y)));
                    bool better = x > 0 && y > 0 && solve(v, int(most), 1 << 28, law_);
                    if (better && strange) better = evidence(v, tmp_) > evidence(v, was);  // a part was given up as unrelated: is this more likely?
                    if (use_mm && mend_memo_.size() < 256)
                        mend_memo_.push_back({A.txt, qa, x, oa, y, chosen, better, u32(in.size()), in_hash, in, better ? tmp_ : Ops{}});
                    if (better) {
                        exact_.push_back({qa, q});
                        append(out, tmp_, back);
                    } else append(out, in, false);
                }
            mend_next:;
            }
        }
        if (!doubt_.back().open) take(A.o1, out);
        A.q1 = q;
        A.o1 = o;
        A.ops.swap(out);
        std::erase_if(A.odd, [&](const Aln::Odd& e) { return e.qa < A.q0 || e.qb > A.q1 || exact(e.qa, e.qb); });
        if (grown && turns) mend(A, lo, hi, chosen, turns - 1);  // it goes on: now both sides may be certain
    }
    // The last stretch of a path, from the last certain base (q, o) outwards: p, over x bases of the read and y of the text;
    // `rest` bases of the read follow that no path explains. In a repeat (copy) they may belong to it behind a large gap.
    // True: this is another path, or a shorter one.
    bool last_stretch(u32 txt, i32 q, i64 o, bool back, bool copy, i32 rest, Ops& p, i32& x, i64& y) {
        STADIA_CLOCK(last_stretch);
        constexpr i32 REACH = 1024;
        const int clip = int(BIT) * rate_.clip;
        const i64 room = back ? o : text_len(txt) - o;
        View v;
        window(back ? q - x : q, x, txt, back ? o - y : o, i32(y), back, v);
        set_law(back ? q - x : q, back ? q : q + x);
        const int spent = cost(v, p, law_);
        End best = end_of(p, txt, q, o, back, rest);
        bool better = false;
        for (i32 far = !copy || rest < i32(LARGE) ? 0 : std::min(rest, REACH); !better; far = 0) {  // with these bases and without
            if (far || spent > gap_pen(law_, 1)) {
                const int loss = int(i64(x) - y + spent + 2 * i64(far) + (far ? clip : 0));  // against a read that fits, 2 a base
                i32 g = 0;                                                                   // no deletion longer than this can win
                for (i32 s = 1 << 13; s; s >>= 1)
                    if (gap_pen(law_, g + s) - (g + s) < loss) g += s;
                const i32 ty = i32(std::min<i64>(room, i64(x) + far + g + 1));
                window(back ? q - x - far : q, x + far, txt, back ? o - ty : o, ty, back, v);
                i32 used = 0;
                if (solve_open(v, loss, used))
                    if (const End e = end_of(tmp_, txt, q, o, back, rest - far); e.worth >= best.worth) {
                        best = e;
                        p = tmp_;
                        x += far;
                        rest -= far;
                        better = true;
                    }
            }
            if (!far) break;
        }
        if (!better && best.x == x) return false;
        p.resize(std::min(p.size(), best.op + (best.part > 0)));
        if (best.part) p[best.op].n = best.part;
        const bool whole = best.x == x;
        x = best.x;
        y = best.y;
        if (better && whole && rest > 0) {
            Ops more;
            i32 dq;
            i64 dt;
            const i32 qe = back ? q - x : q + x;
            const i64 oe = back ? o - y : o + y;
            if (tail(back ? qe - rest : qe, rest, txt, back ? 0 : oe, back ? oe : text_len(txt) - oe, back, rate_.clip, more, dq, dt); dq > 0) {
                append(p, more, false);
                x += dq;
                y += dt;
            }
        }
        return true;
    }
    // How far an end is shown: as far as it is worth most, base by base. In a repeat, and behind a gap as long as the bases would
    // fit without it about as well, another path could explain a match, too: there it is worth half a bit. And n bases behind an
    // insertion of n bases in a repeat could be the inserted ones: they say nothing.
    struct End {
        double worth = 0;
        size_t op = 0;  // the path up to this operation, and `part` bases of it
        u32 part = 0;
        i32 x = 0;
        i64 y = 0;
    };
    End end_of(const Ops& p, u32 txt, i32 q, i64 o, bool back, i32 rest) const {
        constexpr double WEAK = 0.5;
        End top;
        double s = 0;
        i32 a = 0, vague = 0, none = 0;  // bases of the read behind (q, o); up to there they would fit without a gap; could be inserted ones
        i64 b = 0;
        size_t z = 0;
        const size_t Z = weak_.size();
        const auto weak = [&](i64 v) {  // the base behind v bases of the text lies in a repeat; v never falls
            if (back) {
                while (z < Z && o - 1 - v < weak_[Z - 1 - z].first) ++z;
                return z < Z && o - 1 - v < weak_[Z - 1 - z].second;
            }
            while (z < Z && weak_[z].second <= o + v) ++z;
            return z < Z && weak_[z].first <= o + v;
        };
        for (size_t i = 0; i < p.size(); ++i) {
            const i32 n = i32(p[i].n);
            if (p[i].c == 'M')
                for (i32 k = 0; k < n; k += 32) {
                    const i32 m = std::min(32, n - k), u = a + k;
                    const u64 d = back ? differ(txt, q - u - m, o - b - k - m) : differ(txt, q + u, o + b + k);
                    for (i32 h = 0; h < m; ++h) {
                        const Bits& e = ends_worth_[Q_.qual[size_t(back ? q - u - h - 1 : q + u + h)]];
                        const bool w = weak(b + k + h) || u + h < vague;
                        if (d >> (2 * (back ? m - 1 - h : h)) & 1) {
                            s += w ? std::max(WEAK - COPY.x / BIT, e.miss) : e.miss;
                            continue;
                        }
                        s += !w ? e.hit : u + h < none ? 0 : std::min(WEAK, e.hit);
                        if (s > top.worth) top = {s, i, u32(k + h + 1), a + k + h + 1, b + k + h + 1};
                    }
                }
            else {
                const Bits& e = ends_worth_[Q_.qual[size_t(std::clamp(back ? q - a - 1 : q + a, 0, Q_.n - 1))]];
                s -= std::min(Law::gap(Law::GERM, double(n)), e.gap + 2.0 * (n - 1));
                vague = std::max(vague, a + likes(txt, back ? q - a : q + a, back ? o - b : o + b, back));
                if (p[i].c == 'I') none = std::max(none, a + 2 * n);
            }
            if (p[i].c != 'D') a += n;
            if (p[i].c != 'I') b += n;
        }
        // A read that is used up has no junction there, and one that stops to fit has: see give_up_ends.
        if (const double all = s + (rest > 0 ? 0 : rate_.clip + CUT); all >= top.worth && !p.empty()) top = {all, p.size(), 0, a, b};
        return top;
    }

    // how far a gap can move without changing the alignment of any base; bounded by the matched stretches around it
    int slide(const Aln& A, char c, i32 q, i64 o, i32 g, int room, bool left) const {
        const u64 T = text_begin(A.txt);
        int s = 0;
        auto tb = [&](i64 x) { return g_.in_segment(T + u64(x)) ? g_.base(T + u64(x)) : 4; };
        if (c == 'D') {
            if (left)
                while (s < room && tb(o - 1 - s) == tb(o + g - 1 - s)) ++s;
            else
                while (s < room && tb(o + s) == tb(o + g + s)) ++s;
        } else {
            if (left)
                while (s < room && Q_.code[size_t(q - 1 - s)] == Q_.code[size_t(q + g - 1 - s)]) ++s;
            else
                while (s < room && Q_.code[size_t(q + s)] == Q_.code[size_t(q + g + s)]) ++s;
        }
        return s;
    }
    struct Count {
        double sub = 0, gap = 0, paired = 0;
    };
    // What inserted bases would be worth at their place. Where they repeat what lies beside them, any of the copies can be the
    // inserted one, and all but the first are known from the read itself: the gap may lie at either end of the repeat.
    double inserted(const Aln& A, i32 q, i32 n) const {
        double least = fall(q, q + n);
        if (known_.empty() || n < 32) return least;
        for (int side = 0; side < 2; ++side)
            for (i32 at = q;;) {
                at += side ? 32 : -32;
                if (at < A.q0 || at + n > A.q1) break;
                const i32 from = side ? at - 32 : at;
                if (std::popcount(mism_bits(get32(Q_.f(), from) ^ get32(Q_.f(), i64(from) + n))) > 4) break;
                least = std::min(least, fall(at, at + n));
            }
        return least;
    }
    // Lists the differences of an alignment with the bits that each costs under the read's rates; a gap counts once
    // for all of its equivalent placements. The score is what the matching bases are worth less these costs. An odd
    // stretch is one difference.
    double score(Aln& A) const {
        STADIA_CLOCK(score);
        const u64 T = text_begin(A.txt);
        i32 q = A.q0;
        i64 o = A.o0;
        A.nm = 0;
        A.ev.clear();
        A.run.clear();
        A.prior = 0;
        double lost = 0;
        size_t z = 0;
        i64 same = 0;
        int wrong = 0, gaps = 0;
        auto put = [&](i32 a, i32 b, double bits, bool sub = false) {
            A.ev.push_back({a, b, bits, sub});
            lost += bits;
        };
        for (const auto& e : A.odd) {
            const double g =
                e.llr > 0 ? Law::gap(Law::GERM, double(std::max<i64>(e.qb - e.qa, e.ob - e.oa)))
                          : Law::gap(Law::GERM, double(e.qb - e.qa)) + Law::gap(Law::GERM, double(e.ob - e.oa));
            put(e.qa, e.qb, fall(e.qa, e.qb) + g - (generous_ ? std::max(0.0, e.llr) : 0));
        }
        for (size_t i = 0; i < A.ops.size(); ++i) {
            const auto [op, len] = A.ops[i];
            if (op == 'M') {
                A.run.push_back({q, o});
                const bool clean = inside(T + u64(o), T + u64(o) + len);
                for (u32 b = 0; b < len; b += 32) {
                    u64 d = mism_bits(get32(Q_.f(), q + i64(b)) ^ g_.text32(i64(T) + o + b));
                    if (Q_.has_n) d |= get32(Q_.NF.data() + Query::PADW, q + i64(b)) & ODD;
                    if (!clean) d |= g_.nmask32(i64(T) + o + b, T, T + u64(text_len(A.txt)));
                    for (d &= low_bases(int(std::min<u32>(32, len - b))); d; d &= d - 1) {
                        const i32 p = q + i32(b) + (std::countr_zero(d) >> 1);
                        ++A.nm;
                        while (z < A.odd.size() && p >= A.odd[z].qb) ++z;
                        if (z < A.odd.size() && p >= A.odd[z].qa) continue;
                        const u8 w = Q_.qual[size_t(p)];
                        ++wrong;
                        put(p, p + 1, Q_.code[size_t(p)] > 3 ? rate_.hit[w] : rate_.hit[w] - rate_.miss[w], true);
                    }
                }
                q += i32(len);
                o += len;
                same += len;
                continue;
            }
            A.nm += int(len);
            bool in = false;
            for (const auto& e : A.odd)
                in |= q >= e.qa && o >= e.oa && q + (op == 'I' ? i32(len) : 0) <= e.qb &&
                      o + (op == 'D' ? i64(len) : 0) <= e.ob;
            if (!in) {
                const int L = i && A.ops[i - 1].c == 'M' ? int(std::min<u32>(A.ops[i - 1].n, 64)) : 0,
                          R = i + 1 < A.ops.size() && A.ops[i + 1].c == 'M' ? int(std::min<u32>(A.ops[i + 1].n, 64))
                                                                            : 0;
                const int ways = 1 + slide(A, op, q, o, i32(len), L, true) + slide(A, op, q, o, i32(len), R, false);
                const double g = std::max(1.0, rate_.gap_cost(double(len)) - std::log2(double(ways)));
                ++gaps;
                put(q, op == 'I' ? q + i32(len) : q, g + (op == 'I' ? inserted(A, q, i32(len)) : 0));
            }
            if (op == 'I') q += i32(len);
            else o += len;
        }
        if (!A.odd.empty())
            std::stable_sort(A.ev.begin(), A.ev.end(), [](const Ev& a, const Ev& b) { return a.q < b.q; });
        const double raw = fall(A.q0, A.q1) - lost;
        if (const double like = generous_ ? 0 : A.similar();
            like > 0) {  // counts where the read is held to be at this place although only a distant relative would
                         // look like that
            for (const auto& e : A.odd) same -= e.qb - e.qa;
            A.prior = std::max(0.0, like + 1.66 * double(same) - 4.46 * wrong - 4.9 * gaps - raw);
            if (A.prior > 0)
                for (const auto& e : A.odd)
                    if (e.llr > 0)
                        for (Ev& x : A.ev)
                            if (x.q == e.qa && x.e == e.qb) {
                                x.bits += A.prior * e.llr / like;
                                break;
                            }
        }
        A.S = raw - A.prior - (A.q0 > 0 ? rate_.clip : 0) - (A.q1 < Q_.n ? rate_.clip : 0);
        return A.S;
    }
    // Only where the differences are, not what they cost.
    void differences(Aln& A) const {
        i32 q = A.q0;
        i64 o = A.o0;
        A.ev.clear();
        A.run.clear();
        for (const auto& e : A.ops) {
            if (e.c == 'M') {
                A.run.push_back({q, o});
                for (u32 b = 0; b < e.n; b += 32)
                    for (u64 d = differ(A.txt, q + i32(b), o + b) & low_bases(int(std::min<u32>(32, e.n - b))); d; d &= d - 1) {
                        const i32 p = q + i32(b) + (std::countr_zero(d) >> 1);
                        A.ev.push_back({p, p + 1, 0, Q_.code[size_t(p)] < 4});
                    }
            } else A.ev.push_back({q, e.c == 'I' ? q + i32(e.n) : q, 0, false});
            if (e.c != 'D') q += i32(e.n);
            if (e.c != 'I') o += e.n;
        }
    }
    Count tally(const Aln& A) const {  // differences outside of odd stretches
        i32 q = A.q0;
        i64 o = A.o0;
        Count c;
        size_t z = 0;
        for (const auto& e : A.ops) {
            while (z < A.odd.size() && q >= A.odd[z].qb) ++z;
            const bool in = z < A.odd.size() && q + i32(e.c == 'D' ? 0 : e.n) >
                                                    A.odd[z].qa;  // a run that touches an odd stretch does not count
            if (!in && e.c == 'M') {
                int m = 0;
                for (u32 b = 0; b < e.n; b += 32) m += std::popcount(differ(A.txt, q + i32(b), o + b) & low_bases(int(std::min<u32>(32, e.n - b))));
                c.sub += m;
                c.paired += e.n;
            } else if (!in) c.gap += 1;
            if (e.c != 'D') q += i32(e.n);
            if (e.c != 'I') o += e.n;
        }
        return c;
    }
    void set_rates(double sub, double gap, double n, double called = 0) {
        rate_.set(sub, gap, n, called, scale_, Q_.kinds);
        earn();
    }
    // Which path an alignment takes is decided by one law for all reads, so that each of them shows a variant in the
    // same way. How far it goes is another question: a difference says less in a read whose qualities announce many
    // errors, and in a sample that differs from the reference everywhere. How much the place at hand differs does not
    // count: that may be because it is the wrong one.
    Pen ends_ = PATH;
    double soft_ = 1;
    static constexpr double NOISY = 1.5;  // soft_: 1 and what a base of the read costs on average under the path law
    void soften() {
        double e = 0;
        for (const auto& [w, n] : Q_.kinds) e += phred()[w] * n;
        e = std::min(0.15, e / std::max(1, Q_.n));
        const double far = scale_.base + scale_.unit, M = scale_.mis * e + far + 1e-4, O = scale_.ind * e + 0.1 * far + 1e-5,
                     hit = 2 + std::log2(1 - M - O);
        const int x = std::clamp(int(std::lround(2 - 2 * std::log2(4 * M / 3) / hit)), 4, PATH.x),
                  g = std::clamp(int(std::lround(-2 * std::log2(0.75 * O) / hit)), 4, PATH.o1 + PATH.e1);
        soft_ = 1 + PATH.x * M + (PATH.o1 + PATH.e1) * O;
        ends_ = PATH;
        ends_.x = x;
        ends_.e1 = std::clamp(int(std::lround(PATH.e1 + 1 - soft_)), 3, PATH.e1);
        ends_.o1 = std::max(1, g - ends_.e1);  // every further base of an error costs 2 bits
    }
    void earn() {
        ready_ = false;
        if (Q_.qual.none()) rate_.sum_up();  // the rates may be those of the read before
        if (!known_.empty() && known_.sparse()) {
            known_.cap(rate_.hit);
            earn_.resize(size_t(Q_.n) / 64 + 2);
            double t = 0;
            earn_[0] = 0;
            for (i32 b = 0; b < Q_.n; b += 64) {
                t += worth(b, std::min(b + 64, Q_.n));
                earn_[size_t(b >> 6) + 1] = t;
            }
            return;
        }
        if (!known_.empty())  // under these rates, too, no base is worth less than nothing
            for (i32 i = 0; i < Q_.n; ++i) known_.v[size_t(i)] = std::min(known_.v[size_t(i)], float(rate_.hit[Q_.qual[size_t(i)]]));
        earn_.resize(size_t(Q_.n) / 64 + 2);
        double t = 0;
        earn_[0] = 0;
        for (i32 b = 0; b < Q_.n; b += 64) {
            t += worth(b, std::min(b + 64, Q_.n));
            earn_[size_t(b >> 6) + 1] = t;
        }
    }
    double worth(i32 a, i32 b) const {  // bits of the bases [a,b) if all match
        double s[4] = {0, 0, 0, 0};
        const u8* const w = Q_.qual.at;
        i32 i = a;
        double t;
        if (Q_.qual.none() && b - a <= 64) t = rate_.run[size_t(std::max(0, b - a))];
        else {
            const size_t m = Q_.qual.mask;
            for (; i + 4 <= b; i += 4)
                for (int k = 0; k < 4; ++k) s[k] += rate_.hit[w[size_t(i + k) & m]];
            for (; i < b; ++i) s[0] += rate_.hit[w[size_t(i) & m]];
            t = (s[0] + s[1]) + (s[2] + s[3]);
        }
        if (known_.sparse()) {
            if (!known_.empty()) t -= double(a < b && !(a & 63) && b == std::min(a + 64, Q_.n) ? known_.whole(a) : a < b ? known_.of(a, b) : 0.f);
        } else if (!known_.v.empty()) {
            float f[8] = {};
            const float* const x = known_.v.data();
            for (i = a; i + 8 <= b; i += 8)
                for (int k = 0; k < 8; ++k) f[k] += x[i + k];
            for (; i < b; ++i) f[0] += x[i];
            t -= double(((f[0] + f[1]) + (f[2] + f[3])) + ((f[4] + f[5]) + (f[6] + f[7])));
        }
        return t;
    }
    double fall(i32 a, i32 b) const {
        if ((a >> 6) == (b >> 6)) return a < b ? worth(a, b) : 0.0;
        const i32 x = (a + 63) >> 6, y = b >> 6;
        return (a & 63 ? worth(a, x << 6) : 0.0) + (earn_[size_t(y)] - earn_[size_t(x)]) +
               (b & 63 ? worth(y << 6, b) : 0.0);
    }
    // Discounts what could be known without a place, from now on and in the places found so far.
    void discount(std::vector<Aln>& pool) {
        if (!known_.empty() || !Q_.n) return;
        novelty();
        earn();
        for (Aln& a : pool) score(a);
    }
    // How much of the 2 bits of each base can be predicted without knowing where the read comes from: by a mixture of
    // four predictors, a uniform one, the contexts of the genome, the last place in the read with the same 11 bases
    // before it, and what has followed the last two bases in this read so far. Each has the weight that its predictions
    // so far have earned (fixed-share mixing). Tandem repeats, satellites, transposons and stretches of few different
    // words say little about where a read comes from.
    void novelty() {
        STADIA_CLOCK(novelty);
        // No prediction of a base can be better than what the sequencer makes of the right one.
        std::array<std::array<float, 2>, 256> law{};
        for (const auto& x : Q_.kinds) law[x.first] = {float(std::exp2(rate_.hit[x.first] - 2)), float(std::exp2(rate_.miss[x.first] - 2))};
        known_.build(Q_, cx_, law, rate_.hit, seen_);
    }

    // The part of an alignment on read [a,b) and text [ta,tb), from its first to its last matched base; no operations
    // if nothing is left.
    static Aln part(const Aln& A, i32 a, i32 b, i64 ta = 0, i64 tb = std::numeric_limits<i64>::max()) {
        Aln P;
        P.txt = A.txt;
        P.line = A.line;
        i32 q = A.q0;
        i64 o = A.o0;
        bool on = false;
        for (const auto& e : A.ops) {
            if (e.c == 'M') {
                const i64 x = std::max<i64>({0, a - i64(q), ta - o}),
                          y = std::min<i64>({i64(e.n), b - i64(q), tb - o});
                if (y > x) {
                    if (!on) {
                        P.q0 = q + i32(x);
                        P.o0 = o + x;
                        on = true;
                    }
                    push(P.ops, 'M', y - x);
                    P.q1 = q + i32(y);
                    P.o1 = o + y;
                }
                q += i32(e.n);
                o += e.n;
            } else {
                if (on && q < b && o < tb) push(P.ops, e.c, e.n);
                if (e.c == 'I') q += i32(e.n);
                else o += e.n;
            }
        }
        while (!P.ops.empty() && P.ops.back().c != 'M') P.ops.pop_back();
        for (const auto& e : A.odd)
            if (on && e.qa >= P.q0 && e.qb <= P.q1 && e.oa >= P.o0 && e.ob <= P.o1) P.odd.push_back(e);
        return P;
    }
    // Two alignments on one text that cover the same bases of the read (a deletion between similar sequences) or of
    // the text (an additional copy) are cut where the two together are worth most.
    void meet(Aln& x, Aln& y) const {
        const bool late = against(x.txt);
        std::vector<double> l, r;
        for (int turn = 0; turn < 2 && !x.ops.empty() && !y.ops.empty() && (x.q1 > y.q0 || x.o1 > y.o0); ++turn) {
            const bool text = x.q1 <= y.q0;
            const i64 lo = text ? y.o0 : y.q0, hi = text ? x.o1 : x.q1;
            earned(x, text, lo, hi, l);
            earned(y, text, lo, hi, r);
            size_t at = 0;
            double most = -1e300;
            for (size_t c = 0; c < l.size(); ++c) {
                const double t = l[c] - r[c];
                if (t > most + 1e-9 || (late && t > most - 1e-9)) {
                    most = std::max(most, t);
                    at = c;
                }
            }
            const i64 cut = lo + i64(at);
            constexpr i32 Q = std::numeric_limits<i32>::max();
            constexpr i64 O = std::numeric_limits<i64>::max();
            x = text ? part(x, 0, Q, 0, cut) : part(x, 0, i32(cut));
            y = text ? part(y, 0, Q, cut, O) : part(y, i32(cut), Q);
        }
    }
    // Bits earned under the path law before each coordinate of [lo,hi], along the text or along the read.
    void earned(const Aln& A, bool text, i64 lo, i64 hi, std::vector<double>& s) const {
        std::vector<double> d(size_t(hi - lo) + 2, 0.0);
        const u64 T = text_begin(A.txt);
        i64 q = A.q0, o = A.o0;
        auto at = [&](i64 c, double v) { d[size_t(std::clamp<i64>(c - lo, -1, hi - lo) + 1)] += v; };
        for (const auto& e : A.ops) {
            if (e.c != 'M') {
                at(text ? o : q, double(e.n) - gap_pen(PATH, e.n));
                (e.c == 'I' ? q : o) += e.n;
                continue;
            }
            const i64 c = text ? o : q, a = std::max<i64>(0, lo - c),
                      b = std::min<i64>(e.n, hi - c);  // what lies before adds the same to every cut
            for (i64 i = a; i < b; ++i)
                at(c + i, g_.in_segment(T + u64(o + i)) && g_.base(T + u64(o + i)) == Q_.code[size_t(q + i)]
                              ? 2.0
                              : 2.0 - PATH.x);
            q += e.n;
            o += e.n;
        }
        s.resize(size_t(hi - lo) + 1);
        double c = 0;
        for (size_t i = 0; i < s.size(); ++i) s[i] = c += d[i];
    }

    // ---------------------------------------------------------------- competing places
    // What the best chain explains of the read up to each position; a stretch that another chain leaves out may be a
    // copy of it, at the price of two junctions.
    void survey() {
        i32 end = 0;
        cover_from_ = Q_.n;  // of a long contig only the stretch in question is looked at
        for (const Frag& f : frag_) {
            cover_from_ = std::min(cover_from_, f.q);
            end = std::max(end, f.q + f.n);
        }
        cover_from_ >>= 4;
        if (chain_.empty()) return cover_.assign(2, 0.0);
        cover_.assign(size_t(end >> 4) - size_t(cover_from_) + 3, 0.0);
        auto put = [&](i32 a, i32 b, double v) {
            for (i32 x = a; x < b;) {
                const i32 e = std::min(b, (x | 15) + 1);
                cover_[size_t((x >> 4) - cover_from_) + 1] += v * (e - x);
                x = e;
            }
        };
        i32 at = 0;
        for (i32 k : fr_of(chain_[0])) {
            const Frag& f = frag_[size_t(k)];
            const i32 a = std::max(at, f.q), b = f.q + f.n;
            if (b <= a) continue;
            if (dense_) put(a, b, 2.0);
            else
                for (auto z = std::lower_bound(start_.begin(), start_.end(), a); z != start_.end() && *z <= b - ix_.k;
                     ++z)
                    cover_[size_t((*z >> 4) - cover_from_) + 1] += value_[size_t(z - start_.begin())];
            at = b;
        }
        for (size_t i = 1; i < cover_.size(); ++i) cover_[i] += cover_[i - 1];
    }
    double copied(i32 a, i32 b) const {
        return b - a < 53 ? 0.0 : std::max(0.0, cover_[size_t((b >> 4) - cover_from_)] - cover_[size_t(((a + 15) >> 4) - cover_from_)] - 2 * far_);
    }
    // Score of the best path of chains through each of the given chains: what counts is not how much of the read one
    // chain explains, but how much of it can be explained together with that chain. `in`, `off`: what it costs to
    // come to a chain from what is explained already, and to leave it. Returns what the best path explains by itself.
    double through(const std::vector<i32>& use, std::vector<double>& T, const std::vector<double>& in,
                   const std::vector<double>& off) const {
        const size_t N = use.size();
        T.assign(N, 0.0);
        std::vector<i32> v(N);
        std::iota(v.begin(), v.end(), 0);
        double all = 0;
        auto C = [&](i32 k) -> const Chain& { return chain_[size_t(use[size_t(k)])]; };
        std::sort(v.begin(), v.end(), [&](i32 a, i32 b) {
            return C(a).q0 != C(b).q0   ? C(a).q0 < C(b).q0
                   : C(a).q1 != C(b).q1 ? C(a).q1 < C(b).q1
                                        : use[size_t(a)] < use[size_t(b)];
        });
        std::vector<double> F(N), B(N), P(N, 0.0), E(N * N, -1e18), own(N);
        for (size_t j = 0; j < N; ++j) {
            const Chain& c = C(v[j]);
            own[j] = c.f;
            const auto cfr = fr_of(c);
            for (size_t i = 1; i < cfr.size(); ++i) {
                const Frag &x = frag_[size_t(cfr[i - 1])], &y = frag_[size_t(cfr[i])];
                if ((y.q - x.q) - (y.o - x.o) >= 53) own[j] += copied(x.q + x.n, y.q);
            }
        }
        for (size_t j = 0; j < N; ++j) {
            const Chain& b = C(v[j]);
            F[j] = -in[size_t(v[j])];
            B[j] = -off[size_t(v[j])];
            for (size_t i = 0; i < j; ++i) {
                const Chain& a = C(v[i]);
                const i32 ov = std::max(0, a.q1 - b.q0);
                if (b.q1 <= a.q1 || b.q0 <= a.q0 || 2 * i64(ov) > std::min(a.q1 - a.q0, b.q1 - b.q0)) continue;
                const double e = -(dense_ ? 2.0 : 10.0 * double(cert_.size()) / std::max(1, Q_.n)) * ov -
                                 leap(a.txt, a.q1, a.o0, a.o1, b.txt, b.q0, b.o0, b.o1) + copied(a.q1, b.q0);
                E[i * N + j] = e;
                F[j] = std::max(F[j], F[i] + e);
                P[j] = std::max(P[j], P[i] + e);
            }
            F[j] += own[j];
            P[j] += own[j];
            all = std::max(all, P[j]);
        }
        for (size_t i = N; i-- > 0;) {
            for (size_t j = i + 1; j < N; ++j) B[i] = std::max(B[i], E[i * N + j] + own[j] + B[j]);
            T[size_t(v[i])] = F[i] + B[i];
        }
        return all;
    }
    // Seeds with more places than are listed may lack the one next to what is explained already, which is the most
    // likely one: it is looked up there.
    void look_around(const Span& u, const std::vector<Aln>& pool) {
        bool open = false;
        for (const Cert& c : cert_) open |= c.left > 0;
        if (!open) return;
        const int k = ix_.k;
        constexpr i64 SIDE = 1000;
        std::vector<std::pair<u64, u64>> win;  // stretches of the doubled text
        for (const Aln& a : pool)
            for (int end = 0; end < 2; ++end) {
                if (end ? std::abs(a.q0 - u.second) > 50 : std::abs(a.q1 - u.first) > 50) continue;
                const i64 at = end ? a.o0 : a.o1, len = u.second - u.first, L = text_len(a.txt);
                const u64 T = text_begin(a.txt);
                win.push_back({T + u64(std::max<i64>(0, at - len - SIDE)), T + u64(std::min(L, at + len + SIDE))});
            }
        if (win.empty() || win.size() > 8) return;
        std::vector<std::pair<u64, i32>> key;
        for (size_t i = 0; i < seed_.size(); ++i) key.push_back({seed_[i].w >> (64 - 2 * k), i32(i)});
        std::sort(key.begin(), key.end());
        std::vector<u8> code;
        for (auto [a, b] : win) {
            code.resize(size_t(b - a));
            for (u64 x = a; x < b; ++x) code[size_t(x - a)] = g_.in_segment(x) ? u8(g_.base(x)) : u8(4);
            scan_syncmers(code.data(), i64(b - a), k, ix_.s, [&](i64 q, bool rc) {
                const u64 X = a + u64(q), t = rc ? 2 * g_.G - X - u64(k) : X,
                          w = rev2(g_.text32(i64(t))) >> (64 - 2 * k);
                for (auto z = std::lower_bound(key.begin(), key.end(), std::pair<u64, i32>{w, 0});
                     z != key.end() && z->first == w; ++z) {
                    const Seed& x = seed_[size_t(z->second)];
                    hit_.push_back({x.q, x.rc ? 2 * g_.G - u64(k) - t : t});
                }
                return false;
            });
        }
    }

    // Cuts out of alignments what is unrelated, and keeps those that are worth something.
    template <class Seen>
    void pieces(std::vector<Aln>& piece, std::vector<Aln>& pool, Seen&& seen) {
        const auto keep = [&](Aln&& P) {
            if (P.ops.empty()) return;
            score(P);
            seen(P);
            if (P.S + P.prior + P.similar() + 2 * rate_.clip > 0) pool.push_back(std::move(P));
        };
        for (Aln& A : piece) {
            if (!single_ && std::all_of(A.odd.begin(), A.odd.end(), [](const Aln::Odd& e) { return e.llr > 0; })) {
                keep(std::move(A));
                continue;
            }
            i32 from = A.q0;
            for (size_t z = 0; z <= A.odd.size(); ++z) {
                if (z < A.odd.size() && A.odd[z].llr > 0) continue;
                Aln P = part(A, from, z < A.odd.size() ? A.odd[z].qa : A.q1);
                if (z < A.odd.size()) from = A.odd[z].qb;
                keep(std::move(P));
            }
        }
    }
    // What the bases of a chain can be worth at most: each break of its matches holds a difference, at the base behind
    // the match or as a gap, and so do its ends, unless they are left out.
    double promise(const Chain& c) const {
        const auto differ = [&](i32 q) {
            const u8 w = Q_.qual[size_t(q)];
            return std::min(rate_.hit[w] - rate_.miss[w], rate_.shut[1]);
        };
        double t = fall(0, Q_.n);
        const auto fr = fr_of(c);
        for (size_t i = 0; i + 1 < fr.size(); ++i) {
            const Frag &a = frag_[size_t(fr[i])], &b = frag_[size_t(fr[i + 1])];
            t -= a.q + a.n < b.q ? differ(a.q + a.n) : rate_.shut[1];
        }
        if (c.q0 > 0) t -= std::min(differ(c.q0 - 1), fall(0, c.q0) + rate_.clip);
        if (c.q1 < Q_.n) t -= std::min(differ(c.q1), fall(c.q1, Q_.n) + rate_.clip);
        return t;
    }
    // Mates in repeats have dozens of places, and only one of them is shown. What the others are worth is all that is
    // asked for, so they are not aligned: the longest match of a place is followed to both sides, and only the costs
    // are kept. Not for chains whose matches lie on diagonals far apart.
    // For short reads only, which hold a byte for every base (see Query::most).
    void ready() {
        STADIA_CLOCK(ready);
        const size_t N = size_t(Q_.n);
        upto_.resize(N + 1);  // what the first bases are worth, one by one
        upto_[0] = 0;
        for (size_t q = 0; q < N; ++q) upto_[q + 1] = upto_[q] + rate_.hit[Q_.qual[q]] - (known_.empty() ? 0.0 : double(known_[q]));
        glance_.read(
            Q_.n, rate_.shut[1] - (rate_.shut[2] - rate_.shut[1]), rate_.shut[2] - rate_.shut[1], Q_.codes.data(),
            [&](i32 q) {
                const u8 w = Q_.qual[size_t(q)];
                return Q_.code[size_t(q)] > 3 ? rate_.hit[w] : rate_.hit[w] - rate_.miss[w];
            },
            upto_.data(), rate_.clip);
        whole_worth_ = fall(0, Q_.n);
        ready_ = true;
    }
    std::vector<double> upto_;
    // Whether both sides of match f together surely cost more than `most`; `paid` >= 0: the side in front costs that.
    bool hopeless(const Frag& f, i32 most, i32 paid) {
        if (Q_.has_n || most < 0 || most > 8000 || !glance_.sieve_ready()) return false;
#if defined(__x86_64__) && defined(__GNUC__) && defined(__AVX2__) && !defined(STADIA_PORTABLE)
        const u64 T = text_begin(f.txt);
        const i64 L = text_len(f.txt), d = f.o - f.q;  // text against read base q
        const i32 e = f.q + f.n;
        const i64 lo = paid >= 0 || !f.q ? i64(e & ~31) : 0, hi = e < Q_.n ? i64((Q_.n + 31) & ~31) : i64((f.q + 31) & ~31);
        if (d + lo - 16 < 0 || d + hi + 64 > L || !inside(T + u64(d + lo - 16), T + u64(d + hi + 64))) return false;
        const i64 base = i64(T) + d;
        const auto text = [&](i32 q) { return g_.text32(base + q); };
        const i32 rest = e < Q_.n ? glance_.stop(true, Q_.n - e) : 0;
        const i32 l = paid >= 0 ? paid : glance_.at_least(false, f.q, most, most - rest, text);
        if (l < 0) return false;
        if (l > most) return true;
        return glance_.at_least(true, e, most - l, most - l, text) > most - l;
#else
        (void)f; (void)paid;
        return false;
#endif
    }
    i32 sieve_most_ = -1, sieve_paid_ = -1;
    bool sieved_ = false;
    // Costs of `limit` bits and more are of no interest. False: this place has to be aligned.
    bool count(const Chain& c, double limit, Aln& a) {
        const auto fr = fr_of(c);
        const Frag* f = &frag_[size_t(fr[0])];
        for (const i32 i : fr)
            if (frag_[size_t(i)].n > f->n) f = &frag_[size_t(i)];
        for (const i32 i : fr)
            if (std::abs((frag_[size_t(i)].o - frag_[size_t(i)].q) - (f->o - f->q)) > Glance::BAND) return false;
        a = {};
        a.txt = c.txt;
        const i32 most = i32(std::min(limit, 1000.0) * Glance::UNIT);
        sieve_most_ = limit < 1000 && limit > 0 && glance_.min_miss(true) >= 0 ? most + 1 : -1;
        sieve_paid_ = -1;
        sieved_ = false;
        const Glance::End l = side(false, *f, most);
        if (sieved_) {
            a.S = whole_worth_ - double(most + 8) / Glance::UNIT;
            return true;
        }
        if (limit < 1000 && l.cost > most) {  // the other side can only add to it
            sieve_most_ = -1;
            a.S = whole_worth_ - double(l.cost) / Glance::UNIT;
            return true;
        }
        sieve_paid_ = l.cost;
        const Glance::End r = side(true, *f, limit < 1000 ? std::min(most, most - l.cost + 1) : most);  // what is left of the limit
        sieve_most_ = -1;
        if (sieved_) {
            a.S = whole_worth_ - double(most + 8) / Glance::UNIT;
            return true;
        }
        a.q0 = f->q - l.v;
        a.o0 = f->o - l.h;
        a.q1 = f->q + f->n + r.v;
        a.o1 = f->o + f->n + r.h;
        a.S = whole_worth_ - double(l.cost + r.cost) / Glance::UNIT;
        for (const i32 i : fr) a.core.push_back(frag_[size_t(i)]);
        return true;
    }
    static const std::array<u64, 256>& four() {  // four packed bases, each in 16 bits
        static const auto T = [] {
            std::array<u64, 256> t{};
            for (u64 x = 0; x < 256; ++x) t[x] = (x & 3) | (x >> 2 & 3) << 16 | (x >> 4 & 3) << 32 | (x >> 6 & 3) << 48;
            return t;
        }();
        return T;
    }
    Glance::End side(bool behind, const Frag& f, i32 limit) {
        const i32 bases = behind ? Q_.n - f.q - f.n : f.q;
        if (!bases) return {};
        const i64 L = text_len(f.txt), o = behind ? f.o + f.n : f.o;
        const u64 T = text_begin(f.txt);
        const i32 len = i32(std::min<i64>(behind ? L - o : o, bases + 2 * Glance::BAND));
        const bool clean = !Q_.has_n && (behind ? inside(T + u64(o), T + u64(o + len)) : inside(T + u64(o - len), T + u64(o)));
        if (clean && len >= bases) {  // no gap can pay for itself if the mismatches, or all that is of interest, cost less than one
            const i32 none = glance_.gap();
            i32 cost = 0;
            Glance::End best{glance_.stop(behind, bases), 0, 0};
            bool plain = true;
            for (i32 k = 0; k < bases && plain; k += 32) {
                u64 d = behind ? mism_bits(get32(Q_.f(), f.q + f.n + k) ^ g_.text32(i64(T) + o + k))
                               : rev2(mism_bits(get32(Q_.f(), i64(f.q) - k - 32) ^ g_.text32(i64(T) + o - k - 32)));
                d &= low_bases(std::min(32, bases - k)) & ODD;
                for (; d; d &= d - 1) {
                    const i32 v = k + (std::countr_zero(d) >> 1), left = bases - v;  // matching bases up to here
                    if (const i32 t = cost + glance_.stop(behind, left); t < best.cost || (t == best.cost && v > best.v)) best = {t, v, v};
                    cost += glance_.miss(behind, left - 1);
                }
                plain = cost <= none;
            }
            if (plain || limit < none) return plain && cost <= best.cost ? Glance::End{cost, bases, bases} : best;
        }
        if (sieve_most_ >= 0) {
            const i32 sm = sieve_most_;
            sieve_most_ = -1;
            if (hopeless(f, sm, sieve_paid_)) {
                sieved_ = true;
                return {sm + 8, 0, 0};
            }
        }
        i16* const t = glance_.text();
        for (i32 k = 0; k < bases + 48; k += 32) {
            const i64 at = behind ? i64(T) + o + k : i64(T) + o - k - 32;
            if (clean && k + 32 <= len) {
                u64 w = g_.text32(at);
                if (!behind) w = rev2(w);
#if defined(__AVX2__) && defined(__BMI2__) && !defined(STADIA_PORTABLE)
                constexpr u64 M8 = 0x0303030303030303ULL;
                const u64 b0 = _pdep_u64(w, M8), b1 = _pdep_u64(w >> 16, M8),
                          b2 = _pdep_u64(w >> 32, M8), b3 = _pdep_u64(w >> 48, M8);
                _mm256_storeu_si256(reinterpret_cast<__m256i*>(t + k), _mm256_cvtepu8_epi16(_mm_set_epi64x(i64(b1), i64(b0))));
                _mm256_storeu_si256(reinterpret_cast<__m256i*>(t + k + 16), _mm256_cvtepu8_epi16(_mm_set_epi64x(i64(b3), i64(b2))));
#else
                for (int b = 0; b < 8; ++b) {
                    const u64 x = four()[w >> (8 * b) & 255];
                    std::memcpy(t + k + 4 * b, &x, 8);
                }
#endif
                continue;
            }
            u64 w = 0, n = ~0ULL;
            if (k < len) {
                w = g_.text32(at);
                n = clean ? 0 : g_.nmask32(at, T, T + u64(L));
                if (!behind) {
                    w = rev2(w);
                    n = rev2(n);
                }
            }
            if (k + 32 <= len) n &= ODD;
            else n = k < len ? (n & ODD) | (ODD << (2 * (len - k))) : ODD;
            for (int b = 0; b < 8; ++b) {  // four bases at a time; N and what is outside become 6
                const u64 out = four()[n >> (8 * b) & 255] * 0xFFFF;
                const u64 x = (four()[w >> (8 * b) & 255] & ~out) | (out & 0x0006000600060006ULL);
                std::memcpy(t + k + 4 * b, &x, 8);
            }
        }
        return glance_.run(behind, bases, limit);
    }
    void rate_by(const std::vector<Aln>& piece) {  // the best chain tells how accurate the read is
        rated_ = true;
        Count n;
        double exp = 0;
        for (const Aln& A : piece) {
            const Count t = tally(A);
            n.sub += t.sub;
            n.gap += t.gap;
            n.paired += t.paired;
            double e[4] = {0, 0, 0, 0};
            i32 q = A.q0;
            for (; q + 4 <= A.q1; q += 4)
                for (int k = 0; k < 4; ++k) e[k] += phred()[Q_.qual[size_t(q + k)]];
            exp += e[0] + e[1] + e[2] + e[3];
        }
        set_rates(n.sub, n.gap, std::max(1.0, n.paired), exp);
    }
    // The first look at the places of a mate, for reads that one of them explains from end to end. Empty: not such a read.
    std::vector<Aln> glimpse() {
        STADIA_CLOCK(glimpse);
        std::vector<Aln> pool, piece;
        if (chain_.empty() || Q_.n > Glance::MOST) return pool;
        rate_.clip = int(std::lround(std::log2(2.0 * (Q_.n + 1))));
        rival_.clear();
        base_.clear();
        if (!rated_) {  // the best chain tells how accurate the read is
            rate_.set(0, 0, Q_.n, 0, scale_, Q_.kinds);
            earn_.clear();
            base_align(chain_[0], 0, Q_.n, piece);
            if (piece.empty()) return pool;
            rate_by(piece);
        }
        if (known_.empty()) {
            novelty();
            earn();
        }
        whole_worth_ = fall(0, Q_.n);
        const bool one = chain_.size() == 1 && !piece.empty();
        std::vector<Aln> first_piece;
        if (one) {
            piece[0].line = 1 << 8;
            pieces(piece, pool, [](Aln&) {});
        } else {
            if (!piece.empty()) first_piece.swap(piece);
            if (!ready_) ready();
        }
        double lead = pool.empty() ? -1e300 : pool[0].S;
        size_t best = 0;
        u32 lines = 0;
        for (size_t ci = 0; ci < chain_.size(); ++ci) {
            const Chain& c = chain_[ci];
            if (ci + 2 < chain_.size()) {
                const Chain& nc = chain_[ci + 2];
                const u64 nt = text_begin(nc.txt) + u64(std::max<i64>(0, nc.o0));
                const u64 nx = nt < g_.G ? nt : 2 * g_.G - 1 - std::min<u64>(nt, 2 * g_.G - 1);
                __builtin_prefetch(&g_.pac[(nx + Genome::PAD) >> 5]);
            }
            if (one || promise(c) < lead - 60) continue;
            Aln a;
            ++lines;
            if (count(c, whole_worth_ - lead + 60, a)) {
                a.line = lines << 8;
                if (a.S < lead - 60) continue;
                pool.push_back(std::move(a));
            } else if (ci == 0 && !first_piece.empty()) {
                for (size_t z = 0; z < first_piece.size(); ++z) first_piece[z].line = lines << 8 | u32(std::min<size_t>(z, 255));
                pieces(first_piece, pool, [](Aln&) {});
            } else {
                rival_.clear();
                floor_ = lead - 60;
                base_align(c, 0, Q_.n, piece);
                floor_ = -1e300;
                for (size_t z = 0; z < piece.size(); ++z) piece[z].line = lines << 8 | u32(std::min<size_t>(z, 255));
                pieces(piece, pool, [](Aln&) {});
            }
            for (size_t i = best; i < pool.size(); ++i)
                if (pool[i].S > lead) {
                    lead = pool[i].S;
                    best = i;
                }
        }
        if (pool.empty()) return pool;
        for (size_t i = 0; i < pool.size(); ++i)
            if (pool[i].S > pool[best].S) best = i;
        const Aln& a = pool[best];
        if (a.S <= place_ || a.q0 >= ix_.k || Q_.n - a.q1 >= ix_.k) pool.clear();  // something is left to search for
        else crowd_ = hidden_;
        return pool;
    }
    Glance glance_;
    double whole_worth_ = 0;
    bool ready_ = false;
    // The alignments in a window: of all chains that can be worth `floor` bits and that are not far worse than the best
    // one. What they leave open is not searched for: only the places in the window are asked for.
    std::vector<Aln> beside(double floor) {
        STADIA_CLOCK(beside);
        std::vector<Aln> pool, piece;
        rival_.clear();
        base_.clear();
        rate_.clip = int(std::lround(std::log2(2.0 * (Q_.n + 1))));
        if (known_.empty()) {
            novelty();
            earn();
        }
        if (!ready_ && Q_.n <= Glance::MOST) ready();
        double lead = -1e300;
        u32 lines = 0;
        for (const Chain& c : chain_) {
            if (promise(c) < std::max(floor, lead - 60)) continue;
            ++lines;
            if (Aln a; Q_.n <= Glance::MOST && count(c, whole_worth_ - std::max(floor, lead - 60), a)) {
                a.line = lines << 8;
                if (a.S < std::max(floor, lead - 60)) continue;
                lead = std::max(lead, a.S);
                pool.push_back(std::move(a));
                continue;
            }
            rival_.clear();
            floor_ = std::max(floor, lead - 60);
            base_align(c, 0, Q_.n, piece);
            floor_ = -1e300;
            for (size_t z = 0; z < piece.size(); ++z) piece[z].line = lines << 8 | u32(std::min<size_t>(z, 255));
            pieces(piece, pool, [&](Aln& P) { lead = std::max(lead, P.S); });
        }
        std::erase_if(pool, [&](const Aln& a) { return a.S < floor; });
        return pool;
    }

    // Alignments of all chains that can matter: those through which a path runs that is about as good as the best.
    // They are cut where they stop following the read, and stretches that the best path of alignments leaves
    // unexplained are searched again.
    std::vector<Aln> compete() {
        STADIA_CLOCK(compete);
        std::vector<Aln> pool;
        rival_.clear();
        base_.clear();
        crowd_ = 0;
        stray_ = false;
        double lead = -1e300;
        u32 lines = 0;
        if (chain_.empty()) return pool;
        if (few_chains()) {
            if (auto p = glimpse(); !p.empty()) return p;
        }
        taken_.assign(chain_.size(), 0);
        rate_.clip = int(std::lround(std::log2(2.0 * (Q_.n + 1))));
        if (!rated_) {
            rate_.set(0, 0, Q_.n, 0, scale_, Q_.kinds);
            earn_.clear();
        }
        struct Known {
            u32 txt;
            i32 from, to;
            i64 d0, d1;
        };
        std::vector<Known>
            known;  // the explanation so far: what lies where, and the diagonals at both ends of each step
        std::vector<Span> open{{0, Q_.n}}, past;
        std::vector<i32> use, pick;
        std::vector<double> T;
        std::vector<Hit> hits;
        std::vector<Cert> certs;
        const u64 few = few_, over = over_;
        const bool dense = dense_;
        const i64 reach = reach_;
        bool kept = false;
        for (int round = 0; round < 6 && !open.empty() && pool.size() < 512 + size_t(Q_.n) / 1000; ++round) {
            bool found = false;
            for (const Span& u : open) {
                past.push_back(u);
                use.clear();
                bool crowded = false, again = false;
                std::vector<double> in, off;
                std::vector<std::pair<i32, double>> rest;
                const size_t before = pool.size();
                double alone = 0;
                const size_t looks = look_.size();
            search:
                if (round) {  // a sample was enough for the read as a whole; what is left of it gets a sample of its
                              // own
                    if (!kept) {
                        kept = true;
                        hits.swap(hit_);
                        certs.swap(cert_);
                    }
                    const i32 a = std::max(0, u.first - ix_.k), b = std::min(Q_.n, u.second + ix_.k),
                              step = sample(a, b);
                    dense_ = again || step < 24;
                    reach_ = dense_ ? MAXGAP : 1 << 20;
                    if (again) {  // seeds with many places have nothing to say about a distant relative
                        aside_.clear();
                        seeds(a, b, 1, CAP, true, &aside_);
                    } else {
                        seeds(a, b, dense_ ? 1 : step, CAP, true);
                        if (dense_) look_around(u, pool);
                    }
                    fragments();
                    chains(true);
                    taken_.assign(chain_.size(), 0);
                }
                use.clear();
                in.clear();
                off.clear();
                rest.clear();
                for (size_t i = 0; i < chain_.size(); ++i)
                    if (use.size() < 64) use.push_back(i32(i));
                    else if (2 * chain_[i].f >= chain_[0].f) rest.push_back({i32(i), 0.0});
                if (use.empty()) continue;
                if (round) {  // the way there and back counts as much as what is found
                    std::vector<std::pair<double, double>> way(chain_.size());
                    std::vector<double> net(chain_.size());
                    std::priority_queue<double, std::vector<double>, std::greater<double>> best;  // the 64 best
                    size_t some = 0, ahead = 0;
                    for (size_t i = 0; i < chain_.size(); ++i, ++some) {
                        const Chain& c = chain_[i];
                        // chains come in the order of f, which is more than they can be worth: the others change nothing
                        if (best.size() == 64 && c.f < best.top() && c.f < net[ahead] - 16 && 2 * c.f < chain_[ahead].f) break;
                        way[i] = fares(c.txt, c.q0, c.q1, c.o0, c.o1, pool, before);
                        if (c.q0 <= ix_.k) way[i].first = 0;
                        if (c.q1 >= Q_.n - ix_.k) way[i].second = 0;
                        net[i] = c.f - way[i].first - way[i].second;
                        if (net[i] > net[ahead]) ahead = i;
                        best.push(net[i]);
                        if (best.size() > 64) best.pop();
                    }
                    use.resize(some);
                    std::iota(use.begin(), use.end(), 0);
                    std::stable_sort(use.begin(), use.end(),
                                     [&](i32 a, i32 b) { return net[size_t(a)] > net[size_t(b)]; });
                    crowded = std::count_if(use.begin(), use.end(), [&](i32 k) { return net[size_t(k)] >= net[size_t(use[0])] - 16; }) > 8;
                    rest.clear();
                    for (size_t i = 64; i < use.size(); ++i)
                        if (const i32 k = use[i]; 2 * chain_[size_t(k)].f >= chain_[size_t(use[0])].f)
                            rest.push_back({k, way[size_t(k)].first + way[size_t(k)].second});
                    if (use.size() > 64) use.resize(64);
                    for (i32 k : use) {
                        in.push_back(way[size_t(k)].first);
                        off.push_back(way[size_t(k)].second);
                    }
                } else {
                    in.assign(use.size(), 0.0);
                    off.assign(use.size(), 0.0);
                }
                remember(use, in, off, rest);
                if (!round) crowd_ = rest.size() + hidden_;
                survey();
                alone = through(use, T, in, off);
                double top = -1e300;
                for (double t : T) top = std::max(top, t);
                if (!round) {
                    sample_ = top;
                    if (!dense_ && top <= 60 + place_) return pool;
                }                    // no place stands out: a denser sample is needed
                else if (!dense_) {  // the best path of places explains less than a quarter of the sample: a distant
                                     // relative, for which every seed is needed, or nothing at all
                    double most = 0;
                    for (double v : value_) most += v;
                    if (alone < 0.25 * intact_ * most) {
                        if (!single_ || look_.size() == looks || look_.back().left > 0) {  // a repeat that lies everywhere: more seeds tell no more
                            look_.erase(look_.begin() + i64(looks), look_.end());
                            continue;
                        }
                        again = true;
                        look_.erase(look_.begin() + i64(looks), look_.end());
                        goto search;
                    }
                }
#ifdef STADIA_DEBUG
                std::fprintf(stderr, "round %d stretch %d-%d dense %d hits %zu frags %zu chains %zu top %.0f\n",
                             round, u.first, u.second, dense_, hit_.size(), frag_.size(), chain_.size(), top);
                for (size_t z = 0; z < use.size() && z < 8; ++z) {
                    const Chain& c = chain_[size_t(use[z])];
                    std::fprintf(stderr, "    %s%c q %d-%d o %lld-%lld f %.0f through %.0f frags %zu\n",
                                 g_.ctg[c.txt >> 1].name.c_str(), c.txt & 1 ? '-' : '+', c.q0, c.q1, (long long)c.o0,
                                 (long long)c.o1, c.f, T[z], size_t(c.fr_len));
                }
#endif
                pick.clear();
                for (size_t i = 0; i < use.size(); ++i)
                    if (T[i] >= top - 0.02 * alone - 60) pick.push_back(i32(i));
                std::sort(pick.begin(), pick.end(), [&](i32 a, i32 b) {
                    return T[size_t(a)] != T[size_t(b)] ? T[size_t(a)] > T[size_t(b)] : a < b;
                });
                if (!dense_) {  // an origin explains most of the seeds that it spans; of distant relatives a few are
                                // enough
                    size_t n = 0;
                    for (size_t i = 0; i < pick.size(); ++i) {
                        const Chain& c = chain_[size_t(use[size_t(pick[i])])];
                        if (i < 4 || (c.got > 2 && c.got > 0.6 * intact_ * c.of)) pick[n++] = pick[i];
                    }
                    pick.resize(n);
                }
                if (!dense_ && pick.size() > 1 && contradict(use)) {
                    crowd_ += pick.size() - 1;
                    pick.resize(1);
                    stray_ |= !round;
                }  // a relative of many places: one of them is shown, none is believed
                if (crowded) {  // it fits many places equally well: one of them, drawn by lot, stands for all
                    size_t n = 0;
                    while (n < pick.size() && T[size_t(pick[n])] >= top - 1e-6) ++n;
                    pick[0] = pick[Q_.hash % n];
                    crowd_ += pick.size() - 1;
                    pick.resize(1);
                }
                if (round)
                    std::erase_if(pick, [&](i32 i) {
                        return message(chain_[size_t(use[size_t(i)])]) < LEAST;
                    });  // too little to pay for a junction
                lead = -1e300;
                rival_.clear();
                // A place may explain neighbouring stretches better than what is known about them, so its alignment
                // goes as far as it can. It ends a little behind the point where the read is known to be at this
                // place anyway.
                auto limits = [&](const Chain& c) {
                    i32 lo = 0, hi = Q_.n;
                    for (const Known& w : known)
                        if (w.txt == c.txt) {
                            if (w.to <= u.first && std::abs(w.d1 - (c.o0 - c.q0)) <= LONGGAP)
                                lo = std::max(lo, w.to - 200);
                            else if (w.from >= u.second && std::abs(w.d0 - (c.o1 - c.q1)) <= LONGGAP)
                                hi = std::min(hi, w.from + 200);
                        }
                    return Span{lo, hi};
                };
                size_t tried = 0;
                bool strangers = false;
                double paid = 0;  // paid: for the junctions of the best place of this stretch
                // Where the seeds show that nobody can place a stretch, one of its places is shown and the others are
                // not even aligned.
                const Look* const look = single_ && !round && !dense_ && !look_.empty() ? &look_.back() : nullptr;
                std::vector<i32> shown;
                for (i32 k : pick) {
                    const size_t c = size_t(use[size_t(k)]);
                    if (look && std::any_of(shown.begin(), shown.end(), [&](i32 h) {
                            const Kin &x = look->kin[size_t(h)], &y = look->kin[size_t(k)];
                            return 2 * i64(std::min(x.q1, y.q1) - std::max(x.q0, y.q0)) >= y.q1 - y.q0;
                        })) {
                        ++crowd_;
                        continue;
                    }
                    if (tried >= 4 && strangers && !flawless(chain_[c])) {
                        if (!round) ++crowd_;
                        continue;
                    }  // the read comes from none of these places
                    if (tried && !matters(chain_[c], pool, before, paid)) continue;
                    ++tried;
                    taken_[c] = 1;
                    found = true;
                    std::vector<Aln> piece;
                    const Span lim = limits(chain_[c]);
                    base_align(chain_[c], lim.first, lim.second, piece);
                    double most = 0;
                    ++lines;
                    for (size_t z = 0; z < piece.size(); ++z)
                        piece[z].line = lines << 8 | u32(std::min<size_t>(z, 255));
                    if (piece.empty()) continue;
                    if (single_ && !round && pick.size() == 1 && piece.size() == 1 && piece[0].odd.empty() &&
                        piece[0].q0 <= 20 &&
                        piece[0].q1 >=
                            Q_.n - 20) {  // the read as a whole at one place, and proof that there is no other
                        Aln& A = piece[0];
                        A.nm = edits(A);
                        const double P = double(path_score(A));
                        if (P > 400 && !dense_ && top > 60 + place_) {
                            alone_ = true;
                            A.S = P;
                            pool.push_back(std::move(A));
                            return pool;
                        }
                    }
                    for (Aln& P : piece) {  // what is compared has to be as good as it can be
                        mend(P, 0, Q_.n, false);
                        if (exact_.empty()) continue;
                        exact_.clear();
                        polish(P);
                        give_up_ends(P);
                    }
                    std::erase_if(piece, [](const Aln& P) { return P.ops.empty(); });
                    if (piece.empty()) continue;
                    if (!rated_) rate_by(piece);
                    pieces(piece, pool, [&](Aln& P) {
                        most = std::max(most, P.S);
                        if (P.S <= lead) return;
                        lead = P.S;
                        set_rival(P);
                        paid = 0;
                        if (round) {
                            const auto [in, off] = fares(P.txt, P.q0, P.q1, P.o0, P.o1, pool, before);
                            paid = (P.q0 > OWN ? in : 0) + (P.q1 < Q_.n - OWN ? off : 0);
                        }
                    });
                    if (look && most > place_ + 2 * rate_.clip && !flawless(chain_[c]) &&
                        forlorn(*look, look->kin[size_t(k)]) > Doubt::VAIN && distance(piece) >= Doubt::FITS)
                        shown.push_back(
                            k);  // unless it fits after all: seeds with thousands of places do not list every one
                    if (tried > 1 && !strangers && pool.size() > before + 1) strangers = conflict(pool, before);
                }
            }
            if (!found || stray_) break;
            if (Q_.n < 200) {
                discount(pool);  // too short for the question below
            } else {
                const auto way = explain(pool);
                if (way.size() != 1 || pool[size_t(way[0].piece)].S < 400 || way[0].from > 50 ||
                    way[0].to < Q_.n - 50)
                    discount(pool);
            }
            open.clear();
            base_.clear();
            i32 at = 0;  // what is still unexplained is searched again
            auto gap = [&](i32 a, i32 b) {
                if (b - a >= ix_.k && std::find(past.begin(), past.end(), Span{a, b}) == past.end())
                    open.push_back({a, b});
            };
            known.clear();
            for (const auto& w : explain(pool)) {
                const Aln& z = pool[size_t(w.piece)];
                known.push_back({z.txt, w.from, w.to, z.at(w.from) - w.from, z.at(w.to - 1) - (w.to - 1)});
                gap(at, w.from);
                bare(base_, at, w.from);
                losses(base_, z, w.from, w.to);
                at = std::max(at, w.to);
            }
            gap(at, Q_.n);
            bare(base_, at, Q_.n);
        }
        if (!pool.empty() && !generous_) {  // nothing in the read follows its rates: a distant relative of the
                                            // reference is still better than nothing
            double t;
            explain(pool, &t);
            if (t <= place_) {
                generous_ = true;
                for (Aln& a : pool) score(a);
            }
        }
        if (kept) {
            hits.swap(hit_);
            certs.swap(cert_);
            few_ = few;
            over_ = over;
            dense_ = dense;
            reach_ = reach;
        }
        stay(pool, lines);
        copies(pool);
        return pool;
    }
    // A read that leaves a place, lies elsewhere for a while and comes back might as well have stayed: the sequence
    // in between is aligned there, too. Whether it did is decided with the differences in view (see settle_down).
    void stay(std::vector<Aln>& pool, u32 lines) {
        STADIA_CLOCK(stay);
        const auto way = explain(pool);
        rival_.clear();
        std::vector<Aln> more;
        constexpr i32 LEAST_WAY = 100, MOST_WAY = 1 << 20;
        for (size_t i = 0; i + 2 < way.size(); ++i)
            for (size_t k = i + 1; k < way.size(); ++k) {
                const Aln &a = pool[size_t(way[i].piece)], &c = pool[size_t(way[k].piece)];
                if (c.txt != a.txt || way[i].to <= a.q0 || way[i].to > a.q1 || way[k].from < c.q0 ||
                    way[k].from >= c.q1)
                    continue;
                const i32 q = way[i].to, q2 = way[k].from;
                const i64 o = a.at(q - 1) + 1, o2 = c.at(q2), dq = q2 - q, dt = o2 - o;
                if (k == i + 1 || std::min(dq, dt) < LEAST_WAY || std::max(dq, dt) > MOST_WAY ||
                    std::abs(dq - dt) > LONGGAP)
                    break;
                // as far as the two known alignments reach into the detour, they are used; what they leave open is
                // filled
                Aln A = a.q1 > q ? part(a, q, std::min(a.q1, q2)) : Aln{},
                    C = c.q0 < q2 ? part(c, std::max(c.q0, q), q2) : Aln{};
                A.txt = C.txt = a.txt;
                if (A.ops.empty()) {
                    A.q0 = A.q1 = q;
                    A.o0 = A.o1 = o;
                }
                if (C.ops.empty()) {
                    C.q0 = C.q1 = q2;
                    C.o0 = C.o1 = o2;
                }
                if (!A.ops.empty() && !C.ops.empty()) {
                    meet(A, C);
                    if (A.ops.empty() || C.ops.empty()) break;
                }
                if (C.q0 < A.q1 || C.o0 < A.o1) break;
                fill(A, A.q1, A.o1, C.q0, C.o0);
                for (const auto& e : C.ops) push(A.ops, e.c, e.n);
                for (const auto& e : C.odd) A.odd.push_back(e);
                A.q1 = C.q1;
                A.o1 = C.o1;
                polish(A);
                if (A.ops.empty()) break;
                ++lines;
                u32 n = 0;
                i32 from = A.q0;
                for (size_t z = 0; z <= A.odd.size(); ++z) {
                    if (z < A.odd.size() && A.odd[z].llr > 0) continue;
                    Aln P = part(A, from, z < A.odd.size() ? A.odd[z].qa : A.q1);
                    if (z < A.odd.size()) from = A.odd[z].qb;
                    if (P.ops.empty()) continue;
                    P.line = lines << 8 | std::min(n++, 255u);
                    score(P);
                    if (P.S + P.prior + P.similar() + 2 * rate_.clip > 0) more.push_back(std::move(P));
                }
                break;
            }
        for (Aln& a : more) pool.push_back(std::move(a));
    }
    // Keeps the places of the current search for the question how sure the chosen one is.
    // rest: chains that are not weighed further because there are too many, and their fares; as places they count.
    void remember(const std::vector<i32>& use, const std::vector<double>& in, const std::vector<double>& off,
                  const std::vector<std::pair<i32, double>>& rest) {
        if (!single_ || use.empty()) return;
        Look l;
        const i32 k = ix_.k;
        if (cert_.empty() && level_.empty()) return;
        std::vector<std::pair<i32, i32>> v;
        for (const auto& c : cert_) v.push_back({c.q, c.b - c.a});
        for (const auto& c : level_) v.push_back({c.q, c.room});
        std::sort(v.begin(), v.end());
        for (const auto& x : v) {
            l.seed.push_back(x.first);
            l.wide.push_back(float(x.second));
        }
        l.errors = -std::log(std::max(1e-9, intact_)) / k;
        std::vector<u64> left;
        for (const auto& c : cert_) left.push_back(c.left);
        for (const auto& c : level_) left.push_back(c.left);
        std::nth_element(left.begin(), left.begin() + i64(left.size() / 2), left.end());
        l.left = double(left[left.size() / 2]);
        for (size_t i = 0; i < use.size() + rest.size(); ++i) {
            const auto [id, fare] = i < use.size() ? std::pair<i32, double>(use[i], in[i] + off[i]) : rest[i - use.size()];
            const Chain& c = chain_[size_t(id)];
            Kin y;
            y.txt = c.txt;
            y.q0 = c.q0;
            y.q1 = c.q1;
            y.fare = fare;
            i32 done = -1;
            for (i32 z : fr_of(c)) {
                const Frag& f = frag_[size_t(z)];
                for (auto a = std::lower_bound(l.seed.begin(), l.seed.end(), std::max(f.q, done));
                     a != l.seed.end() && *a <= f.q + f.n - k; ++a) {
                    y.at.push_back(*a);
                    y.line.push_back(f.o - f.q);
                    done = *a + 1;
                }
            }
            if (y.at.empty()) y.line.push_back(c.o0 - c.q0);
            l.kin.push_back(std::move(y));
        }
        look_.push_back(std::move(l));
    }
    // How many differences per base, beyond sequencing errors, a place has that n of the seeds on read [q0,q1) list.
    // A seed lists it if it has no difference within the window that the other places, those not listed, leave the
    // read in. Substitutions per base: 85 % of all differences.
    double drift(const Look& l, i32 q0, i32 q1, double n) const {
        const size_t a = size_t(std::lower_bound(l.seed.begin(), l.seed.end(), q0) - l.seed.begin()),
                     b = size_t(std::upper_bound(l.seed.begin(), l.seed.end(), q1 - ix_.k) - l.seed.begin());
        n = std::max(n, 0.5);
        double x = l.errors;
        for (int turn = 0; turn < 12;
             ++turn) {  // Newton's method from below: the number listed is a convex function that falls
            double f = 0, g = 0;
            for (size_t i = a; i < b; ++i) {
                const double w = double(l.wide[i]), p = std::exp(-x * w);
                f += p;
                g += p * w;
            }
            if (f <= n || g <= 0) break;
            const double step = (f - n) / g;
            x += step;
            if (step < 1e-6) break;
        }
        return 0.85 * (x - l.errors);
    }
    // The same question asked of the seeds alone, before anything is aligned: how many of the seeds in its range a
    // chain explains, and who else explains how many of them. Returns odds.
    double forlorn(const Look& l, const Kin& x) const {
        const i32 k = ix_.k;
        auto within = [&](const std::vector<i32>& v) {
            return double(std::upper_bound(v.begin(), v.end(), x.q1 - k) -
                          std::lower_bound(v.begin(), v.end(), x.q0));
        };
        const double g1 = double(x.at.size()), rate = drift(l, x.q0, x.q1, g1), d1 = scale_.at(rate),
                     len = x.q1 - x.q0;
        double kin = 0, m = 0;
        std::vector<double> d2(size_t(g1) + 1, -1);
        for (const Kin& y : l.kin) {
            if (&y == &x || 2 * i64(std::min(x.q1, y.q1) - std::max(x.q0, y.q0)) < x.q1 - x.q0 ||
                y.same(x.txt, x.near(x.q0 + (x.q1 - x.q0) / 2), x.q0 + (x.q1 - x.q0) / 2))
                continue;
            if (const double g = within(y.at); g >= 1) {
                double& d = d2[size_t(std::min(g, g1))];
                if (d < 0) d = g < g1 ? scale_.at(drift(l, x.q0, x.q1, g)) : d1;
                kin += Doubt::ratio(d1, d);
                m += 1;
            }
        }
        return kin + (m > 0 ? l.left * kin / m : 0) + Doubt::missing(scale_, rate * len, 1e-3 * len, 0);
    }
    double noise(i32 a, i32 b) const {
        double e = 0;
        if (!Q_.qual.none())
            for (i32 q = a; q < b; ++q) e += phred()[Q_.qual[size_t(q)]];
        return b > a ? e / (b - a) : 0;
    }  // announced errors per base
    // Substitutions of the pieces of an alignment that are not sequencing errors, in units of Doubt.
    double distance(const std::vector<Aln>& piece) const {
        double n = 0, len = 0;
        Aln x;
        for (const Aln& a : piece) {
            x = a;
            differences(x);
            for (const Ev& e : x.ev)
                if (e.sub && std::none_of(a.odd.begin(), a.odd.end(),
                                          [&](const Aln::Odd& o) { return e.q >= o.qa && e.q < o.qb; }))
                    n += double(real_[Q_.qual[size_t(e.q)]]);
            len += a.q1 - a.q0;
        }
        return len > 0 ? scale_.at(n / len) : 0;
    }
    // The chance that a segment lies at the wrong place (see Doubt). extra: distance of the read from this reference
    // that substitutions do not show.
    Trust misplaced(const Aln& a, double extra, const std::vector<Aln>& pool, bool main) const {
        const i32 q0 = a.q0, q1 = a.q1, k = ix_.k;
        const double kb = 1e-3 * std::max(1, q1 - q0);
        auto weigh = [&](const Ev& e) { return double(real_[Q_.qual[size_t(e.q)]]); };
        double n = 0;
        for (const Ev& e : a.ev)
            if (e.sub) n += weigh(e);
        const double rate = 1e-3 * n / kb, d1 = scale_.at(rate) + extra;
        double kin = 0, others = 0, next = 1e3;
        double shifts = 0, shifted = 0;  // places inside the same repeat: as such they are not wrong, but those that no seed lists may be anywhere
        std::vector<std::pair<u32, i64>> seen;
        const i32 mid = q0 + (q1 - q0) / 2;
        // This place itself: the two paths meet somewhere. A large gap in the middle moves the diagonal by thousands of bases.
        const auto here_too = [&](u32 txt, i32 q, i64 d) { return txt == a.txt && q >= q0 && q < q1 && std::abs(a.at(q) - q - d) < 1000; };
        const auto itself = [&](const Kin& y) {
            const size_t b = size_t(std::lower_bound(y.at.begin(), y.at.end(), q0) - y.at.begin()), e = size_t(std::upper_bound(y.at.begin(), y.at.end(), q1 - k) - y.at.begin());
            if (b >= e) return y.same(a.txt, a.at(mid) - mid, mid);
            for (size_t i = 1; i < 6; i += 2)
                if (const size_t z = b + i * (e - b) / 6; here_too(y.txt, y.at[z], y.line[z])) return true;
            return false;
        };
        auto line = [&](const Aln& x) {
            const i32 q = std::clamp(mid, x.q0, x.q1 - 1);
            return x.at(q) - q;
        };  // the diagonal in the middle of this segment
        auto known = [&](u32 txt, i64 d) {
            for (auto& z : seen)
                if (z.first == txt && std::abs(z.second - d) < 1000) return true;
            return false;
        };
        for (const Aln& x : pool) {  // places that were aligned: where only one of the two disagrees with the read,
                                     // the copies differ
            const i32 lo = std::max(q0, x.q0), hi = std::min(q1, x.q1);
            if (2 * i64(hi - lo) < q1 - q0 || known(x.txt, line(x))) continue;
            if (const auto met = [&](i32 q) { return here_too(x.txt, q, x.at(q) - q); }; met(lo + (hi - lo) / 6) || met(lo + (hi - lo) / 2) || met(hi - 1 - (hi - lo) / 6)) continue;
            double both = 0;
            int here = 0, there = 0, large = 0;
            auto from = [&](const Aln& y) {
                return std::lower_bound(y.ev.begin(), y.ev.end(), lo, [](const Ev& e, i32 q) { return e.q < q; });
            };
            auto p = from(a), r = from(x);
            for (;;) {
                while (p != a.ev.end() && p->q < hi && !p->sub) ++p;
                while (r != x.ev.end() && r->q < hi && !r->sub) {
                    large += r->bits > 40;
                    ++r;
                }
                const i32 u = p != a.ev.end() && p->q < hi ? p->q : hi, v = r != x.ev.end() && r->q < hi ? r->q : hi;
                if (u == hi && v == hi) break;
                if (u == v) {
                    both += weigh(*p);
                    ++p;
                    ++r;
                } else if (u < v) {
                    ++here;
                    ++p;
                } else {
                    ++there;
                    ++r;
                }
            }
            const double ov = hi - lo, e1 = scale_.at((here + both) / ov) + extra,
                         more = scale_.spread(
                             Doubt::BREAK * large +
                                 (hi - lo < q1 - q0 - 100 ? Doubt::BREAK + Doubt::BASE * (q1 - q0 - hi + lo) : 0),
                             q1 - q0),
                         e2 = scale_.at((there + both) / ov) + extra + more;
            kin += Doubt::ratio(e1, e2);
            others += 1;
            next = std::min(next, (there - here) / ov / scale_.unit + more);
            seen.push_back({x.txt, line(x)});
        }
        for (const Look& l : look_) {  // the others: by the seeds that they share with it
            auto a0 = std::lower_bound(l.seed.begin(), l.seed.end(), q0),
                 a1 = std::upper_bound(l.seed.begin(), l.seed.end(), q1 - k);
            if (a1 <= a0) continue;
            double own = 1e9, sum = 0, m = 0;
            std::vector<i32> mine;
            for (const Kin& y : l.kin)  // the seeds that this place explains
                if (itself(y)) {
                    own = std::min(own, y.fare);
                    for (i32 z : y.at)
                        if (z >= q0 && z <= q1 - k) mine.push_back(z);
                }
            if (mine.empty()) continue;
            std::sort(mine.begin(), mine.end());
            const double g1 = double(std::unique(mine.begin(), mine.end()) - mine.begin());
            double near = -1, self = 0;
            for (const Kin& y : l.kin) {
                if (2 * i64(std::min(q1, y.q1) - std::max(q0, y.q0)) < q1 - q0) continue;
                const double g = double(std::upper_bound(y.at.begin(), y.at.end(), q1 - k) -
                                        std::lower_bound(y.at.begin(), y.at.end(), q0));
                if (g < 1) continue;
                const double gap = 0.85 * std::max(0.0, std::log(g1 / g)) / k, d2 = scale_.at(rate + gap) + extra;
                if (itself(y)) {
                    const double odds = Doubt::ratio(d1, d2);
                    shifts += odds;
                    shifted += 1;
                    if (g > near) near = g, self = odds;
                    continue;
                }
                if (known(y.txt, y.near(mid))) continue;
                next = std::min(next, gap / scale_.unit);
                sum += Doubt::ratio(d1, d2) * (main || own > 1e8 ? 1.0 : std::exp2(std::min(0.0, own - y.fare)));
                m += 1;
                seen.push_back({y.txt, y.near(mid)});
            }
            if (near > 0) shifts -= self, shifted -= 1;  // the best of them is this place itself
            kin += sum;
            if (l.left > 0 && m + others + shifted > 0) {
                kin += l.left * ((kin + shifts) / (m + others + shifted));
                if (shifted > 0) next = std::min(next, std::max(0.0, (d1 + Doubt::HALF) * (shifted / std::max(shifts, 1e-9) - 1)));
            }
        }
        return {kin, Doubt::missing(scale_, n, kb, extra), next, d1, 1e3 * kb * scale_.unit, 0, 0, {}};
    }
    // What it costs to come to a stretch from the first n places of a list, and to go from it to one of them.
    std::pair<double, double> fares(u32 txt, i32 q0, i32 q1, i64 o0, i64 o1, const std::vector<Aln>& pool,
                                    size_t n) const {
        double in = far_, off = far_;
        for (size_t i = 0; i < n; ++i) {
            const Aln& x = pool[i];
            if (x.q0 < q0)
                in = std::min(in, x.txt == txt && x.q1 > q0 ? Law::gap(Law::GERM, 1)
                                                            : leap(x.txt, std::min(x.q1, q0), x.o0,
                                                                   std::min(x.o1, x.at(q0)), txt, q0, o0, o1));
            if (x.q1 > q1)
                off = std::min(off, x.txt == txt && x.q0 < q1 ? Law::gap(Law::GERM, 1)
                                                              : leap(txt, q1, o0, o1, x.txt, std::max(x.q0, q1),
                                                                     std::max(x.o0, x.at(q1)), x.o1));
        }
        return {in, off};
    }
    // Could a chain change the best explanation of the read so far, or the confidence in it? It can only gain what
    // that explanation loses on the bases that the chain covers, less its own differences (every break of a chain is
    // one) and what it costs to go there and back.
    bool matters(const Chain& c, const std::vector<Aln>& pool, size_t before, double paid) const {
        if (rival_.size() < 2) return true;
        auto upto = [&](i32 x) {
            auto z =
                std::upper_bound(rival_.begin(), rival_.end(), x, [](i32 a, const auto& r) { return a < r.first; });
            return z == rival_.begin() ? 0.0 : (z - 1)->second;
        };
        i32 a = std::max(0, c.q0 - 2 * ix_.k), b = std::min(Q_.n, c.q1 + 2 * ix_.k), own = 0;
        if (dense_) {
            const auto cfr = fr_of(c);
            for (size_t i = 1; i < cfr.size(); ++i)
                own += frag_[size_t(cfr[i])].q > frag_[size_t(cfr[i - 1])].q + frag_[size_t(cfr[i - 1])].n ||
                       frag_[size_t(cfr[i])].o - frag_[size_t(cfr[i])].q !=
                           frag_[size_t(cfr[i - 1])].o - frag_[size_t(cfr[i - 1])].q;
        } else {
            auto z = std::lower_bound(start_.begin(), start_.end(), c.q0);
            a = z == start_.begin() ? 0 : *(z - 1);
            z = std::upper_bound(start_.begin(), start_.end(), c.q1 - ix_.k);
            b = z == start_.end() ? Q_.n : *z + ix_.k;
            own = c.of - c.got;
        }
        const auto [in, off] = a > 0 || b < Q_.n ? fares(c.txt, c.q0, c.q1, c.o0, c.o1, pool, before ? before : pool.size()) : std::pair{0.0, 0.0};
        const double cost = std::min(rate_.hit[255] - rate_.miss[255], rate_.shut[1]);
        const double most = upto(b) - upto(a) - (a > 0 ? in : 0) - (b < Q_.n ? off : 0) + paid +
                            (single_ ? 0 : 60);  // bits that its own differences may cost
        if (most - own * cost <= 0) return false;
        if (dense_ || !single_) return true;
        // A place that differs from the read so little would be listed for more seeds: how many of them, if its
        // differences lie anywhere?
        double mean = 0, var = 0;
        const double rate = most / cost / std::max(1, b - a);
        for (auto z = std::lower_bound(start_.begin(), start_.end(), a); z != start_.end() && *z <= b - ix_.k; ++z) {
            const Cert& x = cert_[size_t(z - start_.begin())];
            const double p = std::exp(-rate * (x.b - x.a));
            mean += p;
            var += p * (1 - p);
        }
        return c.got + 0.5 >= mean - 3 * std::sqrt(var);
    }
    // Could the stretch that a chain spans come from there as it is, apart from the errors that the base qualities
    // announce?
    bool flawless(const Chain& c) const {
        return dense_ ? c.f >= 1.9 * (c.q1 - c.q0) : c.got >= 0.9 * intact_ * c.of - 1;
    }
    // The same question asked of the seeds: the best two places over a stretch, each explaining seeds that the other
    // does not, in turns along the read. A read with one origin contradicts it nowhere but at its few errors.
    bool contradict(const std::vector<i32>& use) const {
        if (use.empty()) return false;
        const Chain& x = chain_[size_t(use[0])];
        if (flawless(x)) return false;
        auto mark = [&](const Chain& c, std::vector<u8>& m) {
            m.assign(start_.size(), 0);
            for (i32 z : fr_of(c)) {
                const Frag& f = frag_[size_t(z)];
                for (auto a = std::lower_bound(start_.begin(), start_.end(), f.q);
                     a != start_.end() && *a <= f.q + f.n - ix_.k; ++a)
                    m[size_t(a - start_.begin())] = 1;
            }
        };
        std::vector<u8> mx, my;
        mark(x, mx);
        for (size_t i = 1; i < use.size() && i < 8; ++i) {
            const Chain& y = chain_[size_t(use[i])];
            const i32 lo = std::max(x.q0, y.q0), hi = std::min(x.q1, y.q1);
            if (2 * i64(hi - lo) < x.q1 - x.q0) continue;
            mark(y, my);
            int a = 0, b = 0, turns = 0, last = 0;
            for (size_t z = 0; z < start_.size(); ++z)
                if (start_[z] >= lo && start_[z] < hi && mx[z] != my[z]) {
                    const int w = mx[z] ? 1 : 2;
                    (mx[z] ? a : b) += 1;
                    turns += w != last;
                    last = w;
                }
            if (b >= 6 && turns >= 6 && double(a - b) * (a - b) < 9.0 * (a + b)) return true;
        }
        return false;
    }
    // Two places that each explain many of the other's differences: the read comes from neither of them, but from a
    // relative of both.
    bool conflict(const std::vector<Aln>& pool, size_t from) const {
        size_t w = from;
        for (size_t i = from; i < pool.size(); ++i)
            if (pool[i].S > pool[w].S) w = i;
        const Aln& x = pool[w];
        for (size_t i = from; i < pool.size(); ++i)
            if (i != w) {
                const Aln& y = pool[i];
                const i32 lo = std::max(x.q0, y.q0), hi = std::min(x.q1, y.q1);
                if (2 * i64(hi - lo) < x.q1 - x.q0) continue;
                int a = 0, b = 0;
                auto p = std::lower_bound(x.ev.begin(), x.ev.end(), lo, [](const Ev& e, i32 q) { return e.q < q; }),
                     q = std::lower_bound(y.ev.begin(), y.ev.end(), lo, [](const Ev& e, i32 v) { return e.q < v; });
                while (p != x.ev.end() && q != y.ev.end() && p->q < hi && q->q < hi) {
                    if (std::abs(p->q - q->q) <= 2) {
                        ++p;
                        ++q;
                    } else if (p->q < q->q) {
                        ++b;
                        ++p;
                    } else {
                        ++a;
                        ++q;
                    }
                }  // b: only the best place differs from the read, a: only the other one
                for (; p != x.ev.end() && p->q < hi; ++p) ++b;
                for (; q != y.ev.end() && q->q < hi; ++q) ++a;
                if (b >= 8 && double(a - b) * (a - b) < 9.0 * (a + b)) return true;
            }
        return false;
    }
    // Sequence of the read that one place lacks may be a copy of another place, at the price of two junctions: it
    // costs no more than that.
    void copies(std::vector<Aln>& pool) const {
        const i32 LEAST = i32(far_) + 1;
        bool any = false;
        for (const Aln& a : pool)
            for (const Ev& e : a.ev) any |= e.e - e.q >= LEAST;
        if (pool.size() < 2 || !any) return;
        std::vector<i32> v(pool.size());
        std::iota(v.begin(), v.end(), 0);
        std::sort(v.begin(), v.end(), [&](i32 a, i32 b) {
            return pool[size_t(a)].S != pool[size_t(b)].S ? pool[size_t(a)].S > pool[size_t(b)].S
                                                          : earlier(pool[size_t(a)], pool[size_t(b)]);
        });
        std::vector<Aln> model;
        for (size_t i = 0; i < v.size() && i < 8; ++i) model.push_back(pool[size_t(v[i])]);
        for (Aln& a : pool)
            for (Ev& e : a.ev)
                if (e.e - e.q >= LEAST) {
                    double least = e.bits;
                    for (const Aln& b : model) {
                        const i32 lo = std::max(b.q0, e.q), hi = std::min(b.q1, e.e);
                        if (hi - lo < LEAST) continue;
                        double x = 2 * far_ + fall(e.q, e.e) - fall(lo, hi);
                        for (const Ev& y : b.ev)
                            if (y.q >= lo && y.q < hi) x += y.bits;
                        least = std::min(least, x);
                    }
                    a.S += e.bits - least;
                    e.bits = least;
                }
    }
    static constexpr i32 OWN = 20;       // bases that a place must add to follow another one
    static constexpr double LEAST = 30;  // bits that the shortest junctions cost
    // The pieces of a list as a mosaic, in the order v.
    void lay(const std::vector<Aln>& p, const std::vector<i32>& v) {
        const size_t N = v.size();
        mos_.p.resize(N);
        mos_.into.clear();
        STADIA_CLOCK(lay);
        // What lies between two places is asked for every pair of them; the parts at its ends belong to one place each.
        edge_.resize(N);
        for (size_t j = 0; j < N; ++j) {
            const i32 a = p[size_t(v[j])].q1, b = p[size_t(v[j])].q0;
            edge_[j] = {a & 63 ? worth(a, std::min(Q_.n, (a + 63) & ~63)) : 0.0, b & 63 ? worth(b & ~63, b) : 0.0};
        }
        const auto between = [&](size_t k, size_t j, i32 a, i32 b) {  // fall(a, b), a the end of k, b the start of j
            return (a >> 6) == (b >> 6) ? worth(a, b) : edge_[k].first + (earn_[size_t(b >> 6)] - earn_[size_t((a + 63) >> 6)]) + edge_[j].second;
        };
        // Pieces one behind the other that explain more than it costs to go there and on. A way past them loses more than the one over
        // them, and if it is more than 60 bits, it counts for nothing in the sum over all ways either: such links are left out.
        const double most = far_ + rate_.clip;
        solid_.clear();
        lies_.resize(N);
        for (size_t j = 0; j < N; ++j) {
            const Aln& a = p[size_t(v[j])];
            double gain = fall(a.q0, a.q1) - most;
            for (const Ev& e : a.ev) gain -= e.bits;
            lies_[j] = {a.q0, a.q1, a.txt, a.line, 0};
            if (gain <= 0 || a.q1 - a.q0 < OWN) continue;
            if (solid_.empty() || a.q0 >= solid_.back().q1) solid_.push_back({a.q0, a.q1, gain});
            else if (gain > solid_.back().sum) solid_.back() = {a.q0, a.q1, gain};
        }
        double sum = 0;
        for (Solid& x : solid_) sum += std::exchange(x.sum, sum);
        solid_.push_back({Q_.n, Q_.n + 1, sum});
        for (Lies& e : lies_)
            e.solid = e.q1 - e.q0 < OWN ? solid_.size() : size_t(std::lower_bound(solid_.begin(), solid_.end(), e.q1, [](const Solid& x, i32 q) { return x.q0 < q; }) - solid_.begin());
        std::vector<i32> model;  // the best places, for what lies between two others
        const auto copied = [&](size_t k, size_t j, double most) {  // what the bases between the end of k and the start of j cost at most
            if (model.empty()) {
                models(p, model);
                past_.resize(N * model.size());
                for (size_t m = 0; m < model.size(); ++m) {
                    const Aln& c = p[size_t(model[m])];
                    lost_.assign(1, 0.0);
                    for (const Ev& e : c.ev) lost_.push_back(lost_.back() + e.bits);
                    const auto lost = [&](i32 q) {
                        return lost_[size_t(std::lower_bound(c.ev.begin(), c.ev.end(), q, [](const Ev& e, i32 x) { return e.q < x; }) - c.ev.begin())];
                    };
                    for (size_t i = 0; i < N; ++i) {
                        const Aln& a = p[size_t(v[i])];
                        const i32 lo = std::max(c.q0, a.q1), hi = std::min(c.q1, a.q0);
                        past_[i * model.size() + m] = {double(lo), fall(a.q1, lo) - lost(lo), double(hi), hi < a.q0 ? fall(std::max(0, hi), a.q0) + lost(hi) : lost(hi)};
                    }
                }
            }
            const size_t M = model.size();
            const Past *const x = past_.data() + k * M, *const y = past_.data() + j * M;
            for (size_t m = 0; m < M; ++m)
                if (y[m].hi - x[m].lo > std::floor(far_)) most = std::min(most, 2 * far_ + x[m].before + y[m].behind);
            return most;
        };
        for (size_t j = 0; j < N; ++j) {
            const Aln& b = p[size_t(v[j])];
            mos_.p[j] = {b.q0, b.q1, (b.q0 > 0 ? rate_.clip + fall(0, b.q0) : 0),
                         b.q1 < Q_.n ? rate_.clip + fall(b.q1, Q_.n) : 0, &b.ev};
            // A change of place has to explain bases that the first place cannot align. Two places that both align
            // the same stretch and differ in a few bases are copies between which sequence has been exchanged: the
            // molecule still lies at one of them. The pieces of one chain do follow each other: the gap between them
            // is an ordinary insertion or deletion, even if each of them can be carried on to the ends of the read.
            const size_t B = size_t(std::upper_bound(solid_.begin(), solid_.end(), std::min(b.q0, b.q1 - OWN), [](i32 q, const Solid& x) { return q < x.q1; }) - solid_.begin());
            for (size_t k = 0; k < N; ++k) {
                const Lies& e = lies_[k];
                if (k == j || !((b.q0 - e.q0 >= OWN && b.q1 - e.q1 >= OWN) || (e.line >> 8 == b.line >> 8 && e.line < b.line))) continue;
                const Aln& a = p[size_t(v[k])];
                const bool same = e.txt == b.txt, gap = b.q0 > e.q1;
                // at least so much is lost on the way over the solid pieces in between
                const double less = e.solid < B ? solid_[B].sum - solid_[e.solid].sum - most - 60 : 0;
                if (less > 0 && !same) continue;
                double rest = gap ? between(k, j, e.q1, b.q0) : 0;
                const double over = rest - less;
                if (gap && same && b.q0 - e.q1 > i32(far_) && !(less > 0 && over < 2 * far_)) rest = copied(k, j, rest);
                if (less > 0 && rest > over && !inserted(a, b, double(b.q0) - e.q1, double(b.o0 - a.o1))) continue;
                mos_.into.add(i32(k), jump(a, b) + (b.q0 > e.q1 + OWN && !same ? rate_.clip : 0) + rest);
            }
            mos_.into.next();
        }
    }
    // A stretch between two pieces of one place costs at most what it costs as a copy of another place: of one of the best.
    struct Past {
        double lo, before, hi, behind;  // where that copy can begin behind the one piece, and end before the other, with the bits lost up to there
    };
    std::vector<Past> past_;
    struct Solid {
        i32 q0, q1;
        double sum;  // of what those before it explain, less the changes of place
    };
    std::vector<Solid> solid_;
    struct Lies {
        i32 q0, q1;
        u32 txt, line;
        size_t solid;  // the first solid piece behind it
    };
    std::vector<Lies> lies_;
    std::vector<double> lost_;
    void models(const std::vector<Aln>& p, std::vector<i32>& v) const {
        v.resize(p.size());
        std::iota(v.begin(), v.end(), 0);
        const size_t M = std::min<size_t>(8, v.size());
        std::partial_sort(v.begin(), v.begin() + i64(M), v.end(), [&](i32 a, i32 b) {
            return p[size_t(a)].S != p[size_t(b)].S ? p[size_t(a)].S > p[size_t(b)].S
                                                    : earlier(p[size_t(a)], p[size_t(b)]);
        });
        v.resize(M);
    }
    // Whether no piece of a list can follow another one: they lie side by side on the read.
    static bool apart(const std::vector<Aln>& p) {
        i32 a0 = std::numeric_limits<i32>::max(), a1 = -1, b0 = a0, b1 = -1;
        for (const Aln& x : p) {
            if (x.line & 255) return false;
            a0 = std::min(a0, x.q0);
            a1 = std::max(a1, x.q0);
            b0 = std::min(b0, x.q1);
            b1 = std::max(b1, x.q1);
        }
        return a1 - a0 < OWN || b1 - b0 < OWN;
    }
    // Whether the best piece, `top` bits behind a perfect one, explains the read better than any path of several.
    bool alone(const std::vector<Aln>& p, double top) { return apart(p) || -top < least_jump(p) - 1e-3; }
    std::vector<double> whole_;
    int look_back_ = LOOK;
    // What the cheapest change of place between two pieces of a list costs at least: it depends on how close to each other they lie.
    double least_jump(const std::vector<Aln>& p) {
        near_by_.clear();
        for (const Aln& a : p) {
            if (a.line & 255) return 0;
            const i64 L = text_len(a.txt);
            const bool r = a.txt & 1;
            near_by_.push_back({a.txt >> 1, r ? L - a.o1 : a.o0, r ? L - a.o0 : a.o1});
        }
        std::sort(near_by_.begin(), near_by_.end(), [](const Range& a, const Range& b) { return a.ctg != b.ctg ? a.ctg < b.ctg : a.beg < b.beg; });
        i64 least = 1ll << 60, end = 0;
        for (size_t i = 0; i < near_by_.size(); ++i) {
            const Range& x = near_by_[i];
            if (i && near_by_[i - 1].ctg == x.ctg) least = std::min(least, std::max<i64>(0, x.beg - end)), end = std::max(end, x.end);
            else end = x.end;
        }
        return least >= 1ll << 60 ? far_ : std::min(far_, Law::gap(Law::GERM, 1 + double(least)));
    }
    struct Range {
        u32 ctg;
        i64 beg, end;
    };
    std::vector<Range> near_by_;
    u64 asked_ = 0;  // the list that explain was asked about last, and its answer
    double worth_ = 0;
    std::vector<Mosaic::Step> answer_;
    // The best explanation of the read by the places of a list; steps refer to the list. `bits`: what it is worth.
    std::vector<Mosaic::Step> explain(const std::vector<Aln>& p, double* bits = nullptr) {
        STADIA_CLOCK(explain);
        std::vector<Mosaic::Step> way;
        if (p.empty()) return way;
        {   // the best piece by itself, unless a change of place could pay
            whole_.resize(p.size());
            double top = -1e300;
            for (size_t i = 0; i < p.size(); ++i) {
                const Aln& a = p[i];
                double x = -(a.q0 > 0 ? rate_.clip + fall(0, a.q0) : 0) - (a.q1 < Q_.n ? rate_.clip + fall(a.q1, Q_.n) : 0);
                for (const Ev& e : a.ev) x -= e.bits;
                whole_[i] = x;
                top = std::max(top, x);
            }
            i32 j = -1;  // of equally good ones the first one in the order of by_read
            for (size_t i = 0; i < p.size(); ++i)
                if (whole_[i] >= top - Mosaic::EPS && (j < 0 || (p[i].q0 != p[size_t(j)].q0 ? p[i].q0 < p[size_t(j)].q0 : p[i].q1 < p[size_t(j)].q1))) j = i32(i);
            if (alone(p, top)) {
                if (bits) *bits = fall(0, Q_.n) + whole_[size_t(j)];
                way.push_back({j, p[size_t(j)].q0, p[size_t(j)].q1});
                return way;
            }
        }
        // The same question comes up again when a round of the search has added nothing.
        u64 key = p.size() * 0x9E3779B97F4A7C15ULL ^ std::bit_cast<u64>(fall(0, Q_.n));
        const auto mix = [&](u64 x) { key = std::rotl(key ^ x, 23) * 0xD6E8FEB86659FD93ULL; };
        for (const Aln& a : p) {
            mix(std::bit_cast<u64>(a.S));
            mix(std::bit_cast<u64>(a.prior));
            mix(u64(a.txt) << 32 | a.line);
            mix(u64(u32(a.q0)) << 32 | u32(a.q1));
            mix(u64(a.o0) << 20 ^ u64(a.o1));
            mix(a.ev.size());
        }
        if (key != asked_) {
            asked_ = key;
            const auto v = by_read(p);
            lay(p, v);
            worth_ = mos_.best(answer_);
            for (auto& w : answer_) w.piece = v[size_t(w.piece)];
        }
        if (bits) *bits = fall(0, Q_.n) + worth_;
        return answer_;
    }
    // Where to change from a to b on read [lo,hi]: the range of equally good positions. Of several such ranges the
    // one that leaves most to the place that comes first on the reference is taken, so that every read shows the
    // junction in the same way.
    Span change(const Aln& a, const Aln& b, i32 lo, i32 hi) const {
        std::vector<std::pair<i32, double>> turn;
        double cost =
            0;  // changing at c costs the differences of a that begin before c and those of b that end behind c
        for (const Ev& e : a.ev)
            if (e.q >= lo && e.q < hi) turn.push_back({e.q + 1, e.bits});
        for (const Ev& e : b.ev)
            if (e.e > lo && e.q < hi) {
                cost += e.bits;
                if (e.e <= hi) turn.push_back({e.e, -e.bits});
            }
        std::sort(turn.begin(), turn.end());
        auto at = [&](const Aln& p) {
            return std::pair<u64, i64>{u64(g_.ctg[p.txt >> 1].rank), against(p.txt) ? text_len(p.txt) - p.o1 : p.o0};
        };
        struct Part {
            i32 from, to;
            double cost;
        };
        std::vector<Part> w;
        i32 from = lo;
        double least = 1e300;
        for (size_t i = 0;;) {
            const i32 to = i < turn.size() ? turn[i].first - 1 : hi;
            if (to >= from) {
                if (!w.empty() && w.back().to == from - 1 && std::abs(w.back().cost - cost) < 1e-6) w.back().to = to;
                else w.push_back({from, to, cost});
                least = std::min(least, cost);
            }
            if (i >= turn.size()) break;
            from = turn[i].first;
            while (i < turn.size() && turn[i].first == from) cost += turn[i++].second;
        }
        if (at(a) < at(b)) std::reverse(w.begin(), w.end());
        for (const Part& x : w)
            if (x.cost < least + 1e-6) return {x.from, x.to};
        return {lo, hi};
    }
    std::vector<i32> by_read(const std::vector<Aln>& p) const {
        std::vector<i32> v(p.size());
        std::iota(v.begin(), v.end(), 0);
        std::sort(v.begin(), v.end(), [&](i32 a, i32 b) {
            const Aln &x = p[size_t(a)], &y = p[size_t(b)];
            return x.q0 != y.q0 ? x.q0 < y.q0 : x.q1 != y.q1 ? x.q1 < y.q1 : a < b;
        });
        return v;
    }

public:
    bool earlier(const Aln& a,
                 const Aln& b) const {  // a fixed order of places that survives every symmetry of the input
        const u32 ra = g_.ctg[a.txt >> 1].rank, rb = g_.ctg[b.txt >> 1].rank;
        if (ra != rb) return ra < rb;
        return a.o0 != b.o0 ? a.o0 < b.o0 : a.q0 != b.q0 ? a.q0 < b.q0 : a.o1 != b.o1 ? a.o1 < b.o1 : a.txt < b.txt;
    }
    static bool same_place(const Aln& a, const Aln& b) {
        return a.txt == b.txt && ((a.o0 == b.o0 && a.q0 == b.q0) || (a.o1 == b.o1 && a.q1 == b.q1));
    }
    void order(std::vector<Aln>& p)
        const {  // best first, each place once; equals are drawn by lot, the lot being the read itself
        if (p.size() <= 1) return;
        std::sort(p.begin(), p.end(),
                  [&](const Aln& a, const Aln& b) { return a.S != b.S ? a.S > b.S : earlier(a, b); });
        size_t kept = 0;
        for (size_t i = 0; i < p.size(); ++i) {
            bool dup = false;
            for (size_t j = 0; j < kept && !dup; ++j) dup = same_place(p[i], p[j]);
            if (dup) continue;
            if (kept != i) p[kept] = std::move(p[i]);
            ++kept;
        }
        p.resize(kept);
        std::vector<Aln>& u = p;
        for (size_t i = 0; i < u.size();) {
            size_t j = i;
            while (j < u.size() && u[j].S > u[i].S - 1e-6) ++j;
            if (j - i > 1) {
                std::sort(u.begin() + i64(i), u.begin() + i64(j),
                          [&](const Aln& a, const Aln& b) { return earlier(a, b); });
                std::rotate(u.begin() + i64(i), u.begin() + i64(i + Q_.hash % (j - i)), u.begin() + i64(j));
            }
            i = j;
        }
    }

    int edits(const Aln& A) const {  // mismatches and gap bases
        const u64 T = text_begin(A.txt);
        i32 q = A.q0;
        i64 o = A.o0;
        int m = 0;
        for (const auto& e : A.ops) {
            if (e.c == 'M') {
                const bool clean = !Q_.has_n && inside(T + u64(o), T + u64(o) + e.n);
                for (u32 b = 0; b < e.n; b += 32) {
                    u64 d = mism_bits(get32(Q_.f(), q + i64(b)) ^ g_.text32(i64(T) + o + b));
                    if (!clean) {
                        if (Q_.has_n) d |= get32(Q_.NF.data() + Query::PADW, q + i64(b)) & ODD;
                        d |= g_.nmask32(i64(T) + o + b, T, T + u64(text_len(A.txt)));
                    }
                    m += std::popcount(d & low_bases(int(std::min<u32>(32, e.n - b))));
                }
            } else m += int(e.n);
            if (e.c != 'D') q += i32(e.n);
            if (e.c != 'I') o += e.n;
        }
        return m;
    }
    // Places that no seed has listed. Disjoint stretches of the read must each hold a difference from them, which
    // bounds the bits that one can have. A seed lists its longest matches, so the places left out are no better than
    // the listed ones other than the best.
    Unlisted unseen(i32 q0, i32 q1, const std::vector<Aln>& p) {
        std::sort(cert_.begin(), cert_.end(),
                  [](const Cert& x, const Cert& y) { return x.b != y.b ? x.b < y.b : x.a < y.a; });
        i32 last = q0;
        int err = 0;
        u64 left = std::max(over_, u64(crowd_)), out = 0;
        for (auto& x : cert_) {
            if (x.a < q0 || x.b > q1) continue;
            left = std::max(left, x.left);
            out = std::max(out, x.left);
            if (x.a >= last) {
                ++err;
                last = x.b;
            }
        }
        if (!left) return {-1e9, -1e9, 0};
        double top = -1e9;
        for (const Aln& x : p)
            if (2 * i64(std::min(q1, x.q1) - std::max(q0, x.q0)) > q1 - q0) top = std::max(top, x.S);
        double sum = listed_;
        bool best = true;
        for (const Aln& x : p)
            if (2 * i64(std::min(q1, x.q1) - std::max(q0, x.q0)) > q1 - q0) {
                if (best && x.S == top) best = false;
                else sum += std::exp2(x.S - top + 60);
            }
        const double most = fall(q0, q1) - err * (rate_.hit[255] - rate_.miss[255]);
        return {most, top - 60 + std::log2(sum / listed_), double(left), out && most + std::log2(double(out)) > top - 20 ? fitting(q0, q1, out) : -1e9, top};
    }
    // How many of the places that no seed has listed can be expected to differ from the read once in each of the disjoint
    // stretches and nowhere else (as a logarithm). The index knows how many places match any part of a stretch. Copies
    // that match its widest one go on being lost, with every further base, at the rate at which they were lost at its end;
    // and for a difference in a stretch there are as many as end at its last base, and at that rate anywhere before.
    double fitting(i32 q0, i32 q1, u64 out) const {
        struct Group {
            const Cert* c;
            i32 from, to;  // one difference in here lies in every stretch of the group
        };
        std::vector<Group> group;
        i32 last = q0;
        for (const Cert& x : cert_) {  // by their ends
            if (x.a < q0 || x.b > q1) continue;
            if (x.a >= last) {
                group.push_back({&x, x.a, x.b});
                last = x.b;
            } else {
                Group& g = group.back();
                g.from = std::max(g.from, x.a);
                if (x.left && (!g.c->left || x.b - x.a > g.c->b - g.c->a)) g.c = &x;
            }
        }
        const Group* wide = nullptr;
        for (const Group& g : group)
            if (g.c->left && (!wide || g.c->b - g.c->a > wide->c->b - wide->c->a)) wide = &g;
        if (!wide) return -1e9;
        const auto ends = [&](const Cert& c) {  // of the places that match all but the last base: how many differ there
            const double all = double(matching(c, c.b - c.a - 1));
            return std::pair{all, all > 0 ? 1 - double(matching(c, c.b - c.a)) / all : 1.0};
        };
        const auto [all, off] = ends(*wide->c);
        const i32 w = wide->c->b - wide->c->a - 1, h = std::max(ix_.k, w - 32);
        const double rate = h < w ? std::max(1e-4, std::log(double(matching(*wide->c, h)) / std::max(1.0, all)) / (w - h)) : 0.5;
        double n = std::log2(std::max(1.0, all)) - 1.4427 * rate * (q1 - q0 - w);
        for (const Group& g : group) {
            const Cert& c = *g.c;
            const i32 at = c.q == c.a ? c.b - 1 : c.a;  // its last base, seen from the seed
            const double here = !c.left || at < g.from || at >= g.to ? 0 : &g == wide ? off : ends(c).second;
            n += std::log2(std::max(1e-9, std::max(here, rate * std::max(1, g.to - g.from))));
        }
        return std::min(n, std::log2(double(out)));
    }
    // How often the sequence that a place aligns occurs in the reference, by its seeds and the matching bases around each.
    u64 copies(const Aln& a) const {
        Aln x = a;
        differences(x);
        u64 least = ~0ULL;
        const int k = ix_.k;
        if (a.q1 - a.q0 < k) return least;
        scan_syncmers(Q_.code.data() + a.q0, a.q1 - a.q0, k, ix_.s, [&](i64 at, bool rc) {
            const i32 q = a.q0 + i32(at);
            i32 from = a.q0, to = a.q1;
            for (const Ev& e : x.ev) {
                if (e.q >= q + k) to = std::min(to, e.q);
                else if (e.e <= q) from = std::max(from, e.e);
                else from = q + 1;  // the seed itself holds a difference
            }
            if (from > q) return false;
            const u64 n = rc ? matching({q - 1, q + k, 0, q}, q + k - from) : matching({q, to, 0, q}, to - q);
            if (n) least = std::min(least, n);
            return least == 1;
        });
        return least;
    }
    // The places in the index that match the read from the seed of a stretch on over n bases.
    u64 matching(const Cert& c, i32 n) const {
        const int k = ix_.k, p = ix_.p, kb = ix_.kb, tb = ix_.tb;
        const bool rc = c.q != c.a;
        Seed s;
        s.q = c.q;
        s.rc = rc;
        s.room = rc ? Q_.room_left(c.q + k) : Q_.room_right(c.q);
        u64 w = rc ? get32(Q_.r(), Q_.n - k - c.q) : get32(Q_.f(), c.q);
        if (s.room < 32) w &= low_bases(s.room);
        s.w = rev2(w);
        const u64 x = s.w >> (64 - 2 * p), *const E = ix_.ent.data(), ctx = (s.w << (2 * p)) >> (64 - 2 * kb);
        const int kept = std::clamp(n - p, 0, kb), low = 2 * (kb - kept);
        const u64 a0 = (ctx >> low) << low, a1 = low < 64 ? a0 + (1ULL << low) : ~0ULL;
        const auto cut = [&](u64 lo, u64 hi, auto&& pred) {
            while (lo < hi) {
                const u64 m = (lo + hi) / 2;
                if (pred(m)) lo = m + 1;
                else hi = m;
            }
            return lo;
        };
        u64 x0 = 0, x1 = 0;
        if (n >= p + kb && c.y0 != ~0ULL) {
            x0 = c.y0;
            x1 = c.y1;
        } else {
            const u64 b = (n >= k && c.m0 != ~0ULL) ? c.m0 : ix_.start(x),
                      e = (n >= k && c.m1 != ~0ULL) ? c.m1 : ix_.start(x + 1);
            x0 = cut(b, e, [&](u64 i) { return (E[i] >> tb) < a0; });
            x1 = cut(x0, e, [&](u64 i) { return (E[i] >> tb) < a1; });
        }
        if (n <= p + kb || x0 == x1) return x1 - x0;
        // the texts behind them are in order, too: those that agree over n bases lie side by side
        const auto side = [&](u64 i) {  // -1: this text precedes the read's, 0: they agree, 1: it follows
            const u64 t = ix_.coord(E[i]);
            const i32 d = match_text(s, t, std::min(p + kb, s.room));
            if (d >= n) return 0;
            if (d >= s.room) return 0;
            if (!(brief() && g_.inside(t)) && d == i32(std::min<u64>(1u << 30, g_.locate(t).end - t))) return -1;
            const int qb = int((rc ? get32(Q_.r(), Q_.n - k - c.q + d) : get32(Q_.f(), c.q + d)) & 3);
            return g_.base(t + u64(d)) < qb ? -1 : 1;
        };
        const u64 y0 = cut(x0, x1, [&](u64 i) { return side(i) < 0; });
        return cut(y0, x1, [&](u64 i) { return side(i) <= 0; }) - y0;
    }

    // Where a molecule lies is another question than which places its sequence is closest to. Copies exchange
    // sequence: a molecule can lie at one place and show the sequence of another, differences and large events
    // included. How rare that is depends on how much closer the other place is (see Trust::PASS), not on the number
    // of errors that the sequencer would have to make. So steps of a path are given up for one place that aligns the
    // same bases, or for an insertion between their neighbours, if the changes of place cost more.
    // An event is weighed the same way: by the chance that a locus has one at least as large, which follows from the law of gaps.
    struct Paid {
        double few = 0, large = 0, bits = 0;
    };  // for the differences of a stretch: how many, what the size of the large ones costs, all of them under the error law
    static double locus() { return std::log2(double(Rates1::WINDOW)); }
    static double size(double g) { return std::log2(std::max(1.0, g)); }                          // more than a gap of one base
    static double event(double g) { return std::max(0.0, Law::GERM + Law::GAP_NORM - locus()) + size(g); }
    // A change of place on this scale. One along the text is an event of the molecule, wherever it is seen from. A change to
    // an unrelated text is a rare junction that has met this very place.
    double turn(const Aln& a, const Aln& b) const {
        if ((a.txt >> 1) != (b.txt >> 1)) return far_ - locus();
        const i32 lo = std::max(a.q0, b.q0), hi = std::min(a.q1, b.q1), qa = lo < hi ? lo + (hi - lo) / 2 : a.q1 - 1, qb = lo < hi ? qa : b.q0;
        const i64 x = a.at(qa), y = b.at(qb), dq = std::max(0, qb - qa - 1);
        if (a.txt == b.txt) return event(double(1 + std::max(dq, std::abs(y - x - (qb > qa ? 1 : 0)))));
        const i64 L = text_len(a.txt), z = L - 1 - y;
        return 4 + event(double(1 + std::min({std::abs(x - z), std::abs(x - (L - 1 - b.o0)), std::abs(x - (L - b.o1)), std::abs(a.o0 - z), std::abs(a.o1 - 1 - z)})));
    }
    class Purse {  // the same for any stretch of any piece
        const Aligner& a_;
        const std::vector<Aln>& p_;
        const std::vector<i32>& v_;
        std::vector<std::vector<Paid>> sum_;

    public:
        Purse(const Aligner& a, const std::vector<Aln>& p, const std::vector<i32>& v) : a_(a), p_(p), v_(v), sum_(v.size()) {}
        // The law of gaps falls with the square of the size, its tail with the size itself. What is inserted does not matter.
        double large(const Ev& e) const { return e.sub ? 0.0 : std::max(0.0, e.bits - a_.fall(e.q, e.e) - Law::GERM - Law::GAP_NORM) / 2; }
        const Aln& piece(i32 k) const { return p_[size_t(v_[size_t(k)])]; }
        Paid of(i32 k, i32 a, i32 b) {
            const auto& ev = piece(k).ev;
            auto& t = sum_[size_t(k)];
            if (t.empty()) {
                t.push_back({});
                for (const Ev& e : ev) {
                    Paid x = t.back();
                    x.bits += e.bits;
                    x.large += large(e);
                    ++x.few;
                    t.push_back(x);
                }
            }
            const auto at = [&](i32 q) {
                return size_t(std::lower_bound(ev.begin(), ev.end(), q, [](const Ev& e, i32 x) { return e.q < x; }) -
                              ev.begin());
            };
            const Paid &x = t[at(a)], &y = t[std::max(at(a), at(b))];
            return {y.few - x.few, y.large - x.large, y.bits - x.bits};
        }
    };
    // Bits against a molecule that lies at one place and shows n differences more there than at another one, on len bases.
    // Loci of some 10,000 bases have a history of their own, so on longer stretches each of them bears witness.
    double unlikely(double n, i32 len) const {
        return std::max(0.0, n) / (scale_.unit * std::clamp(len, 1, Rates1::WINDOW)) / Trust::PASS * 1.4427;
    }
    // Whether the bases between two pieces on one text can be an insertion. The pieces meet on the reference, or the second
    // one starts again inside the first one. Pieces that are short in comparison meet by chance: then what lies between them
    // is the molecule, and they are copies in it.
    static bool inserted(const Aln& a, const Aln& b, double dq, double dt) {
        if (a.txt != b.txt || dq <= 0 || dt >= LARGE) return false;
        const double x = a.q1 - a.q0, y = b.q1 - b.q0;
        return dt > -double(LARGE) ? dq <= std::min(double(LONGGAP), 4 * (x + y)) : -dt <= x && dq <= std::min(x, y);
    }
    void settle_down(const std::vector<Aln>& p, const std::vector<i32>& v, std::vector<Mosaic::Step>& way,
                     std::vector<u8>& put) {
        put.assign(way.size(), 0);
        Purse purse(*this, p, v);
        come_back(p, v, purse, way, put);
        for (size_t most = way.size(); most-- && way.size() > 1;) {
            give_up(p, v, purse, way, put);
            if (way.size() < 2 || !straighten(p, v, purse, way, put)) break;
        }
    }
    void give_up(const std::vector<Aln>& p, const std::vector<i32>& v, Purse& purse, std::vector<Mosaic::Step>& way,
                 std::vector<u8>& put) const {
        const size_t N = v.size();
        auto at = [&](size_t k) -> const Aln& { return p[size_t(v[k])]; };
        // Only a place that spans the steps can take them over. Both ends of the steps move to the right, so the places are
        // taken up in the order in which they begin, and those that end too early are dropped for good.
        std::vector<i32> begins(N), here, spans;
        std::iota(begins.begin(), begins.end(), 0);
        std::stable_sort(begins.begin(), begins.end(), [&](i32 a, i32 b) { return mos_.p[size_t(a)].q0 < mos_.p[size_t(b)].q0; });
        const auto drop = [&](std::vector<i32>& c, i32 b) { std::erase_if(c, [&](i32 k) { return mos_.p[size_t(k)].q1 < b - OWN; }); };
        while (way.size() > 1) {
            const size_t W = way.size();
            double most = 0;
            size_t begun = 0;
            here.clear();
            size_t bi = 0, bj = 0;
            std::vector<std::pair<double, i32>> best;
            std::vector<double> front(W + 1, 0.0);  // the change of place in front of each step; what no place explains is no change
            for (size_t s = 1; s < W; ++s) front[s] = turn(at(size_t(way[s - 1].piece)), at(size_t(way[s].piece)));
            for (size_t i = 0; i < W; ++i) {
                double n = 0, large = 0, turns = front[i];
                for (; begun < N && mos_.p[size_t(begins[begun])].q0 <= way[i].from + OWN; ++begun) here.push_back(begins[begun]);
                drop(here, way[i].to);
                spans = here;
                for (size_t j = i; j < W; ++j) {  // the steps from i to j are given up
                    const Paid own = purse.of(way[j].piece, way[j].from, way[j].to);
                    n += own.few;
                    large += own.large;
                    if (j > i) turns += front[j];
                    const i32 a = way[i].from, b = way[j].to;
                    const double old = turns + front[j + 1];
                    if (old <= most + 1e-6) continue;
                    drop(spans, b);
                    for (const i32 k : spans) {
                        const size_t c = size_t(k);
                        if (i == j && (k == way[i].piece || (i && k == way[i - 1].piece) || (j + 1 < W && k == way[j + 1].piece))) continue;
                        const double now = (i ? turn(at(size_t(way[i - 1].piece)), at(c)) : 0) +
                                           (j + 1 < W ? turn(at(c), at(size_t(way[j + 1].piece))) : 0);
                        if (old - now <= most - 1e-6) continue;
                        const Paid m = purse.of(i32(c), a, b);
                        const double gain = old - now - std::max(0.0, m.large - large) - unlikely(m.few - n, b - a);
                        if (gain > most + 1e-6) {
                            most = gain;
                            bi = i;
                            bj = j;
                            best.assign(1, {m.bits, i32(c)});
                        } else if (gain > most - 1e-6 && most > 0 && i == bi && j == bj)
                            best.push_back({m.bits, i32(c)});
                    }
                    if (i && j + 1 < W) {
                        const Aln &x = at(size_t(way[i - 1].piece)), &y = at(size_t(way[j + 1].piece));
                        if (x.txt != y.txt || a > x.q1 || b < y.q0 || a >= b) continue;
                        const double dq = b - a, dt = double(y.at(b) - x.at(a - 1) - 1);
                        if (!inserted(x, y, dq, dt) || y.at(b) <= x.o0) continue;
                        const double gain = old - exchanged(dq, dt);
                        if (gain > most + 1e-6) {
                            most = gain;
                            bi = i;
                            bj = j;
                            best.assign(1, {0, -1});
                        }
                    }
                }
            }
            if (best.empty()) return;
            if (best[0].second < 0) {
                way.erase(way.begin() + i64(bi), way.begin() + i64(bj) + 1);
                put.erase(put.begin() + i64(bi), put.begin() + i64(bj) + 1);
                continue;
            }
            // Whether the steps are given up is a question of events. For which place, the differences tell: of all that need no
            // dearer changes the closest one, of equally close ones any.
            if (bj > bi) {
                const auto dear = [&](i32 k) {
                    return (bi ? turn(at(size_t(way[bi - 1].piece)), at(size_t(k))) : 0) + (bj + 1 < W ? turn(at(size_t(k)), at(size_t(way[bj + 1].piece))) : 0);
                };
                const double limit = dear(best[0].second) + 1e-6;
                for (size_t k = 0; k < N; ++k)
                    if (mos_.p[k].q0 <= way[bi].from + OWN && mos_.p[k].q1 >= way[bj].to - OWN && dear(i32(k)) <= limit) best.push_back({purse.of(i32(k), way[bi].from, way[bj].to).bits, i32(k)});
            }
            double least = best[0].first;
            for (const auto& x : best) least = std::min(least, x.first);
            std::erase_if(best, [&](const auto& x) { return x.first > least + 1e-6; });
            std::sort(best.begin(), best.end(), [&](const auto& x, const auto& y) {
                return earlier(p[size_t(v[size_t(x.second)])], p[size_t(v[size_t(y.second)])]);
            });
            best.erase(std::unique(best.begin(), best.end(), [](const auto& x, const auto& y) { return x.second == y.second; }), best.end());
            way[bi] = {best[Q_.hash % best.size()].second, way[bi].from, way[bj].to};
            put[bi] = 1;
            way.erase(way.begin() + i64(bi) + 1, way.begin() + i64(bj) + 1);
            put.erase(put.begin() + i64(bi) + 1, put.begin() + i64(bj) + 1);
        }
    }
    // A path that leaves a place, lies on a copy of it for a while and comes back: the molecule lies at that place all
    // the time, and the sequence there has been exchanged for that of the copy. How far the two differ does not matter
    // then. It is shown at its place if that explains more of the stretch than it leaves open, as one piece or as
    // several with events between them. An inserted copy has nothing to be aligned with, and neither has sequence that
    // took the place of unrelated sequence. An inversion lies at its place already, the other way round.
    void come_back(const std::vector<Aln>& p, const std::vector<i32>& v, Purse& purse, std::vector<Mosaic::Step>& way,
                   std::vector<u8>& put) {
        const auto at = [&](i32 k) -> const Aln& { return p[size_t(v[size_t(k)])]; };
        for (size_t x = 0; x + 2 < way.size(); ++x)
            for (size_t y = x + 2; y < way.size(); ++y) {
                const Aln &a = at(way[x].piece), &b = at(way[y].piece);
                if (a.txt != b.txt) continue;
                const i32 q = way[x].to, q2 = way[y].from, from = way[x].from, to = way[y].to;
                const i64 o = a.at(q - 1) + 1, o2 = b.at(q2);
                if (o2 <= o || q2 - q < i32(LARGE) || o2 - o < i64(LARGE)) break;
                const auto within = [&](i32 k) {  // whether a piece lies between the two flanks, where the read is there
                    const Aln& c = at(k);
                    if (c.txt != a.txt || c.q0 >= q2 || c.q1 <= q) return false;
                    const i32 lo = std::max(c.q0, q), hi = std::min(c.q1, q2);
                    const i64 z = c.at(lo + (hi - lo) / 2);
                    return z >= o - i64(LARGE) && z < o2 + i64(LARGE);
                };
                bool away = false, turned = false;
                for (size_t z = x + 1; z < y; ++z) {
                    const Aln& c = at(way[z].piece);
                    away |= !within(way[z].piece);
                    if (c.txt != (a.txt ^ 1)) continue;
                    const i64 L = text_len(a.txt), m = L - 1 - c.at(way[z].from + (way[z].to - way[z].from) / 2);
                    turned |= m >= o - i64(LARGE) && m < o2 + i64(LARGE);
                }
                if (!away || turned) continue;
                std::vector<i32> own;
                for (size_t k = 0; k < v.size(); ++k)
                    if (within(i32(k))) own.push_back(i32(k));
                const auto place = [&](i32 k) {
                    const auto z = std::find(own.begin(), own.end(), k);
                    if (z == own.end()) own.push_back(k);
                };
                place(way[x].piece);
                place(way[y].piece);
                const size_t N = own.size();
                std::vector<std::vector<Ev>> ev(N);
                plain_.p.resize(N);
                plain_.into.clear();
                for (size_t j = 0; j < N; ++j) {
                    const Aln& c = at(own[j]);
                    for (const Ev& e : c.ev)
                        if (e.q >= from && e.e <= to) ev[j].push_back(e);
                    plain_.p[j] = {std::max(c.q0, from), std::min(c.q1, to), own[j] == way[x].piece ? 0 : 1e8, own[j] == way[y].piece ? 0 : 1e8, &ev[j]};
                    for (size_t k = 0; k < N; ++k)
                        if (const Aln& d = at(own[k]); k != j && ((c.q0 - d.q0 >= OWN && c.q1 - d.q1 >= OWN) || (d.line >> 8 == c.line >> 8 && d.line < c.line)))
                            plain_.into.add(i32(k), jump(d, c) + (c.q0 > d.q1 ? fall(d.q1, c.q0) : 0));
                    plain_.into.next();
                }
                std::vector<Mosaic::Step> now;
                const double cost = -plain_.best(now);
                const double flanks = purse.of(way[x].piece, from, q).bits + purse.of(way[y].piece, q2, to).bits,
                             none = fall(q, q2) + std::min(jump(a, b), replaced(q2 - q, double(o2 - o)));  // if nothing in between belongs here
                if (now.empty() || 2 * (cost - flanks) >= none || own[size_t(now.front().piece)] != way[x].piece || own[size_t(now.back().piece)] != way[y].piece) break;
                for (auto& w : now) w.piece = own[size_t(w.piece)];
                now.front().from = from;
                now.back().to = to;
                way.erase(way.begin() + i64(x), way.begin() + i64(y) + 1);
                put.erase(put.begin() + i64(x), put.begin() + i64(y) + 1);
                way.insert(way.begin() + i64(x), now.begin(), now.end());
                put.insert(put.begin() + i64(x), now.size(), u8(1));
                break;
            }
    }
    // What it costs a molecule to have dq bases in the place of dt bases (fewer than none: some are there twice): these very
    // ones, and on the scale of a locus.
    static double replaced(double dq, double dt) {
        return dt < 0 ? Law::gap(Law::GERM, dq - dt)
                      : (dq > 0 ? Law::gap(Law::GERM, dq) : 0) + (dt > 0 ? Law::gap(Law::GERM, dt) : 0);
    }
    static double exchanged(double dq, double dt) { return dt < 0 ? event(dq - dt) : (dq > 0 ? event(dq) : 0) + (dt > 0 ? event(dt) : 0); }
    // The same with events along one text: a place with a deletion or an insertion is still one place. For that the
    // path is laid once more, now under the law of genomes: small differences are almost free, an insertion is one
    // event, and changes of place cost what they do. Where the two paths differ, the changes that the new one saves
    // are weighed against its additional differences.
    Mosaic plain_;
    bool straighten(const std::vector<Aln>& p, const std::vector<i32>& v, Purse& purse, std::vector<Mosaic::Step>& way,
                    std::vector<u8>& put) {
        const size_t N = v.size();
        auto at = [&](i32 k) -> const Aln& { return p[size_t(v[size_t(k)])]; };
        const double each = unlikely(1, std::max(1000, Q_.n / 2));
        std::vector<std::vector<Ev>> ev(N);
        plain_.p = mos_.p;
        plain_.into = mos_.into;
        for (size_t k = 0; k < N; ++k) {
            ev[k] = at(i32(k)).ev;
            for (Ev& e : ev[k]) e.bits = std::max(0.0, std::min(e.bits, each + purse.large(e)));
            plain_.p[k].ev = &ev[k];
        }
        // Along one text: one event, whatever the inserted bases are. Sequence in the place of other sequence is none, and
        // neither is sequence that follows the first piece or leads to the second one on this very text: it is at home.
        const size_t W = way.size();
        std::vector<double> home(2 * N * (W + 1), 0.0);  // bits at home up to each step: seen from the end of a piece, from its start
        std::vector<size_t> first(N), last(N);           // the first step behind the end of a piece, the first one that is not before its start
        for (size_t k = 0; k < N; ++k) {
            const Aln& a = at(i32(k));
            double *const h = home.data() + 2 * k * (W + 1), *const g = h + W + 1;
            first[k] = last[k] = W;
            for (size_t s = W; s--;) {
                const i32 m = way[s].from + (way[s].to - way[s].from) / 2;
                if (m >= a.q1) first[k] = s;
                if (m >= a.q0) last[k] = s;
            }
            for (size_t s = 0; s < W; ++s) {
                const Aln& z = at(way[s].piece);
                const i32 m = way[s].from + (way[s].to - way[s].from) / 2;
                const i64 behind = m - a.q1, ahead = a.q0 - m;
                const bool same = z.txt == a.txt, x = same && behind > 0 && std::abs(z.at(m) - a.o1 - behind) <= behind,
                           y = same && ahead > 0 && std::abs(a.o0 - z.at(m) - ahead) <= ahead;
                h[s + 1] = h[s] + (x ? fall(way[s].from, way[s].to) : 0.0);
                g[s + 1] = g[s] + (y ? fall(way[s].from, way[s].to) : 0.0);
            }
        }
        const auto bend = [&](i32 k, i32 j) {
            const Aln &a = at(k), &b = at(j);
            const double dq = b.q0 - a.q1, dt = double(b.o0 - a.o1);
            if (inserted(a, b, dq, dt)) {
                const size_t x = first[size_t(k)], y = std::max(x, last[size_t(j)]);
                const double *const h = home.data() + 2 * size_t(k) * (W + 1), *const g = home.data() + (2 * size_t(j) + 1) * (W + 1);
                return exchanged(dq, dt) + std::max(h[y] - h[x], g[y] - g[x]);
            }
            return turn(a, b) + (dq > 0 ? fall(a.q1, b.q0) : 0);
        };
        for (size_t j = 0; j < N; ++j)
            for (u32 l = plain_.into.start[j]; l < plain_.into.start[j + 1]; ++l)
                plain_.into.cost[l] = std::min(plain_.into.cost[l], bend(plain_.into.from[l], i32(j)));
        std::vector<Mosaic::Step> now;
        plain_.best(now);
        std::vector<i32> cut;
        for (const auto* w : {&way, &now})
            for (const auto& s : *w) {
                cut.push_back(s.from);
                cut.push_back(s.to);
            }
        std::sort(cut.begin(), cut.end());
        cut.erase(std::unique(cut.begin(), cut.end()), cut.end());
        const auto on = [](const std::vector<Mosaic::Step>& w, i32 q) {
            for (const auto& s : w)
                if (q >= s.from && q < s.to) return s.piece;
            return -1;
        };
        // one path on a stretch: its changes of place, there and at its ends, and what else it leaves to be explained
        struct Side {
            double turns = 0, few = 0, large = 0;
        };
        const auto side = [&](const std::vector<Mosaic::Step>& w, i32 a, i32 b, bool old) {
            Side x;
            for (size_t s = 0; s < w.size(); ++s) {
                if (s && w[s].from >= a && w[s - 1].to <= b) x.turns += old ? turn(at(w[s - 1].piece), at(w[s].piece)) : bend(w[s - 1].piece, w[s].piece);
                const i32 lo = std::max(a, w[s].from), hi = std::min(b, w[s].to);
                if (lo >= hi) continue;
                const Paid c = purse.of(w[s].piece, lo, hi);
                x.few += c.few;
                x.large += c.large;
            }
            if (a < w.front().from) x.turns += rate_.clip + fall(a, std::min(b, w.front().from));
            if (b > w.back().to) x.turns += rate_.clip + fall(std::max(a, w.back().to), b);
            return x;
        };
        std::vector<Mosaic::Step> next;
        std::vector<u8> from_new;
        bool any = false;
        for (size_t i = 0; i + 1 < cut.size();) {
            // Bases that neither path explains belong to the stretch beside them: the change of place lies there.
            size_t j = i;
            bool other = false, take = false;
            for (; j + 1 < cut.size(); ++j) {
                const i32 x = on(way, cut[j]), y = on(now, cut[j]);
                if (x == y && x >= 0) break;
                other |= x != y;
            }
            if (other) {
                const i32 a = cut[i], b = cut[j];
                const Side x = side(way, a, b, true), y = side(now, a, b, false);
                take = x.turns - y.turns - std::max(0.0, y.large - x.large) - unlikely(y.few - x.few, b - a) > 1e-6;
                any |= take;
            } else j = std::max(j, i + 1);
            for (size_t z = i; z < j; ++z)
                if (const i32 k = on(take ? now : way, cut[z]); k >= 0) {
                    u8 mark = take;
                    if (!take)
                        for (size_t s = 0; s < way.size(); ++s)
                            if (cut[z] >= way[s].from && cut[z] < way[s].to) mark = put[s];
                    if (!next.empty() && next.back().piece == k && next.back().to == cut[z]) {
                        next.back().to = cut[z + 1];
                        from_new.back() |= mark;
                    } else {
                        next.push_back({k, cut[z], cut[z + 1]});
                        from_new.push_back(mark);
                    }
                }
            i = j;
        }
        if (!any) return false;
        way.swap(next);
        put.swap(from_new);
        return true;
    }
    // The read as a path through its places (see mosaic.hpp), and how sure each step of it is. With an anchor, the
    // reported path is the best one through that place.
    std::vector<Segment> resolve(const std::vector<Aln>& p, i32 anchor = -1) {
        STADIA_CLOCK(resolve);
        std::vector<Segment> out;
        if (p.empty()) return out;
        auto v = by_read(p);
        i32 mark = -1;
        if (anchor >= 0) {  // the read can only gain from another place what this one leaves unexplained
            const Aln& a = p[size_t(anchor)];
            const double lost = fall(0, Q_.n) - a.S;
            std::erase_if(v, [&](i32 i) {
                const Aln& x = p[size_t(i)];
                if (i == anchor) return false;
                if (x.counted()) return true;
                if (lost < Law::GERM || (x.q0 + OWN > a.q0 && x.q1 < a.q1 + OWN && x.line >> 8 != a.line >> 8)) return true;  // it can neither come before nor behind
                return std::min(jump(a, x), jump(x, a)) >= lost;
            });
            mark = i32(std::find(v.begin(), v.end(), anchor) - v.begin());
        }
        const size_t N = v.size();
        std::vector<Mosaic::Step> way;
        const double base = fall(0, Q_.n) - place_;
        lay(p, v);
        const double most = base + mos_.best(way, mark);
        if (anchor < 0 && most <= 0) return out;  // the read is as well explained without the reference
        std::vector<u8> put(way.size(), 0);
        if (single_ && anchor < 0 && way.size() > 1) settle_down(p, v, way, put);
#ifdef STADIA_DEBUG  // STADIA_DEBUG_WAY
        for (size_t k = 0; k < N; ++k) {
            const Aln& x = p[size_t(v[k])];
            std::fprintf(stderr,
                         "  piece %zu line %u.%u %s%c q %d-%d fwd %lld-%lld S %.0f prior %.0f similar %.0f "
                         "differences %zu worth %.0f\n",
                         k, x.line >> 8, x.line & 255, g_.ctg[x.txt >> 1].name.c_str(), x.txt & 1 ? '-' : '+', x.q0,
                         x.q1, (long long)(x.txt & 1 ? text_len(x.txt) - x.o1 : x.o0),
                         (long long)(x.txt & 1 ? text_len(x.txt) - x.o0 : x.o1), x.S, x.prior, x.similar(),
                         x.ev.size(), [&] {
                             double t = 0;
                             for (auto& e : x.ev) t += e.bits;
                             return t;
                         }());
        }
        for (auto& w : way) std::fprintf(stderr, "  way: piece %d for read %d-%d\n", w.piece, w.from, w.to);
#endif
        mos_.sum(way);
        const double sum = base + mos_.Z - (way.empty() ? 0 : broken(way.front().from, way.back().to)),
                     Z = Mosaic::add(sum, scale_.strange);  // or the read is not from this reference
        std::vector<Span> keep;
        for (const auto& w : way) keep.push_back({w.from, w.to});
        auto piece = [&](size_t s) -> const Aln& { return p[size_t(v[size_t(way[s].piece)])]; };
        for (size_t s = 0; s + 1 < way.size(); ++s) {
            const i32 lo = std::max(piece(s + 1).q0, keep[s].first), hi = std::min(piece(s).q1, keep[s + 1].second);
            if (hi >= lo) {
                const Span c = change(piece(s), piece(s + 1), lo, hi);
                keep[s].second = c.second;
                keep[s + 1].first = c.first;
            }
        }
        size_t main = way.size();
        for (size_t s = 0; s < way.size(); ++s) {
            const Aln& a = piece(s);
            const i32 j = way[s].piece, t = mos_.when[s];
            auto z = mos_.share[s].begin();
            Segment S;
            double here = 0, there = 0;
            const Aln* next = nullptr;
            S.a = keep[s].first <= a.q0 && keep[s].second >= a.q1 ? a : part(a, keep[s].first, keep[s].second);
            if (S.a.ops.empty()) continue;
            for (size_t k = 0; k < N;
                 ++k) {  // here: the read lies at this place; there: it lies on the reference, wherever that is
                const Aln& x = p[size_t(v[k])];
                const double share = z != mos_.share[s].end() && z->first == i32(k) ? (z++)->second : 0;
                const bool same = i32(k) == j || (share > 0 && x.txt == a.txt && std::abs(x.at(t) - a.at(t)) <= 8);
                there += share;
                if (same) here += share;
                else if (2 * i64(std::min(a.q1, x.q1) - std::max(a.q0, x.q0)) > a.q1 - a.q0 && (!next || x.S > next->S))
                    next = &x;
            }
            if (anchor >= 0) {
                next = nullptr;
                for (const Aln& x : p)
                    if (2 * i64(std::min(a.q1, x.q1) - std::max(a.q0, x.q0)) > a.q1 - a.q0 && (!next || x.S > next->S) &&
                        !(x.txt == a.txt && std::abs((x.o0 - x.q0) - (a.o0 - a.q0)) <= 8))
                        next = &x;
            }
            const double lost = way.size() > 1 ? 2 * far_ : 0,
                         un = unseen(a.q0, a.q1, p).log2() - a.S + std::log2(std::max(1e-300, here)) + sum - lost,
                         all = Mosaic::add(Z, un), scale = std::exp2(sum - all);
            S.err = put[s] ? 0 : std::clamp(1 - here * scale, 0.0, 1.0);
            S.doubt = there * scale + std::exp2(un - all) < 0.5;
            S.second = next ? double(path_score(*next)) : 0;
            if (S.a.ops != a.ops) score(S.a);
            if (anchor >= 0 ? j == mark && (main == way.size() || S.a.S > out[main].a.S)
                            : main == way.size() || S.a.S > out[main].a.S)
                main = out.size();
            out.push_back(std::move(S));
        }
        if (out.empty()) return out;
        out[main < out.size() ? main : 0].main = true;
        std::erase_if(out, [](const Segment& s) { return !s.main && s.doubt; });
        for (size_t i = 0;
             i + 1 < out.size();) {  // one molecule, one record: neighbours on one text; the two sides of an
                                     // insertion that was copied from elsewhere, or of an inversion
            if (join(out[i], out[i + 1])) {
                out.erase(out.begin() + i64(i) + 1);
                continue;
            }
            bool done = false;
            double cost = jump(out[i].a, out[i + 1].a), told = 0,
                   bits = 0;  // of the places in between: the bases that they explain, and what that is worth
            for (size_t k = i + 2; k < out.size() && !done; ++k) {
                {
                    const Aln& z = out[k - 1].a;
                    told += matched(z);
                    bits += z.S + (z.q0 > 0 ? rate_.clip : 0) + (z.q1 < Q_.n ? rate_.clip : 0);
                }
                cost += jump(out[k - 1].a, out[k].a);
                const Aln &a = out[i].a, &c = out[k].a;
                if (a.txt != c.txt) continue;
                const double dq = c.q0 - a.q1, dt = double(c.o0 - a.o1);
                const Aln& b = out[i + 1].a;
                const bool turned =
                    k == i + 2 && b.txt == (a.txt ^ 1) && b.q1 - b.q0 <= (a.q1 - a.q0) + (c.q1 - c.q0);
                if (!turned) {
                    if (dq <= 0) continue;
                    if (bits - (cost - jump(a, c)) >= place_) {  // the places in between are no accident
                        const double price = dt < 0
                                                 ? Law::gap(Law::GERM, dq - dt)
                                                 : Law::gap(Law::GERM, dq) + (dt > 0 ? Law::gap(Law::GERM, dt) : 0);
                        if (price + place_ >= cost) continue;  // not cheaper as one insertion
                        if (dt >= LARGE && 2 * told > dq)
                            continue;  // sequence in the place of other sequence: not one insertion
                    }
                }
                if (!join(out[i], out[k])) continue;
                done = true;
                out.erase(out.begin() + i64(k));
                auto shown = [&](const Aln& m) {
                    i64 n = 0;
                    i32 q = out[i].a.q0;
                    for (const auto& e : out[i].a.ops) {
                        if (e.c == 'M') n += std::max(0, std::min(q + i32(e.n), m.q1) - std::max(q, m.q0));
                        if (e.c != 'D') q += i32(e.n);
                    }
                    return 2 * n > m.q1 - m.q0;
                };
                for (size_t z = k; --z > i;)
                    if (!out[z].main && (!turned || shown(out[z].a)))
                        out.erase(
                            out.begin() +
                            i64(z));  // an insertion is shown once, and what the record aligns needs no second one
            }
            if (!done) ++i;
        }
        for (Segment& s : out)
            if (s.joined) {
                polish(s.a);
                score(s.a);
            }
        if (out.size() >
            1) {  // inside a tandem repeat there is one alignment: pieces of the same repeat beside it say nothing
            std::vector<u8> gone(out.size(), 0);
            for (size_t i = 0; i < out.size(); ++i)
                for (size_t j = 0; j < out.size() && !out[i].main && !gone[i]; ++j)
                    if (i != j && !gone[j] && out[i].a.txt == out[j].a.txt) {
                        const auto [a, b] = repeat_of(out[i].a);
                        gone[i] = b > a && out[j].a.o0 < b && out[j].a.o1 > a;
                    }
            size_t n = 0;
            for (size_t i = 0; i < out.size(); ++i)
                if (!gone[i]) {
                    if (n != i) out[n] = std::move(out[i]);
                    ++n;
                }
            out.resize(n);
        }
        if (single_ && anchor < 0) {  // junctions and what no place explains count against all of them, unless the
                                      // qualities announce noise
            double extra = Doubt::BREAK * double(out.size() - 1);
            i32 at = 0;
            auto gap = [&](i32 a, i32 b) {
                if (b - a >= 100) extra += Doubt::clean(noise(a, b)) * (Doubt::BREAK + Doubt::BASE * (b - a));
            };
            for (const Segment& s : out) {
                gap(at, s.a.q0);
                at = std::max(at, s.a.q1);
                for (const auto& e : s.a.odd)
                    if (e.llr <= 0) gap(e.qa, e.qb);
            }
            gap(at, Q_.n);
            extra = scale_.spread(extra, Q_.n);
            for (Segment& s : out) {
                const double e = s.err;
                s.trust = misplaced(s.a, extra, p, s.main);
                s.trust.elsewhere = e;
                const double h = hidden(s.a, p);
                s.trust.hidden = h / (1 + h);
                s.err = s.trust.odds() / (1 + s.trust.odds());
                s.odds = s.trust.mapq_odds();
            }
        }
        return out;
    }

    // Bases that the genome's own statistics predict say little about where a read comes from, and a place in a satellite can
    // be worth less than its differences cost. That is a question of belief. A stretch that no record holds is still shown
    // where it fits best, every base counted in full, but nobody should rely on it.
    void complete(const std::vector<Aln>& pool, std::vector<Segment>& out) {
        constexpr i32 STRETCH = 100;
        if (known_.empty() || pool.empty()) return;
        std::vector<Span> open;
        i32 at = 0;
        for (const Segment& s : out) {
            if (s.a.q0 - at >= STRETCH) open.push_back({at, s.a.q0});
            at = std::max(at, s.a.q1);
        }
        if (Q_.n - at >= STRETCH) open.push_back({at, Q_.n});
        if (open.empty()) return;
        STADIA_CLOCK(complete);
        known_.hide(true);
        const bool generous = generous_;
        generous_ = true;
        earn();
        std::vector<Aln> p;
        for (const Segment& s : out) {
            p.push_back(s.a);
            score(p.back());
        }
        const size_t old = p.size();
        for (const Aln& x : pool)
            for (const Span& u : open)
                if (std::min(x.q1, u.second) - std::max(x.q0, u.first) >= STRETCH / 2) {
                    Aln y = part(x, u.first, u.second);
                    if (!y.ops.empty() && score(y) + 2 * rate_.clip > 0) p.push_back(std::move(y));
                }
        // Sequence assembled across a centromere lies on one copy after the other, and which ones cannot be told from seeds that
        // list a few of thousands of places. Part by part every seed is looked up, and the best chain is taken. What is not
        // longer than one such part has been searched like that already.
        const i32 whole = SAMPLE * WIDE;
        for (const Span& u : open) {
            i32 done = u.first;
            for (const Aln& x : pool)
                if (x.q0 <= done + STRETCH && x.q1 > done && x.q1 - x.q0 >= whole) done = std::min(x.q1, u.second);
            // A single read has been searched with its own seeds already.
            while (u.second - done >= whole && (u.second - u.first) * intact_ >= 2 * whole) {
                const i32 to = u.second - done < 2 * whole ? u.second : done + whole;
                dense_ = true;
                reach_ = MAXGAP;
                seeds(done, to, 1, CAP, true);
                fragments();
                chains(true);
                i32 end = to;
                if (!chain_.empty()) {
                    std::vector<Aln> piece;
                    rival_.clear();
                    base_.clear();
                    base_align(chain_[0], std::max(u.first, done - whole), u.second, piece);  // what lies behind has been explained
                    for (Aln& x : piece) {
                        x.line = u32(p.size() + pool.size() + 1) << 8;
                        if (score(x) + 2 * rate_.clip <= 0) continue;
                        if (x.q0 < to && x.q1 > end) end = x.q1;
                        p.push_back(std::move(x));
                    }
                }
                done = end;
            }
        }
        std::vector<Mosaic::Step> way;
        const auto v = by_read(p);
        if (p.size() > old) {
            lay(p, v);
            if (fall(0, Q_.n) + mos_.best(way) <= place_) way.clear();
            else mos_.sum(way);
        }
        std::vector<u8> fresh(old, 0);
        for (size_t s = 0; s < way.size(); ++s) {
            const size_t j = size_t(v[size_t(way[s].piece)]);
            if (j < old) continue;
            const Aln& a = p[j];
            const i32 t = mos_.when[s];
            double here = 0, there = 0;
            for (const auto& [k, share] : mos_.share[s]) {
                const Aln& x = p[size_t(v[size_t(k)])];
                there += share;
                if (size_t(v[size_t(k)]) == j || (share > 0 && x.txt == a.txt && std::abs(x.at(t) - a.at(t)) <= 8)) here += share;
            }
            Segment S;
            S.a = part(a, way[s].from, way[s].to);
            // What is worth less than the choice among all places could be anywhere.
            if (S.a.ops.empty() || score(S.a) + ((S.a.q0 > 0) + (S.a.q1 < Q_.n)) * rate_.clip < place_) continue;
            S.trust.elsewhere = there > 0 ? std::clamp(1 - here / there, 0.0, 1.0) : 1;
            S.err = std::max(0.5, S.trust.elsewhere);
            S.trust.gone = 10 * Trust::SURE;  // never more than MAPQ 1, and 0 if another place is half as likely
            S.trust.hidden = 3 * S.trust.elsewhere < 1 ? 0 : 1;
            S.odds = S.trust.mapq_odds();
            for (size_t k = 0; k < p.size(); ++k)
                if (k != j && 2 * i64(std::min(a.q1, p[k].q1) - std::max(a.q0, p[k].q0)) > a.q1 - a.q0) S.second = std::max(S.second, double(path_score(p[k])));
            const size_t to = size_t(std::find_if(out.begin(), out.end(), [&](const Segment& x) { return x.a.q0 > S.a.q0; }) - out.begin());
            out.insert(out.begin() + i64(to), std::move(S));
            fresh.insert(fresh.begin() + i64(to), 1);
        }
        for (size_t i = 0; i + 1 < out.size();) {  // in line, but no large event on such evidence
            Segment &a = out[i], &b = out[i + 1];
            const bool both = fresh[i] && fresh[i + 1];
            const i64 dq = b.a.q0 - a.a.q1, dt = b.a.o0 - a.a.o1;
            Segment one = a;
            const bool near = both ? std::max(dt, dq) <= std::min(a.a.q1 - a.a.q0, b.a.q1 - b.a.q0) : std::abs(dt - dq) < LARGE && std::max(dt, dq) < LARGE;
            if ((fresh[i] || fresh[i + 1]) && a.a.txt == b.a.txt && near && join(one, b)) {
                const Segment& sure = b.odds < a.odds ? b : a;
                one.trust = sure.trust;
                one.odds = sure.odds;
                one.err = sure.err;
                one.second = sure.second;
                polish(one.a);
                score(one.a);
                a = std::move(one);
                fresh[i] = both;
                out.erase(out.begin() + i64(i) + 1);
                fresh.erase(fresh.begin() + i64(i) + 1);
            } else ++i;
        }
        known_.hide(false);
        generous_ = generous;
        earn();
        // A stretch that says nothing about where it comes from is shown only where the rest of the molecule expects it. The
        // reads of all satellites would otherwise lie on the one array of the reference that is most like them. And a stretch of
        // which less than half can be shown is other sequence: a few scraps in it say nothing.
        std::vector<i64> shown(open.size(), 0);
        for (size_t k = 0; k < open.size(); ++k)
            for (size_t i = 0; i < out.size(); ++i)
                if (fresh[i]) shown[k] += std::max(0, std::min(out[i].a.q1, open[k].second) - std::max(out[i].a.q0, open[k].first));
        for (size_t i = 0; i < out.size();) {
            const Aln& x = out[i].a;
            bool here = !fresh[i];
            if (Aln y; !here) y = x, here = score(y) + ((y.q0 > 0) + (y.q1 < Q_.n)) * rate_.clip > place_;
            const auto u = std::find_if(open.begin(), open.end(), [&](const Span& z) { return z.first <= x.q0 && x.q1 <= z.second; });
            for (size_t j = 0; j < out.size() && !here && u != open.end(); ++j) {
                const Aln& z = out[j].a;
                const i64 by = z.q0 < x.q0 ? z.o1 - z.q1 : z.o0 - z.q0;
                here = !fresh[j] && z.txt == x.txt && std::abs(x.o0 - x.q0 - by) <= u->second - u->first;
            }
            if (fresh[i])
                for (size_t k = 0; k < open.size(); ++k)
                    here &= x.q0 >= open[k].second || x.q1 <= open[k].first || 2 * shown[k] >= open[k].second - open[k].first;
            if (here) ++i;
            else {
                out.erase(out.begin() + i64(i));
                fresh.erase(fresh.begin() + i64(i));
            }
        }
        if (!out.empty() && std::none_of(out.begin(), out.end(), [](const Segment& x) { return x.main; }))
            std::max_element(out.begin(), out.end(), [](const Segment& a, const Segment& b) { return a.a.S < b.a.S; })->main = true;
    }

private:
    double leap(u32 ta, i32 aq1, i64 ao0, i64 ao1, u32 tb, i32 bq0, i64 bo0,
                i64 bo1) const {  // bits paid to go from the end of chain a to the start of chain b
        const i64 ov = std::max(0, aq1 - bq0), dq = std::max(0, bq0 - aq1);
        if (ta == tb) return std::min(far_, Law::gap(Law::GERM, double(1 + std::max(dq, std::abs(bo0 + ov - ao1)))));
        if (ta == (tb ^ 1)) {
            const i64 L = text_len(ta), e = L - ao1;
            return std::min(
                far_, Law::gap(Law::GERM + 4, double(1 + std::min(std::abs(bo0 - e), std::abs(bo1 - (L - ao0))))));
        }
        return far_;
    }
    // Between two alignments the distance is taken where they meet: in the middle of the bases that both cover, or
    // between the end of a and the start of b.
    double jump(const Aln& a, const Aln& b) const {
        if ((a.txt >> 1) != (b.txt >> 1)) return far_;
        const i32 lo = std::max(a.q0, b.q0), hi = std::min(a.q1, b.q1), qa = lo < hi ? lo + (hi - lo) / 2 : a.q1 - 1,
                  qb = lo < hi ? qa : b.q0;
        const i64 x = a.at(qa), y = b.at(qb), dq = std::max(0, qb - qa - 1);
        if (a.txt == b.txt)
            return std::min(far_, Law::gap(Law::GERM, double(1 + std::max(dq, std::abs(y - x - (qb > qa ? 1 : 0))))));
        const i64 L = text_len(a.txt), z = L - 1 - y;
        return std::min(far_,
                        Law::gap(Law::GERM + 4, double(1 + std::min({std::abs(x - z), std::abs(x - (L - 1 - b.o0)),
                                                                     std::abs(x - (L - b.o1)), std::abs(a.o0 - z),
                                                                     std::abs(a.o1 - 1 - z)}))));
    }
    static double matched(const Aln& a) {
        double n = 0;
        for (const auto& e : a.ops)
            if (e.c == 'M') n += e.n;
        return n;
    }
    // Two segments that follow each other on the same text become one record with a gap between them, if both sides
    // keep an anchor of their own. A deletion longer than the read stays a junction between two records.
    bool join(Segment& A, Segment& B) {
        Aln x = A.a, y = B.a;
        if (x.txt != y.txt || y.o0 <= x.o0 || y.o1 <= x.o1 || y.q0 <= x.q0 || y.q1 <= x.q1 ||
            std::abs((y.o0 - x.o1) - i64(y.q0 - x.q1)) > std::min<i64>(LONGGAP, Q_.n) ||
            std::min<i64>(y.o0 - x.o1, y.q0 - x.q1) > LONGGAP)
            return false;
        // Where the end of the one is the beginning of the other, base by base, they are one alignment already.
        const bool one = x.q1 > y.q0 && x.at(y.q0) == y.o0 && y.at(x.q1 - 1) == x.o1 - 1;
        meet(x, y);
        if (x.ops.empty() || y.ops.empty()) return false;
        if (y.q0 < x.q1 || y.o0 < x.o1) return false;
        for (Aln* z : {&x, &y}) {  // a base that was cut off was worth 2 bits at most
            if (one) break;
            const Aln& w = z == &x ? A.a : B.a;
            if (w.S - 2.0 * ((w.q1 - w.q0) - (z->q1 - z->q0)) - 2 * rate_.clip >= far_) continue;
            if (score(*z) + (z->q0 > 0 ? rate_.clip : 0) + (z->q1 < Q_.n ? rate_.clip : 0) < far_) return false;
        }
        bridge(x, x.q1, x.o1, y.q0, y.o0);
        for (auto& e : y.ops) push(x.ops, e.c, e.n);  // what is left between them, if anything
        x.q1 = y.q1;
        x.o1 = y.o1;
        for (auto& e : y.odd) x.odd.push_back(e);
        score(x);
        A.joined = true;
        if (B.main || (!A.main && B.a.S > A.a.S)) {
            A.err = B.err;
            A.second = B.second;
        }
        A.main |= B.main;
        A.a = std::move(x);
        return true;
    }

public:
    // Every read shows the same gap at the same place. A gap joins two diagonals; it is moved to the place at which
    // the two together have the fewest mismatches (among places that are equal but not neighbours, the first one in
    // the direction of the contig), and then to the left end of its repeat. Those that go first stand further left, and are in
    // nobody's way.
    void settle(Aln& A, bool written = false) const {  // written: left on the contig as it is written
        STADIA_CLOCK(settle);
        const bool late = written ? A.txt & 1 : against(A.txt);
        const u64 T = text_begin(A.txt);
        const i64 L = text_len(A.txt);
        A.q1 = A.q0;
        A.o1 = A.o0;
        for (const Op& e : A.ops) {
            A.q1 += e.c == 'D' ? 0 : i32(e.n);
            A.o1 += e.c == 'I' ? 0 : i64(e.n);
        }
        const bool clean = !Q_.has_n && inside(T + u64(A.o0), T + u64(A.o1));
        auto word = [&](i64 q, i64 o) {  // mismatches of 32 bases; outside of the text everything is one
            u64 d = mism_bits(get32(Q_.f(), q) ^ g_.text32(i64(T) + o));
            if (Q_.has_n) d |= get32(Q_.NF.data() + Query::PADW, q) & ODD;
            if (!clean || o < A.o0 || o + 32 > A.o1) d |= g_.nmask32(i64(T) + o, T, T + u64(L));
            return d;
        };
        struct Shift {
            i64 sum = 0, at = 0;  // mismatches more than here, bases to the right
        };
        i64 q = late ? A.q1 : A.q0, o = late ? A.o1 : A.o0;  // where an operation begins
        for (size_t k = 0; k < A.ops.size(); ++k) {
            const size_t i = late ? A.ops.size() - 1 - k : k;
            const char c = A.ops[i].c;
            const i64 n = A.ops[i].n, dq = c == 'D' ? 0 : n, dt = c == 'I' ? 0 : n;
            if (late) {
                q -= dq;
                o -= dt;
            }
            if (c != 'M' && i && i + 1 < A.ops.size() && A.ops[i - 1].c == 'M' && A.ops[i + 1].c == 'M') {
                i64 most0 = A.ops[i - 1].n, most1 = A.ops[i + 1].n;
                bool in = false;
                for (const auto& e : A.odd) {
                    if (e.qa <= q + dq && e.qb >= q && e.oa <= o + dt && e.ob >= o) in = true;
                    else if (e.qb <= q) most0 = std::min<i64>(most0, q - e.qb);
                    else if (e.qa >= q + dq) most1 = std::min<i64>(most1, e.qa - q - dq);
                }
                if (!in) {
                    const auto move = [&](i64 by) {
                        A.ops[i - 1].n = u32(i64(A.ops[i - 1].n) + by);
                        A.ops[i + 1].n = u32(i64(A.ops[i + 1].n) - by);
                        most0 += by;
                        most1 -= by;
                        q += by;
                        o += by;
                    };
                    const int BARRIER = n > 4 ? 30 : 3;
                    u64 x = 0, y = 0;
                    Shift l, r;
                    i64 sum = 0;
                    for (i64 s = 1; s < most0; ++s) {  // the last s bases before the gap go to its other side
                        if (((s - 1) & 31) == 0) {
                            x = word(q + dq - s - 31, o + dt - s - 31);
                            y = word(q - s - 31, o - s - 31);
                        }
                        sum += int(x >> 62 & 1) - int(y >> 62 & 1);
                        x <<= 2;
                        y <<= 2;
                        if (sum < l.sum || (sum == l.sum && !late)) l = {sum, -s};
                        else if (sum > l.sum + BARRIER) break;
                    }
                    sum = 0;
                    for (i64 s = 0; s + 1 < most1; ++s) {
                        if ((s & 31) == 0) {
                            x = word(q + s, o + s);
                            y = word(q + dq + s, o + dt + s);
                        }
                        sum += int(x & 1) - int(y & 1);
                        x >>= 2;
                        y >>= 2;
                        if (sum < r.sum || (sum == r.sum && late)) r = {sum, s + 1};
                        else if (sum > r.sum + BARRIER) break;
                    }
                    if (const i64 by = (late ? r.sum <= l.sum : r.sum < l.sum) ? r.at : l.at) move(by);
                    const i64 room = (late ? most1 : most0) - 1;
                    if (const int by = room > 0 ? slide(A, c, i32(q), o, i32(n), int(std::min<i64>(room, 1 << 20)), !late) : 0) move(late ? by : -by);
                }
            }
            if (!late) {
                q += dq;
                o += dt;
            }
        }
    }
};
}  // namespace stadia
