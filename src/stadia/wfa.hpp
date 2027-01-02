// Alignment kernels. Penalties are whole bits of a transformed score: matches cost 0; every aligned, inserted or
// deleted base has already given up the 1 bit that it could have earned. Score of an alignment of v query and h text
// bases with penalty p: v + h - p bits.
#pragma once
#include "common.hpp"
#if defined(__x86_64__)
#include <immintrin.h>
#endif
namespace stadia {
#if defined(__x86_64__) && defined(__GNUC__)
// The processor is asked once; the tests turn it off to compare both ways.
#ifdef STADIA_PORTABLE
inline bool wide_vectors = false;
#else
inline bool wide_vectors = __builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512bw") && __builtin_cpu_supports("avx512vl");
#endif
#endif
struct Pen {
    int x, o1, e1, o2, e2;
    int unit = 1;  // 2: x and the openings are even, the bases odd, and the kernel counts in pairs of them
    bool operator==(const Pen&) const = default;
};

struct View {
    const u64* q;
    int n;
    const u64* t;
    int m;
    const u64* qn = nullptr;
    const u64* tn = nullptr;
};

// End-to-end alignment on anti-diagonals. A cell keeps only how much better it is than its neighbours; these
// differences are small numbers whatever the size of the problem (Suzuki and Kasahara 2018), so 32 cells fit into one
// vector. Scores: 2 per match, 2 - x per mismatch, -(o + (e - 1) g) per gap of g bases, which is the penalty scale of
// Pen seen from the other side. Of equal paths the one with matches as far as possible towards the end is taken.
class Grid {
    static constexpr int W = 32;
    typedef i8 V __attribute__((vector_size(W)));
    static V load(const i8* p) {
        V v;
        std::memcpy(&v, p, W);
        return v;
    }
    static void store(i8* p, V v) { std::memcpy(p, &v, W); }
    static V all(int x) { return V{} + i8(x); }
    typedef u8 U __attribute__((vector_size(W)));  // lanes beyond the band hold anything and may wrap around
    static V add(V a, V b) { return V(U(a) + U(b)); }
    static V sub(V a, V b) { return V(U(a) - U(b)); }
    std::vector<i8> row_, q_, t_;
    Sheet from_;
    struct Line {
        u32 at;
        i32 st;
    };
    std::vector<Line> line_;
    std::vector<i32> high_;
    struct Mark { size_t at; i32 lo, len; };
    std::vector<Mark> marks_;
    std::vector<i32> ends_;
    static int gap(const Pen& P, i64 g) {
        return g ? int(std::min<i64>({P.o1 + P.e1 * g, P.o2 + P.e2 * g, 1 << 29})) : 0;
    }

public:
    void slim() {
        give_back(row_, q_, t_, line_, high_, marks_, ends_);
    }
    static constexpr i64 MOST = 64000000;  // cells
    // How far a path that costs less than `bound` can stray from the diagonals between its two ends.
    static i32 stray(const Pen& P, i64 net, int bound) {
        i32 w = 0;
        for (i32 s = 1 << 14; s; s >>= 1)
            if (gap(P, w + s) + gap(P, net + w + s) < bound) w += s;
        return w + 1;
    }
    static i64 cells(const View& s, const Pen& P, int bound) {
        const i64 net = std::abs(i64(s.m) - s.n);
        return std::min<i64>(i64(s.n) * s.m, (i64(s.n) + s.m) * ((net + 2 * i64(stray(P, net, bound))) / 2 + 1));
    }
    // Cheapest path if one costs less than `bound`. Returns its penalty, or `bound` if there is none. Large problems are tried with a small bound first: most paths cost little, and a small bound
    // needs a narrow band.
    int global(const View& s, const Pen& P, int bound, Ops& out) {
        const i64 all = cells(s, P, bound);
        int cost = bound;  // more than MOST cells are never looked at: a path that needs them is not found
        const Sheet::Use use{from_};
        bool unpacked = false;
        if (all > LARGE) {
            const int net = gap(P, std::abs(i64(s.m) - s.n));
            double more = 128 + (s.n + s.m) / 32;  // how far a bound has lasted tells which one will do
            while (net + more < bound && std::min(all, MOST) * 2 > 3 * cells(s, P, net + int(more))) {
                const int b = net + int(more);
                if ((cost = path(s, P, b, unpacked)) < b) {
                    give(out);
                    return cost;
                }
                unpacked = true;
                more *= std::max(2.0, 1.25 * (s.n + s.m) / (died_ + 1));
            }
        }
        int last = bound;  // the largest one for which there is room: so the answer does not depend on those tried before
        if (all > MOST) {
            last = 0;
            for (int b = 1 << 28; b; b >>= 1)
                if (last + b < bound && cells(s, P, last + b) <= MOST) last += b;
            if (!last) return bound;
        }
        cost = path(s, P, last, unpacked);
        if (cost >= last) return bound;
        give(out);
        return cost;
    }

private:
    static constexpr i64 LARGE = 1 << 15;
    static constexpr i32 PERIOD = 64, PAD = 288;  // PAD: the widest band of narrow512 reads up to 255 bases before the first one
    // A path may still run along the edge of the matrix, as one gap that it begins with. No cell shows that, so a survey has to
    // ask for it, for both edges. What such a path has left below `bound` if it turns off at diagonal k and ends at K:
    static int skirt(const Pen& P, int bound, i32 k, i32 K, int least) { return bound - gap(P, std::abs(k)) - least * std::abs(K - k); }
    // One byte per base, with room on both sides. What lies beyond the ends, and any N, equals nothing on the other side.
    static void unpack(const u64* s, const u64* gone, i32 n, u8 none, bool back, std::vector<i8>& to) {
        const bool was_empty = to.empty();
        if (to.size() < size_t(n) + 2 * PAD + 8) {
            to.resize(2 * size_t(n) + 2 * PAD + 8);
            std::memset(to.data(), none, PAD);
        } else if (was_empty || u8(to[0]) != none) {
            std::memset(to.data(), none, PAD);
        }
        i8* const p = to.data() + PAD;
        if (!gone) {
            i32 i = 0;
#if defined(__AVX2__) && defined(__BMI2__) && !defined(STADIA_PORTABLE)
            constexpr u64 M8 = 0x0303030303030303ULL;
            for (; i + 32 <= n; i += 32) {
                const u64 x = s[i >> 5];
                const u64 z0 = _pdep_u64(x, M8), z1 = _pdep_u64(x >> 16, M8),
                          z2 = _pdep_u64(x >> 32, M8), z3 = _pdep_u64(x >> 48, M8);
                if (!back) {
                    _mm256_storeu_si256(reinterpret_cast<__m256i*>(p + i),
                                        _mm256_set_epi64x(i64(z3), i64(z2), i64(z1), i64(z0)));
                } else {
                    _mm256_storeu_si256(reinterpret_cast<__m256i*>(p + n - 32 - i),
                                        _mm256_set_epi64x(i64(__builtin_bswap64(z0)), i64(__builtin_bswap64(z1)),
                                                          i64(__builtin_bswap64(z2)), i64(__builtin_bswap64(z3))));
                }
            }
#endif
            for (; i < n; i += 8) {
                const u64 x = s[i >> 5] >> (2 * (i & 31));
#ifdef __BMI2__
                const u64 z = _pdep_u64(x, 0x0303030303030303ULL);
#else
                u64 z = 0;
                for (int k = 0; k < 8; ++k) z |= (x >> (2 * k) & 3) << (8 * k);
#endif
                const u64 w = back ? __builtin_bswap64(z) : z;
                std::memcpy(back ? p + n - 8 - i : p + i, &w, 8);
            }
        } else {
            for (i32 i = 0; i < n; i += 8) {
                const u64 x = s[i >> 5] >> (2 * (i & 31)), y = gone[i >> 5] >> (2 * (i & 31)) & 0x5555;
#ifdef __BMI2__
                const u64 z = _pdep_u64(x, 0x0303030303030303ULL) | _pdep_u64(y, 0x0303030303030303ULL) * none;
#else
                u64 z = 0;
                for (int k = 0; k < 8; ++k) z |= ((x >> (2 * k) & 3) | (y >> (2 * k) & 1) * none) << (8 * k);
#endif
                const u64 w = back ? __builtin_bswap64(z) : z;
                std::memcpy(back ? p + n - 8 - i : p + i, &w, 8);
            }
        }
        std::memset(p - 8, none, 8);
        std::memset(p + n, none, PAD);
    }
    static V larger(V a, V b) { return a > b ? a : b; }
    static V up(V v, V below) {  // each lane takes the one before it, the first one the last of `below`
#ifdef __AVX2__
        const __m256i a = __m256i(v), b = __m256i(below);
        return V(_mm256_alignr_epi8(a, _mm256_permute2x128_si256(b, a, 0x21), 15));
#else
        V r;
        r[0] = below[W - 1];
        for (int i = 1; i < W; ++i) r[i] = v[i - 1];
        return r;
#endif
    }
    static V down(V v, V above) {  // each lane takes the one behind it, the last one the first of `above`
#ifdef __AVX2__
        const __m256i a = __m256i(v), b = __m256i(above);
        return V(_mm256_alignr_epi8(_mm256_permute2x128_si256(a, b, 0x21), a, 1));
#else
        V r;
        r[W - 1] = above[0];
        for (int i = 0; i + 1 < W; ++i) r[i] = v[i + 1];
        return r;
#endif
    }
    // The same in a band of at most 32 N cells: the last row stays in registers, and the window moves by one cell with
    // every other row.
    template <int N>
    int narrow(i32 n, i32 m, const Pen& P, i32 kl) {
        const bool two = P.o2 / P.unit <= 100;
        const int o1 = P.o1 / P.unit, e1 = (P.e1 - 1) / P.unit, o2 = two ? P.o2 / P.unit : o1, e2 = two ? (P.e2 - 1) / P.unit : e1;
        const auto G = [&](i64 g) { return g ? std::min(o1 + e1 * g, o2 + e2 * g) : 0; };
        const V HIT = all(2 / P.unit), MISS = all((2 - P.x) / P.unit), Q1 = all(o1), QE1 = all(o1 + e1), Q2 = all(o2), QE2 = all(o2 + e2), Z = V{}, S1 = sub(Z, QE1),
                S2 = sub(Z, QE2), C1 = all(1), C2 = all(2), C3 = all(3), C4 = all(4), F1 = all(8), F2 = all(16), F3 = all(32), F4 = all(64);
        static const auto LANE = [] {
            std::array<i8, 2 * W> a{};
            a[W - 1] = -1;
            return a;
        }();
        const i32 last = n + m - 2;
        if (from_.size() < size_t(last + 1) * size_t(N * W)) from_.resize(2 * size_t(last + 1) * size_t(N * W));
        i8* D = from_.data();
        const i8 *const q = q_.data() + PAD, *const t = t_.data() + PAD;
        V u[N], v[N], x[N], y[N], X[N], Y[N];
        for (int k = 0; k < N; ++k) {
            u[k] = v[k] = x[k] = y[k] = S1;
            X[k] = Y[k] = S2;
        }
        for (i32 r = 0; r <= last; ++r, D += N * W) {
            const i32 a = r + kl + 1, base = a >> 1;
            if (a & 1) {
                for (int k = N; k--;) {
                    v[k] = up(v[k], k ? v[k - 1] : S1);
                    x[k] = up(x[k], k ? x[k - 1] : S1);
                    X[k] = up(X[k], k ? X[k - 1] : S2);
                }
            } else {
                for (int k = 0; k < N; ++k) {
                    u[k] = down(u[k], k + 1 < N ? u[k + 1] : S1);
                    y[k] = down(y[k], k + 1 < N ? y[k + 1] : S1);
                    Y[k] = down(Y[k], k + 1 < N ? Y[k + 1] : S2);
                }
            }
            const i32 l0 = -base, l1 = r - base;  // where the first base of the text is, and the first one of the query
            if (l0 >= 0 || l1 < N * W) {
                const V edge = all(int(G(r) - G(i64(r) + 1)));
                if (l0 >= 0) {
                    const V on = load(LANE.data() + (W - 1 - (l0 & (W - 1))));
                    const int k = l0 / W;
                    v[k] = on ? edge : v[k];
                    x[k] = on ? S1 : x[k];
                    X[k] = on ? S2 : X[k];
                }
                if (l1 < N * W) {
                    const V on = load(LANE.data() + (W - 1 - (l1 & (W - 1))));
                    const int k = l1 / W;
                    u[k] = on ? edge : u[k];
                    y[k] = on ? S1 : y[k];
                    Y[k] = on ? S2 : Y[k];
                }
            }
            const i8 *const qq = q + (n - 1 - r) + base, *const tt = t + base;
            for (int k = 0; k < N; ++k) {
                const V z0 = load(qq + k * W) == load(tt + k * W) ? HIT : MISS;
                V a1 = add(x[k], v[k]), b1 = add(y[k], u[k]), a2 = add(X[k], v[k]), b2 = add(Y[k], u[k]);
                const V z = larger(larger(larger(z0, a1), larger(b1, a2)), b2), ou = u[k], z1 = sub(z, Q1), z2 = sub(z, Q2);
                V d = z == a2 ? C3 : C4;
                d = z == b1 ? C2 : d;
                d = z == a1 ? C1 : d;
                d = z == z0 ? Z : d;
                u[k] = sub(z, v[k]);
                v[k] = sub(z, ou);
                a1 = larger(sub(a1, z1), Z);
                b1 = larger(sub(b1, z1), Z);
                a2 = larger(sub(a2, z2), Z);
                b2 = larger(sub(b2, z2), Z);
                d |= ((a1 > Z) & F1) | ((b1 > Z) & F2) | ((a2 > Z) & F3) | ((b2 > Z) & F4);
                x[k] = sub(a1, QE1);
                y[k] = sub(b1, QE1);
                X[k] = sub(a2, QE2);
                Y[k] = sub(b2, QE2);
                store(D + k * W, d);
            }
        }
        const i8* const all_ = from_.data();
        return trace(n, m, P, [&](i32 r, i32 i) { return u8(all_[size_t(r) * size_t(N * W) + size_t(i - ((r + kl + 1) >> 1))]); });
    }
    Ops tmp_;
    i32 died_ = 0;  // row in which the last search ended
    void give(Ops& out) const {
        for (size_t k = tmp_.size(); k--;) push(out, tmp_[k].c, tmp_[k].n);
    }
#if defined(__x86_64__) && defined(__GNUC__) && !defined(STADIA_PORTABLE)
    __attribute__((target("avx512f,avx512bw,avx512vl"))) static __m512i up512(__m512i v, __m512i below) {
        const __m512i x = _mm512_alignr_epi32(v, below, 12);
        return _mm512_alignr_epi8(v, x, 15);
    }
    __attribute__((target("avx512f,avx512bw,avx512vl"))) static __m512i down512(__m512i v, __m512i above) {
        const __m512i x = _mm512_alignr_epi32(above, v, 4);
        return _mm512_alignr_epi8(x, v, 1);
    }
    __attribute__((target("avx512f,avx512bw,avx512vl"))) static i8 lane512(__m512i v, int l) {
        const __m512i q8 = _mm512_permutexvar_epi64(_mm512_set1_epi64(l >> 3), v);
        const u64 w64 = u64(_mm_cvtsi128_si64(_mm512_castsi512_si128(q8)));
        return i8(w64 >> (8 * (l & 7)));
    }

    template <int W8, int N, bool TWO, class Mt>
    int trace_masks(i32 n, i32 m, const Pen& P, i32 kl, const Mt* all_) {
        constexpr int NM = TWO ? 8 : 4;
        const i8 *const q = q_.data() + PAD, *const t = t_.data() + PAD;
        i32 i = m - 1, j = n - 1;
        int st = 0, cost = 0, run = 0;
        char what = 'M';
        const auto one = [&](char c) {
            if (c != what) { flush(what, run, P, cost); what = c; run = 0; }
            ++run;
        };
        while (i >= 0 && j >= 0) {
            const i32 r = i + j, l = i - ((r + kl + 1) >> 1);
            if (u32(l) >= u32(N * W8)) [[unlikely]] { died_ = n + m - 2; return 1 << 30; }
            const Mt* const d = all_ + (size_t(r) * N + size_t(l / W8)) * NM;
            const int b = l % W8;
            const auto bit = [&](int c) { return int((u64(d[c]) >> b) & 1); };
            if (st && !bit(st <= 2 ? st + 1 : st + 3)) st = 0;
            if (!st && !bit(0)) {
                if (bit(1)) st = 1;
                else if constexpr (!TWO) st = 2;
                else st = bit(4) ? 2 : bit(5) ? 3 : 4;
            }
            if (!st) { one('M'); cost += q[n - 1 - j] == t[i] ? 0 : P.x; --i; --j; }
            else if (st & 1) { one('D'); --i; }
            else { one('I'); --j; }
        }
        while (i >= 0) { one('D'); --i; }
        while (j >= 0) { one('I'); --j; }
        flush(what, run, P, cost);
        died_ = n + m - 2;
        return cost;
    }
#define STADIA_KSET(x) _mm_set1_epi8(i8(x))
#define STADIA_KZERO _mm_setzero_si128()
#define STADIA_KLD(p) _mm_loadu_si128((const __m128i*)(p))
#define STADIA_KST(p,v) _mm_storeu_si128((__m128i*)(p),v)
#define STADIA_KUP(a,b) _mm_alignr_epi8(a,b,15)
#define STADIA_KDN(a,b) _mm_alignr_epi8(b,a,1)
#define STADIA_KGET8(z) _mm_shuffle_epi8(z, pick)
#define STADIA_KADD(a,b) _mm_add_epi8(a,b)
#define STADIA_KSUB(a,b) _mm_sub_epi8(a,b)
#define STADIA_KMX(a,b) _mm_max_epi8(a,b)
#define STADIA_KEQ(a,b) _mm_cmpeq_epi8_mask(a,b)
#define STADIA_KGT(a,b) _mm_cmpgt_epi8_mask(a,b)
#define STADIA_KMV(a,m,b) _mm_mask_mov_epi8(a,m,b)
#define STADIA_KBL(m,a,b) _mm_mask_blend_epi8(m,a,b)
#define STADIA_KACC(k, zz)

    template <int N, bool TWO, bool EARLY>
    __attribute__((target("avx512f,avx512bw,avx512vl"))) int band16(i32 n, i32 m, i32 K, const Pen& P, i32 kl, int bound) {
        constexpr int W8 = 16, NM = TWO ? 8 : 4, ALL = N * W8;
        typedef __m128i Vv; typedef u16 Mt;
        const int o1 = P.o1 / P.unit, e1 = (P.e1 - 1) / P.unit, o2 = TWO ? P.o2 / P.unit : o1, e2 = TWO ? (P.e2 - 1) / P.unit : e1;
        const auto G = [&](i64 g) { return g ? (TWO ? std::min(o1 + e1 * g, o2 + e2 * g) : o1 + e1 * g) : 0; };
        const Vv HIT = STADIA_KSET(2 / P.unit), MISS = STADIA_KSET((2 - P.x) / P.unit), Q1 = STADIA_KSET(o1), QE1 = STADIA_KSET(o1 + e1),
            Q2 = STADIA_KSET(o2), QE2 = STADIA_KSET(o2 + e2), Z = STADIA_KZERO, S1 = STADIA_KSUB(Z, QE1), S2 = STADIA_KSUB(Z, QE2);
        (void)Q2; (void)S2;
        const i32 last = n + m - 2;
        const size_t need = size_t(last + 1) * size_t(N * NM) * sizeof(Mt);
        if (from_.size() < need) from_.resize(2 * need);
        Mt* D = reinterpret_cast<Mt*>(from_.data());
        const i8 *const q = q_.data() + PAD, *const t = t_.data() + PAD;
        Vv u[N], v[N], x[N], y[N], X[TWO ? N : 1], Y[TWO ? N : 1];
        for (int k = 0; k < N; ++k) {
            u[k] = v[k] = x[k] = y[k] = S1;
            if constexpr (TWO) X[k] = Y[k] = S2;
        }
        // The score is followed along one even diagonal: its cells lie in even rows, always in the same lane.
        const i32 A = EARLY ? (K / 2) & ~1 : 0;
        const i32 la = (A >> 1) - ((kl + 1) >> 1), ka = la / W8;
        __m256i acc = _mm256_setzero_si256();
        const __m128i pick = _mm_add_epi8(_mm_set1_epi8(i8(la & 8)), _mm_setr_epi8(0, 1, 2, 3, 4, 5, 6, 7, 0, 1, 2, 3, 4, 5, 6, 7)); (void)pick;
#define STADIA_KROW(r, ODD, EDGE) { \
            const i32 base = ((r) + kl + 1) >> 1; \
            if constexpr (ODD) { \
                for (int k = N; k--;) { \
                    v[k] = STADIA_KUP(v[k], (k ? v[k - 1] : S1)); \
                    x[k] = STADIA_KUP(x[k], (k ? x[k - 1] : S1)); \
                    if constexpr (TWO) X[k] = STADIA_KUP(X[k], (k ? X[k - 1] : S2)); \
                } \
            } else { \
                for (int k = 0; k < N; ++k) { \
                    u[k] = STADIA_KDN(u[k], (k + 1 < N ? u[k + 1] : S1)); \
                    y[k] = STADIA_KDN(y[k], (k + 1 < N ? y[k + 1] : S1)); \
                    if constexpr (TWO) Y[k] = STADIA_KDN(Y[k], (k + 1 < N ? Y[k + 1] : S2)); \
                } \
            } \
            if constexpr (EDGE) { \
                const i32 l0 = -base, l1 = (r) - base; \
                const Vv edge = STADIA_KSET(G(r) - G(i64(r) + 1)); \
                for (int k = 0; k < N; ++k) { \
                    if (l0 >= k * W8 && l0 < (k + 1) * W8) { \
                        const __mmask16 m0 = __mmask16(Mt(1) << (l0 - k * W8)); \
                        v[k] = STADIA_KMV(v[k], m0, edge); x[k] = STADIA_KMV(x[k], m0, S1); \
                        if constexpr (TWO) X[k] = STADIA_KMV(X[k], m0, S2); \
                    } \
                    if (l1 >= k * W8 && l1 < (k + 1) * W8) { \
                        const __mmask16 m1 = __mmask16(Mt(1) << (l1 - k * W8)); \
                        u[k] = STADIA_KMV(u[k], m1, edge); y[k] = STADIA_KMV(y[k], m1, S1); \
                        if constexpr (TWO) Y[k] = STADIA_KMV(Y[k], m1, S2); \
                    } \
                } \
            } \
            const i8 *const qq = q + (n - 1 - (r)) + base, *const tt = t + base; \
            for (int k = 0; k < N; ++k) { \
                const Vv z0 = STADIA_KBL(STADIA_KEQ(STADIA_KLD(qq + k * W8), STADIA_KLD(tt + k * W8)), MISS, HIT); \
                const Vv a1 = STADIA_KADD(x[k], v[k]), b1 = STADIA_KADD(y[k], u[k]); \
                const Vv ou = u[k]; \
                Mt* const d = D + k * NM; \
                if constexpr (!TWO) { \
                    const Vv zz = STADIA_KMX(STADIA_KMX(z0, a1), b1); \
                    STADIA_KACC(k, zz) const Vv z1 = STADIA_KSUB(zz, Q1); \
                    u[k] = STADIA_KSUB(zz, v[k]); v[k] = STADIA_KSUB(zz, ou); \
                    const Vv c1 = STADIA_KMX(STADIA_KSUB(a1, z1), Z), c2 = STADIA_KMX(STADIA_KSUB(b1, z1), Z); \
                    d[0] = Mt(STADIA_KEQ(zz, z0)); d[1] = Mt(STADIA_KEQ(zz, a1)); d[2] = Mt(STADIA_KGT(c1, Z)); d[3] = Mt(STADIA_KGT(c2, Z)); \
                    x[k] = STADIA_KSUB(c1, QE1); y[k] = STADIA_KSUB(c2, QE1); \
                } else { \
                    const Vv a2 = STADIA_KADD(X[k], v[k]), b2 = STADIA_KADD(Y[k], u[k]); \
                    const Vv zz = STADIA_KMX(STADIA_KMX(STADIA_KMX(z0, a1), STADIA_KMX(b1, a2)), b2); \
                    STADIA_KACC(k, zz) const Vv z1 = STADIA_KSUB(zz, Q1), z2 = STADIA_KSUB(zz, Q2); \
                    u[k] = STADIA_KSUB(zz, v[k]); v[k] = STADIA_KSUB(zz, ou); \
                    const Vv c1 = STADIA_KMX(STADIA_KSUB(a1, z1), Z), c2 = STADIA_KMX(STADIA_KSUB(b1, z1), Z); \
                    const Vv c3 = STADIA_KMX(STADIA_KSUB(a2, z2), Z), c4 = STADIA_KMX(STADIA_KSUB(b2, z2), Z); \
                    d[0] = Mt(STADIA_KEQ(zz, z0)); d[1] = Mt(STADIA_KEQ(zz, a1)); d[2] = Mt(STADIA_KGT(c1, Z)); d[3] = Mt(STADIA_KGT(c2, Z)); \
                    d[4] = Mt(STADIA_KEQ(zz, b1)); d[5] = Mt(STADIA_KEQ(zz, a2)); d[6] = Mt(STADIA_KGT(c3, Z)); d[7] = Mt(STADIA_KGT(c4, Z)); \
                    x[k] = STADIA_KSUB(c1, QE1); y[k] = STADIA_KSUB(c2, QE1); X[k] = STADIA_KSUB(c3, QE2); Y[k] = STADIA_KSUB(c4, QE2); \
                } \
            } \
            D += N * NM; \
        }
        // rows in which an edge of the matrix lies inside the band
        const i32 redge = std::min(std::max({0, -kl + 1, 2 * ALL + kl + 1}), last + 1);
#define STADIA_KANYROW(r) { if ((r) < redge) { if (((r) + kl + 1) & 1) STADIA_KROW(r, true, true) else STADIA_KROW(r, false, true) } \
                    else { if (((r) + kl + 1) & 1) STADIA_KROW(r, true, false) else STADIA_KROW(r, false, false) } }
        i32 r = 0;
        (void)K; (void)bound; (void)ka; (void)acc;
        if constexpr (EARLY) {
            const i32 least = TWO ? std::min(P.e1, P.e2) : P.e1;
            const i32 r_from = std::abs(A), r_to = std::min(2 * (m - 1) - A, 2 * (n - 1) + A);
            alignas(64) i8 uu[ALL], vv[ALL];
            i32 score = -i32(G(std::abs(A)));
            for (; r < r_from; ++r) STADIA_KANYROW(r)
            for (i32 due = (r_from + PERIOD + 1) & ~1; due + 1 <= last && due <= r_to; due += PERIOD) {
#undef STADIA_KACC
#define STADIA_KACC(k, zz) if ((k) == ka) acc = _mm256_add_epi32(acc, _mm256_cvtepi8_epi32(STADIA_KGET8(zz)));
                for (; r < due && r < redge; r += 2) {
                    if ((r + kl + 1) & 1) STADIA_KROW(r, true, true) else STADIA_KROW(r, false, true)
#undef STADIA_KACC
#define STADIA_KACC(k, zz)
                    if ((r + 1 + kl + 1) & 1) STADIA_KROW(r + 1, true, true) else STADIA_KROW(r + 1, false, true)
#undef STADIA_KACC
#define STADIA_KACC(k, zz) if ((k) == ka) acc = _mm256_add_epi32(acc, _mm256_cvtepi8_epi32(STADIA_KGET8(zz)));
                }
                if ((r + kl + 1) & 1) {
                    for (; r < due; r += 2) {
                        STADIA_KROW(r, true, false)
#undef STADIA_KACC
#define STADIA_KACC(k, zz)
                        STADIA_KROW(r + 1, false, false)
#undef STADIA_KACC
#define STADIA_KACC(k, zz) if ((k) == ka) acc = _mm256_add_epi32(acc, _mm256_cvtepi8_epi32(STADIA_KGET8(zz)));
                    }
                } else {
                    for (; r < due; r += 2) {
                        STADIA_KROW(r, false, false)
#undef STADIA_KACC
#define STADIA_KACC(k, zz)
                        STADIA_KROW(r + 1, true, false)
#undef STADIA_KACC
#define STADIA_KACC(k, zz) if ((k) == ka) acc = _mm256_add_epi32(acc, _mm256_cvtepi8_epi32(STADIA_KGET8(zz)));
                    }
                }
                STADIA_KANYROW(r)
#undef STADIA_KACC
#define STADIA_KACC(k, zz)
                alignas(32) i32 sum[8];
                _mm256_store_si256(reinterpret_cast<__m256i*>(sum), acc);
                score += sum[la & 7];
                acc = _mm256_setzero_si256();
                bool alive = (r < n && skirt(P, bound, -r - 1, K, least) > 0) || (r < m && skirt(P, bound, r + 1, K, least) > 0);
                i32 at = score, was = 0;
                for (int s = 0; s < 2; ++s, ++r) {
                    if (s) STADIA_KANYROW(r)
                    if (alive) continue;
                    for (int k = 0; k < N; ++k) { STADIA_KST(uu + k * W8, u[k]); STADIA_KST(vv + k * W8, v[k]); }
                    const i32 base = (r + kl + 1) >> 1;
                    const i32 i_st = std::max({0, r - n + 1, base}), i_en = std::min({m - 1, r, base + ALL - 1});
                    const i32 l_st = i_st - base, l_en = i_en - base;
                    if (!s) {
                        for (i32 l = la; l > l_st; --l) at -= uu[l] - vv[l - 1];
                        was = i_st;
                    } else at = i_st == 0 ? (uu[l_st] - i32(G(i64(r) + 1))) : i_st == was ? (at + vv[l_st]) : (at + uu[l_st]);
                    const i32 have = bound - r - 2;
                    for (i32 l = l_st, h = at; l <= l_en; ++l) {
                        if (have + P.unit * h - least * std::abs(K - (2 * (base + l) - r)) > 0) { alive = true; break; }
                        if (l < l_en) h += uu[l + 1] - vv[l];
                    }
                }
                if (!alive) { died_ = r - 1; return bound; }
            }
        }
        for (; r <= last && r < redge; ++r) { if ((r + kl + 1) & 1) STADIA_KROW(r, true, true) else STADIA_KROW(r, false, true) }
        if (r <= last && ((r + kl + 1) & 1)) { STADIA_KROW(r, true, false) ++r; }
        for (; r < last; r += 2) { STADIA_KROW(r, false, false) STADIA_KROW(r + 1, true, false) }
        if (r <= last) STADIA_KROW(r, false, false)
#undef STADIA_KROW
#undef STADIA_KANYROW
        return trace_masks<W8, N, TWO>(n, m, P, kl, reinterpret_cast<const Mt*>(from_.data()));
    }
#undef STADIA_KACC
#undef STADIA_KSET
#undef STADIA_KZERO
#undef STADIA_KLD
#undef STADIA_KST
#undef STADIA_KUP
#undef STADIA_KDN
#undef STADIA_KGET8
#undef STADIA_KADD
#undef STADIA_KSUB
#undef STADIA_KMX
#undef STADIA_KEQ
#undef STADIA_KGT
#undef STADIA_KMV
#undef STADIA_KBL
#define STADIA_KSET(x) _mm256_set1_epi8(i8(x))
#define STADIA_KZERO _mm256_setzero_si256()
#define STADIA_KLD(p) _mm256_loadu_si256((const __m256i*)(p))
#define STADIA_KST(p,v) _mm256_storeu_si256((__m256i*)(p),v)
#define STADIA_KUP(a,b) _mm256_alignr_epi8(a,_mm256_permute2x128_si256(b,a,0x21),15)
#define STADIA_KDN(a,b) _mm256_alignr_epi8(_mm256_permute2x128_si256(a,b,0x21),a,1)
#define STADIA_KGET8(z) _mm256_castsi256_si128(_mm256_permutexvar_epi64(pick, z))
#define STADIA_KADD(a,b) _mm256_add_epi8(a,b)
#define STADIA_KSUB(a,b) _mm256_sub_epi8(a,b)
#define STADIA_KMX(a,b) _mm256_max_epi8(a,b)
#define STADIA_KEQ(a,b) _mm256_cmpeq_epi8_mask(a,b)
#define STADIA_KGT(a,b) _mm256_cmpgt_epi8_mask(a,b)
#define STADIA_KMV(a,m,b) _mm256_mask_mov_epi8(a,m,b)
#define STADIA_KBL(m,a,b) _mm256_mask_blend_epi8(m,a,b)
#define STADIA_KACC(k, zz)

    template <int N, bool TWO, bool EARLY>
    __attribute__((target("avx512f,avx512bw,avx512vl"))) int band32(i32 n, i32 m, i32 K, const Pen& P, i32 kl, int bound) {
        constexpr int W8 = 32, NM = TWO ? 8 : 4, ALL = N * W8;
        typedef __m256i Vv; typedef u32 Mt;
        const int o1 = P.o1 / P.unit, e1 = (P.e1 - 1) / P.unit, o2 = TWO ? P.o2 / P.unit : o1, e2 = TWO ? (P.e2 - 1) / P.unit : e1;
        const auto G = [&](i64 g) { return g ? (TWO ? std::min(o1 + e1 * g, o2 + e2 * g) : o1 + e1 * g) : 0; };
        const Vv HIT = STADIA_KSET(2 / P.unit), MISS = STADIA_KSET((2 - P.x) / P.unit), Q1 = STADIA_KSET(o1), QE1 = STADIA_KSET(o1 + e1),
            Q2 = STADIA_KSET(o2), QE2 = STADIA_KSET(o2 + e2), Z = STADIA_KZERO, S1 = STADIA_KSUB(Z, QE1), S2 = STADIA_KSUB(Z, QE2);
        (void)Q2; (void)S2;
        const i32 last = n + m - 2;
        const size_t need = size_t(last + 1) * size_t(N * NM) * sizeof(Mt);
        if (from_.size() < need) from_.resize(2 * need);
        Mt* D = reinterpret_cast<Mt*>(from_.data());
        const i8 *const q = q_.data() + PAD, *const t = t_.data() + PAD;
        Vv u[N], v[N], x[N], y[N], X[TWO ? N : 1], Y[TWO ? N : 1];
        for (int k = 0; k < N; ++k) {
            u[k] = v[k] = x[k] = y[k] = S1;
            if constexpr (TWO) X[k] = Y[k] = S2;
        }
        // The score is followed along one even diagonal: its cells lie in even rows, always in the same lane.
        const i32 A = EARLY ? (K / 2) & ~1 : 0;
        const i32 la = (A >> 1) - ((kl + 1) >> 1), ka = la / W8;
        __m256i acc = _mm256_setzero_si256();
        const __m256i pick = _mm256_set1_epi64x((la % W8) >> 3); (void)pick;
#define STADIA_KROW(r, ODD, EDGE) { \
            const i32 base = ((r) + kl + 1) >> 1; \
            if constexpr (ODD) { \
                for (int k = N; k--;) { \
                    v[k] = STADIA_KUP(v[k], (k ? v[k - 1] : S1)); \
                    x[k] = STADIA_KUP(x[k], (k ? x[k - 1] : S1)); \
                    if constexpr (TWO) X[k] = STADIA_KUP(X[k], (k ? X[k - 1] : S2)); \
                } \
            } else { \
                for (int k = 0; k < N; ++k) { \
                    u[k] = STADIA_KDN(u[k], (k + 1 < N ? u[k + 1] : S1)); \
                    y[k] = STADIA_KDN(y[k], (k + 1 < N ? y[k + 1] : S1)); \
                    if constexpr (TWO) Y[k] = STADIA_KDN(Y[k], (k + 1 < N ? Y[k + 1] : S2)); \
                } \
            } \
            if constexpr (EDGE) { \
                const i32 l0 = -base, l1 = (r) - base; \
                const Vv edge = STADIA_KSET(G(r) - G(i64(r) + 1)); \
                for (int k = 0; k < N; ++k) { \
                    if (l0 >= k * W8 && l0 < (k + 1) * W8) { \
                        const __mmask32 m0 = __mmask32(Mt(1) << (l0 - k * W8)); \
                        v[k] = STADIA_KMV(v[k], m0, edge); x[k] = STADIA_KMV(x[k], m0, S1); \
                        if constexpr (TWO) X[k] = STADIA_KMV(X[k], m0, S2); \
                    } \
                    if (l1 >= k * W8 && l1 < (k + 1) * W8) { \
                        const __mmask32 m1 = __mmask32(Mt(1) << (l1 - k * W8)); \
                        u[k] = STADIA_KMV(u[k], m1, edge); y[k] = STADIA_KMV(y[k], m1, S1); \
                        if constexpr (TWO) Y[k] = STADIA_KMV(Y[k], m1, S2); \
                    } \
                } \
            } \
            const i8 *const qq = q + (n - 1 - (r)) + base, *const tt = t + base; \
            for (int k = 0; k < N; ++k) { \
                const Vv z0 = STADIA_KBL(STADIA_KEQ(STADIA_KLD(qq + k * W8), STADIA_KLD(tt + k * W8)), MISS, HIT); \
                const Vv a1 = STADIA_KADD(x[k], v[k]), b1 = STADIA_KADD(y[k], u[k]); \
                const Vv ou = u[k]; \
                Mt* const d = D + k * NM; \
                if constexpr (!TWO) { \
                    const Vv zz = STADIA_KMX(STADIA_KMX(z0, a1), b1); \
                    STADIA_KACC(k, zz) const Vv z1 = STADIA_KSUB(zz, Q1); \
                    u[k] = STADIA_KSUB(zz, v[k]); v[k] = STADIA_KSUB(zz, ou); \
                    const Vv c1 = STADIA_KMX(STADIA_KSUB(a1, z1), Z), c2 = STADIA_KMX(STADIA_KSUB(b1, z1), Z); \
                    d[0] = Mt(STADIA_KEQ(zz, z0)); d[1] = Mt(STADIA_KEQ(zz, a1)); d[2] = Mt(STADIA_KGT(c1, Z)); d[3] = Mt(STADIA_KGT(c2, Z)); \
                    x[k] = STADIA_KSUB(c1, QE1); y[k] = STADIA_KSUB(c2, QE1); \
                } else { \
                    const Vv a2 = STADIA_KADD(X[k], v[k]), b2 = STADIA_KADD(Y[k], u[k]); \
                    const Vv zz = STADIA_KMX(STADIA_KMX(STADIA_KMX(z0, a1), STADIA_KMX(b1, a2)), b2); \
                    STADIA_KACC(k, zz) const Vv z1 = STADIA_KSUB(zz, Q1), z2 = STADIA_KSUB(zz, Q2); \
                    u[k] = STADIA_KSUB(zz, v[k]); v[k] = STADIA_KSUB(zz, ou); \
                    const Vv c1 = STADIA_KMX(STADIA_KSUB(a1, z1), Z), c2 = STADIA_KMX(STADIA_KSUB(b1, z1), Z); \
                    const Vv c3 = STADIA_KMX(STADIA_KSUB(a2, z2), Z), c4 = STADIA_KMX(STADIA_KSUB(b2, z2), Z); \
                    d[0] = Mt(STADIA_KEQ(zz, z0)); d[1] = Mt(STADIA_KEQ(zz, a1)); d[2] = Mt(STADIA_KGT(c1, Z)); d[3] = Mt(STADIA_KGT(c2, Z)); \
                    d[4] = Mt(STADIA_KEQ(zz, b1)); d[5] = Mt(STADIA_KEQ(zz, a2)); d[6] = Mt(STADIA_KGT(c3, Z)); d[7] = Mt(STADIA_KGT(c4, Z)); \
                    x[k] = STADIA_KSUB(c1, QE1); y[k] = STADIA_KSUB(c2, QE1); X[k] = STADIA_KSUB(c3, QE2); Y[k] = STADIA_KSUB(c4, QE2); \
                } \
            } \
            D += N * NM; \
        }
        // rows in which an edge of the matrix lies inside the band
        const i32 redge = std::min(std::max({0, -kl + 1, 2 * ALL + kl + 1}), last + 1);
#define STADIA_KANYROW(r) { if ((r) < redge) { if (((r) + kl + 1) & 1) STADIA_KROW(r, true, true) else STADIA_KROW(r, false, true) } \
                    else { if (((r) + kl + 1) & 1) STADIA_KROW(r, true, false) else STADIA_KROW(r, false, false) } }
        i32 r = 0;
        (void)K; (void)bound; (void)ka; (void)acc;
        if constexpr (EARLY) {
            const i32 least = TWO ? std::min(P.e1, P.e2) : P.e1;
            const i32 r_from = std::abs(A), r_to = std::min(2 * (m - 1) - A, 2 * (n - 1) + A);
            alignas(64) i8 uu[ALL], vv[ALL];
            i32 score = -i32(G(std::abs(A)));
            for (; r < r_from; ++r) STADIA_KANYROW(r)
            for (i32 due = (r_from + PERIOD + 1) & ~1; due + 1 <= last && due <= r_to; due += PERIOD) {
#undef STADIA_KACC
#define STADIA_KACC(k, zz) if ((k) == ka) acc = _mm256_add_epi32(acc, _mm256_cvtepi8_epi32(STADIA_KGET8(zz)));
                for (; r < due && r < redge; r += 2) {
                    if ((r + kl + 1) & 1) STADIA_KROW(r, true, true) else STADIA_KROW(r, false, true)
#undef STADIA_KACC
#define STADIA_KACC(k, zz)
                    if ((r + 1 + kl + 1) & 1) STADIA_KROW(r + 1, true, true) else STADIA_KROW(r + 1, false, true)
#undef STADIA_KACC
#define STADIA_KACC(k, zz) if ((k) == ka) acc = _mm256_add_epi32(acc, _mm256_cvtepi8_epi32(STADIA_KGET8(zz)));
                }
                if ((r + kl + 1) & 1) {
                    for (; r < due; r += 2) {
                        STADIA_KROW(r, true, false)
#undef STADIA_KACC
#define STADIA_KACC(k, zz)
                        STADIA_KROW(r + 1, false, false)
#undef STADIA_KACC
#define STADIA_KACC(k, zz) if ((k) == ka) acc = _mm256_add_epi32(acc, _mm256_cvtepi8_epi32(STADIA_KGET8(zz)));
                    }
                } else {
                    for (; r < due; r += 2) {
                        STADIA_KROW(r, false, false)
#undef STADIA_KACC
#define STADIA_KACC(k, zz)
                        STADIA_KROW(r + 1, true, false)
#undef STADIA_KACC
#define STADIA_KACC(k, zz) if ((k) == ka) acc = _mm256_add_epi32(acc, _mm256_cvtepi8_epi32(STADIA_KGET8(zz)));
                    }
                }
                STADIA_KANYROW(r)
#undef STADIA_KACC
#define STADIA_KACC(k, zz)
                alignas(32) i32 sum[8];
                _mm256_store_si256(reinterpret_cast<__m256i*>(sum), acc);
                score += sum[la & 7];
                acc = _mm256_setzero_si256();
                bool alive = (r < n && skirt(P, bound, -r - 1, K, least) > 0) || (r < m && skirt(P, bound, r + 1, K, least) > 0);
                i32 at = score, was = 0;
                for (int s = 0; s < 2; ++s, ++r) {
                    if (s) STADIA_KANYROW(r)
                    if (alive) continue;
                    for (int k = 0; k < N; ++k) { STADIA_KST(uu + k * W8, u[k]); STADIA_KST(vv + k * W8, v[k]); }
                    const i32 base = (r + kl + 1) >> 1;
                    const i32 i_st = std::max({0, r - n + 1, base}), i_en = std::min({m - 1, r, base + ALL - 1});
                    const i32 l_st = i_st - base, l_en = i_en - base;
                    if (!s) {
                        for (i32 l = la; l > l_st; --l) at -= uu[l] - vv[l - 1];
                        was = i_st;
                    } else at = i_st == 0 ? (uu[l_st] - i32(G(i64(r) + 1))) : i_st == was ? (at + vv[l_st]) : (at + uu[l_st]);
                    const i32 have = bound - r - 2;
                    for (i32 l = l_st, h = at; l <= l_en; ++l) {
                        if (have + P.unit * h - least * std::abs(K - (2 * (base + l) - r)) > 0) { alive = true; break; }
                        if (l < l_en) h += uu[l + 1] - vv[l];
                    }
                }
                if (!alive) { died_ = r - 1; return bound; }
            }
        }
        for (; r <= last && r < redge; ++r) { if ((r + kl + 1) & 1) STADIA_KROW(r, true, true) else STADIA_KROW(r, false, true) }
        if (r <= last && ((r + kl + 1) & 1)) { STADIA_KROW(r, true, false) ++r; }
        for (; r < last; r += 2) { STADIA_KROW(r, false, false) STADIA_KROW(r + 1, true, false) }
        if (r <= last) STADIA_KROW(r, false, false)
#undef STADIA_KROW
#undef STADIA_KANYROW
        return trace_masks<W8, N, TWO>(n, m, P, kl, reinterpret_cast<const Mt*>(from_.data()));
    }
#undef STADIA_KACC
#undef STADIA_KSET
#undef STADIA_KZERO
#undef STADIA_KLD
#undef STADIA_KST
#undef STADIA_KUP
#undef STADIA_KDN
#undef STADIA_KGET8
#undef STADIA_KADD
#undef STADIA_KSUB
#undef STADIA_KMX
#undef STADIA_KEQ
#undef STADIA_KGT
#undef STADIA_KMV
#undef STADIA_KBL
#define STADIA_KSET(x) _mm512_set1_epi8(i8(x))
#define STADIA_KZERO _mm512_setzero_si512()
#define STADIA_KLD(p) _mm512_loadu_si512(p)
#define STADIA_KST(p,v) _mm512_storeu_si512(p,v)
#define STADIA_KUP(a,b) up512(a,b)
#define STADIA_KDN(a,b) down512(a,b)
#define STADIA_KGET8(z) _mm512_castsi512_si128(_mm512_permutexvar_epi64(pick, z))
#define STADIA_KADD(a,b) _mm512_add_epi8(a,b)
#define STADIA_KSUB(a,b) _mm512_sub_epi8(a,b)
#define STADIA_KMX(a,b) _mm512_max_epi8(a,b)
#define STADIA_KEQ(a,b) _mm512_cmpeq_epi8_mask(a,b)
#define STADIA_KGT(a,b) _mm512_cmpgt_epi8_mask(a,b)
#define STADIA_KMV(a,m,b) _mm512_mask_mov_epi8(a,m,b)
#define STADIA_KBL(m,a,b) _mm512_mask_blend_epi8(m,a,b)
#define STADIA_KACC(k, zz)

    template <int N, bool TWO, bool EARLY>
    __attribute__((target("avx512f,avx512bw,avx512vl"))) int band64(i32 n, i32 m, i32 K, const Pen& P, i32 kl, int bound) {
        constexpr int W8 = 64, NM = TWO ? 8 : 4, ALL = N * W8;
        typedef __m512i Vv; typedef u64 Mt;
        const int o1 = P.o1 / P.unit, e1 = (P.e1 - 1) / P.unit, o2 = TWO ? P.o2 / P.unit : o1, e2 = TWO ? (P.e2 - 1) / P.unit : e1;
        const auto G = [&](i64 g) { return g ? (TWO ? std::min(o1 + e1 * g, o2 + e2 * g) : o1 + e1 * g) : 0; };
        const Vv HIT = STADIA_KSET(2 / P.unit), MISS = STADIA_KSET((2 - P.x) / P.unit), Q1 = STADIA_KSET(o1), QE1 = STADIA_KSET(o1 + e1),
            Q2 = STADIA_KSET(o2), QE2 = STADIA_KSET(o2 + e2), Z = STADIA_KZERO, S1 = STADIA_KSUB(Z, QE1), S2 = STADIA_KSUB(Z, QE2);
        (void)Q2; (void)S2;
        const i32 last = n + m - 2;
        const size_t need = size_t(last + 1) * size_t(N * NM) * sizeof(Mt);
        if (from_.size() < need) from_.resize(2 * need);
        Mt* D = reinterpret_cast<Mt*>(from_.data());
        const i8 *const q = q_.data() + PAD, *const t = t_.data() + PAD;
        Vv u[N], v[N], x[N], y[N], X[TWO ? N : 1], Y[TWO ? N : 1];
        for (int k = 0; k < N; ++k) {
            u[k] = v[k] = x[k] = y[k] = S1;
            if constexpr (TWO) X[k] = Y[k] = S2;
        }
        // The score is followed along one even diagonal: its cells lie in even rows, always in the same lane.
        const i32 A = EARLY ? (K / 2) & ~1 : 0;
        const i32 la = (A >> 1) - ((kl + 1) >> 1), ka = la / W8;
        __m256i acc = _mm256_setzero_si256();
        const __m512i pick = _mm512_set1_epi64((la % W8) >> 3); (void)pick;
#define STADIA_KROW(r, ODD, EDGE) { \
            const i32 base = ((r) + kl + 1) >> 1; \
            if constexpr (ODD) { \
                for (int k = N; k--;) { \
                    v[k] = STADIA_KUP(v[k], (k ? v[k - 1] : S1)); \
                    x[k] = STADIA_KUP(x[k], (k ? x[k - 1] : S1)); \
                    if constexpr (TWO) X[k] = STADIA_KUP(X[k], (k ? X[k - 1] : S2)); \
                } \
            } else { \
                for (int k = 0; k < N; ++k) { \
                    u[k] = STADIA_KDN(u[k], (k + 1 < N ? u[k + 1] : S1)); \
                    y[k] = STADIA_KDN(y[k], (k + 1 < N ? y[k + 1] : S1)); \
                    if constexpr (TWO) Y[k] = STADIA_KDN(Y[k], (k + 1 < N ? Y[k + 1] : S2)); \
                } \
            } \
            if constexpr (EDGE) { \
                const i32 l0 = -base, l1 = (r) - base; \
                const Vv edge = STADIA_KSET(G(r) - G(i64(r) + 1)); \
                for (int k = 0; k < N; ++k) { \
                    if (l0 >= k * W8 && l0 < (k + 1) * W8) { \
                        const __mmask64 m0 = __mmask64(Mt(1) << (l0 - k * W8)); \
                        v[k] = STADIA_KMV(v[k], m0, edge); x[k] = STADIA_KMV(x[k], m0, S1); \
                        if constexpr (TWO) X[k] = STADIA_KMV(X[k], m0, S2); \
                    } \
                    if (l1 >= k * W8 && l1 < (k + 1) * W8) { \
                        const __mmask64 m1 = __mmask64(Mt(1) << (l1 - k * W8)); \
                        u[k] = STADIA_KMV(u[k], m1, edge); y[k] = STADIA_KMV(y[k], m1, S1); \
                        if constexpr (TWO) Y[k] = STADIA_KMV(Y[k], m1, S2); \
                    } \
                } \
            } \
            const i8 *const qq = q + (n - 1 - (r)) + base, *const tt = t + base; \
            for (int k = 0; k < N; ++k) { \
                const Vv z0 = STADIA_KBL(STADIA_KEQ(STADIA_KLD(qq + k * W8), STADIA_KLD(tt + k * W8)), MISS, HIT); \
                const Vv a1 = STADIA_KADD(x[k], v[k]), b1 = STADIA_KADD(y[k], u[k]); \
                const Vv ou = u[k]; \
                Mt* const d = D + k * NM; \
                if constexpr (!TWO) { \
                    const Vv zz = STADIA_KMX(STADIA_KMX(z0, a1), b1); \
                    STADIA_KACC(k, zz) const Vv z1 = STADIA_KSUB(zz, Q1); \
                    u[k] = STADIA_KSUB(zz, v[k]); v[k] = STADIA_KSUB(zz, ou); \
                    const Vv c1 = STADIA_KMX(STADIA_KSUB(a1, z1), Z), c2 = STADIA_KMX(STADIA_KSUB(b1, z1), Z); \
                    d[0] = Mt(STADIA_KEQ(zz, z0)); d[1] = Mt(STADIA_KEQ(zz, a1)); d[2] = Mt(STADIA_KGT(c1, Z)); d[3] = Mt(STADIA_KGT(c2, Z)); \
                    x[k] = STADIA_KSUB(c1, QE1); y[k] = STADIA_KSUB(c2, QE1); \
                } else { \
                    const Vv a2 = STADIA_KADD(X[k], v[k]), b2 = STADIA_KADD(Y[k], u[k]); \
                    const Vv zz = STADIA_KMX(STADIA_KMX(STADIA_KMX(z0, a1), STADIA_KMX(b1, a2)), b2); \
                    STADIA_KACC(k, zz) const Vv z1 = STADIA_KSUB(zz, Q1), z2 = STADIA_KSUB(zz, Q2); \
                    u[k] = STADIA_KSUB(zz, v[k]); v[k] = STADIA_KSUB(zz, ou); \
                    const Vv c1 = STADIA_KMX(STADIA_KSUB(a1, z1), Z), c2 = STADIA_KMX(STADIA_KSUB(b1, z1), Z); \
                    const Vv c3 = STADIA_KMX(STADIA_KSUB(a2, z2), Z), c4 = STADIA_KMX(STADIA_KSUB(b2, z2), Z); \
                    d[0] = Mt(STADIA_KEQ(zz, z0)); d[1] = Mt(STADIA_KEQ(zz, a1)); d[2] = Mt(STADIA_KGT(c1, Z)); d[3] = Mt(STADIA_KGT(c2, Z)); \
                    d[4] = Mt(STADIA_KEQ(zz, b1)); d[5] = Mt(STADIA_KEQ(zz, a2)); d[6] = Mt(STADIA_KGT(c3, Z)); d[7] = Mt(STADIA_KGT(c4, Z)); \
                    x[k] = STADIA_KSUB(c1, QE1); y[k] = STADIA_KSUB(c2, QE1); X[k] = STADIA_KSUB(c3, QE2); Y[k] = STADIA_KSUB(c4, QE2); \
                } \
            } \
            D += N * NM; \
        }
        // rows in which an edge of the matrix lies inside the band
        const i32 redge = std::min(std::max({0, -kl + 1, 2 * ALL + kl + 1}), last + 1);
#define STADIA_KANYROW(r) { if ((r) < redge) { if (((r) + kl + 1) & 1) STADIA_KROW(r, true, true) else STADIA_KROW(r, false, true) } \
                    else { if (((r) + kl + 1) & 1) STADIA_KROW(r, true, false) else STADIA_KROW(r, false, false) } }
        i32 r = 0;
        (void)K; (void)bound; (void)ka; (void)acc;
        if constexpr (EARLY) {
            const i32 least = TWO ? std::min(P.e1, P.e2) : P.e1;
            const i32 r_from = std::abs(A), r_to = std::min(2 * (m - 1) - A, 2 * (n - 1) + A);
            alignas(64) i8 uu[ALL], vv[ALL];
            i32 score = -i32(G(std::abs(A)));
            for (; r < r_from; ++r) STADIA_KANYROW(r)
            for (i32 due = (r_from + PERIOD + 1) & ~1; due + 1 <= last && due <= r_to; due += PERIOD) {
#undef STADIA_KACC
#define STADIA_KACC(k, zz) if ((k) == ka) acc = _mm256_add_epi32(acc, _mm256_cvtepi8_epi32(STADIA_KGET8(zz)));
                for (; r < due && r < redge; r += 2) {
                    if ((r + kl + 1) & 1) STADIA_KROW(r, true, true) else STADIA_KROW(r, false, true)
#undef STADIA_KACC
#define STADIA_KACC(k, zz)
                    if ((r + 1 + kl + 1) & 1) STADIA_KROW(r + 1, true, true) else STADIA_KROW(r + 1, false, true)
#undef STADIA_KACC
#define STADIA_KACC(k, zz) if ((k) == ka) acc = _mm256_add_epi32(acc, _mm256_cvtepi8_epi32(STADIA_KGET8(zz)));
                }
                if ((r + kl + 1) & 1) {
                    for (; r < due; r += 2) {
                        STADIA_KROW(r, true, false)
#undef STADIA_KACC
#define STADIA_KACC(k, zz)
                        STADIA_KROW(r + 1, false, false)
#undef STADIA_KACC
#define STADIA_KACC(k, zz) if ((k) == ka) acc = _mm256_add_epi32(acc, _mm256_cvtepi8_epi32(STADIA_KGET8(zz)));
                    }
                } else {
                    for (; r < due; r += 2) {
                        STADIA_KROW(r, false, false)
#undef STADIA_KACC
#define STADIA_KACC(k, zz)
                        STADIA_KROW(r + 1, true, false)
#undef STADIA_KACC
#define STADIA_KACC(k, zz) if ((k) == ka) acc = _mm256_add_epi32(acc, _mm256_cvtepi8_epi32(STADIA_KGET8(zz)));
                    }
                }
                STADIA_KANYROW(r)
#undef STADIA_KACC
#define STADIA_KACC(k, zz)
                alignas(32) i32 sum[8];
                _mm256_store_si256(reinterpret_cast<__m256i*>(sum), acc);
                score += sum[la & 7];
                acc = _mm256_setzero_si256();
                bool alive = (r < n && skirt(P, bound, -r - 1, K, least) > 0) || (r < m && skirt(P, bound, r + 1, K, least) > 0);
                i32 at = score, was = 0;
                for (int s = 0; s < 2; ++s, ++r) {
                    if (s) STADIA_KANYROW(r)
                    if (alive) continue;
                    for (int k = 0; k < N; ++k) { STADIA_KST(uu + k * W8, u[k]); STADIA_KST(vv + k * W8, v[k]); }
                    const i32 base = (r + kl + 1) >> 1;
                    const i32 i_st = std::max({0, r - n + 1, base}), i_en = std::min({m - 1, r, base + ALL - 1});
                    const i32 l_st = i_st - base, l_en = i_en - base;
                    if (!s) {
                        for (i32 l = la; l > l_st; --l) at -= uu[l] - vv[l - 1];
                        was = i_st;
                    } else at = i_st == 0 ? (uu[l_st] - i32(G(i64(r) + 1))) : i_st == was ? (at + vv[l_st]) : (at + uu[l_st]);
                    const i32 have = bound - r - 2;
                    for (i32 l = l_st, h = at; l <= l_en; ++l) {
                        if (have + P.unit * h - least * std::abs(K - (2 * (base + l) - r)) > 0) { alive = true; break; }
                        if (l < l_en) h += uu[l + 1] - vv[l];
                    }
                }
                if (!alive) { died_ = r - 1; return bound; }
            }
        }
        for (; r <= last && r < redge; ++r) { if ((r + kl + 1) & 1) STADIA_KROW(r, true, true) else STADIA_KROW(r, false, true) }
        if (r <= last && ((r + kl + 1) & 1)) { STADIA_KROW(r, true, false) ++r; }
        for (; r < last; r += 2) { STADIA_KROW(r, false, false) STADIA_KROW(r + 1, true, false) }
        if (r <= last) STADIA_KROW(r, false, false)
#undef STADIA_KROW
#undef STADIA_KANYROW
        return trace_masks<W8, N, TWO>(n, m, P, kl, reinterpret_cast<const Mt*>(from_.data()));
    }
#undef STADIA_KACC
#undef STADIA_KSET
#undef STADIA_KZERO
#undef STADIA_KLD
#undef STADIA_KST
#undef STADIA_KUP
#undef STADIA_KDN
#undef STADIA_KGET8
#undef STADIA_KADD
#undef STADIA_KSUB
#undef STADIA_KMX
#undef STADIA_KEQ
#undef STADIA_KGT
#undef STADIA_KMV
#undef STADIA_KBL

    // Cost of the shortest gap for which the second kind of gap is no dearer than the first. No cheaper path takes the
    // second kind: where both cost the same, the first is taken.
    static int second_from(const Pen& P) {
        if (P.e2 >= P.e1 || P.o2 < P.o1) return 0;
        const i64 g = std::max<i64>(1, (i64(P.o2) - P.o1 + (P.e1 - P.e2) - 1) / (P.e1 - P.e2));
        return int(std::min<i64>(1 << 28, P.o2 + P.e2 * g));
    }
    // End to end, 64 cells at a time. Only every SEG-th row is kept: the rows in between are filled again on the way back.
    static constexpr i32 SEG = 64;
    template <bool TWO>
    __attribute__((target("avx512f,avx512bw,avx512vl"))) int path512(i32 n, i32 m, i32 K, i32 kl, i32 kh, const Pen& P, int bound) {
        constexpr int W8 = 64, CH = TWO ? 6 : 4;
        const size_t R = (size_t(m) + 4 * W8 + 127) & ~size_t(63);
        if (row_.size() < size_t(CH) * R) row_.resize(size_t(CH) * R);
        if (line_.size() < size_t(n) + size_t(m)) { line_.resize(size_t(n) + size_t(m)); }
        if (ends_.size() < line_.size()) ends_.resize(line_.size());
        const int o1 = P.o1 / P.unit, e1 = (P.e1 - 1) / P.unit, o2 = TWO ? P.o2 / P.unit : o1, e2 = TWO ? (P.e2 - 1) / P.unit : e1;
        i8* O[6];
        // Rows are filled in whole cache lines, so that what one row stores is loaded in the same pieces by the next.
        i8* const base_ = row_.data() + ((64 - (reinterpret_cast<uintptr_t>(row_.data()) & 63)) & 63);
        for (int c = 0; c < CH; ++c) O[c] = base_ + size_t(c) * R + W8;
        if constexpr (!TWO) O[4] = O[5] = O[0];
        auto G = [&](i64 g) { return g ? (TWO ? std::min(o1 + e1 * g, o2 + e2 * g) : o1 + e1 * g) : 0; };
        auto edge = [&](i32 k) { return i8(G(k) - G(k + 1)); };
        const __m512i HIT = _mm512_set1_epi8(i8(2 / P.unit)), MISS = _mm512_set1_epi8(i8((2 - P.x) / P.unit)),
                      Q1 = _mm512_set1_epi8(i8(o1)), QE1 = _mm512_set1_epi8(i8(o1 + e1)),
                      Q2 = _mm512_set1_epi8(i8(o2)), QE2 = _mm512_set1_epi8(i8(o2 + e2)),
                      Z = _mm512_setzero_si512(),
                      C1 = _mm512_set1_epi8(1), C2 = _mm512_set1_epi8(2), C3 = _mm512_set1_epi8(3), C4 = _mm512_set1_epi8(4),
                      F1 = _mm512_set1_epi8(8), F2 = _mm512_set1_epi8(16), F3 = _mm512_set1_epi8(32), F4 = _mm512_set1_epi8(64);
        (void)Q2; (void)QE2; (void)C3; (void)C4; (void)F3; (void)F4;
        size_t used = 0;
        const i32 last = n + m - 2, least = TWO ? std::min(P.e1, P.e2) : P.e1;
        constexpr i32 OFF = 1 << 30;
        i32 ps = 0, pe = -1, lo = OFF, hi = -OFF, first = 0;
        bool listed = false;
        auto survey = [&](i32 r, i32 st, i32 en, const i8* u, const i8* v) __attribute__((target("avx512f,avx512bw,avx512vl"))) {
            const i32 c = en - st + 1;
            if (high_.size() < size_t(c)) high_.resize(size_t(c));
            i32* const h = high_.data();
            i32 at = first;
            for (i32 i = 0; i < c - 1; ++i) {
                h[i] = at;
                at += u[st + i + 1] - v[st + i];
            }
            h[c - 1] = at;
            const i32 have = bound - r - 2, k0 = 2 * st - r, twice = 2 * least;
            i32 a = lo, b = hi, i = 0;
            const __m512i v_have = _mm512_set1_epi32(have), v_least = _mm512_set1_epi32(least),
                          v_K = _mm512_set1_epi32(K), v_twice = _mm512_set1_epi32(twice),
                          v_step = _mm512_setr_epi32(0, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30),
                          v_zero = _mm512_setzero_si512(), v_unit = _mm512_set1_epi32(P.unit);
            __m512i va = _mm512_set1_epi32(a), vb = _mm512_set1_epi32(b);
            for (; i + 16 <= c; i += 16) {
                const __m512i vk = _mm512_add_epi32(_mm512_set1_epi32(k0 + 2 * i), v_step);
                const __m512i vh = _mm512_loadu_si512(h + i);
                const __m512i vdiff = _mm512_abs_epi32(_mm512_sub_epi32(v_K, vk));
                const __m512i vrest = _mm512_sub_epi32(_mm512_add_epi32(v_have, _mm512_mullo_epi32(v_unit, vh)), _mm512_mullo_epi32(v_least, vdiff));
                const __mmask16 pos = _mm512_cmpgt_epi32_mask(vrest, v_zero);
                if (pos) {
                    const __m512i vx = _mm512_sub_epi32(_mm512_mullo_epi32(v_twice, _mm512_min_epi32(vk, v_K)), vrest);
                    const __m512i vy = _mm512_add_epi32(_mm512_mullo_epi32(v_twice, _mm512_max_epi32(vk, v_K)), vrest);
                    va = _mm512_mask_min_epi32(va, pos, va, vx);
                    vb = _mm512_mask_max_epi32(vb, pos, vb, vy);
                }
            }
            a = std::min(a, _mm512_reduce_min_epi32(va));
            b = std::max(b, _mm512_reduce_max_epi32(vb));
            for (; i < c; ++i) {
                const i32 k = k0 + 2 * i, rest = have + P.unit * h[i] - least * std::abs(K - k),
                          x = twice * std::min(k, K) - rest, y = twice * std::max(k, K) + rest;
                a = rest > 0 && x < a ? x : a;
                b = rest > 0 && y > b ? y : b;
            }
            for (const i32 k : {-r - 1, r + 1})
                if (const i32 rest = skirt(P, bound, k, K, least); k >= -n && k <= m && rest > 0) {
                    a = std::min(a, twice * std::min(k, K) - rest);
                    b = std::max(b, twice * std::max(k, K) + rest);
                }
            lo = a;
            hi = b;
        };
        i8 *const U = O[0], *const Vv = O[1], *const X = O[2], *const Y = O[3], *const X2 = O[4], *const Y2 = O[5];
        auto edges = [&](i32 r, i32 st, i32 en, i32 ps, i32 pe) {
            if (!st) {
                Vv[-1] = edge(r);
                X[-1] = i8(-o1 - e1);
                if constexpr (TWO) X2[-1] = i8(-o2 - e2);
            } else if (st - 1 < ps || st - 1 > pe) {
                Vv[st - 1] = X[st - 1] = i8(-o1 - e1);
                if constexpr (TWO) X2[st - 1] = i8(-o2 - e2);
            }
            if (en == r) {
                U[r] = edge(r);
                Y[r] = i8(-o1 - e1);
                if constexpr (TWO) Y2[r] = i8(-o2 - e2);
            } else if (en > pe) {
                U[en] = Y[en] = i8(-o1 - e1);
                if constexpr (TWO) Y2[en] = i8(-o2 - e2);
            }
        };
        marks_.clear();
        Line* const LN = line_.data();
        i32* const EN = ends_.data();
        const i8 *const q0 = q_.data() + PAD + (n - 1), *const t = t_.data() + PAD;
        i32 due = 0;
        for (i32 r = 0; r <= last; ++r) {
            const i32 st = std::max({0, r - n + 1, (r + kl + 1) >> 1}), en = std::min({m - 1, r, (r + kh) >> 1});
            if (!(r & (SEG - 1))) {
                const i32 len = std::max(0, pe - ps + 1);
                const size_t need = size_t(len) * CH;
                if (from_.size() < used + need + 64) from_.resize(2 * from_.size() + need + 64);
                marks_.push_back({used, ps, len});
                if (len) for (int c = 0; c < CH; ++c) std::memcpy(from_.data() + used + size_t(c) * size_t(len), O[c] + ps, size_t(len));
                used += need;
            }
            edges(r, st, en, ps, pe);
            LN[r].st = st;
            EN[r] = en;
            const i8* const q = q0 - r;
            for (i32 i = en & ~63; i > st - 64; i -= W8) {
                const __m512i v1 = _mm512_loadu_si512(Vv + i - 1), x1 = _mm512_loadu_si512(X + i - 1),
                              u1 = _mm512_loadu_si512(U + i), y1 = _mm512_loadu_si512(Y + i);
                const __m512i a = _mm512_add_epi8(x1, v1), b = _mm512_add_epi8(y1, u1);
                const __mmask64 eq = _mm512_cmpeq_epi8_mask(_mm512_loadu_si512(q + i), _mm512_loadu_si512(t + i));
                const __m512i z0 = _mm512_mask_blend_epi8(eq, MISS, HIT);
                if constexpr (!TWO) {
                    const __m512i z = _mm512_max_epi8(_mm512_max_epi8(a, b), z0);
                    _mm512_storeu_si512(U + i, _mm512_sub_epi8(z, v1));
                    _mm512_storeu_si512(Vv + i, _mm512_sub_epi8(z, u1));
                    const __m512i z1 = _mm512_sub_epi8(z, Q1);
                    _mm512_storeu_si512(X + i, _mm512_sub_epi8(_mm512_max_epi8(_mm512_sub_epi8(a, z1), Z), QE1));
                    _mm512_storeu_si512(Y + i, _mm512_sub_epi8(_mm512_max_epi8(_mm512_sub_epi8(b, z1), Z), QE1));
                } else {
                    const __m512i a2 = _mm512_add_epi8(_mm512_loadu_si512(X2 + i - 1), v1), b2 = _mm512_add_epi8(_mm512_loadu_si512(Y2 + i), u1);
                    const __m512i z = _mm512_max_epi8(_mm512_max_epi8(_mm512_max_epi8(a, b), _mm512_max_epi8(a2, b2)), z0);
                    _mm512_storeu_si512(U + i, _mm512_sub_epi8(z, v1));
                    _mm512_storeu_si512(Vv + i, _mm512_sub_epi8(z, u1));
                    const __m512i z1 = _mm512_sub_epi8(z, Q1), z2 = _mm512_sub_epi8(z, Q2);
                    _mm512_storeu_si512(X + i, _mm512_sub_epi8(_mm512_max_epi8(_mm512_sub_epi8(a, z1), Z), QE1));
                    _mm512_storeu_si512(Y + i, _mm512_sub_epi8(_mm512_max_epi8(_mm512_sub_epi8(b, z1), Z), QE1));
                    _mm512_storeu_si512(X2 + i, _mm512_sub_epi8(_mm512_max_epi8(_mm512_sub_epi8(a2, z2), Z), QE2));
                    _mm512_storeu_si512(Y2 + i, _mm512_sub_epi8(_mm512_max_epi8(_mm512_sub_epi8(b2, z2), Z), QE2));
                }
            }
            if (last > 3 * PERIOD) {
                first = !st        ? O[0][0] - i32(G(i64(r) + 1))
                        : st == ps ? first + O[1][st]
                                   : (listed ? high_[size_t(st - 1 - ps)] : first) + O[0][st];
                listed = false;
                if (!r) due = PERIOD;
                if (r >= due) {
                    survey(r, st, en, O[0], O[1]);
                    listed = true;
                    if (r > due) {
                        if (lo > hi) {
                            died_ = r;
                            return bound;
                        }
                        const i32 twice = 2 * least;
                        kl = std::max(kl, lo >= 0 ? lo / twice : -((-lo + twice - 1) / twice));
                        kh = std::min(kh, hi >= 0 ? (hi + twice - 1) / twice : -(-hi / twice));
                        if (kh - kl < 2) {
                            --kl;
                            ++kh;
                        }
                        lo = OFF;
                        hi = -OFF;
                        due = r + std::max(PERIOD, (kh - kl) / 8);
                    }
                }
            }
            ps = st;
            pe = en;
        }
        // Back from the end: each stretch is filled again, only where the path can have come from.
        constexpr int CW = (SEG + 63) / 64 * 64 + 64;
        alignas(64) i8 notes[SEG * CW];
        i32 nb[SEG];
        const i8* const qq = q_.data() + PAD;
        i32 ti = m - 1, tj = n - 1;
        int tst = 0, cost = 0, run = 0;
        char what = 'M';
        auto one = [&](char c) {
            if (c != what) { flush(what, run, P, cost); what = c; run = 0; }
            ++run;
        };
        while (ti >= 0 && tj >= 0) {
            const i32 r1 = ti + tj, sg = r1 / SEG, r0 = sg * SEG;
            const Mark mk = marks_[size_t(sg)];
            const i32 top = ti, bot = ti - (r1 - r0);
            if (mk.len) {
                const i32 a0 = std::max(mk.lo, bot - 2), a1 = std::min(mk.lo + mk.len, top + 2);
                if (a1 > a0) for (int c = 0; c < CH; ++c)
                    std::memcpy(O[c] + a0, from_.data() + mk.at + size_t(c) * size_t(mk.len) + size_t(a0 - mk.lo), size_t(a1 - a0));
            }
            for (i32 r = r0; r <= r1; ++r) {
                const i32 st = LN[r].st, en = EN[r];
                edges(r, st, en, r ? LN[r - 1].st : 0, r ? EN[r - 1] : -1);
                const i32 c0 = std::max(st, top - (r1 - r)), c1 = std::min(en, top);
                nb[r - r0] = c0;
                i8* const D = notes + (r - r0) * CW - c0;
                const i8* const q = q0 - r;
                if (c0 > c1) continue;
                for (i32 i = c0 + ((c1 - c0) & ~63); i >= c0; i -= W8) {
                    const __m512i v1 = _mm512_loadu_si512(Vv + i - 1), u1 = _mm512_loadu_si512(U + i);
                    __m512i a = _mm512_add_epi8(_mm512_loadu_si512(X + i - 1), v1), b = _mm512_add_epi8(_mm512_loadu_si512(Y + i), u1);
                    const __mmask64 eq = _mm512_cmpeq_epi8_mask(_mm512_loadu_si512(q + i), _mm512_loadu_si512(t + i));
                    const __m512i z0 = _mm512_mask_blend_epi8(eq, MISS, HIT);
                    __m512i d;
                    if constexpr (!TWO) {
                        const __m512i z = _mm512_max_epi8(_mm512_max_epi8(z0, a), b);
                        d = _mm512_mask_blend_epi8(_mm512_cmpeq_epi8_mask(z, a), C2, C1);
                        d = _mm512_mask_blend_epi8(_mm512_cmpeq_epi8_mask(z, z0), d, Z);
                        _mm512_storeu_si512(U + i, _mm512_sub_epi8(z, v1));
                        _mm512_storeu_si512(Vv + i, _mm512_sub_epi8(z, u1));
                        const __m512i z1 = _mm512_sub_epi8(z, Q1);
                        a = _mm512_max_epi8(_mm512_sub_epi8(a, z1), Z); b = _mm512_max_epi8(_mm512_sub_epi8(b, z1), Z);
                        d = _mm512_mask_add_epi8(d, _mm512_cmpgt_epi8_mask(a, Z), d, F1);
                        d = _mm512_mask_add_epi8(d, _mm512_cmpgt_epi8_mask(b, Z), d, F2);
                        _mm512_storeu_si512(X + i, _mm512_sub_epi8(a, QE1));
                        _mm512_storeu_si512(Y + i, _mm512_sub_epi8(b, QE1));
                    } else {
                        __m512i a2 = _mm512_add_epi8(_mm512_loadu_si512(X2 + i - 1), v1), b2 = _mm512_add_epi8(_mm512_loadu_si512(Y2 + i), u1);
                        const __m512i z = _mm512_max_epi8(_mm512_max_epi8(_mm512_max_epi8(z0, a), _mm512_max_epi8(b, a2)), b2);
                        d = _mm512_mask_blend_epi8(_mm512_cmpeq_epi8_mask(z, a2), C4, C3);
                        d = _mm512_mask_blend_epi8(_mm512_cmpeq_epi8_mask(z, b), d, C2);
                        d = _mm512_mask_blend_epi8(_mm512_cmpeq_epi8_mask(z, a), d, C1);
                        d = _mm512_mask_blend_epi8(_mm512_cmpeq_epi8_mask(z, z0), d, Z);
                        _mm512_storeu_si512(U + i, _mm512_sub_epi8(z, v1));
                        _mm512_storeu_si512(Vv + i, _mm512_sub_epi8(z, u1));
                        const __m512i z1 = _mm512_sub_epi8(z, Q1), z2 = _mm512_sub_epi8(z, Q2);
                        a = _mm512_max_epi8(_mm512_sub_epi8(a, z1), Z); b = _mm512_max_epi8(_mm512_sub_epi8(b, z1), Z);
                        a2 = _mm512_max_epi8(_mm512_sub_epi8(a2, z2), Z); b2 = _mm512_max_epi8(_mm512_sub_epi8(b2, z2), Z);
                        d = _mm512_mask_add_epi8(d, _mm512_cmpgt_epi8_mask(a, Z), d, F1);
                        d = _mm512_mask_add_epi8(d, _mm512_cmpgt_epi8_mask(b, Z), d, F2);
                        d = _mm512_mask_add_epi8(d, _mm512_cmpgt_epi8_mask(a2, Z), d, F3);
                        d = _mm512_mask_add_epi8(d, _mm512_cmpgt_epi8_mask(b2, Z), d, F4);
                        _mm512_storeu_si512(X + i, _mm512_sub_epi8(a, QE1));
                        _mm512_storeu_si512(Y + i, _mm512_sub_epi8(b, QE1));
                        _mm512_storeu_si512(X2 + i, _mm512_sub_epi8(a2, QE2));
                        _mm512_storeu_si512(Y2 + i, _mm512_sub_epi8(b2, QE2));
                    }
                    _mm512_storeu_si512(D + i, d);
                }
            }
            while (ti >= 0 && tj >= 0 && ti + tj >= r0) {
                const i32 r = ti + tj;
                const u8 f = u8(notes[(r - r0) * CW + (ti - nb[r - r0])]);
                if (tst && !(f >> (tst + 2) & 1)) tst = 0;
                if (!tst) tst = f & 7;
                if (!tst) { one('M'); cost += qq[n - 1 - tj] == t[ti] ? 0 : P.x; --ti; --tj; }
                else if (tst & 1) { one('D'); --ti; }
                else { one('I'); --tj; }
            }
        }
        while (ti >= 0) { one('D'); --ti; }
        while (tj >= 0) { one('I'); --tj; }
        flush(what, run, P, cost);
        died_ = n + m - 2;
        return cost;
    }
    // From the first corner to the end of the query, in the same way.
    template <bool TWO>
    __attribute__((target("avx512f,avx512bw,avx512vl"))) int open_end512(i32 n, i32 m, const Pen& P, i32 kl, i32 kh, int bound, Ops& out, i32& taken) {
        constexpr int W8 = 64, CH = TWO ? 6 : 4;
        const size_t R = (size_t(m) + 4 * W8 + 127) & ~size_t(63);
        if (row_.size() < size_t(CH) * R) row_.resize(size_t(CH) * R);
        if (line_.size() < size_t(n) + size_t(m)) { line_.resize(size_t(n) + size_t(m)); }
        if (ends_.size() < line_.size()) ends_.resize(line_.size());
        const int o1 = P.o1 / P.unit, e1 = (P.e1 - 1) / P.unit, o2 = TWO ? P.o2 / P.unit : o1, e2 = TWO ? (P.e2 - 1) / P.unit : e1;
        i8* O[6];
        // Rows are filled in whole cache lines, so that what one row stores is loaded in the same pieces by the next.
        i8* const base_ = row_.data() + ((64 - (reinterpret_cast<uintptr_t>(row_.data()) & 63)) & 63);
        for (int c = 0; c < CH; ++c) O[c] = base_ + size_t(c) * R + W8;
        if constexpr (!TWO) O[4] = O[5] = O[0];
        auto G = [&](i64 g) { return g ? (TWO ? std::min(o1 + e1 * g, o2 + e2 * g) : o1 + e1 * g) : 0; };
        auto edge = [&](i32 k) { return i8(G(k) - G(k + 1)); };
        const __m512i HIT = _mm512_set1_epi8(i8(2 / P.unit)), MISS = _mm512_set1_epi8(i8((2 - P.x) / P.unit)),
                      Q1 = _mm512_set1_epi8(i8(o1)), QE1 = _mm512_set1_epi8(i8(o1 + e1)),
                      Q2 = _mm512_set1_epi8(i8(o2)), QE2 = _mm512_set1_epi8(i8(o2 + e2)),
                      Z = _mm512_setzero_si512(),
                      C1 = _mm512_set1_epi8(1), C2 = _mm512_set1_epi8(2), C3 = _mm512_set1_epi8(3), C4 = _mm512_set1_epi8(4),
                      F1 = _mm512_set1_epi8(8), F2 = _mm512_set1_epi8(16), F3 = _mm512_set1_epi8(32), F4 = _mm512_set1_epi8(64);
        (void)Q2; (void)QE2; (void)C3; (void)C4; (void)F3; (void)F4;
        size_t used = 0;
        const i32 last = std::min(n + m - 2, 2 * n - 2 + kh), least = TWO ? std::min(P.e1, P.e2) : P.e1;
        i32 ps = 0, pe = -1, lo = 1 << 30, hi = -(1 << 30), first = 0, best = bound, end = -1;
        bool listed = false;
        i8 *const U = O[0], *const Vv = O[1], *const X = O[2], *const Y = O[3], *const X2 = O[4], *const Y2 = O[5];
        auto edges = [&](i32 r, i32 st, i32 en, i32 ps, i32 pe) {
            if (!st) {
                Vv[-1] = edge(r);
                X[-1] = i8(-o1 - e1);
                if constexpr (TWO) X2[-1] = i8(-o2 - e2);
            } else if (st - 1 < ps || st - 1 > pe) {
                Vv[st - 1] = X[st - 1] = i8(-o1 - e1);
                if constexpr (TWO) X2[st - 1] = i8(-o2 - e2);
            }
            if (en == r) {
                U[r] = edge(r);
                Y[r] = i8(-o1 - e1);
                if constexpr (TWO) Y2[r] = i8(-o2 - e2);
            } else if (en > pe) {
                U[en] = Y[en] = i8(-o1 - e1);
                if constexpr (TWO) Y2[en] = i8(-o2 - e2);
            }
        };
        marks_.clear();
        Line* const LN = line_.data();
        i32* const EN = ends_.data();
        const i8 *const q0 = q_.data() + PAD + (n - 1), *const t = t_.data() + PAD;
        i32 due = PERIOD;
        for (i32 r = 0; r <= last; ++r) {
            const i32 st = std::max({0, r - n + 1, (r + kl + 1) >> 1}), en = std::min({m - 1, r, (r + kh) >> 1});
            if (st > en) break;
            if (!(r & (SEG - 1))) {
                const i32 len = std::max(0, pe - ps + 1);
                const size_t need = size_t(len) * CH;
                if (from_.size() < used + need + 64) from_.resize(2 * from_.size() + need + 64);
                marks_.push_back({used, ps, len});
                if (len) for (int c = 0; c < CH; ++c) std::memcpy(from_.data() + used + size_t(c) * size_t(len), O[c] + ps, size_t(len));
                used += need;
            }
            edges(r, st, en, ps, pe);
            LN[r].st = st;
            EN[r] = en;
            const i8* const q = q0 - r;
            for (i32 i = en & ~63; i > st - 64; i -= W8) {
                const __m512i v1 = _mm512_loadu_si512(Vv + i - 1), x1 = _mm512_loadu_si512(X + i - 1),
                              u1 = _mm512_loadu_si512(U + i), y1 = _mm512_loadu_si512(Y + i);
                const __m512i a = _mm512_add_epi8(x1, v1), b = _mm512_add_epi8(y1, u1);
                const __mmask64 eq = _mm512_cmpeq_epi8_mask(_mm512_loadu_si512(q + i), _mm512_loadu_si512(t + i));
                const __m512i z0 = _mm512_mask_blend_epi8(eq, MISS, HIT);
                if constexpr (!TWO) {
                    const __m512i z = _mm512_max_epi8(_mm512_max_epi8(a, b), z0);
                    _mm512_storeu_si512(U + i, _mm512_sub_epi8(z, v1));
                    _mm512_storeu_si512(Vv + i, _mm512_sub_epi8(z, u1));
                    const __m512i z1 = _mm512_sub_epi8(z, Q1);
                    _mm512_storeu_si512(X + i, _mm512_sub_epi8(_mm512_max_epi8(_mm512_sub_epi8(a, z1), Z), QE1));
                    _mm512_storeu_si512(Y + i, _mm512_sub_epi8(_mm512_max_epi8(_mm512_sub_epi8(b, z1), Z), QE1));
                } else {
                    const __m512i a2 = _mm512_add_epi8(_mm512_loadu_si512(X2 + i - 1), v1), b2 = _mm512_add_epi8(_mm512_loadu_si512(Y2 + i), u1);
                    const __m512i z = _mm512_max_epi8(_mm512_max_epi8(_mm512_max_epi8(a, b), _mm512_max_epi8(a2, b2)), z0);
                    _mm512_storeu_si512(U + i, _mm512_sub_epi8(z, v1));
                    _mm512_storeu_si512(Vv + i, _mm512_sub_epi8(z, u1));
                    const __m512i z1 = _mm512_sub_epi8(z, Q1), z2 = _mm512_sub_epi8(z, Q2);
                    _mm512_storeu_si512(X + i, _mm512_sub_epi8(_mm512_max_epi8(_mm512_sub_epi8(a, z1), Z), QE1));
                    _mm512_storeu_si512(Y + i, _mm512_sub_epi8(_mm512_max_epi8(_mm512_sub_epi8(b, z1), Z), QE1));
                    _mm512_storeu_si512(X2 + i, _mm512_sub_epi8(_mm512_max_epi8(_mm512_sub_epi8(a2, z2), Z), QE2));
                    _mm512_storeu_si512(Y2 + i, _mm512_sub_epi8(_mm512_max_epi8(_mm512_sub_epi8(b2, z2), Z), QE2));
                }
            }
            first = !st        ? O[0][0] - i32(G(i64(r) + 1))
                    : st == ps ? first + O[1][st]
                               : (listed ? high_[size_t(st - 1 - ps)] : first) + O[0][st];
            listed = false;
            if (r - st == n - 1 && 2 * n - P.unit * first < best) {
                best = 2 * n - P.unit * first;
                end = st;
            }
            if (r >= due) {
                const i32 c = en - st + 1;
                if (high_.size() < size_t(c)) high_.resize(size_t(c));
                i32 at = first;
                for (i32 k = 0; k < c; ++k) {
                    if (k) at += O[0][st + k] - O[1][st + k - 1];
                    high_[size_t(k)] = at;
                    const i32 i = st + k, left = best - (2 * (r - i + 1) - P.unit * at);
                    if (left <= 0) continue;
                    lo = std::min(lo, 2 * i - r - left / (least + 1) - 1);
                    hi = std::max(hi, least > 1 ? 2 * i - r + left / (least - 1) + 1 : m);
                }
                for (const i32 k : {-r - 1, r + 1})
                    if (const i32 left = skirt(P, best, k, k, least) + k; k >= -n && k <= m && left > 0) {
                        lo = std::min(lo, k - left / (least + 1) - 1);
                        hi = std::max(hi, least > 1 ? k + left / (least - 1) + 1 : m);
                    }
                listed = true;
                if (r > due) {
                    if (lo > hi) break;
                    kl = std::max(kl, lo);
                    kh = std::min(kh, hi);
                    if (kh - kl < 2) --kl, ++kh;
                    lo = 1 << 30;
                    hi = -(1 << 30);
                    due = r + std::max(PERIOD, (kh - kl) / 8);
                }
            }
            ps = st;
            pe = en;
        }
        if (end < 0) return bound;
        // Back from the end: each stretch is filled again, only where the path can have come from.
        constexpr int CW = (SEG + 63) / 64 * 64 + 64;
        alignas(64) i8 notes[SEG * CW];
        i32 nb[SEG];
        const i8* const qq = q_.data() + PAD;
        i32 ti = end, tj = n - 1;
        int tst = 0, cost = 0, run = 0;
        char what = 'M';
        auto one = [&](char c) {
            if (c != what) { flush(what, run, P, cost); what = c; run = 0; }
            ++run;
        };
        while (ti >= 0 && tj >= 0) {
            const i32 r1 = ti + tj, sg = r1 / SEG, r0 = sg * SEG;
            const Mark mk = marks_[size_t(sg)];
            const i32 top = ti, bot = ti - (r1 - r0);
            if (mk.len) {
                const i32 a0 = std::max(mk.lo, bot - 2), a1 = std::min(mk.lo + mk.len, top + 2);
                if (a1 > a0) for (int c = 0; c < CH; ++c)
                    std::memcpy(O[c] + a0, from_.data() + mk.at + size_t(c) * size_t(mk.len) + size_t(a0 - mk.lo), size_t(a1 - a0));
            }
            for (i32 r = r0; r <= r1; ++r) {
                const i32 st = LN[r].st, en = EN[r];
                edges(r, st, en, r ? LN[r - 1].st : 0, r ? EN[r - 1] : -1);
                const i32 c0 = std::max(st, top - (r1 - r)), c1 = std::min(en, top);
                nb[r - r0] = c0;
                i8* const D = notes + (r - r0) * CW - c0;
                const i8* const q = q0 - r;
                if (c0 > c1) continue;
                for (i32 i = c0 + ((c1 - c0) & ~63); i >= c0; i -= W8) {
                    const __m512i v1 = _mm512_loadu_si512(Vv + i - 1), u1 = _mm512_loadu_si512(U + i);
                    __m512i a = _mm512_add_epi8(_mm512_loadu_si512(X + i - 1), v1), b = _mm512_add_epi8(_mm512_loadu_si512(Y + i), u1);
                    const __mmask64 eq = _mm512_cmpeq_epi8_mask(_mm512_loadu_si512(q + i), _mm512_loadu_si512(t + i));
                    const __m512i z0 = _mm512_mask_blend_epi8(eq, MISS, HIT);
                    __m512i d;
                    if constexpr (!TWO) {
                        const __m512i z = _mm512_max_epi8(_mm512_max_epi8(z0, a), b);
                        d = _mm512_mask_blend_epi8(_mm512_cmpeq_epi8_mask(z, a), C2, C1);
                        d = _mm512_mask_blend_epi8(_mm512_cmpeq_epi8_mask(z, z0), d, Z);
                        _mm512_storeu_si512(U + i, _mm512_sub_epi8(z, v1));
                        _mm512_storeu_si512(Vv + i, _mm512_sub_epi8(z, u1));
                        const __m512i z1 = _mm512_sub_epi8(z, Q1);
                        a = _mm512_max_epi8(_mm512_sub_epi8(a, z1), Z); b = _mm512_max_epi8(_mm512_sub_epi8(b, z1), Z);
                        d = _mm512_mask_add_epi8(d, _mm512_cmpgt_epi8_mask(a, Z), d, F1);
                        d = _mm512_mask_add_epi8(d, _mm512_cmpgt_epi8_mask(b, Z), d, F2);
                        _mm512_storeu_si512(X + i, _mm512_sub_epi8(a, QE1));
                        _mm512_storeu_si512(Y + i, _mm512_sub_epi8(b, QE1));
                    } else {
                        __m512i a2 = _mm512_add_epi8(_mm512_loadu_si512(X2 + i - 1), v1), b2 = _mm512_add_epi8(_mm512_loadu_si512(Y2 + i), u1);
                        const __m512i z = _mm512_max_epi8(_mm512_max_epi8(_mm512_max_epi8(z0, a), _mm512_max_epi8(b, a2)), b2);
                        d = _mm512_mask_blend_epi8(_mm512_cmpeq_epi8_mask(z, a2), C4, C3);
                        d = _mm512_mask_blend_epi8(_mm512_cmpeq_epi8_mask(z, b), d, C2);
                        d = _mm512_mask_blend_epi8(_mm512_cmpeq_epi8_mask(z, a), d, C1);
                        d = _mm512_mask_blend_epi8(_mm512_cmpeq_epi8_mask(z, z0), d, Z);
                        _mm512_storeu_si512(U + i, _mm512_sub_epi8(z, v1));
                        _mm512_storeu_si512(Vv + i, _mm512_sub_epi8(z, u1));
                        const __m512i z1 = _mm512_sub_epi8(z, Q1), z2 = _mm512_sub_epi8(z, Q2);
                        a = _mm512_max_epi8(_mm512_sub_epi8(a, z1), Z); b = _mm512_max_epi8(_mm512_sub_epi8(b, z1), Z);
                        a2 = _mm512_max_epi8(_mm512_sub_epi8(a2, z2), Z); b2 = _mm512_max_epi8(_mm512_sub_epi8(b2, z2), Z);
                        d = _mm512_mask_add_epi8(d, _mm512_cmpgt_epi8_mask(a, Z), d, F1);
                        d = _mm512_mask_add_epi8(d, _mm512_cmpgt_epi8_mask(b, Z), d, F2);
                        d = _mm512_mask_add_epi8(d, _mm512_cmpgt_epi8_mask(a2, Z), d, F3);
                        d = _mm512_mask_add_epi8(d, _mm512_cmpgt_epi8_mask(b2, Z), d, F4);
                        _mm512_storeu_si512(X + i, _mm512_sub_epi8(a, QE1));
                        _mm512_storeu_si512(Y + i, _mm512_sub_epi8(b, QE1));
                        _mm512_storeu_si512(X2 + i, _mm512_sub_epi8(a2, QE2));
                        _mm512_storeu_si512(Y2 + i, _mm512_sub_epi8(b2, QE2));
                    }
                    _mm512_storeu_si512(D + i, d);
                }
            }
            while (ti >= 0 && tj >= 0 && ti + tj >= r0) {
                const i32 r = ti + tj;
                const u8 f = u8(notes[(r - r0) * CW + (ti - nb[r - r0])]);
                if (tst && !(f >> (tst + 2) & 1)) tst = 0;
                if (!tst) tst = f & 7;
                if (!tst) { one('M'); cost += qq[n - 1 - tj] == t[ti] ? 0 : P.x; --ti; --tj; }
                else if (tst & 1) { one('D'); --ti; }
                else { one('I'); --tj; }
            }
        }
        while (ti >= 0) { one('D'); --ti; }
        while (tj >= 0) { one('I'); --tj; }
        flush(what, run, P, cost);
        died_ = n + m - 2;
        give(out);
        taken = end + 1;
        return best;
    }
#endif
    int path(const View& s, const Pen& P, int bound, bool already_unpacked = false) {
        const i32 n = s.n, m = s.m, K = m - n, w = stray(P, std::abs(K), bound);
        i32 kl = std::min(0, K) - w, kh = std::max(0, K) + w;
        tmp_.clear();
        if (!already_unpacked) {
            unpack(s.q, s.qn, n, 16, true, q_);  // the query is stored backwards
            unpack(s.t, s.tn, m, 32, false, t_);
        }
#if defined(__x86_64__) && defined(__GNUC__) && !defined(STADIA_PORTABLE)
        if (wide_vectors) {
            const bool two = P.o2 / P.unit <= 100;
            const bool two_n = two && bound > second_from(P), early = n + m - 2 > 2 * PERIOD;
            if (kh - kl <= 30) return two_n ? (early ? band16<1, true, true>(n, m, K, P, kl, bound) : band16<1, true, false>(n, m, K, P, kl, bound)) : (early ? band16<1, false, true>(n, m, K, P, kl, bound) : band16<1, false, false>(n, m, K, P, kl, bound));
            if (kh - kl <= 62) return two_n ? (early ? band32<1, true, true>(n, m, K, P, kl, bound) : band32<1, true, false>(n, m, K, P, kl, bound)) : (early ? band32<1, false, true>(n, m, K, P, kl, bound) : band32<1, false, false>(n, m, K, P, kl, bound));
            if (kh - kl <= 126) return two_n ? (early ? band64<1, true, true>(n, m, K, P, kl, bound) : band64<1, true, false>(n, m, K, P, kl, bound)) : (early ? band64<1, false, true>(n, m, K, P, kl, bound) : band64<1, false, false>(n, m, K, P, kl, bound));
            if (kh - kl <= 254) return two_n ? (early ? band64<2, true, true>(n, m, K, P, kl, bound) : band64<2, true, false>(n, m, K, P, kl, bound)) : (early ? band64<2, false, true>(n, m, K, P, kl, bound) : band64<2, false, false>(n, m, K, P, kl, bound));
            if (kh - kl <= 382) return two_n ? (early ? band64<3, true, true>(n, m, K, P, kl, bound) : band64<3, true, false>(n, m, K, P, kl, bound)) : (early ? band64<3, false, true>(n, m, K, P, kl, bound) : band64<3, false, false>(n, m, K, P, kl, bound));
            return two ? path512<true>(n, m, K, kl, kh, P, bound) : path512<false>(n, m, K, kl, kh, P, bound);
        }
#endif
        if (kh - kl <= 2 * W - 2) return narrow<1>(n, m, P, kl);
        if (kh - kl <= 4 * W - 2) return narrow<2>(n, m, P, kl);
        const size_t R = (size_t(m) + 2 * W + 95) & ~size_t(63);
        row_.resize(12 * R);
        line_.resize(size_t(n) + size_t(m));
        const bool two = P.o2 / P.unit <= 100;
        const int o1 = P.o1 / P.unit, e1 = (P.e1 - 1) / P.unit, o2 = two ? P.o2 / P.unit : o1, e2 = two ? (P.e2 - 1) / P.unit : e1;
        i8* A[2][6];
        for (int a = 0; a < 2; ++a)
            for (int c = 0; c < 6; ++c)
                A[a][c] = row_.data() + size_t(6 * a + c) * R + W;  // u v x y x2 y2; index [-1] is the border
        auto G = [&](i64 g) { return g ? std::min(o1 + e1 * g, o2 + e2 * g) : 0; };
        auto edge = [&](i32 k) { return i8(G(k) - G(k + 1)); };  // border: one more base of one gap
        const V HIT = all(2 / P.unit), MISS = all((2 - P.x) / P.unit), Q1 = all(o1), QE1 = all(o1 + e1), Q2 = all(o2), QE2 = all(o2 + e2),
                Z = V{};
        size_t used = 0;
        const i32 last = n + m - 2, least = two ? std::min(P.e1, P.e2) : P.e1;
        constexpr i32 OFF = 1 << 30;
        i32 ps = 0, pe = -1, lo = OFF, hi = -OFF, first = 0;
        bool listed = false;
        // Now and then the scores themselves are put together from the differences, over two rows, since a match
        // leaps over one. `first`: score of the first cell of a row. A cell is of use if what has been paid up to
        // there and what the way to the end costs at least (a gap may be open already) stay below the bound; what is
        // left pays for a detour. The band shrinks to that.
        auto survey = [&](i32 r, i32 st, i32 en, const i8* u, const i8* v) {
            const i32 c = en - st + 1;
            if (high_.size() < size_t(c)) high_.resize(size_t(c));
            i32* const h = high_.data();
            i32 at = first;
            for (i32 i = 0; i < c - 1; ++i) {
                h[i] = at;
                at += u[st + i + 1] - v[st + i];
            }
            h[c - 1] = at;
            const i32 have = bound - r - 2, k0 = 2 * st - r, twice = 2 * least;
            i32 a = lo, b = hi;  // both in units of what a detour of one diagonal costs, there and back
            for (i32 i = 0; i < c; ++i) {
                const i32 k = k0 + 2 * i, rest = have + P.unit * h[i] - least * std::abs(K - k),
                          x = twice * std::min(k, K) - rest, y = twice * std::max(k, K) + rest;
                a = rest > 0 && x < a ? x : a;
                b = rest > 0 && y > b ? y : b;
            }
            for (const i32 k : {-r - 1, r + 1})
                if (const i32 rest = skirt(P, bound, k, K, least); k >= -n && k <= m && rest > 0) {
                    a = std::min(a, twice * std::min(k, K) - rest);
                    b = std::max(b, twice * std::max(k, K) + rest);
                }
            lo = a;
            hi = b;
        };
        i32 due = 0;  // row of the next survey
        for (i32 r = 0; r <= last; ++r) {
            i32 st = std::max({0, r - n + 1, (r + kl + 1) >> 1}), en = std::min({m - 1, r, (r + kh) >> 1});
            i8 *const *const O = A[(r + 1) & 1], *const *const N = A[r & 1];
            if (!st) {
                O[1][-1] = edge(r);
                O[2][-1] = i8(-o1 - e1);
                O[4][-1] = i8(-o2 - e2);
            } else if (st - 1 < ps || st - 1 > pe) {
                O[1][st - 1] = O[2][st - 1] = i8(-o1 - e1);
                O[4][st - 1] = i8(-o2 - e2);
            }  // left the band: a cell reached by a gap that nobody will continue
            if (en == r) {
                O[0][r] = edge(r);
                O[3][r] = i8(-o1 - e1);
                O[5][r] = i8(-o2 - e2);
            } else if (en > pe) {
                O[0][en] = O[3][en] = i8(-o1 - e1);
                O[5][en] = i8(-o2 - e2);
            }
            if (from_.size() < used + size_t(en - st) + 1 + W)
                from_.resize(2 * from_.size() + size_t(en - st) + 1 + W);
            line_[size_t(r)] = {u32(used), st};
            i8* const D = from_.data() + used - st;
            const i8 *const q = q_.data() + PAD + (n - 1 - r), *const t = t_.data() + PAD;  // cell (text i, query r - i)
            for (i32 i = st; i <= en; i += W) {
                const V v1 = load(O[1] + i - 1), x1 = load(O[2] + i - 1), X1 = load(O[4] + i - 1),
                        u1 = load(O[0] + i), y1 = load(O[3] + i), Y1 = load(O[5] + i);
                V a = add(x1, v1), b = add(y1, u1), a2 = add(X1, v1), b2 = add(Y1, u1),
                  z = load(q + i) == load(t + i) ? HIT : MISS, d = Z;
                V c = a > z;
                d = c ? all(1) : d;
                z = c ? a : z;
                c = b > z;
                d = c ? all(2) : d;
                z = c ? b : z;
                c = a2 > z;
                d = c ? all(3) : d;
                z = c ? a2 : z;
                c = b2 > z;
                d = c ? all(4) : d;
                z = c ? b2 : z;
                store(N[0] + i, sub(z, v1));
                store(N[1] + i, sub(z, u1));
                const V z1 = sub(z, Q1), z2 = sub(z, Q2);
                a = sub(a, z1);
                b = sub(b, z1);
                a2 = sub(a2, z2);
                b2 = sub(b2, z2);
                c = a > Z;
                store(N[2] + i, sub(a & c, QE1));
                d |= c & all(8);
                c = b > Z;
                store(N[3] + i, sub(b & c, QE1));
                d |= c & all(16);
                c = a2 > Z;
                store(N[4] + i, sub(a2 & c, QE2));
                d |= c & all(32);
                c = b2 > Z;
                store(N[5] + i, sub(b2 & c, QE2));
                d |= c & all(64);
                store(D + i, d);
            }
            if (last > 3 * PERIOD) {
                first = !st        ? N[0][0] - i32(G(i64(r) + 1))
                        : st == ps ? first + N[1][st]
                                   : (listed ? high_[size_t(st - 1 - ps)] : first) + N[0][st];
                listed = false;
                if (!r) due = PERIOD;
                if (r >= due) {
                    survey(r, st, en, N[0], N[1]);
                    listed = true;
                    if (r > due) {
                        if (lo > hi) {
                            died_ = r;
                            return bound;
                        }
                        const i32 twice = 2 * least;
                        kl = std::max(kl, lo >= 0 ? lo / twice : -((-lo + twice - 1) / twice));
                        kh = std::min(kh, hi >= 0 ? (hi + twice - 1) / twice : -(-hi / twice));
                        if (kh - kl < 2) {
                            --kl;
                            ++kh;
                        }  // every row keeps a cell
                        lo = OFF;
                        hi = -OFF;
                        due = r + std::max(PERIOD, (kh - kl) / 8);
                    }
                }
            }
            used += size_t(en - st) + 1;
            ps = st;
            pe = en;
        }
        return trace(n, m, P, [&](i32 r, i32 i) { return u8(from_[line_[size_t(r)].at + size_t(i - line_[size_t(r)].st)]); });
    }
public:
    // The best path from the first corner to the end of the query, wherever in the text that is. It counts what is lost
    // against a query that matches throughout, 2 bits a base. Returns the loss, or `bound` if no path loses less.
    int open_end(const View& s, const Pen& P, int bound, Ops& out, i32& used) {
        const i32 n = s.n, m = s.m, U = P.unit;
        used = 0;
        if (n <= 0 || m <= 0 || bound <= 0) return bound;
        const Sheet::Use use{from_};
        i32 kh = 0, kl = 0;  // no path that loses less than `bound` gets further away from the first diagonal
        for (i32 g = 1 << 14; g; g >>= 1) {
            if (gap(P, kh + g) - (kh + g) < bound) kh += g;
            if (gap(P, kl + g) + (kl + g) < bound) kl += g;
        }
        kl = -std::min(kl, n) - 1;
        kh = std::min(kh, m) + 1;  // every row keeps a cell
        if ((i64(n) + std::min(m, n + kh)) * ((kh - kl) / 2 + 1) > MOST) return bound;
        tmp_.clear();
        unpack(s.q, s.qn, n, 16, true, q_);
        unpack(s.t, s.tn, m, 32, false, t_);
#if defined(__x86_64__) && defined(__GNUC__) && !defined(STADIA_PORTABLE)
        if (wide_vectors) {
            if (kh - kl <= 2 * 64 - 2) return narrow_open512<1>(n, m, P, kl, kh, bound, out, used);
            if (kh - kl <= 4 * 64 - 2) return narrow_open512<2>(n, m, P, kl, kh, bound, out, used);
            return P.o2 / U <= 100 ? open_end512<true>(n, m, P, kl, kh, bound, out, used) : open_end512<false>(n, m, P, kl, kh, bound, out, used);
        }
#endif
        const size_t R = (size_t(m) + 2 * W + 95) & ~size_t(63);
        row_.resize(12 * R);
        const i32 last = std::min(n + m - 2, 2 * n - 2 + kh);
        line_.resize(size_t(last) + 1);
        const bool two = P.o2 / U <= 100;
        const int o1 = P.o1 / U, e1 = (P.e1 - 1) / U, o2 = two ? P.o2 / U : o1, e2 = two ? (P.e2 - 1) / U : e1;
        i8* A[2][6];
        for (int a = 0; a < 2; ++a)
            for (int c = 0; c < 6; ++c) A[a][c] = row_.data() + size_t(6 * a + c) * R + W;
        const auto G = [&](i64 g) { return g ? std::min(o1 + e1 * g, o2 + e2 * g) : 0; };
        const auto edge = [&](i32 k) { return i8(G(k) - G(k + 1)); };
        const V HIT = all(2 / U), MISS = all((2 - P.x) / U), Q1 = all(o1), QE1 = all(o1 + e1), Q2 = all(o2), QE2 = all(o2 + e2), Z = V{};
        const i32 least = two ? std::min(P.e1, P.e2) : P.e1;
        size_t used_ = 0;
        i32 ps = 0, pe = -1, first = 0, best = bound, end = -1, due = PERIOD, lo = 1 << 30, hi = -(1 << 30);
        bool listed = false;
        for (i32 r = 0; r <= last; ++r) {
            i32 st = std::max({0, r - n + 1, (r + kl + 1) >> 1}), en = std::min({m - 1, r, (r + kh) >> 1});
            if (st > en) break;
            i8 *const *const O = A[(r + 1) & 1], *const *const N = A[r & 1];
            if (!st) {
                O[1][-1] = edge(r);
                O[2][-1] = i8(-o1 - e1);
                O[4][-1] = i8(-o2 - e2);
            } else if (st - 1 < ps || st - 1 > pe) {
                O[1][st - 1] = O[2][st - 1] = i8(-o1 - e1);
                O[4][st - 1] = i8(-o2 - e2);
            }
            if (en == r) {
                O[0][r] = edge(r);
                O[3][r] = i8(-o1 - e1);
                O[5][r] = i8(-o2 - e2);
            } else if (en > pe) {
                O[0][en] = O[3][en] = i8(-o1 - e1);
                O[5][en] = i8(-o2 - e2);
            }
            if (from_.size() < used_ + size_t(en - st) + 1 + W) from_.resize(2 * from_.size() + size_t(en - st) + 1 + W);
            line_[size_t(r)] = {u32(used_), st};
            i8* const D = from_.data() + used_ - st;
            const i8 *const q = q_.data() + PAD + (n - 1 - r), *const t = t_.data() + PAD;
            for (i32 i = st; i <= en; i += W) {
                const V v1 = load(O[1] + i - 1), x1 = load(O[2] + i - 1), X1 = load(O[4] + i - 1), u1 = load(O[0] + i), y1 = load(O[3] + i), Y1 = load(O[5] + i);
                V a = add(x1, v1), b = add(y1, u1), a2 = add(X1, v1), b2 = add(Y1, u1), z = load(q + i) == load(t + i) ? HIT : MISS, d = Z;
                V c = a > z;
                d = c ? all(1) : d;
                z = c ? a : z;
                c = b > z;
                d = c ? all(2) : d;
                z = c ? b : z;
                c = a2 > z;
                d = c ? all(3) : d;
                z = c ? a2 : z;
                c = b2 > z;
                d = c ? all(4) : d;
                z = c ? b2 : z;
                store(N[0] + i, sub(z, v1));
                store(N[1] + i, sub(z, u1));
                const V z1 = sub(z, Q1), z2 = sub(z, Q2);
                a = sub(a, z1);
                b = sub(b, z1);
                a2 = sub(a2, z2);
                b2 = sub(b2, z2);
                c = a > Z;
                store(N[2] + i, sub(a & c, QE1));
                d |= c & all(8);
                c = b > Z;
                store(N[3] + i, sub(b & c, QE1));
                d |= c & all(16);
                c = a2 > Z;
                store(N[4] + i, sub(a2 & c, QE2));
                d |= c & all(32);
                c = b2 > Z;
                store(N[5] + i, sub(b2 & c, QE2));
                d |= c & all(64);
                store(D + i, d);
            }
            // score of the first cell of the row; from the row of the query's end on, that is the end
            first = !st        ? N[0][0] - i32(G(i64(r) + 1))
                    : st == ps ? first + N[1][st]
                               : (listed ? high_[size_t(st - 1 - ps)] : first) + N[0][st];
            listed = false;
            if (r - st == n - 1 && 2 * n - U * first < best) {
                best = 2 * n - U * first;
                end = st;
            }
            if (r >= due) {  // the band shrinks to what can still lose less than the best end
                const i32 c = en - st + 1;
                if (high_.size() < size_t(c)) high_.resize(size_t(c));
                i32 at = first;
                for (i32 k = 0; k < c; ++k) {
                    if (k) at += N[0][st + k] - N[1][st + k - 1];
                    high_[size_t(k)] = at;
                    const i32 i = st + k, left = best - (2 * (r - i + 1) - U * at);
                    if (left <= 0) continue;
                    lo = std::min(lo, 2 * i - r - left / (least + 1) - 1);
                    hi = std::max(hi, least > 1 ? 2 * i - r + left / (least - 1) + 1 : m);
                }
                for (const i32 k : {-r - 1, r + 1})
                    if (const i32 left = skirt(P, best, k, k, least) + k; k >= -n && k <= m && left > 0) {
                        lo = std::min(lo, k - left / (least + 1) - 1);
                        hi = std::max(hi, least > 1 ? k + left / (least - 1) + 1 : m);
                    }
                listed = true;
                if (r > due) {  // a match leaps over a row: two of them see every path
                    if (lo > hi) break;
                    kl = std::max(kl, lo);
                    kh = std::min(kh, hi);
                    if (kh - kl < 2) --kl, ++kh;
                    lo = 1 << 30;
                    hi = -(1 << 30);
                    due = r + std::max(PERIOD, (kh - kl) / 8);
                }
            }
            used_ += size_t(en - st) + 1;
            ps = st;
            pe = en;
        }
        if (end < 0) return bound;
        trace(n, end + 1, P, [&](i32 r, i32 i) { return u8(from_[line_[size_t(r)].at + size_t(i - line_[size_t(r)].st)]); });
        give(out);
        used = end + 1;
        return best;
    }

private:
#if defined(__x86_64__) && defined(__GNUC__) && !defined(STADIA_PORTABLE)
    template <int N>
    __attribute__((target("avx512f,avx512bw,avx512vl")))
    int narrow_open512(i32 n, i32 m, const Pen& P, i32 kl, i32 kh, int bound, Ops& out, i32& used) {
        constexpr int W8 = 64;
        const int U = P.unit;
        const bool two = P.o2 / U <= 100;
        const int o1 = P.o1 / U, e1 = (P.e1 - 1) / U, o2 = two ? P.o2 / U : o1, e2 = two ? (P.e2 - 1) / U : e1;
        const i32 least = two ? std::min(P.e1, P.e2) : P.e1;
        const auto G = [&](i64 g) { return g ? std::min(o1 + e1 * g, o2 + e2 * g) : 0; };
        const __m512i HIT = _mm512_set1_epi8(i8(2 / U)), MISS = _mm512_set1_epi8(i8((2 - P.x) / U)),
                      Q1 = _mm512_set1_epi8(i8(o1)), QE1 = _mm512_set1_epi8(i8(o1 + e1)),
                      Q2 = _mm512_set1_epi8(i8(o2)), QE2 = _mm512_set1_epi8(i8(o2 + e2)),
                      Z = _mm512_setzero_si512(), S1 = _mm512_sub_epi8(Z, QE1), S2 = _mm512_sub_epi8(Z, QE2),
                      C1 = _mm512_set1_epi8(1), C2 = _mm512_set1_epi8(2), C3 = _mm512_set1_epi8(3), C4 = _mm512_set1_epi8(4),
                      F1 = _mm512_set1_epi8(8), F2 = _mm512_set1_epi8(16), F3 = _mm512_set1_epi8(32), F4 = _mm512_set1_epi8(64);
        const i32 last = std::min(n + m - 2, 2 * n - 2 + kh);
        if (from_.size() < size_t(last + 1) * size_t(N * W8)) from_.resize(2 * size_t(last + 1) * size_t(N * W8));
        i8* D = from_.data();
        const i8 *const q = q_.data() + PAD, *const t = t_.data() + PAD;
        __m512i u[N], v[N], x[N], y[N], X[N], Y[N];
        for (int k = 0; k < N; ++k) {
            u[k] = v[k] = x[k] = y[k] = S1;
            X[k] = Y[k] = S2;
        }
        i32 first = 0, prev_ist = -1, best = bound, end = -1, due = PERIOD;
        bool alive_pair = false;
        for (i32 r = 0; r <= last; ++r, D += N * W8) {
            const i32 a = r + kl + 1, base = a >> 1;
            const i32 i_st = std::max({0, r - n + 1, base}), i_en = std::min({m - 1, r, (r + kh) >> 1, base + N * W8 - 1});
            if (i_st > i_en) break;
            if (a & 1) {
                for (int k = N; k--;) {
                    v[k] = up512(v[k], k ? v[k - 1] : S1);
                    x[k] = up512(x[k], k ? x[k - 1] : S1);
                    X[k] = up512(X[k], k ? X[k - 1] : S2);
                }
            } else {
                for (int k = 0; k < N; ++k) {
                    u[k] = down512(u[k], k + 1 < N ? u[k + 1] : S1);
                    y[k] = down512(y[k], k + 1 < N ? y[k + 1] : S1);
                    Y[k] = down512(Y[k], k + 1 < N ? Y[k + 1] : S2);
                }
            }
            const i32 l0 = -base, l1 = r - base;
            if ((l0 >= 0 && l0 < N * W8) || (l1 >= 0 && l1 < N * W8)) {
                const __m512i edge = _mm512_set1_epi8(i8(G(r) - G(i64(r) + 1)));
                if (l0 >= 0 && l0 < N * W8) {
                    const __mmask64 m0 = 1ULL << (l0 & 63);
                    const int k = l0 / W8;
                    v[k] = _mm512_mask_mov_epi8(v[k], m0, edge);
                    x[k] = _mm512_mask_mov_epi8(x[k], m0, S1);
                    X[k] = _mm512_mask_mov_epi8(X[k], m0, S2);
                }
                if (l1 >= 0 && l1 < N * W8) {
                    const __mmask64 m1 = 1ULL << (l1 & 63);
                    const int k = l1 / W8;
                    u[k] = _mm512_mask_mov_epi8(u[k], m1, edge);
                    y[k] = _mm512_mask_mov_epi8(y[k], m1, S1);
                    Y[k] = _mm512_mask_mov_epi8(Y[k], m1, S2);
                }
            }
            const i8 *const qq = q + (n - 1 - r) + base, *const tt = t + base;
            for (int k = 0; k < N; ++k) {
                const __mmask64 eq = _mm512_cmpeq_epi8_mask(_mm512_loadu_si512(qq + k * W8), _mm512_loadu_si512(tt + k * W8));
                const __m512i z0 = _mm512_mask_blend_epi8(eq, MISS, HIT);
                __m512i a1 = _mm512_add_epi8(x[k], v[k]), b1 = _mm512_add_epi8(y[k], u[k]),
                        a2 = _mm512_add_epi8(X[k], v[k]), b2 = _mm512_add_epi8(Y[k], u[k]);
                const __m512i z = _mm512_max_epi8(_mm512_max_epi8(_mm512_max_epi8(z0, a1), _mm512_max_epi8(b1, a2)), b2);
                const __m512i ou = u[k], z1 = _mm512_sub_epi8(z, Q1), z2 = _mm512_sub_epi8(z, Q2);
                __m512i d = _mm512_mask_blend_epi8(_mm512_cmpeq_epi8_mask(z, a2), C4, C3);
                d = _mm512_mask_blend_epi8(_mm512_cmpeq_epi8_mask(z, b1), d, C2);
                d = _mm512_mask_blend_epi8(_mm512_cmpeq_epi8_mask(z, a1), d, C1);
                d = _mm512_mask_blend_epi8(_mm512_cmpeq_epi8_mask(z, z0), d, Z);
                u[k] = _mm512_sub_epi8(z, v[k]);
                v[k] = _mm512_sub_epi8(z, ou);
                a1 = _mm512_max_epi8(_mm512_sub_epi8(a1, z1), Z);
                b1 = _mm512_max_epi8(_mm512_sub_epi8(b1, z1), Z);
                a2 = _mm512_max_epi8(_mm512_sub_epi8(a2, z2), Z);
                b2 = _mm512_max_epi8(_mm512_sub_epi8(b2, z2), Z);
                d = _mm512_mask_add_epi8(d, _mm512_cmpgt_epi8_mask(a1, Z), d, F1);
                d = _mm512_mask_add_epi8(d, _mm512_cmpgt_epi8_mask(b1, Z), d, F2);
                d = _mm512_mask_add_epi8(d, _mm512_cmpgt_epi8_mask(a2, Z), d, F3);
                d = _mm512_mask_add_epi8(d, _mm512_cmpgt_epi8_mask(b2, Z), d, F4);
                x[k] = _mm512_sub_epi8(a1, QE1);
                y[k] = _mm512_sub_epi8(b1, QE1);
                X[k] = _mm512_sub_epi8(a2, QE2);
                Y[k] = _mm512_sub_epi8(b2, QE2);
                _mm512_storeu_si512(D + k * W8, d);
            }
            const i32 l_st = i_st - base, l_en = i_en - base;
            alignas(64) i8 uu[N * W8], vv[N * W8];
            if (r < due) {
                const int kb = l_st / W8;
                _mm512_store_si512(uu + kb * W8, u[kb]);
                if (i_st == 0) first = uu[l_st] - i32(G(i64(r) + 1));
                else if (i_st == prev_ist) {
                    _mm512_store_si512(vv + kb * W8, v[kb]);
                    first += vv[l_st];
                } else {
                    first += uu[l_st];
                }
                if (r - i_st == n - 1 && 2 * n - U * first < best) {
                    best = 2 * n - U * first;
                    end = i_st;
                }
            } else {
                for (int k = 0; k < N; ++k) {
                    _mm512_store_si512(uu + k * W8, u[k]);
                    _mm512_store_si512(vv + k * W8, v[k]);
                }
                first = i_st == 0 ? (uu[l_st] - i32(G(i64(r) + 1)))
                      : i_st == prev_ist ? (first + vv[l_st])
                      : (first + uu[l_st]);
                if (r - i_st == n - 1 && 2 * n - U * first < best) {
                    best = 2 * n - U * first;
                    end = i_st;
                }
                if (r == due) alive_pair = false;
                for (const i32 k : {-r - 1, r + 1})
                    if (const i32 left = skirt(P, best, k, k, least) + k; k >= -n && k <= m && left > 0 && k - left / (least + 1) - 1 <= kh) alive_pair = true;
                i32 at = first;
                for (i32 l = l_st; l <= l_en && !alive_pair; ++l) {
                    const i32 i_col = base + l, left = best - (2 * (r - i_col + 1) - U * at);
                    if (left > 0) {
                        // and the last base of the read has to be within reach from here
                        const i32 lo_k = 2 * i_col - r - left / (least + 1) - 1;
                        if (lo_k <= kh) {
                            alive_pair = true;
                            break;
                        }
                    }
                    if (l < l_en) at += uu[l + 1] - vv[l];
                }
                if (r > due) {
                    if (!alive_pair) break;
                    due = r + PERIOD;
                }
            }
            prev_ist = i_st;
        }
        if (end < 0) return bound;
        const i8* const all_ = from_.data();
        trace(n, end + 1, P, [&](i32 r, i32 i) { return u8(all_[size_t(r) * size_t(N * W8) + size_t(i - ((r + kl + 1) >> 1))]); });
        give(out);
        used = end + 1;
        return best;
    }
#endif
    // The path from its end to its start; at(r, i): what has been noted for text base i in row r. Returns its penalty.
    template <class At>
    int trace(i32 n, i32 m, const Pen& P, At at) {
        const i8 *const q = q_.data() + PAD, *const t = t_.data() + PAD;
        i32 i = m - 1, j = n - 1;
        int st = 0, cost = 0, run = 0;
        char what = 'M';
        auto one = [&](char c) {
            if (c != what) {
                flush(what, run, P, cost);
                what = c;
                run = 0;
            }
            ++run;
        };
        while (i >= 0 && j >= 0) {
            const u8 f = at(i + j, i);
            if (st && !(f >> (st + 2) & 1)) st = 0;
            if (!st) st = f & 7;
            if (!st) {
                one('M');
                cost += q[n - 1 - j] == t[i] ? 0 : P.x;
                --i;
                --j;
            } else if (st & 1) {
                one('D');
                --i;
            } else {
                one('I');
                --j;
            }
        }
        while (i >= 0) {
            one('D');
            --i;
        }
        while (j >= 0) {
            one('I');
            --j;
        }
        flush(what, run, P, cost);
        died_ = n + m - 2;
        return cost;
    }
    void flush(char c, int run, const Pen& P, int& cost) {
        if (!run) return;
        push(tmp_, c, run);
        if (c != 'M') cost += gap(P, run);
    }
};

// Open-ended extension on anti-diagonals: the best path from a corner to the end of the query, or to any point at the
// price of `clip` bits. Scores as in Grid, as 16-bit numbers, gaps of the first kind only: nothing on the far side
// vouches for a long one. The band is what is still alive: a cell at its edge is given up when it is `drop` bits
// behind the best one or can no longer lead to anything better than what is known.
class Reach {
    static constexpr int W = 16;
    static constexpr i32 NIL = -16000;
    typedef i16 V __attribute__((vector_size(2 * W)));
    typedef i8 B __attribute__((vector_size(W)));
    typedef i16 H8 __attribute__((vector_size(W)));
    static V load(const i16* p) {
        V v;
        std::memcpy(&v, p, sizeof v);
        return v;
    }
    static void store(i16* p, V v) { std::memcpy(p, &v, sizeof v); }
    static V all(int x) { return V{} + i16(x); }
    template <int K>
    static H8 swap(H8 a) {  // lane i takes lane i ^ K
#ifdef __clang__
        return __builtin_shufflevector(a, a, 0 ^ K, 1 ^ K, 2 ^ K, 3 ^ K, 4 ^ K, 5 ^ K, 6 ^ K, 7 ^ K);
#else
        return __builtin_shuffle(a, H8{0 ^ K, 1 ^ K, 2 ^ K, 3 ^ K, 4 ^ K, 5 ^ K, 6 ^ K, 7 ^ K});
#endif
    }
    static i32 top_of(V v) {
        H8 a, b;
        std::memcpy(&a, &v, W);
        std::memcpy(&b, reinterpret_cast<const char*>(&v) + W, W);
        a = a > b ? a : b;
        b = swap<4>(a);
        a = a > b ? a : b;
        b = swap<2>(a);
        a = a > b ? a : b;
        return std::max(a[0], a[1]);
    }
    std::vector<i16> row_, q_, t_;
    Sheet from_;
    struct Line {
        u32 at;
        i32 lo;
    };
    std::vector<Line> line_;
    Ops tmp_;

public:
    void slim() {
        give_back(row_, q_, t_, line_, near_q_, near_t_);
    }
    struct Ext {
        i64 score = 0;
        i32 v = 0, h = 0;
        bool end = false;
    };                                 // v, h: bases of the query and of the text; end: all of the query
    static constexpr i32 MOST = 7900;  // bases of the query, so that no score leaves its 16 bits
    // Only results better than `floor` are of interest.
    Ext extend(const View& s, const Pen& P, int clip, int drop, i64 floor, Ops& out) {
        const Sheet::Use use{from_};
        i32 skip = 0;  // what matches from the start on belongs to every best path
        for (const i32 L = std::min(s.n, s.m); skip < L;) {
            u64 x = get32(s.q, skip) ^ get32(s.t, skip);
            if (s.qn) x |= get32(s.qn, skip);
            if (s.tn) x |= get32(s.tn, skip);
            const i32 r = x ? std::countr_zero(x) >> 1 : 32;
            skip = std::min(L, skip + r);
            if (r < 32) break;
        }
        const i32 n = s.n - skip, m = s.m - skip;
        Pt top{0, 0, 0}, end{n ? -(1 << 29) : 0, 0, 0};
        const i32 base = 2 * skip, least = i32(std::max<i64>(floor - base, -(1 << 29)));
        if (!narrow(s, skip, n, m, P, clip, drop, least, top, end)) wide(s, skip, n, m, P, clip, drop, least, top, end);
        const bool all_ = end.s >= top.s - clip;
        const Pt z = all_ ? end : top;
        const Ext x{i64(base) + z.s, skip + z.r - z.j, skip + z.j, all_};
        if ((all_ ? z.s : z.s - clip) <= least) return x;
        tmp_.clear();
        i32 i = z.r - z.j, j = z.j;
        int st = 0;
        while (i > 0 || j > 0) {
            const Line& l = line_[size_t(i + j)];
            const i8 f = from_[l.at + size_t(j - l.lo)];
            if (!st) st = f & 3;
            if (!st) {
                push(tmp_, 'M', 1);
                --i;
                --j;
            } else if (st == 1) {
                push(tmp_, 'I', 1);
                --i;
                if (!(f & 4)) st = 0;
            } else {
                push(tmp_, 'D', 1);
                --j;
                if (!(f & 8)) st = 0;
            }
        }
        push(out, 'M', skip);
        for (size_t k = tmp_.size(); k--;) push(out, tmp_[k].c, tmp_[k].n);
        return x;
    }

private:
    struct Pt {
        i32 s, r, j;
    };
    // Rarely more than 32 or 64 cells of a row are alive: then the last two rows stay in registers, and scores are counted from
    // a little below the best one, in 8 bits. The window follows what is alive. False if a row does not fit.
    static constexpr int L = 32;
    typedef i8 C __attribute__((vector_size(L)));
    static C get(const i8* p) {
        C v;
        std::memcpy(&v, p, L);
        return v;
    }
    static C every(int x) { return C{} + i8(x); }
    static C larger(C a, C b) { return a > b ? a : b; }
    static C plus(C a, C b) {  // stays within its 8 bits
#ifdef __AVX2__
        return C(_mm256_adds_epi8(__m256i(a), __m256i(b)));
#else
        C r;
        for (int i = 0; i < L; ++i) r[i] = i8(std::clamp(int(a[i]) + b[i], -128, 127));
        return r;
#endif
    }
    static C up(C v, C below) {  // each lane takes the one before it
#ifdef __AVX2__
        const __m256i a = __m256i(v), b = __m256i(below);
        return C(_mm256_alignr_epi8(a, _mm256_permute2x128_si256(b, a, 0x21), 15));
#else
        C r;
        r[0] = below[L - 1];
        for (int i = 1; i < L; ++i) r[i] = v[i - 1];
        return r;
#endif
    }
    static C down(C v, C above) {  // each lane takes the one behind it
#ifdef __AVX2__
        const __m256i a = __m256i(v), b = __m256i(above);
        return C(_mm256_alignr_epi8(_mm256_permute2x128_si256(a, b, 0x21), a, 1));
#else
        C r;
        r[L - 1] = above[0];
        for (int i = 0; i + 1 < L; ++i) r[i] = v[i + 1];
        return r;
#endif
    }
    static u32 bits(C v) {
#ifdef __AVX2__
        return u32(_mm256_movemask_epi8(__m256i(v)));
#else
        u32 m = 0;
        for (int i = 0; i < L; ++i) m |= u32(v[i] < 0) << i;
        return m;
#endif
    }
    std::vector<i8> near_q_, near_t_;
    // One byte per base, 32 at a time; the query backwards.
    [[gnu::noinline]] static void lay(const u64* s, const u64* gone, i32 from, i32 n, i32 to, i32& done, i8* out, bool back) {
        const u64 none = back ? 16 : 32;
        for (; done < std::min(n, to); done += 32) {
            const u64 x = get32(s, from + done), y = gone ? get32(gone, from + done) : 0;
            for (int k = 0; k < 4; ++k) {
                u64 z;
#ifdef __BMI2__
                z = _pdep_u64(x >> (16 * k), 0x0303030303030303ULL) | _pdep_u64(y >> (16 * k) & 0x5555, 0x0303030303030303ULL) * none;
#else
                z = 0;
                for (int b = 0; b < 8; ++b) z |= ((x >> (16 * k + 2 * b) & 3) | (y >> (16 * k + 2 * b) & 1) * none) << (8 * b);
#endif
                if (back) z = __builtin_bswap64(z);
                std::memcpy(back ? out + n - 8 - done - 8 * k : out + done + 8 * k, &z, 8);
            }
        }
    }
    struct Fixed {  // constants of the rows, kept in memory: the registers are for what changes
        alignas(L) i8 from[6 * L], behind[2 * L], before[2 * L], one[4][L], none[L], step[L], hit[L], miss[L], open[L], more[L];
        void set(const Pen& P) {
            for (int i = 0; i < 6 * L; ++i) from[i] = i < 2 * L ? 0 : -1;  // from + 2 L - k: the lanes from k on
            for (int i = 0; i < 2 * L; ++i) {
                behind[i] = i8(2 * (2 * L - 1 - i));
                before[i] = i8(2 * i);
            }
            for (int i = 0; i < L; ++i) {
                for (int k = 0; k < 4; ++k) one[k][i] = i8(1 << k);
                none[i] = -128;
                step[i] = -STEP;
                hit[i] = 2;
                miss[i] = i8(2 - P.x);
                open[i] = i8(-(P.o1 + P.e1 - 1));
                more[i] = i8(-(P.e1 - 1));
            }
        }
    };
    static constexpr int HIGH = 100, STEP = 40;
    static constexpr i32 OFF = 1 << 28;
    Fixed fixed_;
    Pen fixed_for_{};
    struct Run {
        const View& s;
        const i32 skip, n, m, clip, drop;
        Pt &top, &end;
        i32 fin, r = 1, side = -15, off = -HIGH;     // row r begins with text base r / 2 + side; score = lane + off
        i32 lo = 0, hi = 0, lo2 = OFF, hi2 = -OFF;  // alive in the last row and in the one before, from which matches come
        i32 qe = 0, te = 0;                         // how far both sequences have been unpacked
        size_t used = 0;
    };
    template <int N>
    struct Rows {
        C h1[N], h2[N], E[N], F[N];
    };
#if defined(__x86_64__) && defined(__GNUC__) && defined(__AVX2__) && !defined(STADIA_PORTABLE)
    __attribute__((target("avx512f,avx512bw,avx512vl")))
    bool rows512_1(Run& z, Rows<1>& state) {
        constexpr int ALL = L;
        const i8 *const q = near_q_.data() + 3 * L, *const t = near_t_.data() + 3 * L;
        const i32 n = z.n, m = z.m, clip = z.clip, drop = z.drop;
        const auto fit = [](i64 x) { return i8(std::clamp<i64>(x, -128, 127)); };
        const __m256i NONE = _mm256_set1_epi8(-128);
        const __m256i v_more = _mm256_set1_epi8(fixed_.more[0]), v_open = _mm256_set1_epi8(fixed_.open[0]);
        const __m256i v_hit = _mm256_set1_epi8(2), v_miss = _mm256_set1_epi8(fixed_.miss[0]);
        const __m256i v_step = _mm256_set1_epi8(-STEP);
        const __m256i v_beh = _mm256_load_si256(reinterpret_cast<const __m256i*>(fixed_.behind));
        const __m256i v_bef = _mm256_load_si256(reinterpret_cast<const __m256i*>(fixed_.before));
        const __m256i v_o0 = _mm256_set1_epi8(1), v_o1 = _mm256_set1_epi8(2), v_o2 = _mm256_set1_epi8(4), v_o3 = _mm256_set1_epi8(8);
        __m256i h1 = __m256i(state.h1[0]), h2 = __m256i(state.h2[0]), E = __m256i(state.E[0]), F = __m256i(state.F[0]);
        auto rise1 = [&](__m256i v) __attribute__((target("avx512f,avx512bw,avx512vl"))) { return _mm256_alignr_epi8(v, _mm256_permute2x128_si256(NONE, v, 0x21), 15); };
        auto sink1 = [&](__m256i v) __attribute__((target("avx512f,avx512bw,avx512vl"))) { return _mm256_alignr_epi8(_mm256_permute2x128_si256(v, NONE, 0x21), v, 1); };
        i32 lo = z.lo, hi = z.hi, lo2 = z.lo2, hi2 = z.hi2, side = z.side, off = z.off, best = z.top.s, fin = z.fin, room = 0;
        i8* D = nullptr;
        Line* line = nullptr;
        size_t used = z.used;
        i32 a = std::max(std::min(lo, lo2 + 1), z.r - n), b = std::min({std::max(hi, hi2) + 1, m, z.r});
        __m256i vb = _mm256_set1_epi8(i8(best - off)), vb1 = _mm256_set1_epi8(i8(best - off + 1)), low = _mm256_set1_epi8(i8(best - drop - off));
        i32 top_r = -1, top_j = 0;
        const i32 rmax = n + m;
        for (i32 r = z.r; r <= rmax; ++r) {
            if (a > b) break;
            if (b - a >= ALL) [[unlikely]] {
                state.h1[0] = C(h1); state.h2[0] = C(h2); state.E[0] = C(E); state.F[0] = C(F);
                z.r = r; z.lo = lo; z.hi = hi; z.lo2 = lo2; z.hi2 = hi2;
                z.side = side; z.off = off; z.fin = fin; z.used = used;
                if (top_r >= 0) z.top = {best, top_r, top_j};
                return false;
            }
            i32 first = (r >> 1) + side;
            if (a < first || b >= first + ALL) [[unlikely]] {
                for (; a < first; --side, --first) { h1 = rise1(h1); h2 = rise1(h2); E = rise1(E); F = rise1(F); }
                for (; b >= first + ALL; ++side, ++first) { h1 = sink1(h1); h2 = sink1(h2); E = sink1(E); F = sink1(F); }
            }
            if (r >= room) [[unlikely]] {
                room = r + 64;
                lay(z.s.q, z.s.qn, z.skip, n, room + 64, z.qe, near_q_.data() + 3 * L, true);
                lay(z.s.t, z.s.tn, z.skip, m, room + 64, z.te, near_t_.data() + 3 * L, false);
                if (from_.size() < used + 64 * ALL) from_.resize(2 * (used + 64 * ALL));
                if (line_.size() < size_t(room)) line_.resize(2 * size_t(room));
                D = from_.data(); line = line_.data();
            }
            line[r] = {u32(used), first};
            __m256i over = h1, left = h1;
            if (r & 1) { left = rise1(left); F = rise1(F); }
            else { over = sink1(over); E = sink1(E); }
            const __m256i e0 = _mm256_adds_epi8(E, v_more), e1 = _mm256_adds_epi8(over, v_open);
            const __m256i f0 = _mm256_adds_epi8(F, v_more), f1 = _mm256_adds_epi8(left, v_open);
            const __m256i ie = _mm256_max_epi8(e0, e1), iff = _mm256_max_epi8(f0, f1);
            const __mmask32 eq_m = _mm256_cmpeq_epi8_mask(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(q + (n - r) + first)),
                                                          _mm256_loadu_si256(reinterpret_cast<const __m256i*>(t - 1 + first)));
            const __m256i z0 = _mm256_adds_epi8(h2, _mm256_mask_blend_epi8(eq_m, v_miss, v_hit));
            const __m256i z1 = _mm256_max_epi8(z0, iff), z2 = _mm256_max_epi8(z1, ie);
            __m256i d = _mm256_maskz_mov_epi8(_mm256_cmpgt_epi8_mask(iff, z0), v_o1);
            d = _mm256_mask_mov_epi8(d, _mm256_cmpgt_epi8_mask(ie, z1), v_o0);
            d = _mm256_mask_add_epi8(d, _mm256_cmpgt_epi8_mask(e0, e1), d, v_o2);
            d = _mm256_mask_add_epi8(d, _mm256_cmpgt_epi8_mask(f0, f1), d, v_o3);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(D + used), d);
            used += ALL;
            const u32 in_m = (~0U << (a - first)) & (~0U >> (31 - (b - first)));
            h2 = h1;
            h1 = _mm256_mask_blend_epi8(in_m, NONE, z2);
            E = _mm256_mask_blend_epi8(in_m, NONE, ie);
            F = _mm256_mask_blend_epi8(in_m, NONE, iff);
            const u32 more = u32(_mm256_mask_cmpgt_epi8_mask(in_m, h1, vb));
            if (more) {
                const u32 more2 = u32(_mm256_mask_cmpgt_epi8_mask(in_m, h1, vb1));
                const int inc = more2 ? 2 : 1;
                best += inc;
                top_r = r; top_j = first + std::countr_zero(more2 ? more2 : more);
                fin = std::max(fin, best - clip);
                const __m256i vi = _mm256_set1_epi8(i8(inc));
                vb = _mm256_add_epi8(vb, vi); vb1 = _mm256_add_epi8(vb1, vi); low = _mm256_add_epi8(low, vi);
            }
            if (r - n == a) [[unlikely]] {
                alignas(32) i8 v[ALL];
                _mm256_store_si256(reinterpret_cast<__m256i*>(v), h1);
                if (const i32 x = v[a - first]; x > -128 && x + off > z.end.s) z.end = {x + off, r, a};
                fin = std::max(fin, z.end.s);
                if (z.end.s >= 2 * n) break;
            }
            const __m256i ahead = _mm256_set1_epi8(fit(i64(fin) - off - 2 * i64(n - r + first) - 2 * (2 * L - 1)));
            const __m256i after = _mm256_set1_epi8(fit(i64(fin) - off - 2 * i64(m - first)));
            const __m256i need = _mm256_max_epi8(low, _mm256_max_epi8(_mm256_adds_epi8(ahead, v_beh), _mm256_adds_epi8(after, v_bef)));
            const u32 live = u32(_mm256_mask_cmpge_epi8_mask(in_m, h1, need));
            lo2 = lo; hi2 = hi;
            lo = live ? first + std::countr_zero(live) : OFF;
            hi = live ? first + 31 - std::countl_zero(live) : -OFF;
            a = std::max(std::min(lo, lo2 + 1), r + 1 - n);
            b = std::min({std::max(hi, hi2) + 1, m, r + 1});
            if (best - off > HIGH + 10) [[unlikely]] {
                h1 = _mm256_adds_epi8(h1, v_step); h2 = _mm256_adds_epi8(h2, v_step);
                E = _mm256_adds_epi8(E, v_step); F = _mm256_adds_epi8(F, v_step);
                vb = _mm256_add_epi8(vb, v_step); vb1 = _mm256_add_epi8(vb1, v_step); low = _mm256_add_epi8(low, v_step);
                off += STEP;
            }
        }
        if (top_r >= 0) z.top = {best, top_r, top_j};
        return true;
    }
    __attribute__((target("avx512f,avx512bw,avx512vl")))
    bool rows512_2(Run& z, const Rows<2>& state) {
        const Fixed& K = fixed_;
        constexpr int ALL = 2 * L;
        const i8 *const q = near_q_.data() + 3 * L, *const t = near_t_.data() + 3 * L;
        const i32 n = z.n, m = z.m;
        const auto fit = [](i64 x) __attribute__((target("avx512f,avx512bw,avx512vl"))) { return int(std::clamp<i64>(x, -128, 127)); };
        const __m512i NONE = _mm512_set1_epi8(-128);
        const __m512i v_more = _mm512_set1_epi8(K.more[0]);
        const __m512i v_open = _mm512_set1_epi8(K.open[0]);
        const __m512i v_hit  = _mm512_set1_epi8(K.hit[0]);
        const __m512i v_miss = _mm512_set1_epi8(K.miss[0]);
        const __m512i v_step = _mm512_set1_epi8(K.step[0]);
        const __m512i v_beh  = _mm512_loadu_si512(K.behind);
        const __m512i v_bef  = _mm512_loadu_si512(K.before);
        const __m512i v_o0   = _mm512_set1_epi8(1), v_o1 = _mm512_set1_epi8(2), v_o2 = _mm512_set1_epi8(4), v_o3 = _mm512_set1_epi8(8);
        __m512i h1 = _mm512_loadu_si512(state.h1), h2 = _mm512_loadu_si512(state.h2),
                E  = _mm512_loadu_si512(state.E),  F  = _mm512_loadu_si512(state.F);
        auto rise2 = [&](__m512i v) __attribute__((target("avx512f,avx512bw,avx512vl"))) { return _mm512_alignr_epi8(v, _mm512_alignr_epi32(v, NONE, 12), 15); };
        auto sink2 = [&](__m512i v) __attribute__((target("avx512f,avx512bw,avx512vl"))) { return _mm512_alignr_epi8(_mm512_alignr_epi32(NONE, v, 4), v, 1); };
        i32 lo = z.lo, hi = z.hi, lo2 = z.lo2, hi2 = z.hi2, side = z.side, off = z.off, best = z.top.s, fin = z.fin, room = 0;
        i8* D = nullptr;
        Line* line = nullptr;
        size_t used = z.used;
        for (i32 r = z.r; r <= n + m; ++r) {
            const i32 a = std::max(std::min(lo, lo2 + 1), r - n), b = std::min({std::max(hi, hi2) + 1, m, r});
            if (a > b) break;
            if (b - a >= ALL) [[unlikely]] {
                z.r = r; z.lo = lo; z.hi = hi; z.lo2 = lo2; z.hi2 = hi2;
                z.side = side; z.off = off; z.fin = fin; z.used = used;
                return false;
            }
            i32 first = (r >> 1) + side;
            if (a < first || b >= first + ALL) [[unlikely]] {
                for (; a < first; --side, --first) { h1 = rise2(h1); h2 = rise2(h2); E = rise2(E); F = rise2(F); }
                for (; b >= first + ALL; ++side, ++first) { h1 = sink2(h1); h2 = sink2(h2); E = sink2(E); F = sink2(F); }
            }
            if (z.qe < r - a || z.te < b || r >= room) [[unlikely]] {
                lay(z.s.q, z.s.qn, z.skip, n, r - a + 32, z.qe, near_q_.data() + 3 * L, true);
                lay(z.s.t, z.s.tn, z.skip, m, b + 32, z.te, near_t_.data() + 3 * L, false);
                if (r >= room) {
                    room = r + 128;
                    if (from_.size() < used + 128 * ALL) from_.resize(2 * (used + 128 * ALL));
                    if (line_.size() < size_t(room)) line_.resize(2 * size_t(room));
                    D = from_.data(); line = line_.data();
                }
            }
            line[r] = {u32(used), first};
            __m512i over = h1, left = h1;
            if (r & 1) { left = rise2(left); F = rise2(F); }
            else { over = sink2(over); E = sink2(E); }
            const i8 *const qq = q + (n - r) + first, *const tt = t - 1 + first;
            const __m512i e0 = _mm512_adds_epi8(E, v_more), e1 = _mm512_adds_epi8(over, v_open);
            const __m512i f0 = _mm512_adds_epi8(F, v_more), f1 = _mm512_adds_epi8(left, v_open);
            const __m512i ie = _mm512_max_epi8(e0, e1), iff = _mm512_max_epi8(f0, f1);
            const __mmask64 eq_m = _mm512_cmpeq_epi8_mask(_mm512_loadu_si512(qq), _mm512_loadu_si512(tt));
            const __m512i z0 = _mm512_adds_epi8(h2, _mm512_mask_blend_epi8(eq_m, v_miss, v_hit));
            const __m512i z1 = _mm512_max_epi8(z0, iff), z2 = _mm512_max_epi8(z1, ie);
            __m512i d = _mm512_maskz_mov_epi8(_mm512_cmpgt_epi8_mask(iff, z0), v_o1);
            d = _mm512_mask_mov_epi8(d, _mm512_cmpgt_epi8_mask(ie, z1), v_o0);
            d = _mm512_or_si512(d, _mm512_maskz_mov_epi8(_mm512_cmpgt_epi8_mask(e0, e1), v_o2));
            d = _mm512_or_si512(d, _mm512_maskz_mov_epi8(_mm512_cmpgt_epi8_mask(f0, f1), v_o3));
            _mm512_storeu_si512(D + used, d);
            const u64 in_m = (~0ULL << (a - first)) & (~0ULL >> (63 - (b - first)));
            h2 = h1;
            h1 = _mm512_mask_blend_epi8(in_m, NONE, z2);
            E  = _mm512_mask_blend_epi8(in_m, NONE, ie);
            F  = _mm512_mask_blend_epi8(in_m, NONE, iff);
            const u64 more = u64(_mm512_cmpgt_epi8_mask(h1, _mm512_set1_epi8(i8(best - off))));
            used += ALL;
            if (more) {
                alignas(64) i8 v[ALL];
                _mm512_store_si512(v, h1);
                int most = -128, at = 0;
                for (u64 k = more; k; k &= k - 1)
                    if (const int x = std::countr_zero(k); v[x] > most) most = v[at = x];
                best = most + off;
                z.top = {best, r, first + at};
                fin = std::max(fin, best - z.clip);
            }
            if (r - n == a) [[unlikely]] {
                alignas(64) i8 v[ALL];
                _mm512_store_si512(v, h1);
                if (const i32 x = v[a - first]; x > -128 && x + off > z.end.s) z.end = {x + off, r, a};
                fin = std::max(fin, z.end.s);
                if (z.end.s >= 2 * n) break;
            }
            const __m512i low = _mm512_set1_epi8(i8(best - z.drop - off));
            const __m512i ahead = _mm512_set1_epi8(i8(fit(i64(fin) - off - 2 * i64(n - r + first) - 2 * (2 * L - 1))));
            const __m512i after = _mm512_set1_epi8(i8(fit(i64(fin) - off - 2 * i64(m - first))));
            const __m512i need = _mm512_max_epi8(low, _mm512_max_epi8(_mm512_adds_epi8(ahead, v_beh), _mm512_adds_epi8(after, v_bef)));
            const u64 live = u64(_mm512_cmpge_epi8_mask(h1, need)) & in_m;
            lo2 = lo; hi2 = hi;
            lo = live ? first + std::countr_zero(live) : OFF;
            hi = live ? first + 63 - std::countl_zero(live) : -OFF;
            if (best - off > HIGH + 10) {
                h1 = _mm512_adds_epi8(h1, v_step); h2 = _mm512_adds_epi8(h2, v_step);
                E = _mm512_adds_epi8(E, v_step); F = _mm512_adds_epi8(F, v_step);
                off += STEP;
            }
        }
        return true;
    }
#endif

    bool narrow(const View& s, i32 skip, i32 n, i32 m, const Pen& P, int clip, int drop, i32 least, Pt& top, Pt& end) {
        if (drop > 70 || P.o1 + P.e1 > 100 || P.x > 100) return false;
        if (!(fixed_for_ == P)) fixed_.set(fixed_for_ = P);
        constexpr size_t ROOM = 6 * L;
        if (near_q_.size() < size_t(n) + ROOM) near_q_.resize(size_t(n) + ROOM);
        if (near_t_.size() < size_t(m) + ROOM) near_t_.resize(size_t(m) + ROOM);
        Run z{s, skip, n, m, clip, drop, top, end, std::max({end.s, top.s - clip, least})};
        Rows<1> a;
        a.h1[0] = a.h2[0] = a.E[0] = a.F[0] = every(-128);
        a.h1[0][-z.side] = HIGH;
#if defined(__x86_64__) && defined(__GNUC__) && defined(__AVX2__) && !defined(STADIA_PORTABLE)
        if (wide_vectors) {
            if (rows512_1(z, a)) return true;
            Rows<2> b;
            const auto widen = [&](const C& from, C(&to)[2]) {
                i8 v[2 * L];
                std::memset(v, -128, sizeof v);
                std::memcpy(v + L / 2, &from, L);
                std::memcpy(to, v, sizeof v);
            };
            widen(a.h1[0], b.h1); widen(a.h2[0], b.h2); widen(a.E[0], b.E); widen(a.F[0], b.F);
            z.side -= L / 2;
            return rows512_2(z, b);
        }
#endif
        if (rows(z, a)) return true;
        Rows<2> b;  // more than 32 cells are alive: on with twice as many
        const auto widen = [&](const C& from, C(&to)[2]) {
            i8 v[2 * L];
            std::memset(v, -128, sizeof v);
            std::memcpy(v + L / 2, &from, L);
            std::memcpy(to, v, sizeof v);
        };
        widen(a.h1[0], b.h1);
        widen(a.h2[0], b.h2);
        widen(a.E[0], b.E);
        widen(a.F[0], b.F);
        z.side -= L / 2;
        return rows(z, b);
    }
    // Rows until nothing is alive or the end is reached; false, before anything has changed, at a row that is too wide.
    template <int N>
    bool rows(Run& z, Rows<N>& state) {
        const Fixed& K = fixed_;
        constexpr int ALL = N * L;
        const i8 *const q = near_q_.data() + 3 * L, *const t = near_t_.data() + 3 * L;
        const i32 n = z.n, m = z.m;
        const auto fit = [](i64 x) { return int(std::clamp<i64>(x, -128, 127)); };
        const C NONE = every(-128);
        C h1[N], h2[N], E[N], F[N];
        for (int k = 0; k < N; ++k) {
            h1[k] = state.h1[k];
            h2[k] = state.h2[k];
            E[k] = state.E[k];
            F[k] = state.F[k];
        }
        const auto rise = [&](C(&v)[N]) {  // each lane takes the one before it
            for (int k = N; k--;) v[k] = up(v[k], k ? v[k - 1] : NONE);
        };
        const auto sink = [&](C(&v)[N]) {
            for (int k = 0; k < N; ++k) v[k] = down(v[k], k + 1 < N ? v[k + 1] : NONE);
        };
        i32 lo = z.lo, hi = z.hi, lo2 = z.lo2, hi2 = z.hi2, side = z.side, off = z.off, best = z.top.s, fin = z.fin, room = 0;
        i8* D = nullptr;
        Line* line = nullptr;
        size_t used = z.used;
        for (i32 r = z.r; r <= n + m; ++r) {
            const i32 a = std::max(std::min(lo, lo2 + 1), r - n), b = std::min({std::max(hi, hi2) + 1, m, r});
            if (a > b) break;
            if (b - a >= ALL) [[unlikely]] {
                for (int k = 0; k < N; ++k) {
                    state.h1[k] = h1[k];
                    state.h2[k] = h2[k];
                    state.E[k] = E[k];
                    state.F[k] = F[k];
                }
                z.r = r;
                z.lo = lo;
                z.hi = hi;
                z.lo2 = lo2;
                z.hi2 = hi2;
                z.side = side;
                z.off = off;
                z.fin = fin;
                z.used = used;
                return false;
            }
            i32 first = (r >> 1) + side;
            if (a < first || b >= first + ALL) [[unlikely]] {
                for (; a < first; --side, --first) {
                    rise(h1);
                    rise(h2);
                    rise(E);
                    rise(F);
                }
                for (; b >= first + ALL; ++side, ++first) {
                    sink(h1);
                    sink(h2);
                    sink(E);
                    sink(F);
                }
            }
            if (z.qe < r - a || z.te < b || r >= room) [[unlikely]] {
                lay(z.s.q, z.s.qn, z.skip, n, r - a + 32, z.qe, near_q_.data() + 3 * L, true);
                lay(z.s.t, z.s.tn, z.skip, m, b + 32, z.te, near_t_.data() + 3 * L, false);
                if (r >= room) {
                    room = r + 128;
                    if (from_.size() < used + 128 * ALL) from_.resize(2 * (used + 128 * ALL));
                    if (line_.size() < size_t(room)) line_.resize(2 * size_t(room));
                    D = from_.data();
                    line = line_.data();
                }
            }
            line[r] = {u32(used), first};
            C over[N], left[N];
            for (int k = 0; k < N; ++k) over[k] = left[k] = h1[k];
            if (r & 1) {
                rise(left);
                rise(F);
            } else {
                sink(over);
                sink(E);
            }
            const i8 *const qq = q + (n - r) + first, *const tt = t - 1 + first;
            u64 more = 0, live = 0;
            const C peak = every(best - off);
            C in[N];
            for (int k = 0; k < N; ++k) {
                const C e0 = plus(E[k], get(K.more)), e1 = plus(over[k], get(K.open)), f0 = plus(F[k], get(K.more)), f1 = plus(left[k], get(K.open)),
                        ie = larger(e0, e1), iff = larger(f0, f1), z0 = plus(h2[k], get(qq + k * L) == get(tt + k * L) ? get(K.hit) : get(K.miss)),
                        z1 = larger(z0, iff), z2 = larger(z1, ie);
                const C d = C(ie > z1 ? get(K.one[0]) : C((iff > z0) & get(K.one[1]))) | C((e0 > e1) & get(K.one[2])) | C((f0 > f1) & get(K.one[3]));
                std::memcpy(D + used + k * L, &d, L);
                in[k] = get(K.from + 2 * L - (a - first) + k * L) & ~get(K.from + 2 * L - (b - first + 1) + k * L);
                h2[k] = h1[k];
                h1[k] = in[k] ? z2 : get(K.none);
                E[k] = in[k] ? ie : get(K.none);
                F[k] = in[k] ? iff : get(K.none);
                more |= u64(bits(h1[k] > peak)) << (32 * k);
            }
            used += ALL;
            if (more) {
                alignas(L) i8 v[ALL];
                std::memcpy(v, h1, sizeof v);
                int most = -128, at = 0;
                for (u64 k = more; k; k &= k - 1)
                    if (const int x = std::countr_zero(k); v[x] > most) most = v[at = x];
                best = most + off;
                z.top = {best, r, first + at};
                fin = std::max(fin, best - z.clip);
            }
            if (r - n == a) [[unlikely]] {
                alignas(L) i8 v[ALL];
                std::memcpy(v, h1, sizeof v);
                if (const i32 x = v[a - first]; x > -128 && x + off > z.end.s) z.end = {x + off, r, a};
                fin = std::max(fin, z.end.s);
                if (z.end.s >= 2 * n) break;
            }
            const C low = every(best - z.drop - off), ahead = every(fit(i64(fin) - off - 2 * i64(n - r + first) - 2 * (2 * L - 1))),
                    after = every(fit(i64(fin) - off - 2 * i64(m - first)));
            for (int k = 0; k < N; ++k) {
                const C need = larger(low, larger(plus(ahead, get(K.behind + k * L)), plus(after, get(K.before + k * L))));
                live |= u64(bits(~(need > h1[k]) & in[k])) << (32 * k);
            }
            lo2 = lo;
            hi2 = hi;
            lo = live ? first + std::countr_zero(live) : OFF;
            hi = live ? first + 63 - std::countl_zero(live) : -OFF;
            if (best - off > HIGH + 10) {
                for (int k = 0; k < N; ++k) {
                    h1[k] = plus(h1[k], get(K.step));
                    h2[k] = plus(h2[k], get(K.step));
                    E[k] = plus(E[k], get(K.step));
                    F[k] = plus(F[k], get(K.step));
                }
                off += STEP;
            }
        }
        return true;
    }
    void wide(const View& s, i32 skip, i32 n, i32 m, const Pen& P, int clip, int drop, i32 least, Pt& top, Pt& end) {
        const int o = P.o1, e = P.e1 - 1;
        const size_t R = (size_t(m) + 3 * W + 63) & ~size_t(63);
        top = {0, 0, 0};
        end = {n ? -(1 << 29) : 0, 0, 0};
        if (row_.size() < 4 * R) row_.resize(4 * R);
        i16 *H[2] = {row_.data() + W, row_.data() + R + W}, *const E = row_.data() + 2 * R + W,
            *const F = row_.data() + 3 * R + W;
        if (q_.size() < size_t(n) + 3 * W) q_.resize(size_t(n) + 3 * W);
        if (t_.size() < size_t(m) + 3 * W) t_.resize(size_t(m) + 3 * W);
        i16 *const q = q_.data() + W, *const t = t_.data() + W;
        i32 qe = 0, te = 0;  // the query is stored backwards; both are unpacked as far as needed
        auto more = [&](i32 qi, i32 ti) {
            for (; qe < std::min(n, qi); qe += 32) {
                const u64 x = get32(s.q, skip + qe), y = s.qn ? get32(s.qn, skip + qe) : 0;
                for (i32 k = 0, z = std::min(32, n - qe); k < z; ++k)
                    q[n - 1 - qe - k] = y >> (2 * k) & 1 ? 4 : i16(x >> (2 * k) & 3);
            }
            for (; te < std::min(m, ti); te += 32) {
                const u64 x = get32(s.t, skip + te), y = s.tn ? get32(s.tn, skip + te) : 0;
                for (i32 k = 0, z = std::min(32, m - te); k < z; ++k)
                    t[te + k] = y >> (2 * k) & 1 ? 5 : i16(x >> (2 * k) & 3);
            }
        };
        H[0][-1] = H[0][1] = H[1][-1] = H[1][0] = H[1][1] = E[-1] = E[0] = E[1] = F[-1] = F[0] = NIL;
        H[0][0] = 0;
        size_t used = 1;
        if (line_.empty()) {
            line_.resize(256);
            from_.resize(4096);
            from_.data()[0] = 0;
        }
        line_[0] = {0, 0};
        const V HIT = all(2), MISS = all(2 - P.x), OPEN = all(o + e), MORE = all(e), Z = V{};
        static const V LANE = [] {
            V v{};
            for (int i = 0; i < W; ++i) v[i] = i16(i);
            return v;
        }();
        constexpr i32 OFF = 1 << 28;
        i32 lo = 0, hi = 0, lo2 = OFF,
            hi2 = -OFF;  // alive in the last row and in the one before, from which matches come
        for (i32 r = 1; r <= n + m; ++r) {
            const i32 a = std::max(std::min(lo, lo2 + 1), r - n), b = std::min({std::max(hi, hi2) + 1, m, r});
            if (a > b) break;
            more(r - a, b);
            if (from_.size() < used + size_t(b - a) + 2 * W) from_.resize(2 * from_.size() + size_t(b - a) + 2 * W);
            i16 *const h = H[r & 1], *const g = H[(r + 1) & 1];
            i8* const D = from_.data() + used - a;
            const i16 *const qq = q + (n - r), *const tt = t - 1;
            V best = all(NIL);  // cell (query r - j, text j)
            for (i32 j = a + (b - a) / W * W; j >= a; j -= W) {
                const V up = load(g + j), left = load(g + j - 1), e0 = load(E + j) - MORE,
                        f0 = load(F + j - 1) - MORE, e1 = up - OPEN, f1 = left - OPEN;
                const V ce = e0 > e1, cf = f0 > f1, ie = ce ? e0 : e1, iff = cf ? f0 : f1;
                V z = load(h + j - 1) + (load(qq + j) == load(tt + j) ? HIT : MISS), d = Z, c = iff > z;
                d = c ? all(2) : d;
                z = c ? iff : z;
                c = ie > z;
                d = c ? all(1) : d;
                z = c ? ie : z;
                d |= (ce & all(4)) | (cf & all(8));
                store(E + j, ie);
                store(F + j, iff);
                store(h + j, z);
                const B x = __builtin_convertvector(d, B);
                std::memcpy(D + j, &x, sizeof x);
                const V in = b - j < W ? (LANE <= i16(b - j) ? z : all(NIL)) : z;
                best = in > best ? in : best;
            }
            const i32 most = top_of(best);
            if (size_t(r) >= line_.size()) line_.resize(2 * line_.size());
            line_[size_t(r)] = {u32(used), a};
            used += size_t(b - a) + 1;
            if (most > top.s) {
                i32 j = a;
                while (h[j] != most) ++j;
                top = {most, r, j};
            }
            if (r - n == a && h[a] > end.s) end = {h[a], r, a};
            const i32 fin = std::max({end.s, top.s - clip, least}), low = top.s - drop;
            auto dead = [&](i32 j) { return h[j] < low || h[j] + 2 * std::min(n - (r - j), m - j) < fin; };
            h[a - 1] = F[a - 1] = h[b + 1] = E[b + 1] = i16(NIL);
            if (end.s >= 2 * n) break;
            lo2 = lo;
            hi2 = hi;
            lo = a;
            hi = b;
            while (lo <= hi && dead(lo)) ++lo;
            while (hi >= lo && dead(hi)) --hi;
            if (lo > hi) {
                lo = OFF;
                hi = -OFF;
            }
        }
    }
};

// What a read can be worth on one side of an exact match, and how far the path goes that is worth it: for places that
// are only counted. The path itself is not kept. Costs are eighths of a bit, with the qualities of the bases in view; a
// row holds the cells of one anti-diagonal, on 31 diagonals around the match. It ends where nothing can become better.
class Glance {
    static constexpr int W = 16;
    static constexpr i16 INF = 12000;
    typedef i16 V __attribute__((vector_size(2 * W)));
    static V load(const i16* p) {
        V v;
        std::memcpy(&v, p, sizeof v);
        return v;
    }
    static V all(int x) { return V{} + i16(x); }
    static V least(V a, V b) { return a < b ? a : b; }
#if defined(__AVX2__) && !defined(STADIA_PORTABLE)
    static V up(V v) {
        const __m256i a = reinterpret_cast<__m256i>(v), inf = _mm256_set1_epi16(INF);
        return reinterpret_cast<V>(_mm256_alignr_epi8(a, _mm256_permute2x128_si256(inf, a, 0x21), 14));
    }
    static V down(V v) {
        const __m256i a = reinterpret_cast<__m256i>(v), inf = _mm256_set1_epi16(INF);
        return reinterpret_cast<V>(_mm256_alignr_epi8(_mm256_permute2x128_si256(a, inf, 0x21), a, 2));
    }
#elif defined(__clang__)
    static V up(V v) {
        return __builtin_shufflevector(v, all(INF), 16, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14);
    }
    static V down(V v) {
        return __builtin_shufflevector(v, all(INF), 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16);
    }
#else
    static V up(V v) { return __builtin_shuffle(v, all(INF), V{16, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14}); }
    static V down(V v) { return __builtin_shuffle(v, all(INF), V{1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16}); }
#endif
    static i16 smallest(V v) {
#ifdef __SSE4_1__
        __m128i a, b;
        std::memcpy(&a, &v, W);
        std::memcpy(&b, reinterpret_cast<const char*>(&v) + W, W);
        return i16(_mm_extract_epi16(_mm_minpos_epu16(_mm_min_epu16(a, b)), 0));  // costs are not negative
#else
        i16 t[W], m = INF;
        std::memcpy(t, &v, sizeof v);
        for (const i16 x : t) m = std::min(m, x);
        return m;
#endif
    }
    static constexpr i32 PAD = 2 * W;
    // Of the read, for the side in front of a match and for the one behind it. Index: how many bases are left on this
    // side once this one is used up.
    struct Side {
        std::vector<i16> code, miss, worth, stop;
    } side_[2];
    std::vector<i16> text_;
    int open_ = 0, more_ = 0, min_miss_[2] = {INF, INF};

    // A lower bound of what `run` finds, from blocks of four bases: a block that no diagonal of the band matches as a whole
    // holds a difference. Blocks lie on the grid of the read; for the side in front they are kept in reverse order.
    static constexpr int SW = 16, SB = 8 * SW;  // words and blocks of a read of MOST bases
    struct Sieve {
        alignas(64) i16 cost[2][SB + 16];
        alignas(64) i16 halt[2][SB + 16];
        u64 word[SW + 2];
        i32 n = 0;
        bool made = false, ok = false;
    };
    mutable Sieve sieve_;
    void make_sieve() const {
        Sieve& z = sieve_;
        z.made = true;
        z.ok = false;
        const i32 n = z.n;
        const int g1 = open_ + more_;
        if (n <= 0 || n > MOST || open_ < 0 || more_ <= 0 || g1 > 2000 || min_miss_[0] < 0) return;
        const Side &l = side_[0], &r = side_[1];
        int wm = INF;
        for (i32 q = 0; q < n; ++q) wm = std::min<int>(wm, l.worth[size_t(q + PAD)]);
        if (wm < 0) return;
        // An inserted stretch of L bases touches at most (L - 2) / 4 + 2 blocks.
        const i64 per = more_ + wm;
        const i64 share = std::min<i64>((open_ + 2 * per) / 2, 4 * per);
        const int most = int(std::min<i64>({i64(g1), share, 1000}));
        const int nb = (n + 3) / 4;
        const int nw = (n + 31) / 32;
        for (int b = nb; b < 8 * nw; ++b) {
            z.cost[1][b] = z.cost[0][SB - 1 - b] = 0;
            z.halt[1][b] = z.halt[0][SB - 1 - b] = INF;
        }
        std::fill_n(z.word, nw, u64(0));
        for (int b = 0; b < nb; ++b) {
            int c = most, hl = INF, hr = INF;
            for (i32 q = 4 * b; q < std::min(n, 4 * b + 4); ++q) {
                c = std::min<int>(c, l.miss[size_t(q + PAD)]);
                hl = std::min<int>(hl, l.stop[size_t(q + 1 + PAD)]);
                hr = std::min<int>(hr, r.stop[size_t(n - q + PAD)]);
                z.word[q >> 5] |= u64(l.code[size_t(q + PAD)] & 3) << (2 * (q & 31));
            }
            z.cost[1][b] = z.cost[0][SB - 1 - b] = i16(c);
            z.halt[1][b] = i16(hr);
            z.halt[0][SB - 1 - b] = i16(hl);
        }
        z.ok = true;
    }

public:
    bool sieve_ready() const {
#if defined(__x86_64__) && defined(__GNUC__) && defined(__AVX2__) && !defined(STADIA_PORTABLE)
        if (!wide_vectors) return false;
        if (!sieve_.made) make_sieve();
        return sieve_.ok;
#else
        return false;
#endif
    }
#if defined(__x86_64__) && defined(__GNUC__) && defined(__AVX2__) && !defined(STADIA_PORTABLE)
    // text(q): the 32 bases of the text that lie against read bases q.. on the diagonal of the match. The side holds read
    // bases [from, n) if behind, else [0, from). Returns no more than the side costs, or -1 once that may be `enough` or less.
    template <class Text>
    __attribute__((target("avx512f,avx512bw,avx512vl")))
    i32 at_least(bool behind, i32 from, i32 limit, i32 enough, Text&& text) const {
        const Sieve& z = sieve_;
        const i32 n = z.n, bases = behind ? n - from : from;
        if (bases <= 0) return enough >= 0 ? -1 : 0;
        i32 lb = stop(behind, bases), cur = 0;
        if (lb <= enough) return -1;
        const __m512i R = _mm512_setr_epi64(0, 2, 4, 6, 8, 10, 12, 14), L = _mm512_setr_epi64(64, 62, 60, 58, 56, 54, 52, 50);
        const auto lanes = [&](u64 lo, u64 hi) __attribute__((target("avx512f,avx512bw,avx512vl"))) {
            return _mm512_or_si512(_mm512_srlv_epi64(_mm512_set1_epi64(i64(lo)), R), _mm512_sllv_epi64(_mm512_set1_epi64(i64(hi)), L));
        };
        // shifts of the text against the read: -16..15 behind the match, -15..16 in front of it
        const i32 lead = behind ? 16 : 15;
        const i32 w_first = behind ? from >> 5 : (from - 1) >> 5, w_end = behind ? (n + 31) >> 5 : -1, dir = behind ? 1 : -1;
        const i16 *const cost = z.cost[behind], *const halt = z.halt[behind];
        __m128i low = _mm_set1_epi16(i16(lb));
        for (i32 w = w_first; w != w_end; w += dir) {
            const i32 q = 32 * w;
            u64 keep = ~u64(0);
            if (behind) {
                if (from > q) keep &= ~u64(0) << (2 * (from - q));
                if (n < q + 32) keep &= low_bases(n - q);
            } else if (from < q + 32) keep &= low_bases(from - q);
            const u64 a = text(q - lead), b = text(q - lead + 32), c = text(q - lead + 64);
            const __m512i Q = _mm512_set1_epi64(i64(z.word[w])), Kp = _mm512_set1_epi64(i64(keep));
            const __m512i m0 = _mm512_ternarylogic_epi64(Q, lanes(a, b), Kp, 0x28);  // (Q ^ t) & keep
            const __m512i m1 = _mm512_ternarylogic_epi64(Q, lanes(a >> 16 | b << 48, b >> 16 | c << 48), Kp, 0x28);
            const __m512i m2 = _mm512_ternarylogic_epi64(Q, lanes(a >> 32 | b << 32, b >> 32 | c << 32), Kp, 0x28);
            const __m512i m3 = _mm512_ternarylogic_epi64(Q, lanes(a >> 48 | b << 16, b >> 48 | c << 16), Kp, 0x28);
            const __m512i m = _mm512_min_epu8(_mm512_min_epu8(m0, m1), _mm512_min_epu8(m2, m3));
            const __m256i m4 = _mm256_min_epu8(_mm512_castsi512_si256(m), _mm512_extracti64x4_epi64(m, 1));
            __m128i m8 = _mm_min_epu8(_mm256_castsi256_si128(m4), _mm256_extracti128_si256(m4, 1));
            m8 = _mm_min_epu8(m8, _mm_unpackhi_epi64(m8, m8));
            u32 u = u32(_mm_test_epi8_mask(m8, m8)) & 0xFF;
            i32 at = 8 * w;
            if (!behind) {
                u = u32(((u * 0x80200802ULL) & 0x0884422110ULL) * 0x0101010101ULL >> 32) & 0xFF;
                at = SB - 8 - 8 * w;
            }
            __m128i s = _mm_maskz_loadu_epi16(__mmask8(u), cost + at);
            s = _mm_add_epi16(s, _mm_bslli_si128(s, 2));
            s = _mm_add_epi16(s, _mm_bslli_si128(s, 4));
            s = _mm_add_epi16(s, _mm_bslli_si128(s, 8));
            const __m128i v = _mm_adds_epi16(_mm_add_epi16(_mm_bslli_si128(s, 2), _mm_set1_epi16(i16(cur))), _mm_loadu_si128(reinterpret_cast<const __m128i*>(halt + at)));
            low = _mm_min_epi16(low, v);
            lb = _mm_extract_epi16(_mm_minpos_epu16(low), 0);
            cur += _mm_extract_epi16(s, 7);
            if (lb <= enough) return -1;
            if (cur > limit) return std::min(lb, cur);
        }
        lb = std::min(lb, cur);
        return lb <= enough ? -1 : lb;
    }
#endif

public:
    static constexpr int UNIT = 8, BAND = 12;  // BAND: diagonals that a match may lie away from the one that the search starts from
    static constexpr i32 MOST = 512;           // bases of a read
    struct End {
        i32 cost = 0, v = 0, h = 0;
    };  // v, h: bases of the read and of the text
    // miss(q): what a mismatch at base q costs; upto[q]: what the first q bases are worth; clip: what it costs to leave
    // out an end, besides its bases
    template <class Miss>
    void read(i32 n, double open, double more, const u8* code, Miss&& miss, const double* upto, double clip) {
        sieve_.n = n;
        sieve_.made = false;
        open_ = int(std::lround(UNIT * open));
        more_ = int(std::lround(UNIT * more));
        const size_t N = size_t(n) + 1 + 2 * PAD;
        for (Side& s : side_)
            if (s.code.size() < N) {
                s.code.resize(N);
                s.miss.resize(N);
                s.worth.resize(N);
                s.stop.resize(N);
            }
        for (Side& s : side_)
            for (size_t k = 0; k < size_t(PAD); ++k)
                for (const size_t z : {k, size_t(n + PAD) + k}) {
                    s.code[z] = 7;
                    s.miss[z] = s.stop[z] = INF;
                    s.worth[z] = INF / 4;
                }
        const auto fixed = [](double x) { return i16(std::min(double(INF), UNIT * x + 0.5)); };
        int mm = INF;
        for (i32 q = 0; q < n; ++q) {
            const size_t a = size_t(q + PAD), b = size_t(n - 1 - q + PAD);
            Side &l = side_[0], &r = side_[1];
            l.code[a] = r.code[b] = i16(code[q]);
            const i16 mv = fixed(miss(q));
            l.miss[a] = r.miss[b] = mv;
            mm = std::min<int>(mm, mv);
            l.worth[a] = r.worth[b] = fixed(std::max(0.0, upto[q + 1] - upto[q]));
            l.stop[a] = fixed(q ? clip + std::max(0.0, upto[q]) : 0.0);
            r.stop[b] = fixed(q < n - 1 ? clip + std::max(0.0, upto[n] - upto[q + 1]) : 0.0);
        }
        for (Side& s : side_) s.stop[size_t(n + PAD)] = fixed(clip + std::max(0.0, upto[n]));
        if (text_.size() < size_t(n) + 4 * PAD) text_.resize(size_t(n) + 4 * PAD);
        min_miss_[0] = min_miss_[1] = mm;
        std::fill_n(text_.data(), PAD, i16(6));
    }
    int gap() const { return open_ + more_; }
    int min_miss(bool behind) const { return min_miss_[behind]; }
    int miss(bool behind, i32 left) const { return side_[behind].miss[size_t(left + PAD)]; }
    int stop(bool behind, i32 left) const { return side_[behind].stop[size_t(left + PAD)]; }
    i16* text() { return text_.data() + PAD; }  // for the text away from the match, i.e. n + PAD bases
    // `bases` bases of the read lie on this side, text() holds what lies there on the reference. Costs of `limit` and more are of no interest.
#if defined(__x86_64__) && defined(__GNUC__) && defined(__AVX2__) && !defined(STADIA_PORTABLE)
    __attribute__((target("avx512f,avx512bw,avx512vl")))
    End run512(bool behind, i32 bases, i32 limit) const {
        const Side& s = side_[behind];
        const i16 *const code = s.code.data() + PAD, *const miss = s.miss.data() + PAD, *const worth = s.worth.data() + PAD,
                  *const stop = s.stop.data() + PAD, *const text = text_.data() + PAD;
        const __m256i OPEN = _mm256_set1_epi16(i16(open_ + more_)), MORE = _mm256_set1_epi16(i16(more_)),
                      TOP = _mm256_set1_epi16(INF), Z = _mm256_setzero_si256(),
                      IDX_UP = _mm256_setr_epi16(16, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14),
                      IDX_DN = _mm256_setr_epi16(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16);
        __m256i h1 = _mm256_setr_epi16(INF, INF, INF, INF, INF, INF, INF, INF, 0, INF, INF, INF, INF, INF, INF, INF);
        __m256i h2 = TOP, e = TOP, f = TOP;
        __m256i best = _mm256_min_epi16(_mm256_add_epi16(h1, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(stop + bases - W / 2))), TOP);
        __m256i at = Z;
        i32 known = std::min<i32>(limit, smallest(reinterpret_cast<V>(best)));
        __m256i v_known = _mm256_set1_epi16(i16(std::clamp<i32>(known, -32768, INF)));
        const i32 last = 2 * bases + W - 1;
        auto step_odd = [&](i32 r) __attribute__((target("avx512f,avx512bw,avx512vl"))) {
            const i32 i0 = (r + W - 1) / 2, j0 = r - i0, at0 = bases - i0;
            const __m256i opened = _mm256_add_epi16(h1, OPEN);
            e = _mm256_permutex2var_epi16(_mm256_min_epi16(opened, _mm256_add_epi16(e, MORE)), IDX_DN, TOP);
            f = _mm256_min_epi16(opened, _mm256_add_epi16(f, MORE));
            e = _mm256_min_epi16(_mm256_add_epi16(e, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(worth + at0))), TOP);
            const __m256i eq = _mm256_cmpeq_epi16(
                _mm256_loadu_si256(reinterpret_cast<const __m256i*>(code + at0)),
                _mm256_loadu_si256(reinterpret_cast<const __m256i*>(text + j0 - 1)));
            const __m256i d = _mm256_add_epi16(
                h2, _mm256_andnot_si256(eq, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(miss + at0))));
            const __m256i h = _mm256_min_epi16(_mm256_min_epi16(d, TOP), _mm256_min_epi16(e, f));
            const __m256i c = _mm256_add_epi16(h, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(stop + at0)));
            const __mmask16 bm = _mm256_cmpgt_epi16_mask(best, c);
            best = _mm256_mask_mov_epi16(best, bm, c);
            at = _mm256_mask_mov_epi16(at, bm, _mm256_set1_epi16(i16(r)));

            h2 = h1;
            h1 = h;
        };
        auto step_even = [&](i32 r) __attribute__((target("avx512f,avx512bw,avx512vl"))) {
            const i32 i0 = r / 2 + W / 2, j0 = r - i0, at0 = bases - i0;
            const __m256i opened = _mm256_add_epi16(h1, OPEN);
            e = _mm256_min_epi16(opened, _mm256_add_epi16(e, MORE));
            f = _mm256_permutex2var_epi16(_mm256_min_epi16(opened, _mm256_add_epi16(f, MORE)), IDX_UP, TOP);
            e = _mm256_min_epi16(_mm256_add_epi16(e, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(worth + at0))), TOP);
            const __m256i eq = _mm256_cmpeq_epi16(
                _mm256_loadu_si256(reinterpret_cast<const __m256i*>(code + at0)),
                _mm256_loadu_si256(reinterpret_cast<const __m256i*>(text + j0 - 1)));
            const __m256i d = _mm256_add_epi16(
                h2, _mm256_andnot_si256(eq, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(miss + at0))));
            const __m256i h = _mm256_min_epi16(_mm256_min_epi16(d, TOP), _mm256_min_epi16(e, f));
            const __m256i c = _mm256_add_epi16(h, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(stop + at0)));
            const __mmask16 bm = _mm256_cmpgt_epi16_mask(best, c);
            best = _mm256_mask_mov_epi16(best, bm, c);
            at = _mm256_mask_mov_epi16(at, bm, _mm256_set1_epi16(i16(r)));

            h2 = h1;
            h1 = h;
        };
        bool stopped = false;
        i32 r = 1;
        for (; r + 3 <= last; r += 4) {
            step_odd(r);
            step_even(r + 1);
            step_odd(r + 2);
            step_even(r + 3);
            v_known = _mm256_min_epi16(v_known, _mm256_set1_epi16(smallest(reinterpret_cast<V>(best))));
            if (_mm256_cmpgt_epi16_mask(v_known, _mm256_min_epi16(h1, h2)) == 0) {
                stopped = true;
                break;
            }
        }
        if (!stopped) {
            for (; r <= last; ++r) {
                if (r & 1) step_odd(r);
                else step_even(r);
            }
        }
        const i32 low = smallest(reinterpret_cast<V>(best));
        if (low >= INF) return End{INF, 0, 0};
        const __mmask16 hit = _mm256_cmpeq_epi16_mask(best, _mm256_set1_epi16(i16(low)));
        // i = (rv + W) / 2 - l for odd and even rows alike
        const __m256i vi = _mm256_sub_epi16(_mm256_srli_epi16(_mm256_add_epi16(at, _mm256_set1_epi16(W)), 1),
                                            _mm256_setr_epi16(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15));
        int l;
        alignas(32) i16 va[W], vv[W];
        _mm256_store_si256(reinterpret_cast<__m256i*>(va), at);
        _mm256_store_si256(reinterpret_cast<__m256i*>(vv), vi);
        if (!(hit & (hit - 1))) l = std::countr_zero(u32(hit));
        else {
            const __m256i inv = _mm256_mask_sub_epi16(_mm256_set1_epi16(-1), hit, _mm256_set1_epi16(16000), vi);
            const i16 top = smallest(reinterpret_cast<V>(inv));
            l = std::countr_zero(u32(_mm256_cmpeq_epi16_mask(inv, _mm256_set1_epi16(top))));
        }
        return End{low, vv[l], va[l] - vv[l]};
    }
#endif
    End run(bool behind, i32 bases, i32 limit) const {
#if defined(__x86_64__) && defined(__GNUC__) && defined(__AVX2__) && !defined(STADIA_PORTABLE)
        if (wide_vectors) return run512(behind, bases, limit);
#endif
        const Side& s = side_[behind];
        const i16 *const code = s.code.data() + PAD, *const miss = s.miss.data() + PAD, *const worth = s.worth.data() + PAD,
                  *const stop = s.stop.data() + PAD, *const text = text_.data() + PAD;
        const V OPEN = all(open_ + more_), MORE = all(more_), TOP = all(INF), Z = V{};
        V h1 = TOP, h2 = TOP, e = TOP, f = TOP;  // lanes: diagonals -16, -14, ... in even rows and -15, -13, ... in odd ones
        h1[W / 2] = 0;
        V best = least(h1 + load(stop + bases - W / 2), TOP), at = Z;
        i32 known = std::min<i32>(limit, smallest(best));
        const i32 last = 2 * bases + W - 1;
        for (i32 r = 1; r <= last; ++r) {
            const bool odd = r & 1;
            const i32 i0 = odd ? (r + W - 1) / 2 : r / 2 + W / 2, j0 = r - i0, at0 = bases - i0;
            const V opened = h1 + OPEN;
            e = least(opened, e + MORE);
            f = least(opened, f + MORE);
            if (odd) e = down(e);
            else f = up(f);
            e = least(e + load(worth + at0), TOP);
            const V d = h2 + (load(code + at0) == load(text + j0 - 1) ? Z : load(miss + at0));
            const V h = least(least(d, TOP), least(e, f)), c = h + load(stop + at0);
            const V better = c < best;
            best = better ? c : best;
            at = better ? all(r) : at;
            h2 = h1;
            h1 = h;
            if (!(r & 3)) {
                known = std::min<i32>(known, smallest(best));
                if (smallest(least(h1, h2)) >= known) break;
            }
        }
        End z{INF, 0, 0};
        for (int l = 0; l < W; ++l) {
            const i32 r = at[l], i = (r & 1 ? (r + W - 1) / 2 : r / 2 + W / 2) - l;
            if (best[l] < z.cost || (best[l] == z.cost && i > z.v)) z = {best[l], i, r - i};
        }
        return z;
    }
};
}  // namespace stadia
