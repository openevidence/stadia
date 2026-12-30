#pragma once
#include "common.hpp"

namespace stadia {

struct AlignResult {
    int32_t score = 0;
    uint32_t u_start = 0;
    uint32_t u_end = 0;
    uint32_t nm = 0;
    uint32_t matches = 0;
    uint32_t max_del = 0;
    uint32_t max_ins = 0;
    std::vector<uint32_t> cigar;
};

struct Anchor {
    uint32_t r_pos = 0;
    uint32_t q_pos = 0;
    int32_t weight = 0;
};

struct Chain {
    uint32_t cid = 0;
    uint8_t strand = 0; // 0: '+', 1: '-'
    int64_t score = 0;
    uint32_t r_first = 0;
    uint32_t r_last = 0;
    uint32_t q_first = 0;
    uint32_t q_last = 0;
    std::vector<Anchor> anchors;
};

inline void finalize_align_stats(const uint8_t* u, const uint8_t* v, AlignResult& res) noexcept {
    uint32_t ui = res.u_start, vi = 0;
    uint32_t nm = 0, matches = 0, mdel = 0, mins = 0;
    int32_t sc = 0;
    for (uint32_t c : res.cigar) {
        uint32_t len = cigar_len(c);
        uint32_t op = cigar_op(c);
        if (op == CIG_M || op == CIG_EQ || op == CIG_X) {
            for (uint32_t k = 0; k < len; ++k) {
                uint8_t bu = u[ui++], bv = v[vi++];
                if (bu < 4 && bv < 4) {
                    if (bu == bv) { sc += SCORE_MATCH; ++matches; }
                    else { sc += SCORE_MISMATCH; ++nm; }
                } else {
                    sc += SCORE_AMBIG; ++nm;
                }
            }
        } else if (op == CIG_I) {
            vi += len; nm += len; mins = std::max(mins, len);
            sc -= std::min(GAP_OPEN1 + static_cast<int32_t>(len) * GAP_EXT1,
                           GAP_OPEN2 + static_cast<int32_t>(len) * GAP_EXT2);
        } else if (op == CIG_D) {
            ui += len; nm += len; mdel = std::max(mdel, len);
            sc -= std::min(GAP_OPEN1 + static_cast<int32_t>(len) * GAP_EXT1,
                           GAP_OPEN2 + static_cast<int32_t>(len) * GAP_EXT2);
        } else if (op == CIG_S) {
            vi += len;
        }
    }
    res.u_end = ui;
    res.nm = nm;
    res.matches = matches;
    res.max_del = mdel;
    res.max_ins = mins;
    res.score = sc;
}

inline uint32_t fast_lcp04(const uint8_t* a, const uint8_t* b, uint32_t max_len) noexcept {
    uint32_t i = 0;
#if defined(__AVX2__)
    const __m256i vfour = _mm256_set1_epi8(4);
    while (i + 32 <= max_len) {
        __m256i va = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(a + i));
        __m256i vb = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(b + i));
        __m256i eq = _mm256_cmpeq_epi8(va, vb);
        __m256i amb = _mm256_or_si256(_mm256_cmpeq_epi8(va, vfour), _mm256_cmpeq_epi8(vb, vfour));
        uint32_t mask = static_cast<uint32_t>(_mm256_movemask_epi8(_mm256_andnot_si256(amb, eq)));
        if (mask != 0xFFFFFFFFu) return i + static_cast<uint32_t>(__builtin_ctz(~mask));
        i += 32;
    }
#endif
    while (i < max_len && a[i] < 4 && a[i] == b[i]) ++i;
    return i;
}

inline int32_t fast_hamming_mismatches(const uint8_t* u, const uint8_t* v, uint32_t n) noexcept {
    uint32_t i = 0;
    int32_t mm = 0;
#if defined(__AVX2__)
    const __m256i vfour = _mm256_set1_epi8(4);
    for (; i + 32 <= n; i += 32) {
        __m256i va = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(u + i));
        __m256i vb = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(v + i));
        __m256i eq = _mm256_cmpeq_epi8(va, vb);
        __m256i amb = _mm256_or_si256(_mm256_cmpeq_epi8(va, vfour), _mm256_cmpeq_epi8(vb, vfour));
        uint32_t mask = static_cast<uint32_t>(_mm256_movemask_epi8(_mm256_andnot_si256(amb, eq)));
        mm += __builtin_popcount(~mask);
    }
#endif
    for (; i < n; ++i) {
        if (u[i] >= 4 || v[i] >= 4 || u[i] != v[i]) ++mm;
    }
    return mm;
}

// Scalar Reference Twin: Banded 2-piece convex affine DP
inline void dp_2piece_banded_scalar(const uint8_t* u, uint32_t nu,
                                    const uint8_t* v, uint32_t nv,
                                    bool free_u_start, bool free_u_end, int32_t band_extra,
                                    uint32_t& out_u_start, uint32_t& out_u_end,
                                    std::vector<uint32_t>& out_cigar,
                                    bool allow_q_end_clip = false, uint32_t* out_v_end = nullptr) {
    out_cigar.clear();
    if (nv == 0) { out_u_start = out_u_end = 0; if (out_v_end) *out_v_end = 0; return; }
    if (nu == 0) { out_u_start = out_u_end = 0; if (allow_q_end_clip && free_u_end) { if (out_v_end) *out_v_end = 0; } else { push_cigar(out_cigar, nv, CIG_I); if (out_v_end) *out_v_end = nv; } return; }

    const int32_t diff = std::abs(static_cast<int32_t>(nu) - static_cast<int32_t>(nv));
    const bool full_u = (free_u_start || free_u_end) && (nu <= nv + static_cast<uint32_t>(2 * band_extra + 512));
    const int32_t hw = diff + band_extra;
    const uint32_t max_a = nu + nv;

    struct AntiSpan { int32_t i0, i1; size_t off; };
    std::vector<AntiSpan> spans(max_a + 1);
    size_t total_cells = 0;
    for (uint32_t a = 0; a <= max_a; ++a) {
        int32_t i_min = std::max<int32_t>(0, static_cast<int32_t>(a) - static_cast<int32_t>(nv));
        int32_t i_max = std::min<int32_t>(static_cast<int32_t>(nu), static_cast<int32_t>(a));
        if (!full_u) {
            int32_t c_i = static_cast<int32_t>((static_cast<int64_t>(a) * nu) / std::max(1u, max_a));
            i_min = std::max(i_min, c_i - hw);
            i_max = std::min(i_max, c_i + hw);
            if (i_min > i_max) i_min = i_max = std::clamp(c_i, 0, static_cast<int32_t>(nu));
        }
        spans[a] = AntiSpan{i_min, i_max, total_cells};
        total_cells += static_cast<size_t>(i_max - i_min + 1);
    }

    std::vector<uint8_t> trace(total_cells, 0);
    const int32_t PAD = 2;
    const size_t stride = static_cast<size_t>(nu + 1 + 2 * PAD);
    std::vector<int32_t> H_pp(stride, NEG_INF), H_p(stride, NEG_INF), H_c(stride, NEG_INF);
    std::vector<int32_t> I1_p(stride, NEG_INF), I1_c(stride, NEG_INF);
    std::vector<int32_t> D1_p(stride, NEG_INF), D1_c(stride, NEG_INF);
    std::vector<int32_t> I2_p(stride, NEG_INF), I2_c(stride, NEG_INF);
    std::vector<int32_t> D2_p(stride, NEG_INF), D2_c(stride, NEG_INF);

    H_p[0 + PAD] = 0;
    const int32_t oe1 = GAP_OPEN1 + GAP_EXT1;
    const int32_t oe2 = GAP_OPEN2 + GAP_EXT2;
    int32_t best_end_sc = (allow_q_end_clip && free_u_end) ? 0 : NEG_INF;
    int32_t best_end_i = (allow_q_end_clip && free_u_end) ? 0 : static_cast<int32_t>(nu);
    int32_t best_end_j = (allow_q_end_clip && free_u_end) ? 0 : static_cast<int32_t>(nv);

    for (uint32_t a = 1; a <= max_a; ++a) {
        const int32_t i0 = spans[a].i0, i1 = spans[a].i1;
        uint8_t* tr = trace.data() + spans[a].off;
        for (int32_t i = i0; i <= i1; ++i) {
            const size_t idx = static_cast<size_t>(i + PAD);
            const int32_t j = static_cast<int32_t>(a) - i;
            if (j == 0) {
                if (free_u_start) {
                    H_c[idx] = 0; I1_c[idx] = I2_c[idx] = D1_c[idx] = D2_c[idx] = NEG_INF;
                    tr[i - i0] = 0;
                } else {
                    int32_t g1 = -(GAP_OPEN1 + i * GAP_EXT1);
                    int32_t g2 = -(GAP_OPEN2 + i * GAP_EXT2);
                    I1_c[idx] = I2_c[idx] = NEG_INF; D1_c[idx] = g1; D2_c[idx] = g2;
                    if (g1 >= g2) { H_c[idx] = g1; tr[i - i0] = static_cast<uint8_t>(2 | ((i > 1) ? 16 : 0)); }
                    else { H_c[idx] = g2; tr[i - i0] = static_cast<uint8_t>(4 | ((i > 1) ? 64 : 0)); }
                }
                continue;
            }
            if (i == 0) {
                uint8_t tb = 0;
                int32_t oi1 = H_p[idx] - oe1, ei1 = I1_p[idx] - GAP_EXT1;
                int32_t ins1 = (ei1 > oi1) ? (tb |= 8u, ei1) : oi1;
                int32_t oi2 = H_p[idx] - oe2, ei2 = I2_p[idx] - GAP_EXT2;
                int32_t ins2 = (ei2 > oi2) ? (tb |= 32u, ei2) : oi2;
                I1_c[idx] = ins1; I2_c[idx] = ins2;
                D1_c[idx] = D2_c[idx] = NEG_INF;
                if (ins1 >= ins2) { H_c[idx] = ins1; tb |= 1u; }
                else { H_c[idx] = ins2; tb |= 3u; }
                tr[0 - i0] = tb;
                continue;
            }
            uint8_t tb = 0;
            int32_t oi1 = H_p[idx] - oe1, ei1 = I1_p[idx] - GAP_EXT1;
            int32_t ins1 = (ei1 > oi1) ? (tb |= 8u, ei1) : oi1;
            int32_t oi2 = H_p[idx] - oe2, ei2 = I2_p[idx] - GAP_EXT2;
            int32_t ins2 = (ei2 > oi2) ? (tb |= 32u, ei2) : oi2;
            I1_c[idx] = ins1; I2_c[idx] = ins2;

            int32_t od1 = H_p[idx - 1] - oe1, ed1 = D1_p[idx - 1] - GAP_EXT1;
            int32_t del1 = (ed1 > od1) ? (tb |= 16u, ed1) : od1;
            int32_t od2 = H_p[idx - 1] - oe2, ed2 = D2_p[idx - 1] - GAP_EXT2;
            int32_t del2 = (ed2 > od2) ? (tb |= 64u, ed2) : od2;
            D1_c[idx] = del1; D2_c[idx] = del2;

            uint8_t bu = u[i - 1], bv = v[j - 1];
            int32_t sc = (bu < 4 && bv < 4) ? ((bu == bv) ? SCORE_MATCH : SCORE_MISMATCH) : SCORE_AMBIG;
            int32_t best = H_pp[idx - 1] + sc;
            uint8_t src = 0;
            if (ins1 > best) { best = ins1; src = 1; }
            if (del1 > best) { best = del1; src = 2; }
            if (ins2 > best) { best = ins2; src = 3; }
            if (del2 > best) { best = del2; src = 4; }
            H_c[idx] = best;
            tr[i - i0] = static_cast<uint8_t>(tb | src);
        }
        if (allow_q_end_clip && free_u_end) {
            for (int32_t k = i0; k <= i1; ++k) {
                int32_t kj = static_cast<int32_t>(a) - k;
                if (kj >= 0 && kj <= static_cast<int32_t>(nv) && H_c[k + PAD] > best_end_sc) {
                    best_end_sc = H_c[k + PAD]; best_end_i = k; best_end_j = kj;
                }
            }
        } else if (a >= nv) {
            int32_t ti = static_cast<int32_t>(a - nv);
            if (ti >= i0 && ti <= i1) {
                int32_t sc = H_c[ti + PAD];
                if (!free_u_end) { if (ti == static_cast<int32_t>(nu)) { best_end_sc = sc; best_end_i = ti; best_end_j = static_cast<int32_t>(nv); } }
                else if (sc > best_end_sc) { best_end_sc = sc; best_end_i = ti; best_end_j = static_cast<int32_t>(nv); }
            }
        }
        std::swap(H_pp, H_p); std::swap(H_p, H_c);
        std::swap(I1_p, I1_c); std::swap(D1_p, D1_c);
        std::swap(I2_p, I2_c); std::swap(D2_p, D2_c);
        if (a >= 2) {
            for (int32_t k = spans[a - 2].i0; k <= spans[a - 2].i1; ++k)
                H_c[k + PAD] = I1_c[k + PAD] = D1_c[k + PAD] = I2_c[k + PAD] = D2_c[k + PAD] = NEG_INF;
        }
    }

    out_u_end = static_cast<uint32_t>(best_end_i);
    if (out_v_end) *out_v_end = static_cast<uint32_t>(best_end_j);
    int32_t ci = best_end_i, cj = best_end_j;
    uint8_t state = 0;
    std::vector<uint32_t> rev_cig;
    rev_cig.reserve(nv / 4 + 8);
    auto push_rev = [&](uint32_t op) {
        if (!rev_cig.empty() && cigar_op(rev_cig.back()) == op)
            rev_cig.back() = make_cigar_op(cigar_len(rev_cig.back()) + 1, op);
        else
            rev_cig.push_back(make_cigar_op(1, op));
    };
    while (cj > 0 || (!free_u_start && ci > 0)) {
        if (cj == 0 && !free_u_start && ci > 0) { push_rev(CIG_D); --ci; continue; }
        uint32_t ca = static_cast<uint32_t>(ci + cj);
        uint8_t tb = trace[spans[ca].off + (ci - spans[ca].i0)];
        if (state == 0) state = tb & 7u;
        if (state == 0) { push_rev(CIG_M); --ci; --cj; }
        else if (state == 1) { push_rev(CIG_I); state = (tb & 8u) ? 1 : 0; --cj; }
        else if (state == 2) { push_rev(CIG_D); state = (tb & 16u) ? 2 : 0; --ci; }
        else if (state == 3) { push_rev(CIG_I); state = (tb & 32u) ? 3 : 0; --cj; }
        else { push_rev(CIG_D); state = (tb & 64u) ? 4 : 0; --ci; }
    }
    out_u_start = static_cast<uint32_t>(ci);
    out_cigar.assign(rev_cig.rbegin(), rev_cig.rend());
}

// Anti-Diagonal AVX2 Vectorized 2-Piece Convex Affine Banded DP (exact match to scalar twin!)
inline void dp_2piece_banded_simd(const uint8_t* u, uint32_t nu,
                                  const uint8_t* v, uint32_t nv,
                                  bool free_u_start, bool free_u_end, int32_t band_extra,
                                  uint32_t& out_u_start, uint32_t& out_u_end,
                                  std::vector<uint32_t>& out_cigar,
                                  bool allow_q_end_clip = false, uint32_t* out_v_end = nullptr) {
    if (nu == 0 || nv == 0 || (nu + nv) < 32) {
        dp_2piece_banded_scalar(u, nu, v, nv, free_u_start, free_u_end, band_extra, out_u_start, out_u_end, out_cigar, allow_q_end_clip, out_v_end);
        return;
    }
    out_cigar.clear();
    const int32_t diff = std::abs(static_cast<int32_t>(nu) - static_cast<int32_t>(nv));
    const bool full_u = (free_u_start || free_u_end) && (nu <= nv + static_cast<uint32_t>(2 * band_extra + 512));
    const int32_t hw = diff + band_extra;
    const uint32_t max_a = nu + nv;

    struct AntiSpan { int32_t i0, i1; size_t off; };
    struct DpScratch {
        std::vector<AntiSpan> spans;
        std::vector<uint8_t> trace;
        std::vector<int32_t> H_pp, H_p, H_c, I1_p, I1_c, D1_p, D1_c, I2_p, I2_c, D2_p, D2_c;
        std::vector<uint8_t> u_pad, v_rev;
    };
    thread_local DpScratch sc_tls;
    auto& spans = sc_tls.spans;
    spans.resize(max_a + 1);
    size_t total_cells = 0;
    for (uint32_t a = 0; a <= max_a; ++a) {
        int32_t i_min = std::max<int32_t>(0, static_cast<int32_t>(a) - static_cast<int32_t>(nv));
        int32_t i_max = std::min<int32_t>(static_cast<int32_t>(nu), static_cast<int32_t>(a));
        if (!full_u) {
            int32_t c_i = static_cast<int32_t>((static_cast<int64_t>(a) * nu) / std::max(1u, max_a));
            i_min = std::max(i_min, c_i - hw);
            i_max = std::min(i_max, c_i + hw);
            if (i_min > i_max) i_min = i_max = std::clamp(c_i, 0, static_cast<int32_t>(nu));
        }
        spans[a] = AntiSpan{i_min, i_max, total_cells};
        total_cells += static_cast<size_t>(i_max - i_min + 1);
    }

    auto& trace = sc_tls.trace;
    if (trace.size() < total_cells) trace.resize(total_cells);
    const int32_t PAD = 32;
    const size_t stride = static_cast<size_t>(nu + 1 + 2 * PAD);
    auto init_vec = [&](std::vector<int32_t>& vbuf) {
        vbuf.assign(stride, NEG_INF);
    };
    auto &H_pp = sc_tls.H_pp, &H_p = sc_tls.H_p, &H_c = sc_tls.H_c;
    auto &I1_p = sc_tls.I1_p, &I1_c = sc_tls.I1_c;
    auto &D1_p = sc_tls.D1_p, &D1_c = sc_tls.D1_c;
    auto &I2_p = sc_tls.I2_p, &I2_c = sc_tls.I2_c;
    auto &D2_p = sc_tls.D2_p, &D2_c = sc_tls.D2_c;
    init_vec(H_pp); init_vec(H_p); init_vec(H_c);
    init_vec(I1_p); init_vec(I1_c); init_vec(D1_p); init_vec(D1_c);
    init_vec(I2_p); init_vec(I2_c); init_vec(D2_p); init_vec(D2_c);

    auto& u_pad = sc_tls.u_pad; u_pad.assign(stride, 4u);
    for (uint32_t i = 1; i <= nu; ++i) u_pad[i + PAD] = u[i - 1];
    auto& v_rev = sc_tls.v_rev; v_rev.assign(nv + nu + 2 * PAD + 32, 4u);
    for (uint32_t j = 1; j <= nv; ++j) v_rev[nv - j + PAD] = v[j - 1];

    H_p[0 + PAD] = 0;
    const int32_t oe1 = GAP_OPEN1 + GAP_EXT1;
    const int32_t oe2 = GAP_OPEN2 + GAP_EXT2;
    int32_t best_end_sc = (allow_q_end_clip && free_u_end) ? 0 : NEG_INF;
    int32_t best_end_i = (allow_q_end_clip && free_u_end) ? 0 : static_cast<int32_t>(nu);
    int32_t best_end_j = (allow_q_end_clip && free_u_end) ? 0 : static_cast<int32_t>(nv);

    for (uint32_t a = 1; a <= max_a; ++a) {
        const int32_t i0 = spans[a].i0, i1 = spans[a].i1;
        uint8_t* tr = trace.data() + spans[a].off;

        if (i0 == 0) {
            const size_t idx = static_cast<size_t>(PAD);
            uint8_t tb = 0;
            int32_t oi1 = H_p[idx] - oe1, ei1 = I1_p[idx] - GAP_EXT1;
            int32_t ins1 = (ei1 > oi1) ? (tb |= 8u, ei1) : oi1;
            int32_t oi2 = H_p[idx] - oe2, ei2 = I2_p[idx] - GAP_EXT2;
            int32_t ins2 = (ei2 > oi2) ? (tb |= 32u, ei2) : oi2;
            I1_c[idx] = ins1; I2_c[idx] = ins2;
            D1_c[idx] = D2_c[idx] = NEG_INF;
            if (ins1 >= ins2) { H_c[idx] = ins1; tb |= 1u; }
            else { H_c[idx] = ins2; tb |= 3u; }
            tr[0 - i0] = tb;
        }

        int32_t simd_beg = std::max(i0, 1);
        int32_t simd_end = (a <= nu && i1 == static_cast<int32_t>(a)) ? (i1 - 1) : i1;
        int32_t i = simd_beg;

#if defined(__AVX512F__) && defined(__AVX512BW__)
        const __m512i v5_oe1 = _mm512_set1_epi32(oe1);
        const __m512i v5_e1  = _mm512_set1_epi32(GAP_EXT1);
        const __m512i v5_oe2 = _mm512_set1_epi32(oe2);
        const __m512i v5_e2  = _mm512_set1_epi32(GAP_EXT2);
        const __m512i v5_mat = _mm512_set1_epi32(SCORE_MATCH);
        const __m512i v5_mis = _mm512_set1_epi32(SCORE_MISMATCH);
        const __m512i v5_amb = _mm512_set1_epi32(SCORE_AMBIG);
        const __m512i v5_zero = _mm512_setzero_si512();
        const __m512i v5_one  = _mm512_set1_epi32(1);
        const __m512i v5_two  = _mm512_set1_epi32(2);
        const __m512i v5_three = _mm512_set1_epi32(3);
        const __m512i v5_four_src = _mm512_set1_epi32(4);

        for (; i + 16 <= simd_end + 1; i += 16) {
            const size_t idx = static_cast<size_t>(i + PAD);
            __m512i hp_same = _mm512_loadu_si512(&H_p[idx]);
            __m512i oi1 = _mm512_sub_epi32(hp_same, v5_oe1);
            __m512i ei1 = _mm512_sub_epi32(_mm512_loadu_si512(&I1_p[idx]), v5_e1);
            __mmask16 gt_i1 = _mm512_cmpgt_epi32_mask(ei1, oi1);
            __m512i ins1 = _mm512_max_epi32(ei1, oi1);
            _mm512_storeu_si512(&I1_c[idx], ins1);

            __m512i oi2 = _mm512_sub_epi32(hp_same, v5_oe2);
            __m512i ei2 = _mm512_sub_epi32(_mm512_loadu_si512(&I2_p[idx]), v5_e2);
            __mmask16 gt_i2 = _mm512_cmpgt_epi32_mask(ei2, oi2);
            __m512i ins2 = _mm512_max_epi32(ei2, oi2);
            _mm512_storeu_si512(&I2_c[idx], ins2);

            __m512i hp_prev = _mm512_loadu_si512(&H_p[idx - 1]);
            __m512i od1 = _mm512_sub_epi32(hp_prev, v5_oe1);
            __m512i ed1 = _mm512_sub_epi32(_mm512_loadu_si512(&D1_p[idx - 1]), v5_e1);
            __mmask16 gt_d1 = _mm512_cmpgt_epi32_mask(ed1, od1);
            __m512i del1 = _mm512_max_epi32(ed1, od1);
            _mm512_storeu_si512(&D1_c[idx], del1);

            __m512i od2 = _mm512_sub_epi32(hp_prev, v5_oe2);
            __m512i ed2 = _mm512_sub_epi32(_mm512_loadu_si512(&D2_p[idx - 1]), v5_e2);
            __mmask16 gt_d2 = _mm512_cmpgt_epi32_mask(ed2, od2);
            __m512i del2 = _mm512_max_epi32(ed2, od2);
            _mm512_storeu_si512(&D2_c[idx], del2);

            __m128i ub16 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(&u_pad[idx]));
            __m128i vb16 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(&v_rev[static_cast<int32_t>(nv) - static_cast<int32_t>(a) + i + PAD]));
            __m512i vu = _mm512_cvtepu8_epi32(ub16);
            __m512i vv = _mm512_cvtepu8_epi32(vb16);
            __mmask16 is_amb = _mm512_cmpgt_epi32_mask(vu, v5_three) | _mm512_cmpgt_epi32_mask(vv, v5_three);
            __mmask16 is_eq  = _mm512_cmpeq_epi32_mask(vu, vv);
            __m512i sub_sc = _mm512_mask_blend_epi32(is_eq, v5_mis, v5_mat);
            sub_sc = _mm512_mask_blend_epi32(is_amb, sub_sc, v5_amb);

            __m512i best = _mm512_add_epi32(_mm512_loadu_si512(&H_pp[idx - 1]), sub_sc);
            __m512i src = v5_zero;

            __mmask16 m1 = _mm512_cmpgt_epi32_mask(ins1, best);
            best = _mm512_max_epi32(best, ins1); src = _mm512_mask_blend_epi32(m1, src, v5_one);
            __mmask16 m2 = _mm512_cmpgt_epi32_mask(del1, best);
            best = _mm512_max_epi32(best, del1); src = _mm512_mask_blend_epi32(m2, src, v5_two);
            __mmask16 m3 = _mm512_cmpgt_epi32_mask(ins2, best);
            best = _mm512_max_epi32(best, ins2); src = _mm512_mask_blend_epi32(m3, src, v5_three);
            __mmask16 m4 = _mm512_cmpgt_epi32_mask(del2, best);
            best = _mm512_max_epi32(best, del2); src = _mm512_mask_blend_epi32(m4, src, v5_four_src);

            _mm512_storeu_si512(&H_c[idx], best);

            __m512i tb32 = src;
            tb32 = _mm512_mask_or_epi32(tb32, gt_i1, tb32, _mm512_set1_epi32(8));
            tb32 = _mm512_mask_or_epi32(tb32, gt_d1, tb32, _mm512_set1_epi32(16));
            tb32 = _mm512_mask_or_epi32(tb32, gt_i2, tb32, _mm512_set1_epi32(32));
            tb32 = _mm512_mask_or_epi32(tb32, gt_d2, tb32, _mm512_set1_epi32(64));
            __m128i tb8 = _mm512_cvtepi32_epi8(tb32);
            _mm_storeu_si128(reinterpret_cast<__m128i*>(&tr[i - i0]), tb8);
        }
#endif
#if defined(__AVX2__)
        const __m256i v_oe1 = _mm256_set1_epi32(oe1);
        const __m256i v_e1  = _mm256_set1_epi32(GAP_EXT1);
        const __m256i v_oe2 = _mm256_set1_epi32(oe2);
        const __m256i v_e2  = _mm256_set1_epi32(GAP_EXT2);
        const __m256i v_mat = _mm256_set1_epi32(SCORE_MATCH);
        const __m256i v_mis = _mm256_set1_epi32(SCORE_MISMATCH);
        const __m256i v_amb = _mm256_set1_epi32(SCORE_AMBIG);
        const __m256i v_zero = _mm256_setzero_si256();
        const __m256i v_one  = _mm256_set1_epi32(1);
        const __m256i v_two  = _mm256_set1_epi32(2);
        const __m256i v_three = _mm256_set1_epi32(3);
        const __m256i v_four_src = _mm256_set1_epi32(4);

        for (; i + 8 <= simd_end + 1; i += 8) {
            const size_t idx = static_cast<size_t>(i + PAD);
            __m256i hp_same = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(&H_p[idx]));
            __m256i oi1 = _mm256_sub_epi32(hp_same, v_oe1);
            __m256i ei1 = _mm256_sub_epi32(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(&I1_p[idx])), v_e1);
            __m256i gt_i1 = _mm256_cmpgt_epi32(ei1, oi1);
            __m256i ins1 = _mm256_max_epi32(ei1, oi1);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(&I1_c[idx]), ins1);

            __m256i oi2 = _mm256_sub_epi32(hp_same, v_oe2);
            __m256i ei2 = _mm256_sub_epi32(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(&I2_p[idx])), v_e2);
            __m256i gt_i2 = _mm256_cmpgt_epi32(ei2, oi2);
            __m256i ins2 = _mm256_max_epi32(ei2, oi2);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(&I2_c[idx]), ins2);

            __m256i hp_prev = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(&H_p[idx - 1]));
            __m256i od1 = _mm256_sub_epi32(hp_prev, v_oe1);
            __m256i ed1 = _mm256_sub_epi32(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(&D1_p[idx - 1])), v_e1);
            __m256i gt_d1 = _mm256_cmpgt_epi32(ed1, od1);
            __m256i del1 = _mm256_max_epi32(ed1, od1);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(&D1_c[idx]), del1);

            __m256i od2 = _mm256_sub_epi32(hp_prev, v_oe2);
            __m256i ed2 = _mm256_sub_epi32(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(&D2_p[idx - 1])), v_e2);
            __m256i gt_d2 = _mm256_cmpgt_epi32(ed2, od2);
            __m256i del2 = _mm256_max_epi32(ed2, od2);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(&D2_c[idx]), del2);

            __m128i ub8 = _mm_loadl_epi64(reinterpret_cast<const __m128i*>(&u_pad[idx]));
            __m128i vb8 = _mm_loadl_epi64(reinterpret_cast<const __m128i*>(&v_rev[static_cast<int32_t>(nv) - static_cast<int32_t>(a) + i + PAD]));
            __m256i vu = _mm256_cvtepu8_epi32(ub8);
            __m256i vv = _mm256_cvtepu8_epi32(vb8);
            __m256i is_amb = _mm256_or_si256(_mm256_cmpgt_epi32(vu, v_three), _mm256_cmpgt_epi32(vv, v_three));
            __m256i is_eq = _mm256_cmpeq_epi32(vu, vv);
            __m256i sub_sc = _mm256_blendv_epi8(v_mis, v_mat, is_eq);
            sub_sc = _mm256_blendv_epi8(sub_sc, v_amb, is_amb);

            __m256i best = _mm256_add_epi32(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(&H_pp[idx - 1])), sub_sc);
            __m256i src = v_zero;

            __m256i m1 = _mm256_cmpgt_epi32(ins1, best);
            best = _mm256_max_epi32(best, ins1); src = _mm256_blendv_epi8(src, v_one, m1);

            __m256i m2 = _mm256_cmpgt_epi32(del1, best);
            best = _mm256_max_epi32(best, del1); src = _mm256_blendv_epi8(src, v_two, m2);

            __m256i m3 = _mm256_cmpgt_epi32(ins2, best);
            best = _mm256_max_epi32(best, ins2); src = _mm256_blendv_epi8(src, v_three, m3);

            __m256i m4 = _mm256_cmpgt_epi32(del2, best);
            best = _mm256_max_epi32(best, del2); src = _mm256_blendv_epi8(src, v_four_src, m4);

            _mm256_storeu_si256(reinterpret_cast<__m256i*>(&H_c[idx]), best);

            __m256i tb32 = src;
            tb32 = _mm256_or_si256(tb32, _mm256_and_si256(gt_i1, _mm256_set1_epi32(8)));
            tb32 = _mm256_or_si256(tb32, _mm256_and_si256(gt_d1, _mm256_set1_epi32(16)));
            tb32 = _mm256_or_si256(tb32, _mm256_and_si256(gt_i2, _mm256_set1_epi32(32)));
            tb32 = _mm256_or_si256(tb32, _mm256_and_si256(gt_d2, _mm256_set1_epi32(64)));
            alignas(32) int32_t tb_arr[8];
            _mm256_store_si256(reinterpret_cast<__m256i*>(tb_arr), tb32);
            for (int k = 0; k < 8; ++k) tr[(i - i0) + k] = static_cast<uint8_t>(tb_arr[k]);
        }
#endif
        for (; i <= simd_end; ++i) {
            const size_t idx = static_cast<size_t>(i + PAD);
            uint8_t tb = 0;
            int32_t oi1 = H_p[idx] - oe1, ei1 = I1_p[idx] - GAP_EXT1;
            int32_t ins1 = (ei1 > oi1) ? (tb |= 8u, ei1) : oi1;
            int32_t oi2 = H_p[idx] - oe2, ei2 = I2_p[idx] - GAP_EXT2;
            int32_t ins2 = (ei2 > oi2) ? (tb |= 32u, ei2) : oi2;
            I1_c[idx] = ins1; I2_c[idx] = ins2;

            int32_t od1 = H_p[idx - 1] - oe1, ed1 = D1_p[idx - 1] - GAP_EXT1;
            int32_t del1 = (ed1 > od1) ? (tb |= 16u, ed1) : od1;
            int32_t od2 = H_p[idx - 1] - oe2, ed2 = D2_p[idx - 1] - GAP_EXT2;
            int32_t del2 = (ed2 > od2) ? (tb |= 64u, ed2) : od2;
            D1_c[idx] = del1; D2_c[idx] = del2;

            uint8_t bu = u[i - 1], bv = v[a - i - 1];
            int32_t sc = (bu < 4 && bv < 4) ? ((bu == bv) ? SCORE_MATCH : SCORE_MISMATCH) : SCORE_AMBIG;
            int32_t best = H_pp[idx - 1] + sc;
            uint8_t src = 0;
            if (ins1 > best) { best = ins1; src = 1; }
            if (del1 > best) { best = del1; src = 2; }
            if (ins2 > best) { best = ins2; src = 3; }
            if (del2 > best) { best = del2; src = 4; }
            H_c[idx] = best;
            tr[i - i0] = static_cast<uint8_t>(tb | src);
        }

        if (a <= nu && i1 == static_cast<int32_t>(a)) {
            int32_t ia = static_cast<int32_t>(a);
            size_t idx = static_cast<size_t>(ia + PAD);
            if (free_u_start) {
                H_c[idx] = 0; I1_c[idx] = I2_c[idx] = D1_c[idx] = D2_c[idx] = NEG_INF;
                tr[ia - i0] = 0;
            } else {
                int32_t g1 = -(GAP_OPEN1 + ia * GAP_EXT1);
                int32_t g2 = -(GAP_OPEN2 + ia * GAP_EXT2);
                I1_c[idx] = I2_c[idx] = NEG_INF; D1_c[idx] = g1; D2_c[idx] = g2;
                if (g1 >= g2) { H_c[idx] = g1; tr[ia - i0] = static_cast<uint8_t>(2 | ((ia > 1) ? 16 : 0)); }
                else { H_c[idx] = g2; tr[ia - i0] = static_cast<uint8_t>(4 | ((ia > 1) ? 64 : 0)); }
            }
        }

        for (int32_t k = i1 + 1; k < i1 + 17 && static_cast<size_t>(k + PAD) < stride; ++k) {
            H_c[k + PAD] = I1_c[k + PAD] = D1_c[k + PAD] = I2_c[k + PAD] = D2_c[k + PAD] = NEG_INF;
        }

        if (allow_q_end_clip && free_u_end) {
            for (int32_t k = i0; k <= i1; ++k) {
                int32_t kj = static_cast<int32_t>(a) - k;
                if (kj >= 0 && kj <= static_cast<int32_t>(nv) && H_c[k + PAD] > best_end_sc) {
                    best_end_sc = H_c[k + PAD]; best_end_i = k; best_end_j = kj;
                }
            }
        } else if (a >= nv) {
            int32_t ti = static_cast<int32_t>(a - nv);
            if (ti >= i0 && ti <= i1) {
                int32_t sc = H_c[ti + PAD];
                if (!free_u_end) { if (ti == static_cast<int32_t>(nu)) { best_end_sc = sc; best_end_i = ti; best_end_j = static_cast<int32_t>(nv); } }
                else if (sc > best_end_sc) { best_end_sc = sc; best_end_i = ti; best_end_j = static_cast<int32_t>(nv); }
            }
        }

        std::swap(H_pp, H_p); std::swap(H_p, H_c);
        std::swap(I1_p, I1_c); std::swap(D1_p, D1_c);
        std::swap(I2_p, I2_c); std::swap(D2_p, D2_c);
        if (a >= 2) {
            for (int32_t k = spans[a - 2].i0; k <= spans[a - 2].i1; ++k)
                H_c[k + PAD] = I1_c[k + PAD] = D1_c[k + PAD] = I2_c[k + PAD] = D2_c[k + PAD] = NEG_INF;
        }
    }

    out_u_end = static_cast<uint32_t>(best_end_i);
    if (out_v_end) *out_v_end = static_cast<uint32_t>(best_end_j);
    int32_t ci = best_end_i, cj = best_end_j;
    uint8_t state = 0;
    std::vector<uint32_t> rev_cig;
    rev_cig.reserve(nv / 4 + 8);
    auto push_rev = [&](uint32_t op) {
        if (!rev_cig.empty() && cigar_op(rev_cig.back()) == op)
            rev_cig.back() = make_cigar_op(cigar_len(rev_cig.back()) + 1, op);
        else
            rev_cig.push_back(make_cigar_op(1, op));
    };
    while (cj > 0 || (!free_u_start && ci > 0)) {
        if (cj == 0 && !free_u_start && ci > 0) { push_rev(CIG_D); --ci; continue; }
        uint32_t ca = static_cast<uint32_t>(ci + cj);
        uint8_t tb = trace[spans[ca].off + (ci - spans[ca].i0)];
        if (state == 0) state = tb & 7u;
        if (state == 0) { push_rev(CIG_M); --ci; --cj; }
        else if (state == 1) { push_rev(CIG_I); state = (tb & 8u) ? 1 : 0; --cj; }
        else if (state == 2) { push_rev(CIG_D); state = (tb & 16u) ? 2 : 0; --ci; }
        else if (state == 3) { push_rev(CIG_I); state = (tb & 32u) ? 3 : 0; --cj; }
        else { push_rev(CIG_D); state = (tb & 64u) ? 4 : 0; --ci; }
    }
    out_u_start = static_cast<uint32_t>(ci);
    out_cigar.assign(rev_cig.rbegin(), rev_cig.rend());
}



// ============================================================================
// Exact Penalty-Dual 2-Piece Convex Affine Wavefront Aligner (O(N + P^2))
// ============================================================================
// Exact duality: Penalty P = 2*(du + dv) - Score >= 0:
//   Match:    du=1, dv=1, Score=+4  => dP = 0
//   Mismatch: du=1, dv=1, Score=-8  => dP = 12
//   Gap1(g):  du+dv=g, Score=-(8+4g)=> dP = 8 + 6*g (open+1 = 14, ext = 6)
//   Gap2(g):  du+dv=g, Score=-(48+g)=> dP = 48 + 3*g (open+1 = 51, ext = 3)
// Returns true if optimal alignment has penalty <= P_MAX (108), writing exact CIGAR!
inline bool wfa_2piece_global(const uint8_t* u, uint32_t nu,
                              const uint8_t* v, uint32_t nv,
                              std::vector<uint32_t>& out_cigar) {
    out_cigar.clear();
    if (nu == 0 && nv == 0) return true;
    if (nu == 0) { push_cigar(out_cigar, nv, CIG_I); return true; }
    if (nv == 0) { push_cigar(out_cigar, nu, CIG_D); return true; }

    const int32_t k_end = static_cast<int32_t>(nu) - static_cast<int32_t>(nv);
    // Quick check: minimum possible penalty to reach diagonal k_end is min(14+6*(|k|-1), 51+3*(|k|-1))
    const int32_t ak = std::abs(k_end);
    const int32_t min_k_pen = (ak == 0) ? 0 : std::min(8 + 6 * ak, 48 + 3 * ak);
    constexpr int32_t P_MAX = 108;
    if (min_k_pen > P_MAX) return false;

    // Fast SIMD check that neither u nor v contains N (4); if N present, fall back to general SIMD DP
    for (uint32_t i = 0; i < nu; ++i) if (u[i] >= 4) return false;
    for (uint32_t j = 0; j < nv; ++j) if (v[j] >= 4) return false;

    // P=0 check: exact match!
    if (k_end == 0) {
        uint32_t l0 = fast_lcp04(u, v, nu);
        if (l0 == nu) {
            push_cigar(out_cigar, nu, CIG_M);
            return true;
        }
    }

    // Diagonals bounded within [-K_LIM, +K_LIM] where K_LIM <= (P_MAX - 8)/6 or (P_MAX - 48)/3 = 20!
    constexpr int32_t K_LIM = 24;
    constexpr int32_t K_OFF = K_LIM + 2;
    constexpr int32_t K_STRIDE = 2 * K_OFF + 1; // 53 ints per wavefront = 212 bytes (fits in L1 cache!)

    struct WfaScratch {
        std::array<int32_t, (P_MAX + 1) * K_STRIDE> M, M0, I1, D1, I2, D2;
        std::array<int8_t, P_MAX + 1> k_lo, k_hi;
        std::array<uint8_t, P_MAX + 1> active;
    };
    thread_local WfaScratch ws;

    ws.active.fill(0);
    auto idx = [](int32_t p, int32_t k) constexpr noexcept -> size_t {
        return static_cast<size_t>(p * K_STRIDE + (k + K_OFF));
    };

    auto clear_wf = [&](int32_t p, int32_t lo, int32_t hi) {
        for (int32_t k = lo - 2; k <= hi + 2; ++k) {
            size_t z = idx(p, k);
            ws.M[z] = ws.M0[z] = ws.I1[z] = ws.D1[z] = ws.I2[z] = ws.D2[z] = -2;
        }
    };

    // Initialize p = 0 at k = 0
    clear_wf(0, 0, 0);
    ws.k_lo[0] = 0; ws.k_hi[0] = 0; ws.active[0] = 2;
    ws.M0[idx(0, 0)] = 0;
    uint32_t lcp0 = fast_lcp04(u, v, std::min(nu, nv));
    ws.M[idx(0, 0)] = static_cast<int32_t>(lcp0);
    if (k_end == 0 && lcp0 == nu) {
        push_cigar(out_cigar, nu, CIG_M);
        return true;
    }
    if (12 <= P_MAX) ws.active[12] = 1;
    if (14 <= P_MAX) ws.active[14] = 1;
    if (51 <= P_MAX) ws.active[51] = 1;

    int32_t solved_p = -1;
    for (int32_t p = 1; p <= P_MAX; ++p) {
        if (!ws.active[p]) continue;

        int32_t lo = K_LIM + 1, hi = -(K_LIM + 1);
        auto expand_bounds = [&](int32_t sp, int32_t dk) {
            if (sp >= 0 && ws.active[sp] == 2) {
                lo = std::min<int32_t>(lo, ws.k_lo[sp] + dk);
                hi = std::max<int32_t>(hi, ws.k_hi[sp] + dk);
            }
        };
        expand_bounds(p - 12, 0);
        expand_bounds(p - 14, -1); expand_bounds(p - 14, +1);
        expand_bounds(p - 6,  -1); expand_bounds(p - 6,  +1);
        expand_bounds(p - 51, -1); expand_bounds(p - 51, +1);
        expand_bounds(p - 3,  -1); expand_bounds(p - 3,  +1);

        lo = std::max<int32_t>(lo, -K_LIM);
        hi = std::min<int32_t>(hi,  K_LIM);
        if (lo > hi) continue;

        clear_wf(p, lo, hi);
        bool any_valid = false;
        int32_t real_lo = hi + 1, real_hi = lo - 1;

        for (int32_t k = lo; k <= hi; ++k) {
            // Admissible remaining diagonal lower bound: inside an open Gap2 (I2/D2), reaching k_end costs >= 3 * |k - k_end|
            int32_t rem_k = std::abs(k - k_end);
            if (p + 3 * rem_k > P_MAX) continue;

            const size_t zk = idx(p, k);
            int32_t i_ins1 = -2, i_del1 = -2, i_ins2 = -2, i_del2 = -2, i_sub = -2;

            // Mismatch from (p - 12, k): (i_prev, j_prev) -> (i_prev + 1, j_prev + 1)
            if (p >= 12 && ws.active[p - 12] == 2 && k >= ws.k_lo[p - 12] && k <= ws.k_hi[p - 12]) {
                int32_t ip = ws.M[idx(p - 12, k)];
                int32_t jp = ip - k;
                if (ip >= 0 && ip < static_cast<int32_t>(nu) && jp >= 0 && jp < static_cast<int32_t>(nv)) {
                    i_sub = ip + 1;
                }
            }

            // Insertion I1 from k + 1: (i_prev, j_prev) -> (i_prev, j_prev + 1)
            if (k + 1 <= K_LIM) {
                int32_t open1 = -2, ext1 = -2;
                if (p >= 14 && ws.active[p - 14] == 2 && k + 1 >= ws.k_lo[p - 14] && k + 1 <= ws.k_hi[p - 14]) {
                    int32_t ip = ws.M[idx(p - 14, k + 1)];
                    int32_t jp = ip - (k + 1);
                    if (ip >= 0 && ip <= static_cast<int32_t>(nu) && jp >= 0 && jp < static_cast<int32_t>(nv)) open1 = ip;
                }
                if (p >= 6 && ws.active[p - 6] == 2 && k + 1 >= ws.k_lo[p - 6] && k + 1 <= ws.k_hi[p - 6]) {
                    int32_t ip = ws.I1[idx(p - 6, k + 1)];
                    int32_t jp = ip - (k + 1);
                    if (ip >= 0 && ip <= static_cast<int32_t>(nu) && jp >= 0 && jp < static_cast<int32_t>(nv)) ext1 = ip;
                }
                i_ins1 = std::max(open1, ext1);

                int32_t open2 = -2, ext2 = -2;
                if (p >= 51 && ws.active[p - 51] == 2 && k + 1 >= ws.k_lo[p - 51] && k + 1 <= ws.k_hi[p - 51]) {
                    int32_t ip = ws.M[idx(p - 51, k + 1)];
                    int32_t jp = ip - (k + 1);
                    if (ip >= 0 && ip <= static_cast<int32_t>(nu) && jp >= 0 && jp < static_cast<int32_t>(nv)) open2 = ip;
                }
                if (p >= 3 && ws.active[p - 3] == 2 && k + 1 >= ws.k_lo[p - 3] && k + 1 <= ws.k_hi[p - 3]) {
                    int32_t ip = ws.I2[idx(p - 3, k + 1)];
                    int32_t jp = ip - (k + 1);
                    if (ip >= 0 && ip <= static_cast<int32_t>(nu) && jp >= 0 && jp < static_cast<int32_t>(nv)) ext2 = ip;
                }
                i_ins2 = std::max(open2, ext2);
            }

            // Deletion D1 from k - 1: (i_prev, j_prev) -> (i_prev + 1, j_prev)
            if (k - 1 >= -K_LIM) {
                int32_t open1 = -2, ext1 = -2;
                if (p >= 14 && ws.active[p - 14] == 2 && k - 1 >= ws.k_lo[p - 14] && k - 1 <= ws.k_hi[p - 14]) {
                    int32_t ip = ws.M[idx(p - 14, k - 1)];
                    int32_t jp = ip - (k - 1);
                    if (ip >= 0 && ip < static_cast<int32_t>(nu) && jp >= 0 && jp <= static_cast<int32_t>(nv)) open1 = ip + 1;
                }
                if (p >= 6 && ws.active[p - 6] == 2 && k - 1 >= ws.k_lo[p - 6] && k - 1 <= ws.k_hi[p - 6]) {
                    int32_t ip = ws.D1[idx(p - 6, k - 1)];
                    int32_t jp = ip - (k - 1);
                    if (ip >= 0 && ip < static_cast<int32_t>(nu) && jp >= 0 && jp <= static_cast<int32_t>(nv)) ext1 = ip + 1;
                }
                i_del1 = std::max(open1, ext1);

                int32_t open2 = -2, ext2 = -2;
                if (p >= 51 && ws.active[p - 51] == 2 && k - 1 >= ws.k_lo[p - 51] && k - 1 <= ws.k_hi[p - 51]) {
                    int32_t ip = ws.M[idx(p - 51, k - 1)];
                    int32_t jp = ip - (k - 1);
                    if (ip >= 0 && ip < static_cast<int32_t>(nu) && jp >= 0 && jp <= static_cast<int32_t>(nv)) open2 = ip + 1;
                }
                if (p >= 3 && ws.active[p - 3] == 2 && k - 1 >= ws.k_lo[p - 3] && k - 1 <= ws.k_hi[p - 3]) {
                    int32_t ip = ws.D2[idx(p - 3, k - 1)];
                    int32_t jp = ip - (k - 1);
                    if (ip >= 0 && ip < static_cast<int32_t>(nu) && jp >= 0 && jp <= static_cast<int32_t>(nv)) ext2 = ip + 1;
                }
                i_del2 = std::max(open2, ext2);
            }

            ws.I1[zk] = i_ins1; ws.D1[zk] = i_del1;
            ws.I2[zk] = i_ins2; ws.D2[zk] = i_del2;

            int32_t m0 = std::max({i_sub, i_ins1, i_del1, i_ins2, i_del2});
            if (m0 >= 0) {
                int32_t j0 = m0 - k;
                if (m0 <= static_cast<int32_t>(nu) && j0 >= 0 && j0 <= static_cast<int32_t>(nv)) {
                    ws.M0[zk] = m0;
                    uint32_t rem = std::min(nu - static_cast<uint32_t>(m0), nv - static_cast<uint32_t>(j0));
                    int32_t m_ext = m0 + static_cast<int32_t>(fast_lcp04(u + m0, v + j0, rem));
                    ws.M[zk] = m_ext;
                    any_valid = true;
                    real_lo = std::min(real_lo, k);
                    real_hi = std::max(real_hi, k);
                    if (k == k_end && m_ext == static_cast<int32_t>(nu)) {
                        solved_p = p;
                    }
                }
            } else if (i_ins1 >= 0 || i_del1 >= 0 || i_ins2 >= 0 || i_del2 >= 0) {
                any_valid = true;
                real_lo = std::min(real_lo, k);
                real_hi = std::max(real_hi, k);
            }
        }

        if (any_valid) {
            ws.active[p] = 2;
            ws.k_lo[p] = static_cast<int8_t>(real_lo);
            ws.k_hi[p] = static_cast<int8_t>(real_hi);
            for (int32_t step : {3, 6, 12, 14, 51}) {
                if (p + step <= P_MAX && !ws.active[p + step]) ws.active[p + step] = 1;
            }
        }
        if (solved_p >= 0) break;
    }

    if (solved_p < 0) return false;

    // Exact wavefront traceback from (p = solved_p, k = k_end, state = 0 [M])
    int32_t cp = solved_p, ck = k_end;
    int state = 0; // 0=M, 1=I1, 2=D1, 3=I2, 4=D2
    std::vector<uint32_t> rev_cig;
    rev_cig.reserve(32);
    auto push_rev = [&](uint32_t len, uint32_t op) {
        if (len == 0) return;
        if (!rev_cig.empty() && cigar_op(rev_cig.back()) == op)
            rev_cig.back() = make_cigar_op(cigar_len(rev_cig.back()) + len, op);
        else
            rev_cig.push_back(make_cigar_op(len, op));
    };

    uint32_t steps = 0;
    while (cp > 0 || ck != 0) {
        if (cp < 0 || ck < -K_LIM || ck > K_LIM || ++steps > nu + nv + 256) return false;
        size_t z = idx(cp, ck);
        if (state == 0) {
            int32_t m_ext = ws.M[z];
            int32_t m0 = ws.M0[z];
            if (m_ext > m0) push_rev(static_cast<uint32_t>(m_ext - m0), CIG_M);
            if (cp == 0 && ck == 0) break;

            // Match predecessor of m0
            if (cp >= 12 && ws.active[cp - 12] == 2 && ck >= ws.k_lo[cp - 12] && ck <= ws.k_hi[cp - 12] &&
                ws.M[idx(cp - 12, ck)] + 1 == m0) {
                push_rev(1, CIG_M);
                cp -= 12;
            } else if (ws.I1[z] == m0) {
                state = 1;
            } else if (ws.D1[z] == m0) {
                state = 2;
            } else if (ws.I2[z] == m0) {
                state = 3;
            } else if (ws.D2[z] == m0) {
                state = 4;
            } else {
                return false;
            }
        } else if (state == 1) {
            int32_t cur_i = ws.I1[z];
            push_rev(1, CIG_I);
            if (cp >= 6 && ws.active[cp - 6] == 2 && ck + 1 >= ws.k_lo[cp - 6] && ck + 1 <= ws.k_hi[cp - 6] &&
                ws.I1[idx(cp - 6, ck + 1)] == cur_i) {
                cp -= 6; ck += 1; state = 1;
            } else {
                cp -= 14; ck += 1; state = 0;
            }
        } else if (state == 2) {
            int32_t cur_i = ws.D1[z];
            push_rev(1, CIG_D);
            if (cp >= 6 && ws.active[cp - 6] == 2 && ck - 1 >= ws.k_lo[cp - 6] && ck - 1 <= ws.k_hi[cp - 6] &&
                ws.D1[idx(cp - 6, ck - 1)] + 1 == cur_i) {
                cp -= 6; ck -= 1; state = 2;
            } else {
                cp -= 14; ck -= 1; state = 0;
            }
        } else if (state == 3) {
            int32_t cur_i = ws.I2[z];
            push_rev(1, CIG_I);
            if (cp >= 3 && ws.active[cp - 3] == 2 && ck + 1 >= ws.k_lo[cp - 3] && ck + 1 <= ws.k_hi[cp - 3] &&
                ws.I2[idx(cp - 3, ck + 1)] == cur_i) {
                cp -= 3; ck += 1; state = 3;
            } else {
                cp -= 51; ck += 1; state = 0;
            }
        } else {
            int32_t cur_i = ws.D2[z];
            push_rev(1, CIG_D);
            if (cp >= 3 && ws.active[cp - 3] == 2 && ck - 1 >= ws.k_lo[cp - 3] && ck - 1 <= ws.k_hi[cp - 3] &&
                ws.D2[idx(cp - 3, ck - 1)] + 1 == cur_i) {
                cp -= 3; ck -= 1; state = 4;
            } else {
                cp -= 51; ck -= 1; state = 0;
            }
        }
    }
    // Emit initial LCP matches at (p=0, k=0)
    int32_t m_init = ws.M[idx(0, 0)];
    if (m_init > 0) push_rev(static_cast<uint32_t>(m_init), CIG_M);

    out_cigar.assign(rev_cig.rbegin(), rev_cig.rend());
    return true;
}

inline void align_global_gap_fast(const uint8_t* u, uint32_t nu,
                                  const uint8_t* v, uint32_t nv,
                                  int32_t band_extra,
                                  std::vector<uint32_t>& out_cigar) {
    out_cigar.clear();
    if (nu == 0 && nv == 0) return;
    if (nu == 0) { push_cigar(out_cigar, nv, CIG_I); return; }
    if (nv == 0) { push_cigar(out_cigar, nu, CIG_D); return; }

    if (nu == nv) {
        int32_t mm = fast_hamming_mismatches(u, v, nu);
        if (mm <= 2) {
            push_cigar(out_cigar, nv, CIG_M);
            return;
        }
    }

    uint32_t min_len = std::min(nu, nv);
    uint32_t pref = fast_lcp04(u, v, min_len);
    if (pref > 4) pref -= 2; else pref = 0;

    uint32_t rem_u = nu - pref, rem_v = nv - pref;
    uint32_t suff = 0;
    while (suff < std::min(rem_u, rem_v)) {
        uint8_t bu = u[nu - 1 - suff], bv = v[nv - 1 - suff];
        if (bu >= 4 || bu != bv) break;
        ++suff;
    }
    if (suff > 4) suff -= 2; else suff = 0;

    if (pref > 0) push_cigar(out_cigar, pref, CIG_M);
    uint32_t core_u = nu - pref - suff;
    uint32_t core_v = nv - pref - suff;
    if (core_u > 0 || core_v > 0) {
        std::vector<uint32_t> mid_cig;
        if (!wfa_2piece_global(u + pref, core_u, v + pref, core_v, mid_cig)) {
            uint32_t us = 0, ue = 0;
            dp_2piece_banded_simd(u + pref, core_u, v + pref, core_v, false, false, band_extra, us, ue, mid_cig);
        }
        for (uint32_t c : mid_cig) push_cigar(out_cigar, cigar_len(c), cigar_op(c));
    }
    if (suff > 0) push_cigar(out_cigar, suff, CIG_M);
}

inline void align_window_forward(const uint8_t* u, uint32_t nu,
                                 const uint8_t* v, uint32_t nv,
                                 const std::vector<std::pair<uint32_t, uint32_t>>& rel_anchors,
                                 bool allow_end_clip,
                                 AlignResult& out) {
    out = AlignResult{};
    if (nv == 0 || nu == 0) return;

    // Fast gapless SIMD Hamming + tight symmetric anchor-band path for short/medium reads!
    if (!rel_anchors.empty() && nv <= 400) {
        int64_t d_min = INT64_MAX, d_max = INT64_MIN;
        for (const auto& [au, av] : rel_anchors) {
            int64_t d = static_cast<int64_t>(au) - static_cast<int64_t>(av);
            d_min = std::min(d_min, d);
            d_max = std::max(d_max, d);
        }
        if (d_min == d_max && d_min >= 0 && d_min + nv <= nu) {
            uint32_t u0 = static_cast<uint32_t>(d_min);
            int32_t mm = fast_hamming_mismatches(u + u0, v, nv);
            if (mm == 0) {
                out.u_start = u0;
                out.u_end = u0 + nv;
                push_cigar(out.cigar, nv, CIG_M);
                finalize_align_stats(u, v, out);
                return;
            }
        }
        if (!allow_end_clip) {
            uint32_t sub_s = static_cast<uint32_t>(std::max<int64_t>(0, d_min - 24));
            uint32_t sub_e = static_cast<uint32_t>(std::min<int64_t>(nu, d_max + static_cast<int64_t>(nv) + 24));
            if (sub_e > sub_s + nv / 2) {
                uint32_t loc_s = 0, loc_e = 0;
                dp_2piece_banded_simd(u + sub_s, sub_e - sub_s, v, nv, true, true, 32, loc_s, loc_e, out.cigar);
                out.u_start = sub_s + loc_s;
                finalize_align_stats(u, v, out);
                return;
            }
        }
    }

    if (!allow_end_clip && nv <= 1000 && nu <= 2000) {
        dp_2piece_banded_simd(u, nu, v, nv, true, true, 64, out.u_start, out.u_end, out.cigar);
        finalize_align_stats(u, v, out);
        return;
    }

    // Select verified exact 11-mer anchor pins spaced >= 128 bp (works on both short & ultra-long reads!)
    std::vector<std::pair<uint32_t, uint32_t>> pins;
    for (const auto& [au, av] : rel_anchors) {
        if (au < 5 || av < 5 || au + 6 > nu || av + 6 > nv) continue;
        if (fast_hamming_mismatches(u + au - 5, v + av - 5, 11) != 0) continue;
        if (!pins.empty()) {
            if (au <= pins.back().first + 12 || av <= pins.back().second + 12) continue;
            uint32_t min_pin_sp = std::clamp<uint32_t>(nv / 6u, 24u, 192u);
            if (au - pins.back().first < min_pin_sp && av - pins.back().second < min_pin_sp) continue;
        }
        pins.emplace_back(au, av);
    }

    if (pins.empty() && allow_end_clip && nu >= 11 && nv >= 11 && nu <= 4096 && nv <= 1024) {
        // Local exact 11-mer diagonal pin finder (used when mate-rescue passes empty_pins with allow_end_clip=true)
        // Groups exact 11-mer matches by diagonal d = u_pos - v_pos, picks the densest diagonal, and emits collinear pins!
        std::vector<std::pair<uint32_t, uint32_t>> u_km;
        u_km.reserve(nu - 10);
        uint32_t km = 0;
        uint32_t valid = 0;
        for (uint32_t i = 0; i < nu; ++i) {
            if (u[i] < 4) { km = ((km << 2) | u[i]) & 0x3FFFFFu; ++valid; }
            else { valid = 0; }
            if (valid >= 11) u_km.emplace_back(km, i - 10u);
        }
        std::sort(u_km.begin(), u_km.end());
        std::vector<std::pair<int32_t, std::pair<uint32_t, uint32_t>>> dhits;
        km = 0; valid = 0;
        for (uint32_t j = 0; j < nv; ++j) {
            if (v[j] < 4) { km = ((km << 2) | v[j]) & 0x3FFFFFu; ++valid; }
            else { valid = 0; }
            if (valid >= 11) {
                uint32_t q0 = j - 10u;
                auto it = std::lower_bound(u_km.begin(), u_km.end(), std::make_pair(km, 0u));
                int cnt = 0;
                while (it != u_km.end() && it->first == km && cnt < 4) {
                    int32_t diag = static_cast<int32_t>(it->second) - static_cast<int32_t>(q0);
                    dhits.push_back({diag, {it->second + 5u, q0 + 5u}});
                    ++it; ++cnt;
                }
            }
        }
        if (!dhits.empty()) {
            std::sort(dhits.begin(), dhits.end(), [](const auto& a, const auto& b) {
                if (a.first != b.first) return a.first < b.first;
                return a.second.second < b.second.second;
            });
            size_t best_b = 0, best_e = 0, cur_b = 0;
            while (cur_b < dhits.size()) {
                size_t cur_e = cur_b + 1;
                while (cur_e < dhits.size() && dhits[cur_e].first - dhits[cur_b].first <= 16) ++cur_e;
                if (cur_e - cur_b > best_e - best_b) { best_b = cur_b; best_e = cur_e; }
                // Advance to next distinct diagonal
                int32_t d0 = dhits[cur_b].first;
                while (cur_b < dhits.size() && dhits[cur_b].first == d0) ++cur_b;
            }
            if (best_e - best_b >= 4) {
                std::vector<std::pair<uint32_t, uint32_t>> cand;
                cand.reserve(best_e - best_b);
                for (size_t k = best_b; k < best_e; ++k) cand.push_back(dhits[k].second);
                std::sort(cand.begin(), cand.end(), [](const auto& a, const auto& b) {
                    if (a.second != b.second) return a.second < b.second;
                    return a.first < b.first;
                });
                for (const auto& [au, av] : cand) {
                    if (!pins.empty() && (au <= pins.back().first + 12 || av <= pins.back().second + 12)) continue;
                    pins.emplace_back(au, av);
                }
            }
        }
    }

    if (pins.empty()) {
        uint32_t rve = nv;
        dp_2piece_banded_simd(u, nu, v, nv, true, true, 128, out.u_start, out.u_end, out.cigar, allow_end_clip, &rve);
        if (allow_end_clip && rve < nv) push_cigar(out.cigar, nv - rve, CIG_S);
        finalize_align_stats(u, v, out);
        return;
    }

    // 1. Left extension from first pin (u0, q0) backwards toward 0
    uint32_t u0 = pins.front().first, q0 = pins.front().second;
    if (q0 == 0) {
        out.u_start = u0;
    } else {
        uint32_t cap_u = std::min(u0, q0 + std::max(96u, q0 / 5));
        std::vector<uint8_t> ur(cap_u), vr(q0);
        for (uint32_t k = 0; k < cap_u; ++k) ur[k] = u[u0 - 1 - k];
        for (uint32_t k = 0; k < q0; ++k) vr[k] = v[q0 - 1 - k];
        uint32_t rus = 0, rue = 0, rve = q0;
        std::vector<uint32_t> lcig;
        bool clip_l = allow_end_clip && (q0 > std::min(200u, nv / 4u));
        dp_2piece_banded_simd(ur.data(), cap_u, vr.data(), q0, false, true, 96, rus, rue, lcig, clip_l, &rve);
        out.u_start = u0 - rue;
        if (rve < q0) push_cigar(out.cigar, q0 - rve, CIG_S);
        for (auto it = lcig.rbegin(); it != lcig.rend(); ++it) {
            push_cigar(out.cigar, cigar_len(*it), cigar_op(*it));
        }
    }

    // 2. Interior pinned inter-anchor gaps (fast SIMD LCP/LCS trim + anti-diagonal 2-piece SIMD DP!)
    for (size_t p = 0; p + 1 < pins.size(); ++p) {
        uint32_t ua = pins[p].first, qa = pins[p].second;
        uint32_t ub = pins[p + 1].first, qb = pins[p + 1].second;
        std::vector<uint32_t> gcig;
        align_global_gap_fast(u + ua, ub - ua, v + qa, qb - qa, 96, gcig);
        for (uint32_t c : gcig) push_cigar(out.cigar, cigar_len(c), cigar_op(c));
    }

    // 3. Right extension from last pin (uk, qk) to end of query nv
    uint32_t uk = pins.back().first, qk = pins.back().second;
    uint32_t q_rem = nv - qk;
    if (q_rem > 0) {
        uint32_t cap_u = std::min(nu - uk, q_rem + std::max(96u, q_rem / 5));
        uint32_t rus = 0, rue = 0, rve = q_rem;
        std::vector<uint32_t> rcig;
        bool clip_r = allow_end_clip && (q_rem > std::min(200u, nv / 4u));
        dp_2piece_banded_simd(u + uk, cap_u, v + qk, q_rem, false, true, 96, rus, rue, rcig, clip_r, &rve);
        for (uint32_t c : rcig) push_cigar(out.cigar, cigar_len(c), cigar_op(c));
        if (rve < q_rem) push_cigar(out.cigar, q_rem - rve, CIG_S);
    }

    finalize_align_stats(u, v, out);
}

// Canonical (U, V) vs (RC(U), RC(V)) Exact Involution Wrapper:
// Guarantees:
//   align(RC(U), RC(V)).cigar == reverse(align(U, V).cigar)
//   align(RC(U), RC(V)).u_start == nu - align(U, V).u_end
//   align(RC(U), RC(V)).u_end   == nu - align(U, V).u_start
inline void align_window_canonical(const uint8_t* u, uint32_t nu,
                                   const uint8_t* v, uint32_t nv,
                                   const std::vector<std::pair<uint32_t, uint32_t>>& rel_anchors,
                                   bool allow_end_clip,
                                   AlignResult& out) {
    int cmp = cmp_pair_vs_rc04(u, nu, v, nv);
    if (cmp <= 0) {
        align_window_forward(u, nu, v, nv, rel_anchors, allow_end_clip, out);
    } else {
        std::vector<uint8_t> rc_u, rc_v;
        revcomp_04(u, nu, rc_u);
        revcomp_04(v, nv, rc_v);
        std::vector<std::pair<uint32_t, uint32_t>> rc_anchors;
        rc_anchors.reserve(rel_anchors.size());
        for (auto it = rel_anchors.rbegin(); it != rel_anchors.rend(); ++it) {
            rc_anchors.emplace_back(nu - 1 - it->first, nv - 1 - it->second);
        }
        AlignResult tmp;
        align_window_forward(rc_u.data(), nu, rc_v.data(), nv, rc_anchors, allow_end_clip, tmp);
        out = std::move(tmp);
        uint32_t orig_s = out.u_start, orig_e = out.u_end;
        out.u_start = nu - orig_e;
        out.u_end = nu - orig_s;
        std::reverse(out.cigar.begin(), out.cigar.end());
    }
}

// ============================================================================
// Collinear 2-Piece Convex Anchor Chaining (Scalar Twin + AVX2 Vectorized)
// ============================================================================
inline int32_t chain_gap_penalty(int32_t dr, int32_t dq) noexcept {
    int32_t delta = std::abs(dr - dq);
    int32_t dmin = std::min(dr, dq);
    int32_t pen_indel = (delta == 0) ? 0 : (std::min(2 * delta, 32 + (delta >> 3)) + 4 * (31 - __builtin_clz(static_cast<uint32_t>(delta + 1))));
    int32_t pen_dist = dmin >> 8;
    return pen_indel + pen_dist;
}

inline void chain_dp_core(const Anchor* anc, size_t n, int32_t max_gap, int32_t max_desert,
                          bool use_simd, std::vector<int32_t>& dp, std::vector<int32_t>& pred) {
    (void)use_simd;
    dp.resize(n);
    pred.assign(n, -1);
    if (n == 0) return;

    thread_local std::vector<int32_t> r_arr, q_arr;
    r_arr.resize(n); q_arr.resize(n);
    for (size_t i = 0; i < n; ++i) {
        r_arr[i] = static_cast<int32_t>(anc[i].r_pos);
        q_arr[i] = static_cast<int32_t>(anc[i].q_pos);
    }

    const size_t MAX_BACK = 96;
    for (size_t i = 0; i < n; ++i) {
        const int32_t ri = r_arr[i];
        const int32_t qi = q_arr[i];
        const int32_t wi = anc[i].weight;
        int32_t best_sc = wi * 19;
        int32_t best_j = -1;

        size_t j_stop = (i > MAX_BACK) ? (i - MAX_BACK) : 0;
        // Find earliest j within max_gap
        while (j_stop < i && ri - r_arr[j_stop] > max_gap) ++j_stop;

        size_t j = j_stop;
#if defined(__AVX2__)
        if (use_simd && i - j >= 8) {
            const __m256i v_ri = _mm256_set1_epi32(ri);
            const __m256i v_qi = _mm256_set1_epi32(qi);
            const __m256i v_mgap = _mm256_set1_epi32(max_gap);
            const __m256i v_mdes = _mm256_set1_epi32(max_desert);
            const __m256i v_19 = _mm256_set1_epi32(19);
            const __m256i v_wi = _mm256_set1_epi32(wi);
            const __m256i v_zero = _mm256_setzero_si256();
            const __m256i v_32 = _mm256_set1_epi32(32);

            for (; j + 8 <= i; j += 8) {
                __m256i vrj = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(&r_arr[j]));
                __m256i vqj = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(&q_arr[j]));
                __m256i vdr = _mm256_sub_epi32(v_ri, vrj);
                __m256i vdq = _mm256_sub_epi32(v_qi, vqj);

                // Valid mask: dr > 0, dq > 0, dr <= max_gap, dq <= max_gap, min(dr, dq) <= max_desert
                __m256i valid = _mm256_and_si256(_mm256_cmpgt_epi32(vdr, v_zero), _mm256_cmpgt_epi32(vdq, v_zero));
                valid = _mm256_and_si256(valid, _mm256_cmpgt_epi32(_mm256_add_epi32(v_mgap, _mm256_set1_epi32(1)), vdr));
                valid = _mm256_and_si256(valid, _mm256_cmpgt_epi32(_mm256_add_epi32(v_mgap, _mm256_set1_epi32(1)), vdq));
                __m256i vdmin = _mm256_min_epi32(vdr, vdq);
                valid = _mm256_and_si256(valid, _mm256_cmpgt_epi32(_mm256_add_epi32(v_mdes, _mm256_set1_epi32(1)), vdmin));

                if (_mm256_movemask_epi8(valid) == 0) continue;

                __m256i vspan = _mm256_min_epi32(v_19, vdmin);
                __m256i vgain = _mm256_mullo_epi32(vspan, v_wi);
                __m256i vdelta = _mm256_abs_epi32(_mm256_sub_epi32(vdr, vdq));
                __m256i vp1 = _mm256_add_epi32(vdelta, vdelta);
                __m256i vp2 = _mm256_add_epi32(v_32, _mm256_srli_epi32(vdelta, 3));
                __m256i vpen_lin = _mm256_min_epi32(vp1, vp2);
                __m256i vdp = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(&dp[j]));
                __m256i vbase = _mm256_sub_epi32(_mm256_add_epi32(vdp, vgain), _mm256_add_epi32(vpen_lin, _mm256_srli_epi32(vdmin, 8)));

                alignas(32) int32_t base_arr[8], del_arr[8], m_arr[8];
                _mm256_store_si256(reinterpret_cast<__m256i*>(base_arr), vbase);
                _mm256_store_si256(reinterpret_cast<__m256i*>(del_arr), vdelta);
                _mm256_store_si256(reinterpret_cast<__m256i*>(m_arr), valid);
                for (size_t k = 0; k < 8; ++k) {
                    if (m_arr[k] == 0) continue;
                    int32_t d = del_arr[k];
                    int32_t plog = (d == 0) ? 0 : (4 * (31 - __builtin_clz(static_cast<uint32_t>(d + 1))));
                    // Note: when d == 0, vpen_lin was min(0, 32) = 0, so base_arr[k] - plog is exact!
                    int32_t sc = base_arr[k] - plog;
                    if (sc > best_sc || (sc == best_sc && static_cast<int32_t>(j + k) > best_j)) {
                        best_sc = sc;
                        best_j = static_cast<int32_t>(j + k);
                    }
                }
            }
        }
#endif
        for (; j < i; ++j) {
            int32_t dr = ri - r_arr[j];
            int32_t dq = qi - q_arr[j];
            if (dr <= 0 || dq <= 0 || dr > max_gap || dq > max_gap) continue;
            int32_t dmin = std::min(dr, dq);
            if (dmin > max_desert) continue;
            int32_t span = std::min(19, dmin);
            int32_t sc = dp[j] + span * wi - chain_gap_penalty(dr, dq);
            if (sc > best_sc || (sc == best_sc && static_cast<int32_t>(j) > best_j)) {
                best_sc = sc;
                best_j = static_cast<int32_t>(j);
            }
        }
        dp[i] = best_sc;
        pred[i] = best_j;
    }
}

// Extract disjoint chains on (cid, strand) with exact canonical reflection symmetry under RC(ref)!
inline void extract_chains_canonical(uint32_t cid, uint8_t strand, uint32_t contig_len, uint32_t q_len,
                                     std::vector<Anchor>& anchors, int32_t min_chain_score,
                                     std::vector<Chain>& out_chains) {
    if (anchors.empty()) return;
    if (anchors.size() == 1) {
        int32_t sc1 = anchors[0].weight * 19;
        if (sc1 >= min_chain_score) {
            Chain ch;
            ch.cid = cid; ch.strand = strand; ch.score = sc1;
            ch.r_first = ch.r_last = anchors[0].r_pos;
            ch.q_first = ch.q_last = anchors[0].q_pos;
            ch.anchors.push_back(anchors[0]);
            out_chains.push_back(std::move(ch));
        }
        return;
    }
    std::sort(anchors.begin(), anchors.end(), [](const Anchor& a, const Anchor& b) {
        if (a.r_pos != b.r_pos) return a.r_pos < b.r_pos;
        return a.q_pos < b.q_pos;
    });
    // Deduplicate identical (r_pos, q_pos) keeping max weight
    size_t w = 0;
    for (size_t i = 0; i < anchors.size(); ++i) {
        if (w > 0 && anchors[w - 1].r_pos == anchors[i].r_pos && anchors[w - 1].q_pos == anchors[i].q_pos) {
            anchors[w - 1].weight = std::max(anchors[w - 1].weight, anchors[i].weight);
        } else {
            anchors[w++] = anchors[i];
        }
    }
    anchors.resize(w);

    // Compare anchors vs reflected anchors (L-1-r, Q-1-q) for exact RC(ref) involution!
    bool flip = false;
    for (size_t i = 0; i < w; ++i) {
        uint32_t rf_r = contig_len - 1 - anchors[w - 1 - i].r_pos;
        uint32_t rf_q = q_len - 1 - anchors[w - 1 - i].q_pos;
        if (anchors[i].r_pos != rf_r) { flip = (rf_r < anchors[i].r_pos); break; }
        if (anchors[i].q_pos != rf_q) { flip = (rf_q < anchors[i].q_pos); break; }
    }

    struct ChainTls {
        std::vector<Anchor> work;
        std::vector<int32_t> dp, pred;
        std::vector<uint32_t> order, chain_idx;
        std::vector<uint8_t> used;
    };
    thread_local ChainTls ctls;
    auto& work = ctls.work;
    const Anchor* ptr = anchors.data();
    if (flip) {
        work.resize(w);
        for (size_t i = 0; i < w; ++i) {
            work[i] = Anchor{contig_len - 1 - anchors[w - 1 - i].r_pos,
                             q_len - 1 - anchors[w - 1 - i].q_pos,
                             anchors[w - 1 - i].weight};
        }
        ptr = work.data();
    }

    int32_t max_gap = static_cast<int32_t>(std::min<uint32_t>(12000u, std::max<uint32_t>(600u, 2u * q_len)));
    int32_t max_desert = 850;

    auto &dp = ctls.dp, &pred = ctls.pred;
    chain_dp_core(ptr, w, max_gap, max_desert, true, dp, pred);

    auto& order = ctls.order;
    order.resize(w);
    for (uint32_t i = 0; i < w; ++i) order[i] = i;
    std::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) {
        if (dp[a] != dp[b]) return dp[a] > dp[b];
        return a < b;
    });

    auto& used = ctls.used;
    used.assign(w, 0);
    auto& chain_idx = ctls.chain_idx;
    for (uint32_t end_i : order) {
        if (dp[end_i] < min_chain_score || used[end_i]) continue;
        chain_idx.clear();
        int32_t cur = static_cast<int32_t>(end_i);
        bool hit_used = false;
        while (cur >= 0) {
            if (used[cur]) { hit_used = true; break; }
            chain_idx.push_back(static_cast<uint32_t>(cur));
            cur = pred[cur];
        }
        if (hit_used) {
            // Recompute exact score of remaining unused suffix
            if (chain_idx.size() < 2) continue;
        }
        int32_t sc = 0;
        if (!hit_used) {
            sc = dp[end_i];
        } else {
            sc = ptr[chain_idx.back()].weight * 19;
            for (size_t k = chain_idx.size() - 1; k > 0; --k) {
                const auto& a0 = ptr[chain_idx[k]];
                const auto& a1 = ptr[chain_idx[k - 1]];
                int32_t dr = static_cast<int32_t>(a1.r_pos) - static_cast<int32_t>(a0.r_pos);
                int32_t dq = static_cast<int32_t>(a1.q_pos) - static_cast<int32_t>(a0.q_pos);
                sc += std::min(19, std::min(dr, dq)) * a1.weight - chain_gap_penalty(dr, dq);
            }
            if (sc < min_chain_score) continue;
        }
        for (uint32_t idx : chain_idx) used[idx] = 1;

        Chain ch;
        ch.cid = cid;
        ch.strand = strand;
        ch.score = sc;
        ch.anchors.reserve(chain_idx.size());
        if (!flip) {
            for (auto it = chain_idx.rbegin(); it != chain_idx.rend(); ++it) ch.anchors.push_back(ptr[*it]);
        } else {
            for (uint32_t idx : chain_idx) {
                ch.anchors.push_back(Anchor{contig_len - 1 - ptr[idx].r_pos,
                                            q_len - 1 - ptr[idx].q_pos,
                                            ptr[idx].weight});
            }
        }
        ch.r_first = ch.anchors.front().r_pos;
        ch.r_last  = ch.anchors.back().r_pos;
        ch.q_first = ch.anchors.front().q_pos;
        ch.q_last  = ch.anchors.back().q_pos;
        out_chains.push_back(std::move(ch));
    }
}

} // namespace stadia
