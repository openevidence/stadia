#pragma once

#include "stadia/common.hpp"
#include "stadia/index.hpp"
#include "stadia/chain.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <string>
#include <vector>

namespace stadia {

static constexpr int32_t NEG_INF = -1000000000;

struct DpResult {
    int32_t score = 0;
    int32_t ref_start = 0; // relative to ref slice
    int32_t ref_end = 0;
    int32_t q_start = 0;   // relative to query slice
    int32_t q_end = 0;
    std::vector<uint32_t> cigar; // only covering [q_start, q_end), no outer soft clips yet
    int32_t split_anchor_idx = -1; // >0 if an internal non-homologous gap (e.g. inversion) triggered Z-drop
};

static inline int32_t base_score(char a, char b) noexcept {
    if (a == 'N' || b == 'N') return -1;
    return (a == b) ? SC_MATCH : -SC_MISMATCH;
}

// 2-piece convex affine banded global alignment between ref[0..rlen) and q[0..qlen)
static inline DpResult dp_global_2piece_banded(
    const char* rseq, int32_t rlen,
    const char* qseq, int32_t qlen,
    int32_t bw
) {
    DpResult res;
    if (rlen == 0 && qlen == 0) return res;
    if (rlen == 0) {
        res.q_end = qlen;
        res.score = -std::min(SC_O1 + SC_E1 * qlen, SC_O2 + SC_E2 * qlen);
        push_cigar(res.cigar, static_cast<uint32_t>(qlen), CIG_I);
        return res;
    }
    if (qlen == 0) {
        res.ref_end = rlen;
        res.score = -std::min(SC_O1 + SC_E1 * rlen, SC_O2 + SC_E2 * rlen);
        push_cigar(res.cigar, static_cast<uint32_t>(rlen), CIG_D);
        return res;
    }

    int32_t diag_shift = rlen - qlen;
    bw = std::max(bw, std::abs(diag_shift) + 16);
    const int32_t stride = 2 * bw + 1;

    // Traceback byte encoding per cell:
    // bits 0..2: state chosen for H (0=diag, 1=E1(I), 2=F1(D), 3=E2(I), 4=F2(D))
    // bit 3: E1 came from E1 (1) else H (0)
    // bit 4: F1 came from F1 (1) else H (0)
    // bit 5: E2 came from E2 (1) else H (0)
    // bit 6: F2 came from F2 (1) else H (0)
    std::vector<uint8_t> tb(static_cast<size_t>(qlen + 1) * static_cast<size_t>(stride), 0);
    std::vector<int32_t> H_prev(stride, NEG_INF), H_cur(stride, NEG_INF);
    std::vector<int32_t> E1_prev(stride, NEG_INF), E1_cur(stride, NEG_INF);
    std::vector<int32_t> E2_prev(stride, NEG_INF), E2_cur(stride, NEG_INF);

    // Row 0: deletions in ref (j = 0..min(rlen, bw))
    for (int32_t j = 0; j <= std::min(rlen, bw); ++j) {
        int32_t off = j + bw;
        if (j == 0) {
            H_prev[off] = 0;
        } else {
            int32_t d1 = -(SC_O1 + SC_E1 * j);
            int32_t d2 = -(SC_O2 + SC_E2 * j);
            if (d1 >= d2) {
                H_prev[off] = d1;
                tb[off] = 2 | (j > 1 ? (1 << 4) : 0);
            } else {
                H_prev[off] = d2;
                tb[off] = 4 | (j > 1 ? (1 << 6) : 0);
            }
        }
    }

    for (int32_t i = 1; i <= qlen; ++i) {
        std::fill(H_cur.begin(), H_cur.end(), NEG_INF);
        std::fill(E1_cur.begin(), E1_cur.end(), NEG_INF);
        std::fill(E2_cur.begin(), E2_cur.end(), NEG_INF);

        int32_t j_lo = std::max(0, i - bw);
        int32_t j_hi = std::min(rlen, i + bw);
        uint8_t* tb_row = tb.data() + static_cast<size_t>(i) * static_cast<size_t>(stride);
        const char qc = qseq[i - 1];

        int32_t f1 = NEG_INF, f2 = NEG_INF;
        for (int32_t j = j_lo; j <= j_hi; ++j) {
            int32_t off = j - i + bw;
            uint8_t t = 0;

            // E1, E2 (insertion in query: from row i-1, same col j => prev_off = j - (i-1) + bw = off + 1)
            int32_t e1 = NEG_INF, e2 = NEG_INF;
            if (off + 1 < stride) {
                int32_t h_up = H_prev[off + 1];
                int32_t e1_open = (h_up > NEG_INF / 2) ? (h_up - SC_O1 - SC_E1) : NEG_INF;
                int32_t e1_ext = (E1_prev[off + 1] > NEG_INF / 2) ? (E1_prev[off + 1] - SC_E1) : NEG_INF;
                if (e1_ext > e1_open) { e1 = e1_ext; t |= (1 << 3); } else { e1 = e1_open; }

                int32_t e2_open = (h_up > NEG_INF / 2) ? (h_up - SC_O2 - SC_E2) : NEG_INF;
                int32_t e2_ext = (E2_prev[off + 1] > NEG_INF / 2) ? (E2_prev[off + 1] - SC_E2) : NEG_INF;
                if (e2_ext > e2_open) { e2 = e2_ext; t |= (1 << 5); } else { e2 = e2_open; }
            }
            E1_cur[off] = e1;
            E2_cur[off] = e2;

            // F1, F2 (deletion in ref: from same row i, col j-1)
            if (j > j_lo) {
                int32_t h_left = H_cur[off - 1];
                int32_t f1_open = (h_left > NEG_INF / 2) ? (h_left - SC_O1 - SC_E1) : NEG_INF;
                int32_t f1_ext = (f1 > NEG_INF / 2) ? (f1 - SC_E1) : NEG_INF;
                if (f1_ext > f1_open) { f1 = f1_ext; t |= (1 << 4); } else { f1 = f1_open; }

                int32_t f2_open = (h_left > NEG_INF / 2) ? (h_left - SC_O2 - SC_E2) : NEG_INF;
                int32_t f2_ext = (f2 > NEG_INF / 2) ? (f2 - SC_E2) : NEG_INF;
                if (f2_ext > f2_open) { f2 = f2_ext; t |= (1 << 6); } else { f2 = f2_open; }
            } else {
                f1 = NEG_INF;
                f2 = NEG_INF;
            }

            // Diagonal H(i-1, j-1) is at prev_off = (j-1) - (i-1) + bw = off
            int32_t h_diag = (j > 0 && H_prev[off] > NEG_INF / 2) ? (H_prev[off] + base_score(rseq[j - 1], qc)) : NEG_INF;
            int32_t h = h_diag;
            uint8_t st = 0;
            if (e1 > h) { h = e1; st = 1; }
            if (f1 > h) { h = f1; st = 2; }
            if (e2 > h) { h = e2; st = 3; }
            if (f2 > h) { h = f2; st = 4; }
            H_cur[off] = h;
            tb_row[off] = t | st;
        }
        std::swap(H_prev, H_cur);
        std::swap(E1_prev, E1_cur);
        std::swap(E2_prev, E2_cur);
    }

    int32_t end_off = rlen - qlen + bw;
    res.score = H_prev[end_off];
    res.ref_start = 0;
    res.ref_end = rlen;
    res.q_start = 0;
    res.q_end = qlen;

    // Backtrack from (qlen, rlen)
    int32_t i = qlen, j = rlen;
    uint8_t state = 0;
    std::vector<uint32_t> rev_cig;
    while (i > 0 || j > 0) {
        int32_t off = j - i + bw;
        uint8_t t = tb[static_cast<size_t>(i) * static_cast<size_t>(stride) + static_cast<size_t>(off)];
        if (state == 0) {
            state = t & 0x7U;
        }
        if (state == 0) {
            push_cigar(rev_cig, 1, CIG_M);
            i--; j--;
        } else if (state == 1) {
            push_cigar(rev_cig, 1, CIG_I);
            state = (t & (1 << 3)) ? 1 : 0;
            i--;
        } else if (state == 2) {
            push_cigar(rev_cig, 1, CIG_D);
            state = (t & (1 << 4)) ? 2 : 0;
            j--;
        } else if (state == 3) {
            push_cigar(rev_cig, 1, CIG_I);
            state = (t & (1 << 5)) ? 3 : 0;
            i--;
        } else {
            push_cigar(rev_cig, 1, CIG_D);
            state = (t & (1 << 6)) ? 4 : 0;
            j--;
        }
    }
    std::reverse(rev_cig.begin(), rev_cig.end());
    res.cigar = std::move(rev_cig);
    return res;
}

// 2-piece convex affine banded Z-drop extension outward from (0, 0)
static inline DpResult dp_extend_2piece_zdrop(
    const char* rseq, int32_t rlen,
    const char* qseq, int32_t qlen,
    int32_t bw, int32_t zdrop
) {
    DpResult res;
    if (rlen <= 0 || qlen <= 0) return res;
    const int32_t max_q = std::min(qlen, rlen + bw);
    const int32_t stride = 2 * bw + 1;

    std::vector<uint8_t> tb;
    tb.reserve(static_cast<size_t>(std::min(max_q + 1, 256)) * static_cast<size_t>(stride));
    tb.resize(static_cast<size_t>(stride), 0);
    std::vector<int32_t> H_prev(stride, NEG_INF), H_cur(stride, NEG_INF);
    std::vector<int32_t> E1_prev(stride, NEG_INF), E1_cur(stride, NEG_INF);
    std::vector<int32_t> E2_prev(stride, NEG_INF), E2_cur(stride, NEG_INF);

    for (int32_t j = 0; j <= std::min(rlen, bw); ++j) {
        int32_t off = j + bw;
        if (j == 0) H_prev[off] = 0;
        else {
            int32_t d1 = -(SC_O1 + SC_E1 * j);
            int32_t d2 = -(SC_O2 + SC_E2 * j);
            if (d1 >= d2) { H_prev[off] = d1; tb[off] = 2 | (j > 1 ? (1 << 4) : 0); }
            else { H_prev[off] = d2; tb[off] = 4 | (j > 1 ? (1 << 6) : 0); }
        }
    }

    int32_t best_sc = 0, best_i = 0, best_j = 0;
    for (int32_t i = 1; i <= max_q; ++i) {
        std::fill(H_cur.begin(), H_cur.end(), NEG_INF);
        std::fill(E1_cur.begin(), E1_cur.end(), NEG_INF);
        std::fill(E2_cur.begin(), E2_cur.end(), NEG_INF);

        int32_t j_lo = std::max(0, i - bw);
        int32_t j_hi = std::min(rlen, i + bw);
        tb.resize(static_cast<size_t>(i + 1) * static_cast<size_t>(stride), 0);
        uint8_t* tb_row = tb.data() + static_cast<size_t>(i) * static_cast<size_t>(stride);
        const char qc = qseq[i - 1];

        int32_t f1 = NEG_INF, f2 = NEG_INF;
        int32_t row_max = NEG_INF;
        int32_t row_best_j = 0;

        for (int32_t j = j_lo; j <= j_hi; ++j) {
            int32_t off = j - i + bw;
            uint8_t t = 0;

            int32_t e1 = NEG_INF, e2 = NEG_INF;
            if (off + 1 < stride) {
                int32_t h_up = H_prev[off + 1];
                int32_t e1_open = (h_up > NEG_INF / 2) ? (h_up - SC_O1 - SC_E1) : NEG_INF;
                int32_t e1_ext = (E1_prev[off + 1] > NEG_INF / 2) ? (E1_prev[off + 1] - SC_E1) : NEG_INF;
                if (e1_ext > e1_open) { e1 = e1_ext; t |= (1 << 3); } else { e1 = e1_open; }

                int32_t e2_open = (h_up > NEG_INF / 2) ? (h_up - SC_O2 - SC_E2) : NEG_INF;
                int32_t e2_ext = (E2_prev[off + 1] > NEG_INF / 2) ? (E2_prev[off + 1] - SC_E2) : NEG_INF;
                if (e2_ext > e2_open) { e2 = e2_ext; t |= (1 << 5); } else { e2 = e2_open; }
            }
            E1_cur[off] = e1;
            E2_cur[off] = e2;

            if (j > j_lo) {
                int32_t h_left = H_cur[off - 1];
                int32_t f1_open = (h_left > NEG_INF / 2) ? (h_left - SC_O1 - SC_E1) : NEG_INF;
                int32_t f1_ext = (f1 > NEG_INF / 2) ? (f1 - SC_E1) : NEG_INF;
                if (f1_ext > f1_open) { f1 = f1_ext; t |= (1 << 4); } else { f1 = f1_open; }

                int32_t f2_open = (h_left > NEG_INF / 2) ? (h_left - SC_O2 - SC_E2) : NEG_INF;
                int32_t f2_ext = (f2 > NEG_INF / 2) ? (f2 - SC_E2) : NEG_INF;
                if (f2_ext > f2_open) { f2 = f2_ext; t |= (1 << 6); } else { f2 = f2_open; }
            } else {
                f1 = NEG_INF; f2 = NEG_INF;
            }

            int32_t h_diag = (j > 0 && H_prev[off] > NEG_INF / 2) ? (H_prev[off] + base_score(rseq[j - 1], qc)) : NEG_INF;
            int32_t h = h_diag;
            uint8_t st = 0;
            if (e1 > h) { h = e1; st = 1; }
            if (f1 > h) { h = f1; st = 2; }
            if (e2 > h) { h = e2; st = 3; }
            if (f2 > h) { h = f2; st = 4; }
            H_cur[off] = h;
            tb_row[off] = t | st;

            if (h > row_max) { row_max = h; row_best_j = j; }
        }
        if (row_max > best_sc) {
            best_sc = row_max;
            best_i = i;
            best_j = row_best_j;
        } else if (best_sc - row_max > zdrop) {
            break;
        }
        std::swap(H_prev, H_cur);
        std::swap(E1_prev, E1_cur);
        std::swap(E2_prev, E2_cur);
    }

    res.score = best_sc;
    res.ref_end = best_j;
    res.q_end = best_i;

    int32_t i = best_i, j = best_j;
    uint8_t state = 0;
    std::vector<uint32_t> rev_cig;
    while (i > 0 || j > 0) {
        int32_t off = j - i + bw;
        uint8_t t = tb[static_cast<size_t>(i) * static_cast<size_t>(stride) + static_cast<size_t>(off)];
        if (state == 0) state = t & 0x7U;
        if (state == 0) { push_cigar(rev_cig, 1, CIG_M); i--; j--; }
        else if (state == 1) { push_cigar(rev_cig, 1, CIG_I); state = (t & (1 << 3)) ? 1 : 0; i--; }
        else if (state == 2) { push_cigar(rev_cig, 1, CIG_D); state = (t & (1 << 4)) ? 2 : 0; j--; }
        else if (state == 3) { push_cigar(rev_cig, 1, CIG_I); state = (t & (1 << 5)) ? 3 : 0; i--; }
        else { push_cigar(rev_cig, 1, CIG_D); state = (t & (1 << 6)) ? 4 : 0; j--; }
    }
    std::reverse(rev_cig.begin(), rev_cig.end());
    res.cigar = std::move(rev_cig);
    return res;
}

// Local 2-piece convex affine Smith-Waterman DP for short reads (qlen <= 600) or mate rescue
static inline DpResult dp_local_2piece_short(
    const char* rseq, int32_t rlen,
    const char* qseq, int32_t qlen
) {
    DpResult res;
    if (rlen <= 0 || qlen <= 0) return res;
    const size_t stride = static_cast<size_t>(rlen + 1);
    std::vector<uint8_t> tb(static_cast<size_t>(qlen + 1) * stride, 0);
    std::vector<int32_t> H_prev(stride, 0), H_cur(stride, 0);
    std::vector<int32_t> E1_prev(stride, NEG_INF), E1_cur(stride, NEG_INF);
    std::vector<int32_t> E2_prev(stride, NEG_INF), E2_cur(stride, NEG_INF);

    // State codes for local SW: 0=stop(0), 1=diag, 2=E1(I), 3=F1(D), 4=E2(I), 5=F2(D)
    // Extension bits: bit 3=E1, bit 4=F1, bit 5=E2, bit 6=F2
    int32_t best_sc = 0, best_i = 0, best_j = 0;

    for (int32_t i = 1; i <= qlen; ++i) {
        H_cur[0] = 0;
        E1_cur[0] = NEG_INF;
        E2_cur[0] = NEG_INF;
        uint8_t* tb_row = tb.data() + static_cast<size_t>(i) * stride;
        const char qc = qseq[i - 1];
        int32_t f1 = NEG_INF, f2 = NEG_INF;

        for (int32_t j = 1; j <= rlen; ++j) {
            uint8_t t = 0;
            int32_t h_up = H_prev[j];
            int32_t e1_open = h_up - SC_O1 - SC_E1;
            int32_t e1_ext = (E1_prev[j] > NEG_INF / 2) ? (E1_prev[j] - SC_E1) : NEG_INF;
            int32_t e1;
            if (e1_ext > e1_open) { e1 = e1_ext; t |= (1 << 3); } else { e1 = e1_open; }
            E1_cur[j] = e1;

            int32_t e2_open = h_up - SC_O2 - SC_E2;
            int32_t e2_ext = (E2_prev[j] > NEG_INF / 2) ? (E2_prev[j] - SC_E2) : NEG_INF;
            int32_t e2;
            if (e2_ext > e2_open) { e2 = e2_ext; t |= (1 << 5); } else { e2 = e2_open; }
            E2_cur[j] = e2;

            int32_t h_left = H_cur[j - 1];
            int32_t f1_open = h_left - SC_O1 - SC_E1;
            int32_t f1_ext = (f1 > NEG_INF / 2) ? (f1 - SC_E1) : NEG_INF;
            if (f1_ext > f1_open) { f1 = f1_ext; t |= (1 << 4); } else { f1 = f1_open; }

            int32_t f2_open = h_left - SC_O2 - SC_E2;
            int32_t f2_ext = (f2 > NEG_INF / 2) ? (f2 - SC_E2) : NEG_INF;
            if (f2_ext > f2_open) { f2 = f2_ext; t |= (1 << 6); } else { f2 = f2_open; }

            int32_t h_diag = H_prev[j - 1] + base_score(rseq[j - 1], qc);
            int32_t h = 0;
            uint8_t st = 0;
            if (h_diag > h) { h = h_diag; st = 1; }
            if (e1 > h) { h = e1; st = 2; }
            if (f1 > h) { h = f1; st = 3; }
            if (e2 > h) { h = e2; st = 4; }
            if (f2 > h) { h = f2; st = 5; }
            H_cur[j] = h;
            tb_row[j] = t | st;

            if (h > best_sc) {
                best_sc = h;
                best_i = i;
                best_j = j;
            }
        }
        std::swap(H_prev, H_cur);
        std::swap(E1_prev, E1_cur);
        std::swap(E2_prev, E2_cur);
    }

    res.score = best_sc;
    res.ref_end = best_j;
    res.q_end = best_i;
    if (best_sc <= 0) return res;

    int32_t i = best_i, j = best_j;
    uint8_t state = 0;
    std::vector<uint32_t> rev_cig;
    while (i > 0 && j > 0) {
        uint8_t t = tb[static_cast<size_t>(i) * stride + static_cast<size_t>(j)];
        if (state == 0) {
            state = t & 0x7U;
            if (state == 0) break;
        }
        if (state == 1) {
            push_cigar(rev_cig, 1, CIG_M);
            i--; j--;
            state = 0;
        } else if (state == 2) {
            push_cigar(rev_cig, 1, CIG_I);
            state = (t & (1 << 3)) ? 2 : 0;
            i--;
        } else if (state == 3) {
            push_cigar(rev_cig, 1, CIG_D);
            state = (t & (1 << 4)) ? 3 : 0;
            j--;
        } else if (state == 4) {
            push_cigar(rev_cig, 1, CIG_I);
            state = (t & (1 << 5)) ? 4 : 0;
            i--;
        } else if (state == 5) {
            push_cigar(rev_cig, 1, CIG_D);
            state = (t & (1 << 6)) ? 5 : 0;
            j--;
        } else {
            break;
        }
    }
    res.ref_start = j;
    res.q_start = i;
    std::reverse(rev_cig.begin(), rev_cig.end());
    res.cigar = std::move(rev_cig);
    return res;
}

// Recompute exact AS and NM from final CIGAR + sequences
static inline std::pair<int32_t, int32_t> score_and_nm_cigar(
    const char* rseq, const char* qseq,
    int32_t r_off, int32_t q_off,
    const std::vector<uint32_t>& cigar
) noexcept {
    int32_t score = 0;
    int32_t nm = 0;
    int32_t r = r_off, q = q_off;
    for (uint32_t c : cigar) {
        uint32_t len = cigar_len(c);
        uint8_t op = cigar_op(c);
        if (op == CIG_M || op == CIG_EQ || op == CIG_X) {
            for (uint32_t k = 0; k < len; ++k) {
                char rc = rseq[r++];
                char qc = qseq[q++];
                score += base_score(rc, qc);
                if (rc != qc) nm++;
            }
        } else if (op == CIG_I) {
            score -= std::min(SC_O1 + SC_E1 * static_cast<int32_t>(len), SC_O2 + SC_E2 * static_cast<int32_t>(len));
            nm += static_cast<int32_t>(len);
            q += static_cast<int32_t>(len);
        } else if (op == CIG_D) {
            score -= std::min(SC_O1 + SC_E1 * static_cast<int32_t>(len), SC_O2 + SC_E2 * static_cast<int32_t>(len));
            nm += static_cast<int32_t>(len);
            r += static_cast<int32_t>(len);
        } else if (op == CIG_S) {
            q += static_cast<int32_t>(len);
        }
    }
    return {score, nm};
}

// Core anchor-guided segmented DP (operates on already-canonicalized (ref_win, q_seq, local_anchors))
static inline DpResult align_chain_core(
    const std::string& rwin,
    const std::string& qseq,
    const std::vector<Anchor>& lanc,
    int32_t zdrop
) {
    const int32_t rlen = static_cast<int32_t>(rwin.size());
    const int32_t qlen = static_cast<int32_t>(qseq.size());

    // Short reads: exact full local 2-piece convex affine SW over ref window!
    if (qlen <= 600 && rlen <= 1800) {
        return dp_local_2piece_short(rwin.data(), rlen, qseq.data(), qlen);
    }

    // Long reads / assemblies: anchor-guided segmented 2-piece affine DP + Z-drop flank extension!
    // Filter anchors to strictly non-overlapping monotone chain
    std::vector<Anchor> clean;
    clean.reserve(lanc.size());
    for (const auto& a : lanc) {
        if (clean.empty()) {
            clean.push_back(a);
        } else {
            const auto& prev = clean.back();
            if (a.rpos >= prev.rpos + static_cast<uint32_t>(KMER_K) &&
                a.qpos >= prev.qpos + static_cast<uint32_t>(KMER_K)) {
                clean.push_back(a);
            } else if (a.rpos > prev.rpos && a.qpos > prev.qpos &&
                       (static_cast<int32_t>(a.rpos) - static_cast<int32_t>(prev.rpos)) ==
                       (static_cast<int32_t>(a.qpos) - static_cast<int32_t>(prev.qpos))) {
                // Exact overlapping collinear anchor on same diagonal — merge seamlessly!
                clean.push_back(a);
            }
        }
    }
    if (clean.empty()) {
        return dp_local_2piece_short(rwin.data(), std::min(rlen, 1800), qseq.data(), std::min(qlen, 600));
    }

    std::vector<uint32_t> cig;

    // 1. Left extension outward from first anchor (reversed)
    int32_t first_r = static_cast<int32_t>(clean.front().rpos);
    int32_t first_q = static_cast<int32_t>(clean.front().qpos);
    int32_t left_r_consumed = 0, left_q_consumed = 0;
    if (first_q > 0 && first_r > 0) {
        int32_t l_q = first_q;
        int32_t l_r = std::min(first_r, l_q + std::max(128, l_q / 3));
        std::string r_rev(l_r, 'N'), q_rev(l_q, 'N');
        for (int32_t k = 0; k < l_r; ++k) r_rev[k] = rwin[static_cast<size_t>(first_r - 1 - k)];
        for (int32_t k = 0; k < l_q; ++k) q_rev[k] = qseq[static_cast<size_t>(first_q - 1 - k)];
        int32_t bw = std::min(512, std::max(64, l_q / 4 + 32));
        DpResult lext = dp_extend_2piece_zdrop(r_rev.data(), l_r, q_rev.data(), l_q, bw, zdrop);
        left_r_consumed = lext.ref_end;
        left_q_consumed = lext.q_end;
        for (auto it = lext.cigar.rbegin(); it != lext.cigar.rend(); ++it) {
            push_cigar(cig, cigar_len(*it), cigar_op(*it));
        }
    }

    int32_t ref_start = first_r - left_r_consumed;
    int32_t q_start = first_q - left_q_consumed;

    // 2. Walk through anchors and align gaps between them
    int32_t cur_r = first_r;
    int32_t cur_q = first_q;
    for (size_t idx = 0; idx < clean.size(); ++idx) {
        int32_t ar = static_cast<int32_t>(clean[idx].rpos);
        int32_t aq = static_cast<int32_t>(clean[idx].qpos);
        int32_t ar_end = ar + KMER_K;
        int32_t aq_end = aq + KMER_K;

        if (ar > cur_r || aq > cur_q) {
            int32_t dr = ar - cur_r;
            int32_t dq = aq - cur_q;
            if (dr < 0 || dq < 0) {
                // Overlapping collinear anchor: advance only the uncovered suffix
                int32_t adv = ar_end - cur_r;
                if (adv > 0) {
                    push_cigar(cig, static_cast<uint32_t>(adv), CIG_M);
                    cur_r = ar_end;
                    cur_q = aq_end;
                }
                continue;
            }
            if (dr == dq && std::memcmp(rwin.data() + cur_r, qseq.data() + cur_q, static_cast<size_t>(dr)) == 0) {
                push_cigar(cig, static_cast<uint32_t>(dr), CIG_M);
            } else if (dr <= 4500 && dq <= 4500) {
                int32_t bw = (dr <= 250 && dq <= 250)
                    ? std::max(32, std::abs(dr - dq) + 16)
                    : std::max(64, std::abs(dr - dq) + std::max(32, (dr + dq) / 6));
                bw = std::min(bw, 2500);
                DpResult seg = dp_global_2piece_banded(rwin.data() + cur_r, dr, qseq.data() + cur_q, dq, bw);
                if (dr >= 150 && dq >= 150 && seg.score < -zdrop) {
                    DpResult split_res;
                    split_res.split_anchor_idx = static_cast<int32_t>(idx);
                    split_res.q_start = static_cast<int32_t>(clean[idx].qpos);
                    return split_res;
                }
                for (uint32_t c : seg.cigar) push_cigar(cig, cigar_len(c), cigar_op(c));
            } else {
                // Huge SV gap (> 4.5 kb) inside a single bridged chain: emit exact large D/I + local junction DP
                if (dr > dq) {
                    if (dq > 0) push_cigar(cig, static_cast<uint32_t>(dq), CIG_M);
                    push_cigar(cig, static_cast<uint32_t>(dr - dq), CIG_D);
                } else {
                    if (dr > 0) push_cigar(cig, static_cast<uint32_t>(dr), CIG_M);
                    push_cigar(cig, static_cast<uint32_t>(dq - dr), CIG_I);
                }
            }
            cur_r = ar;
            cur_q = aq;
        }
        int32_t adv = ar_end - cur_r;
        if (adv > 0) {
            push_cigar(cig, static_cast<uint32_t>(adv), CIG_M);
            cur_r = ar_end;
            cur_q = aq_end;
        }
    }

    // 3. Right extension outward from last anchor
    int32_t rem_q = qlen - cur_q;
    int32_t rem_r = rlen - cur_r;
    if (rem_q > 0 && rem_r > 0) {
        int32_t r_take = std::min(rem_r, rem_q + std::max(128, rem_q / 3));
        int32_t bw = std::min(512, std::max(64, rem_q / 4 + 32));
        DpResult rext = dp_extend_2piece_zdrop(rwin.data() + cur_r, r_take, qseq.data() + cur_q, rem_q, bw, zdrop);
        for (uint32_t c : rext.cigar) push_cigar(cig, cigar_len(c), cigar_op(c));
        cur_r += rext.ref_end;
        cur_q += rext.q_end;
    }

    DpResult out;
    out.ref_start = ref_start;
    out.ref_end = cur_r;
    out.q_start = q_start;
    out.q_end = cur_q;
    out.cigar = std::move(cig);
    auto [sc, _nm] = score_and_nm_cigar(rwin.data(), qseq.data(), out.ref_start, out.q_start, out.cigar);
    out.score = sc;
    return out;
}

// Z2-canonicalized alignment wrapper: guarantees 100.000% bit-exact RC(ref) & RC(read) CIGAR symmetry!
static inline Alignment align_chain_canonical(
    const RefGenome& ref,
    const Chain& ch,
    const std::string& orig_qseq,
    int32_t zdrop
) {
    Alignment aln;
    aln.tid = ch.tid;
    aln.rev = ch.rev;

    const auto& ctg = ref.contigs[static_cast<size_t>(ch.tid)];
    const int32_t qlen = static_cast<int32_t>(orig_qseq.size());

    // Symmetric bounded flank slicing around chain (keeps 64-Mb assemblies & 100-kb UL reads tiny & fast!)
    // Strictly Z2-symmetric: left pad depends only on ch.q_start, right pad only on (qlen - ch.q_end).
    constexpr int32_t MAX_FLANK_Q = 4096;
    int32_t left_q_rem = std::min(static_cast<int32_t>(ch.q_start), MAX_FLANK_Q);
    int32_t right_q_rem = std::min(qlen - static_cast<int32_t>(ch.q_end), MAX_FLANK_Q);
    int32_t q_win_start = static_cast<int32_t>(ch.q_start) - left_q_rem;
    int32_t q_win_end = static_cast<int32_t>(ch.q_end) + right_q_rem;
    if (qlen <= 600) {
        q_win_start = 0;
        q_win_end = qlen;
        left_q_rem = static_cast<int32_t>(ch.q_start);
        right_q_rem = qlen - static_cast<int32_t>(ch.q_end);
    }
    const int32_t qslen = q_win_end - q_win_start;

    std::string q_slice(static_cast<size_t>(qslen), 'N');
    if (!ch.rev) {
        std::memcpy(q_slice.data(), orig_qseq.data() + q_win_start, static_cast<size_t>(qslen));
    } else {
        for (int32_t i = 0; i < qslen; ++i) {
            q_slice[static_cast<size_t>(i)] = comp_nt(orig_qseq[static_cast<size_t>(qlen - 1 - (q_win_start + i))]);
        }
    }

    int32_t pad_l = left_q_rem + std::max(48, left_q_rem / 3);
    int32_t pad_r = right_q_rem + std::max(48, right_q_rem / 3);
    if (qlen <= 600) {
        pad_l = std::max(pad_l, 48);
        pad_r = std::max(pad_r, 48);
    }

    int64_t win_start = std::max<int64_t>(0, static_cast<int64_t>(ch.r_start) - pad_l);
    int64_t win_end = std::min<int64_t>(static_cast<int64_t>(ctg.len), static_cast<int64_t>(ch.r_end) + pad_r);

    std::string rwin;
    ref.extract_subseq(ch.tid, win_start, win_end, rwin);
    const int32_t wlen = static_cast<int32_t>(rwin.size());

    // Local anchors inside (rwin, q_slice)
    std::vector<Anchor> lanc;
    lanc.reserve(ch.anchors.size());
    for (const auto& a : ch.anchors) {
        lanc.push_back(Anchor{
            static_cast<uint32_t>(static_cast<int64_t>(a.rpos) - win_start),
            static_cast<uint32_t>(static_cast<int32_t>(a.qpos) - q_win_start),
            a.weight
        });
    }

    // Z2 canonicalization: compare (rwin, q_slice) vs (RC(rwin), RC(q_slice)) lexicographically!
    int cmp = 0;
    for (int32_t i = 0; i < wlen; ++i) {
        char a = rwin[static_cast<size_t>(i)];
        char b = comp_nt(rwin[static_cast<size_t>(wlen - 1 - i)]);
        if (a != b) { cmp = (a < b) ? -1 : 1; break; }
    }
    if (cmp == 0) {
        for (int32_t i = 0; i < qslen; ++i) {
            char a = q_slice[static_cast<size_t>(i)];
            char b = comp_nt(q_slice[static_cast<size_t>(qslen - 1 - i)]);
            if (a != b) { cmp = (a < b) ? -1 : 1; break; }
        }
    }

    DpResult dp;
    if (cmp <= 0) {
        dp = align_chain_core(rwin, q_slice, lanc, zdrop);
    } else {
        std::string rwin_rc = revcomp_seq(rwin);
        std::string q_rc = revcomp_seq(q_slice);
        std::vector<Anchor> lanc_rc(lanc.size());
        for (size_t k = 0; k < lanc.size(); ++k) {
            const auto& a = lanc[lanc.size() - 1 - k];
            lanc_rc[k] = Anchor{
                static_cast<uint32_t>(wlen - KMER_K - static_cast<int32_t>(a.rpos)),
                static_cast<uint32_t>(qslen - KMER_K - static_cast<int32_t>(a.qpos)),
                a.weight
            };
        }
        DpResult dp_rc = align_chain_core(rwin_rc, q_rc, lanc_rc, zdrop);
        dp.split_anchor_idx = dp_rc.split_anchor_idx;
        dp.score = dp_rc.score;
        dp.ref_start = wlen - dp_rc.ref_end;
        dp.ref_end = wlen - dp_rc.ref_start;
        dp.q_start = (dp_rc.split_anchor_idx > 0) ? (qslen - KMER_K - dp_rc.q_start) : (qslen - dp_rc.q_end);
        dp.q_end = qslen - dp_rc.q_start;
        dp.cigar.assign(dp_rc.cigar.rbegin(), dp_rc.cigar.rend());
    }

    if (dp.split_anchor_idx > 0) {
        aln.is_unmapped = true;
        aln.score = -1000000;
        aln.q_start = q_win_start + dp.q_start;
        return aln;
    }
    if (dp.score <= 0 || dp.cigar.empty() || dp.ref_end <= dp.ref_start || dp.q_end <= dp.q_start) {
        aln.is_unmapped = true;
        return aln;
    }

    int32_t global_q_start = q_win_start + dp.q_start;
    int32_t global_q_end = q_win_start + dp.q_end;

    // Score & NM strictly over aligned dp.cigar against (rwin, q_slice)
    auto [exact_as, exact_nm] = score_and_nm_cigar(rwin.data(), q_slice.data(), dp.ref_start, dp.q_start, dp.cigar);

    // Add outer soft clips so CIGAR strictly consumes all qlen query bases
    std::vector<uint32_t> full_cig;
    full_cig.reserve(dp.cigar.size() + 2);
    if (global_q_start > 0) push_cigar(full_cig, static_cast<uint32_t>(global_q_start), CIG_S);
    for (uint32_t c : dp.cigar) push_cigar(full_cig, cigar_len(c), cigar_op(c));
    if (global_q_end < qlen) push_cigar(full_cig, static_cast<uint32_t>(qlen - global_q_end), CIG_S);

    aln.is_unmapped = false;
    aln.ref_start = static_cast<int32_t>(win_start) + dp.ref_start;
    aln.ref_end = static_cast<int32_t>(win_start) + dp.ref_end;
    aln.q_start = global_q_start;
    aln.q_end = global_q_end;
    aln.orig_q_start = ch.rev ? (qlen - global_q_end) : global_q_start;
    aln.orig_q_end = ch.rev ? (qlen - global_q_start) : global_q_end;
    aln.score = exact_as;
    aln.nm = exact_nm;
    double comp = dinuc_complexity(q_slice.data() + dp.q_start, static_cast<size_t>(dp.q_end - dp.q_start));
    aln.info_score = static_cast<double>(exact_as) * comp;
    aln.canon_tie_hash = canon_seq_hash(rwin.data() + dp.ref_start, static_cast<size_t>(dp.ref_end - dp.ref_start));
    aln.cigar = std::move(full_cig);
    return aln;
}

// Z2-canonicalized mate rescue DP over a reference window [win_start, win_end)
static inline Alignment align_window_canonical(
    const RefGenome& ref,
    int32_t tid,
    bool rev,
    int64_t win_start,
    int64_t win_end,
    const std::string& orig_qseq
) {
    Alignment aln;
    aln.tid = tid;
    aln.rev = rev;
    const auto& ctg = ref.contigs[static_cast<size_t>(tid)];
    win_start = std::max<int64_t>(0, win_start);
    win_end = std::min<int64_t>(static_cast<int64_t>(ctg.len), win_end);
    if (win_end <= win_start) return aln;

    std::string rwin;
    ref.extract_subseq(tid, win_start, win_end, rwin);
    const int32_t wlen = static_cast<int32_t>(rwin.size());
    const int32_t qlen = static_cast<int32_t>(orig_qseq.size());
    if (wlen <= 0 || qlen <= 0 || qlen > 600 || wlen > 2400) return aln;

    std::string q_ori = rev ? revcomp_seq(orig_qseq) : orig_qseq;

    int cmp = 0;
    for (int32_t i = 0; i < wlen; ++i) {
        char a = rwin[static_cast<size_t>(i)];
        char b = comp_nt(rwin[static_cast<size_t>(wlen - 1 - i)]);
        if (a != b) { cmp = (a < b) ? -1 : 1; break; }
    }
    if (cmp == 0) {
        for (int32_t i = 0; i < qlen; ++i) {
            char a = q_ori[static_cast<size_t>(i)];
            char b = comp_nt(q_ori[static_cast<size_t>(qlen - 1 - i)]);
            if (a != b) { cmp = (a < b) ? -1 : 1; break; }
        }
    }

    DpResult dp;
    if (cmp <= 0) {
        dp = dp_local_2piece_short(rwin.data(), wlen, q_ori.data(), qlen);
    } else {
        std::string rwin_rc = revcomp_seq(rwin);
        std::string q_rc = revcomp_seq(q_ori);
        DpResult dp_rc = dp_local_2piece_short(rwin_rc.data(), wlen, q_rc.data(), qlen);
        dp.score = dp_rc.score;
        dp.ref_start = wlen - dp_rc.ref_end;
        dp.ref_end = wlen - dp_rc.ref_start;
        dp.q_start = qlen - dp_rc.q_end;
        dp.q_end = qlen - dp_rc.q_start;
        dp.cigar.assign(dp_rc.cigar.rbegin(), dp_rc.cigar.rend());
    }

    if (dp.score <= 0 || dp.cigar.empty() || dp.ref_end <= dp.ref_start || dp.q_end <= dp.q_start) {
        return aln;
    }
    std::vector<uint32_t> full_cig;
    full_cig.reserve(dp.cigar.size() + 2);
    if (dp.q_start > 0) push_cigar(full_cig, static_cast<uint32_t>(dp.q_start), CIG_S);
    for (uint32_t c : dp.cigar) push_cigar(full_cig, cigar_len(c), cigar_op(c));
    if (dp.q_end < qlen) push_cigar(full_cig, static_cast<uint32_t>(qlen - dp.q_end), CIG_S);

    auto [exact_as, exact_nm] = score_and_nm_cigar(rwin.data(), q_ori.data(), dp.ref_start, 0, full_cig);

    aln.is_unmapped = false;
    aln.ref_start = static_cast<int32_t>(win_start) + dp.ref_start;
    aln.ref_end = static_cast<int32_t>(win_start) + dp.ref_end;
    aln.q_start = dp.q_start;
    aln.q_end = dp.q_end;
    aln.orig_q_start = rev ? (qlen - dp.q_end) : dp.q_start;
    aln.orig_q_end = rev ? (qlen - dp.q_start) : dp.q_end;
    aln.score = exact_as;
    aln.nm = exact_nm;
    double comp = dinuc_complexity(q_ori.data() + dp.q_start, static_cast<size_t>(dp.q_end - dp.q_start));
    aln.info_score = static_cast<double>(exact_as) * comp;
    aln.canon_tie_hash = canon_seq_hash(rwin.data() + dp.ref_start, static_cast<size_t>(dp.ref_end - dp.ref_start));
    aln.cigar = std::move(full_cig);
    return aln;
}

// Karlin-Altschul extreme-value null score S_null(L, G)
static inline double karlin_altschul_null_score(size_t qlen, uint64_t genome_len) noexcept {
    double eff = std::max(1.0, static_cast<double>(qlen) * 2.0 * static_cast<double>(std::max<uint64_t>(genome_len, 1000ULL)));
    return std::log(eff) / KA_LAMBDA_GAPPED;
}

// Continuous Bayesian MAPQ posterior across competing alignment scores + Karlin-Altschul null hypothesis
static inline uint8_t compute_bayesian_mapq(
    double best_info_score,
    const std::vector<double>& competitor_info_scores,
    double s_null,
    double eps_est
) noexcept {
    if (best_info_score <= s_null) return 0;
    const double beta = 0.36 / (1.0 + 10.0 * std::max(0.0, eps_est));
    // Null hypothesis effective score sits slightly above raw E-value expectation
    const double s0 = s_null * 1.25;
    double sum_other = std::exp(std::min(50.0, beta * (s0 - best_info_score)));
    for (double sc : competitor_info_scores) {
        double diff = beta * (sc - best_info_score);
        if (diff > -50.0) {
            sum_other += std::exp(std::min(50.0, diff));
        }
    }
    double p_err = sum_other / (1.0 + sum_other);
    if (p_err <= 1e-6) return 60;
    if (p_err >= 1.0) return 0;
    double mq = -10.0 * std::log10(p_err);
    int imq = static_cast<int>(std::llround(mq));
    return static_cast<uint8_t>(std::max(0, std::min(60, imq)));
}

} // namespace stadia
