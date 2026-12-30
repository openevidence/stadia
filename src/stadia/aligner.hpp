#pragma once
#include "index.hpp"
#include "simd_align.hpp"

namespace stadia {

struct ReadRecord {
    uint64_t read_id = 0;
    std::string name;
    std::string seq;
    std::string qual;
    std::vector<uint8_t> raw_bam_aux; // verbatim uBAM aux tags (MM, ML, rq, ec, RG, ...)
};

struct CalibModel {
    bool is_pe = false;
    double eps_hat = 0.005;
    double beta_mapq = 0.42;
    double pe_mu = 400.0;
    double pe_sigma = 60.0;
};

struct CandAlign {
    uint32_t cid = 0;
    uint8_t strand = 0;     // 0: '+', 1: '-'
    bool is_supp = false;
    uint32_t r_start = 0;   // 0-based on contig
    uint32_t r_end = 0;     // 0-based exclusive
    uint32_t q_cov_beg = 0; // query interval in FORWARD read coordinates [0, |Q|)
    uint32_t q_cov_end = 0;
    int64_t score = 0;
    int64_t sub_score = 0;
    uint32_t nm = 0;
    uint32_t matches = 0;
    uint32_t max_del = 0;
    uint32_t max_ins = 0;
    uint8_t mapq = 0;
    double eff_score = 0.0;
    std::vector<int64_t> comp_scores; // competing locus scores overlapping this segment's query interval
    std::vector<uint32_t> cigar;
};

inline double null_expected_score(uint64_t total_ref_bases, uint32_t qlen) noexcept {
    double g = std::max(1000.0, static_cast<double>(total_ref_bases));
    double q = std::max(30.0, static_cast<double>(qlen));
    // Under M=+4, lambda = ln(2)/2 -> 2 score points per bit of search space 2*G*Q
    return 2.0 * std::log2(4.0 * g * q);
}

inline bool passes_mapping_filter(const CandAlign& c, uint64_t total_ref_bases, uint32_t qlen) noexcept {
    uint32_t aln_q = c.q_cov_end > c.q_cov_beg ? (c.q_cov_end - c.q_cov_beg) : 0;
    uint32_t min_aln = std::clamp<uint32_t>(static_cast<uint32_t>(0.42 * qlen), 38u, 200u);
    if (aln_q < min_aln) return false;
    double s_null = null_expected_score(total_ref_bases, qlen);
    // Require strong separation above Karlin-Altschul random expectation AND positive per-base density
    double min_sc = std::max(s_null + 34.0, 1.10 * static_cast<double>(aln_q));
    if (c.eff_score < min_sc) return false;
    return true;
}

// Canonical candidate comparison (100% invariant under RC(ref), RC(read), and contig order!)
inline bool cand_better_canonical(const StadiaIndex& idx, const CandAlign& a, const CandAlign& b) noexcept {
    if (a.score != b.score) return a.score > b.score;
    uint32_t ra = idx.contigs[a.cid].canon_rank;
    uint32_t rb = idx.contigs[b.cid].canon_rank;
    if (ra != rb) return ra < rb;
    uint32_t La = idx.contigs[a.cid].length;
    uint32_t sym_a = std::min(a.r_start, La - a.r_end);
    uint32_t sym_b = std::min(b.r_start, La - b.r_end);
    if (sym_a != sym_b) return sym_a < sym_b;
    if (a.r_start != b.r_start) return a.r_start < b.r_start;
    return a.strand < b.strand;
}

// Compute aligned forward-read coverage interval [q_cov_beg, q_cov_end) from CIGAR & strand
inline void compute_query_cov(const std::vector<uint32_t>& cigar, uint32_t qlen, uint8_t strand,
                              uint32_t& q_beg, uint32_t& q_end) noexcept {
    auto is_clip = [](uint32_t op) noexcept { return op == CIG_S || op == CIG_H; };
    uint32_t lead_s = (!cigar.empty() && is_clip(cigar_op(cigar.front()))) ? cigar_len(cigar.front()) : 0;
    uint32_t trail_s = (cigar.size() >= 1 && is_clip(cigar_op(cigar.back())) &&
                        !(cigar.size() == 1 && lead_s > 0)) ? cigar_len(cigar.back()) : 0;
    uint32_t o_beg = lead_s;
    uint32_t o_end = (qlen >= trail_s) ? (qlen - trail_s) : qlen;
    if (o_beg > o_end) o_beg = o_end;
    if (strand == 0) {
        q_beg = o_beg;
        q_end = o_end;
    } else {
        q_beg = qlen - o_end;
        q_end = qlen - o_beg;
    }
}

// Streaming Z2-canonicalized mega-contig piecewise aligner (>64 kb up to 250-Mb chromosomes!)
// 100% RC(ref) symmetric, O(1) RAM per gap, respects inner_threads strictly (0 nested pthreads when inner_threads <= 1).
inline void align_mega_streaming_core(
    const StadiaIndex& idx, uint32_t cid, uint32_t win_s, uint32_t win_e,
    const uint8_t* sv_fwd, uint32_t sub_nv,
    const std::vector<std::pair<uint32_t, uint32_t>>& rel_anc,
    bool allow_clip, bool mirror, int inner_threads, AlignResult& ar
) {
    const uint32_t nu = win_e - win_s;
    ar = AlignResult{};

    // Helper: extract u[a..b) in canonical orientation (forward if !mirror, RC of [win_s, win_e) if mirror)
    auto get_u = [&](uint32_t a, uint32_t b, std::vector<uint8_t>& dst) {
        if (!mirror) {
            idx.extract_ref_slice(cid, win_s + a, win_s + b, dst);
        } else {
            idx.extract_ref_slice(cid, win_e - b, win_e - a, dst);
            uint32_t m = static_cast<uint32_t>(dst.size());
            for (uint32_t i = 0; i < m / 2; ++i) {
                uint8_t x = dst[i], y = dst[m - 1 - i];
                dst[i] = (y < 4) ? static_cast<uint8_t>(3u - y) : 4u;
                dst[m - 1 - i] = (x < 4) ? static_cast<uint8_t>(3u - x) : 4u;
            }
            if (m & 1u) {
                uint8_t x = dst[m / 2];
                dst[m / 2] = (x < 4) ? static_cast<uint8_t>(3u - x) : 4u;
            }
        }
    };
    auto get_v = [&](uint32_t a, uint32_t b, std::vector<uint8_t>& dst) {
        uint32_t m = b - a;
        dst.resize(m);
        if (!mirror) {
            std::memcpy(dst.data(), sv_fwd + a, m);
        } else {
            for (uint32_t i = 0; i < m; ++i) {
                uint8_t x = sv_fwd[sub_nv - 1u - (a + i)];
                dst[i] = (x < 4) ? static_cast<uint8_t>(3u - x) : 4u;
            }
        }
    };

    // Build canonical-direction anchor list
    std::vector<std::pair<uint32_t, uint32_t>> can_anc;
    can_anc.reserve(rel_anc.size());
    if (!mirror) {
        can_anc = rel_anc;
    } else {
        for (auto it = rel_anc.rbegin(); it != rel_anc.rend(); ++it) {
            can_anc.emplace_back(nu - 1u - it->first, sub_nv - 1u - it->second);
        }
    }

    std::vector<std::pair<uint32_t, uint32_t>> pins;
    std::vector<uint8_t> tiny_u, tiny_v;
    for (const auto& [au, av] : can_anc) {
        if (au < 5 || av < 5 || au + 6 > nu || av + 6 > sub_nv) continue;
        get_u(au - 5, au + 6, tiny_u);
        get_v(av - 5, av + 6, tiny_v);
        if (fast_hamming_mismatches(tiny_u.data(), tiny_v.data(), 11) != 0) continue;
        if (!pins.empty()) {
            if (au <= pins.back().first + 12 || av <= pins.back().second + 12) continue;
            if (au - pins.back().first < 256 && av - pins.back().second < 256) continue;
        }
        pins.emplace_back(au, av);
    }
    if (pins.empty()) return;

    // 1. Left overhang extension — STRICTLY SYMMETRIC bounds with right overhang (2500u)!
    uint32_t u0 = pins.front().first, q0 = pins.front().second;
    if (q0 == 0) {
        ar.u_start = u0;
    } else {
        uint32_t ext_q = std::min(q0, 2500u);
        uint32_t cap_u = std::min(u0, ext_q + std::max(96u, ext_q / 5u));
        get_u(u0 - cap_u, u0, tiny_u);
        get_v(q0 - ext_q, q0, tiny_v);
        std::vector<uint8_t> ur(cap_u), vr(ext_q);
        for (uint32_t k = 0; k < cap_u; ++k) ur[k] = tiny_u[cap_u - 1 - k];
        for (uint32_t k = 0; k < ext_q; ++k) vr[k] = tiny_v[ext_q - 1 - k];
        uint32_t rus = 0, rue = 0, rve = ext_q;
        std::vector<uint32_t> lcig;
        bool do_clip = (allow_clip && q0 > 200u) || (q0 > 2500u);
        dp_2piece_banded_simd(ur.data(), cap_u, vr.data(), ext_q, false, true, 64, rus, rue, lcig, do_clip, &rve);
        ar.u_start = u0 - rue;
        if (rve < q0) push_cigar(ar.cigar, q0 - rve, CIG_S);
        for (auto it = lcig.rbegin(); it != lcig.rend(); ++it) push_cigar(ar.cigar, cigar_len(*it), cigar_op(*it));
    }

    // 2. Inter-pin gaps (parallelized ONLY when inner_threads > 1; strictly 0 pthreads when inner_threads <= 1!)
    const size_t n_gaps = (pins.size() > 1) ? (pins.size() - 1) : 0;
    const int GT = (n_gaps >= 512 && inner_threads > 1) ? std::min(inner_threads, 16) : 1;
    if (GT <= 1) {
        std::vector<uint32_t> gcig;
        for (size_t p = 0; p < n_gaps; ++p) {
            uint32_t ua = pins[p].first, qa = pins[p].second;
            uint32_t ub = pins[p + 1].first, qb = pins[p + 1].second;
            get_u(ua, ub, tiny_u);
            get_v(qa, qb, tiny_v);
            align_global_gap_fast(tiny_u.data(), ub - ua, tiny_v.data(), qb - qa, 64, gcig);
            for (uint32_t c : gcig) push_cigar(ar.cigar, cigar_len(c), cigar_op(c));
        }
    } else {
        std::vector<std::vector<uint32_t>> gap_cigs(n_gaps);
        std::atomic<size_t> next_g{0};
        auto gap_worker = [&]() {
            std::vector<uint8_t> loc_u, loc_v;
            while (true) {
                size_t p = next_g.fetch_add(32, std::memory_order_relaxed);
                if (p >= n_gaps) break;
                size_t pe = std::min(n_gaps, p + 32);
                for (size_t g = p; g < pe; ++g) {
                    uint32_t ua = pins[g].first, qa = pins[g].second;
                    uint32_t ub = pins[g + 1].first, qb = pins[g + 1].second;
                    get_u(ua, ub, loc_u);
                    get_v(qa, qb, loc_v);
                    align_global_gap_fast(loc_u.data(), ub - ua, loc_v.data(), qb - qa, 64, gap_cigs[g]);
                }
            }
        };
        std::vector<pthread_t> gths(static_cast<size_t>(GT - 1));
        auto gtramp = +[](void* a) -> void* { (*static_cast<decltype(gap_worker)*>(a))(); return nullptr; };
        for (int t = 1; t < GT; ++t) pthread_create(&gths[static_cast<size_t>(t - 1)], nullptr, gtramp, &gap_worker);
        gap_worker();
        for (int t = 1; t < GT; ++t) pthread_join(gths[static_cast<size_t>(t - 1)], nullptr);
        for (size_t p = 0; p < n_gaps; ++p) {
            for (uint32_t c : gap_cigs[p]) push_cigar(ar.cigar, cigar_len(c), cigar_op(c));
        }
    }

    // 3. Right overhang extension — IDENTICAL symmetric bounds with left overhang (2500u)!
    uint32_t uk = pins.back().first, qk = pins.back().second;
    uint32_t q_tail = sub_nv - qk;
    if (q_tail > 0) {
        uint32_t ext_q = std::min(q_tail, 2500u);
        uint32_t cap_u = std::min(nu - uk, ext_q + std::max(96u, ext_q / 5u));
        get_u(uk, uk + cap_u, tiny_u);
        get_v(qk, qk + ext_q, tiny_v);
        uint32_t rus = 0, rue = 0, rve = ext_q;
        std::vector<uint32_t> rcig;
        bool do_clip = (allow_clip && q_tail > 200u) || (q_tail > 2500u);
        dp_2piece_banded_simd(tiny_u.data(), cap_u, tiny_v.data(), ext_q, false, true, 64, rus, rue, rcig, do_clip, &rve);
        for (uint32_t c : rcig) push_cigar(ar.cigar, cigar_len(c), cigar_op(c));
        if (rve < q_tail) push_cigar(ar.cigar, q_tail - rve, CIG_S);
    }

    // 4. Streaming exact stats in 64-KiB chunks (64-bit score!)
    ar.u_end = ar.u_start + cigar_ref_span(ar.cigar);
    uint32_t ui = ar.u_start, vi = 0, cbeg = 0, cend = 0, vbeg = 0, vend = 0;
    for (uint32_t c : ar.cigar) {
        uint32_t len = cigar_len(c), op = cigar_op(c);
        if (op == CIG_M || op == CIG_EQ || op == CIG_X) {
            for (uint32_t k = 0; k < len; ++k) {
                if (ui >= cend || ui < cbeg) {
                    cbeg = ui; cend = std::min(ar.u_end, ui + 65536u);
                    get_u(cbeg, cend, tiny_u);
                }
                if (vi >= vend || vi < vbeg) {
                    vbeg = vi; vend = std::min(sub_nv, vi + 65536u);
                    get_v(vbeg, vend, tiny_v);
                }
                uint8_t bu = tiny_u[ui++ - cbeg], bv = tiny_v[vi++ - vbeg];
                if (bu < 4 && bv < 4) {
                    if (bu == bv) { ar.score += SCORE_MATCH; ++ar.matches; }
                    else { ar.score += SCORE_MISMATCH; ++ar.nm; }
                } else { ar.score += SCORE_AMBIG; ++ar.nm; }
            }
        } else if (op == CIG_I) {
            vi += len; ar.nm += len; ar.max_ins = std::max(ar.max_ins, len);
            ar.score -= std::min<int64_t>(GAP_OPEN1 + static_cast<int64_t>(len) * GAP_EXT1,
                                          GAP_OPEN2 + static_cast<int64_t>(len) * GAP_EXT2);
        } else if (op == CIG_D) {
            ui += len; ar.nm += len; ar.max_del = std::max(ar.max_del, len);
            ar.score -= std::min<int64_t>(GAP_OPEN1 + static_cast<int64_t>(len) * GAP_EXT1,
                                          GAP_OPEN2 + static_cast<int64_t>(len) * GAP_EXT2);
        } else if (op == CIG_S) { vi += len; }
    }
}

// Streaming O(1)-RAM Z2 lexicographical comparison of (U, V) vs (RC(U), RC(V))
inline int cmp_mega_vs_rc(const StadiaIndex& idx, uint32_t cid, uint32_t win_s, uint32_t win_e,
                          const uint8_t* sv, uint32_t sub_nv) {
    const uint32_t nu = win_e - win_s;
    std::vector<uint8_t> uf, ur;
    constexpr uint32_t CH = 4096u;
    for (uint32_t off = 0; off < nu; off += CH) {
        uint32_t take = std::min(CH, nu - off);
        idx.extract_ref_slice(cid, win_s + off, win_s + off + take, uf);
        idx.extract_ref_slice(cid, win_e - off - take, win_e - off, ur);
        for (uint32_t i = 0; i < take; ++i) {
            uint8_t a = uf[i];
            uint8_t b0 = ur[take - 1u - i];
            uint8_t b = (b0 < 4) ? static_cast<uint8_t>(3u - b0) : 4u;
            if (a != b) return (a < b) ? -1 : 1;
        }
    }
    for (uint32_t i = 0; i < sub_nv; ++i) {
        uint8_t a = sv[i];
        uint8_t b0 = sv[sub_nv - 1u - i];
        uint8_t b = (b0 < 4) ? static_cast<uint8_t>(3u - b0) : 4u;
        if (a != b) return (a < b) ? -1 : 1;
    }
    return 0;
}

// Align one chain using symmetric window padding + canonical (U,V) vs (RC(U),RC(V)) involution
inline bool align_chain_candidate(const StadiaIndex& idx, const uint8_t* q_fwd04, const uint8_t* q_rc04,
                                  uint32_t qlen, const Chain& ch, bool force_end_clip, CandAlign& out,
                                  int inner_threads = 1) {
    const uint32_t L = idx.contigs[ch.cid].length;
    const uint8_t* v = (ch.strand == 0) ? q_fwd04 : q_rc04;

    uint32_t q_first = ch.q_first;
    uint32_t q_rem = (qlen - 1) - ch.q_last;
    uint32_t clip_thr = std::min<uint32_t>(220u, std::max<uint32_t>(32u, qlen / 3u));
    bool allow_clip = force_end_clip || (q_first > clip_thr) || (q_rem > clip_thr);

    uint32_t pad_L = (allow_clip && q_first > 300) ? 320u : (q_first + std::max(64u, (q_first * 3u) / 16u + 16u));
    uint32_t pad_R = (allow_clip && q_rem > 300)   ? 320u : (q_rem   + std::max(64u, (q_rem   * 3u) / 16u + 16u));

    uint32_t win_s = (ch.r_first > pad_L) ? (ch.r_first - pad_L) : 0u;
    uint32_t win_e = std::min<uint32_t>(L, ch.r_last + 1u + pad_R);
    if (win_e <= win_s) return false;

    uint32_t v_s = (allow_clip && q_first > 320) ? (q_first - 256u) : 0u;
    uint32_t v_e = (allow_clip && q_rem > 320)   ? (ch.q_last + 1u + 256u) : qlen;
    uint32_t sub_nv = v_e - v_s;
    const uint32_t nu = win_e - win_s;

    thread_local std::vector<std::pair<uint32_t, uint32_t>> rel_anc;
    rel_anc.clear();
    rel_anc.reserve(ch.anchors.size());
    for (const auto& a : ch.anchors) {
        if (a.r_pos >= win_s && a.r_pos < win_e && a.q_pos >= v_s && a.q_pos < v_e) {
            rel_anc.emplace_back(a.r_pos - win_s, a.q_pos - v_s);
        }
    }

    AlignResult ar;
    if (nu <= 65536 && sub_nv <= 65536) {
        thread_local std::vector<uint8_t> u_win;
        idx.extract_ref_slice(ch.cid, win_s, win_e, u_win);
        align_window_canonical(u_win.data(), nu, v + v_s, sub_nv, rel_anc, allow_clip, ar);
    } else {
        int cmp = cmp_mega_vs_rc(idx, ch.cid, win_s, win_e, v + v_s, sub_nv);
        if (cmp <= 0) {
            align_mega_streaming_core(idx, ch.cid, win_s, win_e, v + v_s, sub_nv, rel_anc, allow_clip, false, inner_threads, ar);
        } else {
            AlignResult ar_rc;
            align_mega_streaming_core(idx, ch.cid, win_s, win_e, v + v_s, sub_nv, rel_anc, allow_clip, true, inner_threads, ar_rc);
            ar.score = ar_rc.score;
            ar.nm = ar_rc.nm;
            ar.matches = ar_rc.matches;
            ar.max_del = ar_rc.max_del;
            ar.max_ins = ar_rc.max_ins;
            ar.u_start = nu - ar_rc.u_end;
            ar.u_end   = nu - ar_rc.u_start;
            ar.cigar.assign(ar_rc.cigar.rbegin(), ar_rc.cigar.rend());
        }
    }
    if (ar.cigar.empty() || ar.u_end <= ar.u_start) return false;

    out = CandAlign{};
    out.cid = ch.cid;
    out.strand = ch.strand;
    out.r_start = win_s + ar.u_start;
    out.r_end   = win_s + ar.u_end;
    out.score   = ar.score;
    out.nm      = ar.nm;
    out.matches = ar.matches;
    out.max_del = ar.max_del;
    out.max_ins = ar.max_ins;

    if (v_s > 0) push_cigar(out.cigar, v_s, CIG_S);
    for (uint32_t c : ar.cigar) push_cigar(out.cigar, cigar_len(c), cigar_op(c));
    if (v_e < qlen) push_cigar(out.cigar, qlen - v_e, CIG_S);

    compute_query_cov(out.cigar, qlen, ch.strand, out.q_cov_beg, out.q_cov_end);
    uint32_t cov_len = out.q_cov_end - out.q_cov_beg;
    // Compute Shannon dinucleotide entropy on aligned query slice (invariant under RC!)
    uint32_t o_beg = (ch.strand == 0) ? out.q_cov_beg : (qlen - out.q_cov_end);
    double h2 = seq_entropy_bits(v + o_beg, cov_len);
    double ent_scale = std::clamp(h2 / 1.72, 0.0, 1.0);
    out.eff_score = static_cast<double>(out.score) * ent_scale;
    return true;
}

// Find all chains & aligned candidates for a single read Q
inline void find_read_candidates(const StadiaIndex& idx, std::string_view seq_ascii,
                                 std::vector<CandAlign>& primary_cands,
                                 std::vector<CandAlign>& supp_cands,
                                 int inner_threads = 1) {
    primary_cands.clear();
    supp_cands.clear();
    const uint32_t qlen = static_cast<uint32_t>(seq_ascii.size());
    if (qlen < 25) return;

    struct KeyedAnchor { uint64_t ckey; Anchor anc; };
    struct CandScratch {
        std::vector<uint8_t> q_fwd, q_rc;
        std::vector<QuerySeed> qseeds;
        std::vector<KeyedAnchor> all_anc;
        std::vector<RefHit> hits;
        std::vector<Anchor> grp;
        std::vector<Chain> chains, fb_chains;
    };
    thread_local CandScratch cs;
    auto &q_fwd = cs.q_fwd, &q_rc = cs.q_rc;
    encode_bases_04(seq_ascii, q_fwd);
    revcomp_04(q_fwd.data(), qlen, q_rc);

    auto& qseeds = cs.qseeds;
    extract_query_syncmers(q_fwd.data(), qlen, qseeds);
    if (qseeds.empty()) return;

    auto collect_chains = [&](bool use_15mer_fallback, uint32_t max_occ, std::vector<Chain>& chains_out) {
        chains_out.clear();
        auto& all_anc = cs.all_anc;
        all_anc.clear();
        if (all_anc.capacity() < qseeds.size() * 2) all_anc.reserve(qseeds.size() * 2);
        auto& hits = cs.hits;

        for (const auto& qs : qseeds) {
            if (!use_15mer_fallback && !qs.is_sync19) continue;
            hits.clear();
            bool m19 = (!use_15mer_fallback) ? true : (qs.is_sync19 != 0);
            if (use_15mer_fallback) m19 = false; // full 15-mer sensitivity in fallback pass!
            uint32_t occ = idx.query_seed(qs.mixed_core30, qs.flank8, m19, max_occ, hits);
            if (occ == 0 || occ > max_occ) continue;
            // Smooth IDF weight in [1..4] depending ONLY on exact global frequency `occ`
            int32_t w = (occ == 1) ? 4 : ((occ <= 4) ? 3 : ((occ <= 32) ? 2 : 1));
            for (const auto& h : hits) {
                uint8_t strand = h.sigma ^ qs.sigma;
                uint32_t u_q = (strand == 0) ? qs.q_center : (qlen - 1 - qs.q_center);
                uint64_t ck = (static_cast<uint64_t>(h.cid) << 1) | strand;
                all_anc.push_back(KeyedAnchor{ck, Anchor{h.r_center, u_q, w}});
            }
        }
        if (all_anc.empty()) return;

        std::sort(all_anc.begin(), all_anc.end(), [](const KeyedAnchor& a, const KeyedAnchor& b) {
            return a.ckey < b.ckey;
        });

        int32_t min_ch_sc = std::clamp<int32_t>(36 + static_cast<int32_t>(qlen / 8u), 54, 90);
        auto& grp = cs.grp;
        size_t i = 0;
        while (i < all_anc.size()) {
            size_t j = i + 1;
            while (j < all_anc.size() && all_anc[j].ckey == all_anc[i].ckey) ++j;
            uint32_t cid = static_cast<uint32_t>(all_anc[i].ckey >> 1);
            uint8_t strand = static_cast<uint8_t>(all_anc[i].ckey & 1ULL);
            grp.resize(j - i);
            for (size_t k = i; k < j; ++k) grp[k - i] = all_anc[k].anc;
            extract_chains_canonical(cid, strand, idx.contigs[cid].length, qlen, grp, min_ch_sc, chains_out);
            i = j;
        }
    };

    auto& chains = cs.chains;
    const uint32_t eff_max_occ = static_cast<uint32_t>(std::clamp<double>(256.0 / (1.0 + static_cast<double>(qlen) / 100000.0), 16.0, 256.0));
    collect_chains(false, eff_max_occ, chains);

    // Adaptive zero-knob sensitivity: if best 19-mer chain covers < 40% of read (or < 2 chains when checking paralogs on noisy reads),
    // automatically run 15-mer core lookup in the exact same index!
    uint32_t best_span = 0;
    for (const auto& c : chains) {
        uint32_t sp = c.q_last - c.q_first + 19;
        if (sp > best_span) best_span = sp;
    }
    if (chains.empty() || best_span < static_cast<uint32_t>(0.40 * qlen)) {
        auto& fb_chains = cs.fb_chains;
        collect_chains(true, 256, fb_chains);
        chains.insert(chains.end(), fb_chains.begin(), fb_chains.end());
    }
    if (chains.empty()) return;

    // Sort chains deterministically by score desc + canonical contig rank
    std::sort(chains.begin(), chains.end(), [&](const Chain& a, const Chain& b) {
        if (a.score != b.score) return a.score > b.score;
        uint32_t ra = idx.contigs[a.cid].canon_rank;
        uint32_t rb = idx.contigs[b.cid].canon_rank;
        if (ra != rb) return ra < rb;
        uint32_t La = idx.contigs[a.cid].length;
        uint32_t sa = std::min(a.r_first, La - 1 - a.r_last);
        uint32_t sb = std::min(b.r_first, La - 1 - b.r_last);
        return sa < sb;
    });

    // Align top candidate chains covering the primary query region (up to 12 paralog chains for exact SegDup PSV resolution!)
    const Chain& top_ch = chains[0];
    uint32_t top_qf = (top_ch.strand == 0) ? top_ch.q_first : (qlen - 1 - top_ch.q_last);
    uint32_t top_ql = (top_ch.strand == 0) ? top_ch.q_last  : (qlen - 1 - top_ch.q_first);

    auto chain_overlaps_cand = [](const Chain& ch, const CandAlign& ex) noexcept -> bool {
        if (ex.cid != ch.cid || ex.strand != ch.strand) return false;
        uint32_t cb = (ch.r_first > 9u) ? (ch.r_first - 9u) : 0u;
        uint32_t ce = ch.r_last + 10u;
        int64_t rovl = static_cast<int64_t>(std::min(ex.r_end, ce)) - static_cast<int64_t>(std::max(ex.r_start, cb));
        uint32_t mn = std::max(1u, std::min(ex.r_end - ex.r_start, ce - cb));
        return rovl >= static_cast<int64_t>(0.50 * mn);
    };
    auto cands_same_locus = [](const CandAlign& a, const CandAlign& b) noexcept -> bool {
        if (a.cid != b.cid || a.strand != b.strand) return false;
        int64_t rovl = static_cast<int64_t>(std::min(a.r_end, b.r_end)) - static_cast<int64_t>(std::max(a.r_start, b.r_start));
        uint32_t mn = std::max(1u, std::min(a.r_end - a.r_start, b.r_end - b.r_start));
        return rovl >= static_cast<int64_t>(0.50 * mn);
    };

    size_t aligned_pri = 0;
    size_t raw_pri_tries = 0;
    for (const auto& ch : chains) {
        uint32_t cqf = (ch.strand == 0) ? ch.q_first : (qlen - 1 - ch.q_last);
        uint32_t cql = (ch.strand == 0) ? ch.q_last  : (qlen - 1 - ch.q_first);
        int64_t ovl = static_cast<int64_t>(std::min(top_ql, cql)) - static_cast<int64_t>(std::max(top_qf, cqf));
        uint32_t min_w = std::max(1u, std::min(top_ql - top_qf + 1, cql - cqf + 1));
        if (ovl >= static_cast<int64_t>(0.30 * min_w)) {
            if (aligned_pri >= 1 && !primary_cands.empty() && primary_cands[0].nm <= 1 &&
                static_cast<int64_t>(ch.score) * 100 < static_cast<int64_t>(top_ch.score) * 55 && ch.anchors.size() < 3) {
                break;
            }
            bool strong_competitor = (aligned_pri == 0) ||
                                     (static_cast<int64_t>(ch.score) * 100 >= static_cast<int64_t>(top_ch.score) * 45) ||
                                     (ch.anchors.size() >= 3 && static_cast<int64_t>(ch.score) * 100 >= static_cast<int64_t>(top_ch.score) * 30);
            if (aligned_pri < 6 && raw_pri_tries < 24 && strong_competitor) {
                // Skip shifted tandem-repeat chains already covered by an accepted primary locus BEFORE DP!
                bool pre_dup = false;
                for (const auto& ex : primary_cands) {
                    if (chain_overlaps_cand(ch, ex)) { pre_dup = true; break; }
                }
                if (pre_dup) continue;
                ++raw_pri_tries;
                CandAlign ca;
                if (align_chain_candidate(idx, q_fwd.data(), q_rc.data(), qlen, ch, false, ca, inner_threads)) {
                    bool dup = false;
                    for (auto& ex : primary_cands) {
                        if (cands_same_locus(ex, ca)) {
                            if (cand_better_canonical(idx, ca, ex)) ex = ca;
                            dup = true;
                            break;
                        }
                    }
                    if (!dup) {
                        if (passes_mapping_filter(ca, idx.total_bases, qlen)) {
                            primary_cands.push_back(std::move(ca));
                        }
                        ++aligned_pri;
                    }
                }
            }
        }
    }

    std::sort(primary_cands.begin(), primary_cands.end(), [&](const CandAlign& a, const CandAlign& b) {
        return cand_better_canonical(idx, a, b);
    });
    if (primary_cands.empty()) return;

    // Extract disjoint query-interval supplementary split-SV alignments with smooth monotone thresholds,
    // strict disjointness against covered/emitted loci (zero self-cloning!), and exact per-supp Bayesian MAPQ.
    if (qlen >= 90) {
        const uint32_t min_cspan = std::clamp<uint32_t>(qlen / 6u, 34u, 200u);
        const uint32_t min_saln  = std::clamp<uint32_t>(qlen / 5u, 45u, 200u);
        const size_t max_supps   = std::max<size_t>(16u, static_cast<size_t>(qlen / 50000u));
        std::vector<std::pair<uint32_t, uint32_t>> covered;
        covered.emplace_back(primary_cands[0].q_cov_beg, primary_cands[0].q_cov_end);

        auto overlaps_covered = [&](uint32_t qb, uint32_t qe, double frac) noexcept -> bool {
            uint32_t len = (qe > qb) ? (qe - qb) : 1u;
            for (const auto& [cb, ce] : covered) {
                int64_t ov = static_cast<int64_t>(std::min(ce, qe)) - static_cast<int64_t>(std::max(cb, qb));
                if (ov > static_cast<int64_t>(frac * len)) return true;
            }
            return false;
        };
        auto overlaps_emitted = [&](const CandAlign& x) noexcept -> bool {
            if (cands_same_locus(primary_cands[0], x)) return true;
            for (const auto& ex : supp_cands) {
                if (cands_same_locus(ex, x)) return true;
            }
            return false;
        };

        for (size_t ci = 0; ci < chains.size(); ++ci) {
            if (supp_cands.size() >= max_supps) break;
            const auto& ch = chains[ci];
            uint32_t cqf = (ch.strand == 0) ? ch.q_first : (qlen - 1 - ch.q_last);
            uint32_t cql = (ch.strand == 0) ? ch.q_last  : (qlen - 1 - ch.q_first);
            uint32_t cspan = cql - cqf + 19;
            if (cspan < min_cspan) continue;
            if (overlaps_covered(cqf, cql + 1u, 0.20)) continue;

            // Skip chains whose genomic locus is already emitted as primary or an earlier supplementary
            bool em_pre = chain_overlaps_cand(ch, primary_cands[0]);
            if (!em_pre) {
                for (const auto& ex : supp_cands) {
                    if (chain_overlaps_cand(ch, ex)) { em_pre = true; break; }
                }
            }
            if (em_pre) continue;

            CandAlign sa;
            if (align_chain_candidate(idx, q_fwd.data(), q_rc.data(), qlen, ch, true, sa, inner_threads)) {
                uint32_t saln = sa.q_cov_end - sa.q_cov_beg;
                if (saln >= min_saln && passes_mapping_filter(sa, idx.total_bases, saln) &&
                    !overlaps_covered(sa.q_cov_beg, sa.q_cov_end, 0.25) && !overlaps_emitted(sa)) {
                    const uint32_t orig_qb = sa.q_cov_beg;
                    const uint32_t orig_qe = sa.q_cov_end;

                    // Score competing paralog chains mutually covering THIS supplementary interval [orig_qb, orig_qe)
                    std::vector<CandAlign> scomp_alns;
                    scomp_alns.push_back(sa);
                    size_t s_eval = 0;
                    size_t raw_s_tries = 0;
                    for (size_t cj = 0; cj < chains.size() && s_eval < 5 && raw_s_tries < 20; ++cj) {
                        if (cj == ci) continue;
                        const auto& c2 = chains[cj];
                        if (static_cast<int64_t>(c2.score) * 100 < static_cast<int64_t>(ch.score) * 45) continue;
                        uint32_t qf2 = (c2.strand == 0) ? c2.q_first : (qlen - 1 - c2.q_last);
                        uint32_t ql2 = (c2.strand == 0) ? c2.q_last  : (qlen - 1 - c2.q_first);
                        // Exclude chains overlapping any already-covered primary/supp interval!
                        if (overlaps_covered(qf2, ql2 + 1u, 0.25)) continue;
                        // Require mutual overlap with THIS supplementary segment's own interval!
                        int64_t ovc = static_cast<int64_t>(std::min(orig_qe, ql2 + 1u)) - static_cast<int64_t>(std::max(orig_qb, qf2));
                        if (ovc < static_cast<int64_t>(0.50 * saln)) continue;
                        // Skip shifted tandem-repeat chains already represented in scomp_alns or emitted loci BEFORE DP!
                        bool pre_seen = chain_overlaps_cand(c2, primary_cands[0]);
                        if (!pre_seen) {
                            for (const auto& ex : supp_cands) if (chain_overlaps_cand(c2, ex)) { pre_seen = true; break; }
                        }
                        if (!pre_seen) {
                            for (const auto& ex : scomp_alns) if (chain_overlaps_cand(c2, ex)) { pre_seen = true; break; }
                        }
                        if (pre_seen) continue;

                        ++raw_s_tries;
                        CandAlign alt;
                        if (align_chain_candidate(idx, q_fwd.data(), q_rc.data(), qlen, c2, true, alt, 1)) {
                            if (overlaps_emitted(alt) || overlaps_covered(alt.q_cov_beg, alt.q_cov_end, 0.25)) continue;
                            int64_t ov_alt = static_cast<int64_t>(std::min(orig_qe, alt.q_cov_end)) - static_cast<int64_t>(std::max(orig_qb, alt.q_cov_beg));
                            if (ov_alt < static_cast<int64_t>(0.50 * saln)) continue;
                            bool same_loc = false;
                            for (auto& ex : scomp_alns) {
                                if (cands_same_locus(ex, alt)) {
                                    if (cand_better_canonical(idx, alt, ex)) ex = alt;
                                    same_loc = true;
                                    break;
                                }
                            }
                            if (!same_loc) {
                                scomp_alns.push_back(std::move(alt));
                                ++s_eval;
                            }
                        }
                    }
                    std::sort(scomp_alns.begin(), scomp_alns.end(), [&](const CandAlign& a, const CandAlign& b) {
                        return cand_better_canonical(idx, a, b);
                    });
                    sa = std::move(scomp_alns[0]);
                    sa.comp_scores.clear();
                    for (size_t k = 1; k < scomp_alns.size(); ++k) sa.comp_scores.push_back(scomp_alns[k].score);
                    sa.is_supp = true;
                    // Always mark the tested tail interval covered so repeat chains cannot re-trigger!
                    covered.emplace_back(orig_qb, orig_qe);
                    if (!overlaps_emitted(sa)) {
                        if (sa.q_cov_beg != orig_qb || sa.q_cov_end != orig_qe) {
                            covered.emplace_back(sa.q_cov_beg, sa.q_cov_end);
                        }
                        supp_cands.push_back(std::move(sa));
                    }
                }
            }
        }
    }
}

struct OutRecord {
    std::string qname;
    uint16_t flag = 4;
    int32_t cid = -1;       // -1 if unmapped
    int32_t pos = -1;       // 0-based (-1 if unmapped)
    int32_t end_pos = -1;   // 0-based exclusive
    uint8_t mapq = 0;
    std::vector<uint32_t> cigar;
    int32_t next_cid = -1;
    int32_t next_pos = -1;
    int32_t tlen = 0;
    std::string seq;        // oriented for SAM/BAM (+: fwd, -: RC)
    std::string qual;       // oriented for SAM/BAM (+: fwd, -: rev)
    int32_t nm = 0;
    int32_t as_score = 0;
    int32_t xs_score = 0;
    int32_t mq_mate = -1;   // MQ:i mate MAPQ (-1 if N/A)
    std::string mc_tag;     // MC:Z mate CIGAR
    std::string md_tag;     // MD:Z mismatch/deletion string
    std::string rg_id;      // RG:Z read group ID
    std::string sa_tag;     // "rname,pos1,strand,cigar,mapq,nm;..."
    std::vector<uint8_t> raw_bam_aux;
};

inline std::string compute_md_and_eqx(const StadiaIndex& idx, uint32_t cid, uint32_t r_start, uint32_t r_end,
                                      std::vector<uint32_t>& cigar, std::string_view seq) {
    // Stream reference bases in 64-KiB chunks (zero multi-MB allocation on chromosome assemblies!)
    thread_local std::vector<uint8_t> rchunk;
    uint32_t chunk_beg = r_start, chunk_end = r_start;
    auto ref_at = [&](uint32_t rel_u) -> uint8_t {
        uint32_t g = r_start + rel_u;
        if (g >= chunk_end || g < chunk_beg) {
            chunk_beg = g;
            chunk_end = std::min<uint32_t>(r_end, g + 65536u);
            idx.extract_ref_slice(cid, chunk_beg, chunk_end, rchunk);
        }
        return rchunk[g - chunk_beg];
    };
    std::string md;
    md.reserve(32);
    uint32_t mrun = 0, ui = 0, vi = 0;
    char num[16];
    auto flush_mrun = [&]() {
        int n = std::snprintf(num, sizeof(num), "%u", mrun);
        md.append(num, static_cast<size_t>(n));
        mrun = 0;
    };
    std::vector<uint32_t> eqx_cig;
    eqx_cig.reserve(cigar.size() + 8);
    for (uint32_t c : cigar) {
        uint32_t len = cigar_len(c), op = cigar_op(c);
        if (op == CIG_S || op == CIG_H) {
            if (op == CIG_S) vi += len;
            push_cigar(eqx_cig, len, op);
        } else if (op == CIG_I) {
            vi += len;
            push_cigar(eqx_cig, len, CIG_I);
        } else if (op == CIG_M || op == CIG_EQ || op == CIG_X) {
            for (uint32_t k = 0; k < len; ++k) {
                uint8_t rb04 = ref_at(ui++);
                char rb = BASE_CHAR[rb04 < 4 ? rb04 : 4];
                uint8_t qb04 = BASE_LUT[static_cast<uint8_t>(seq[vi++])];
                if (rb04 < 4 && rb04 == qb04) {
                    ++mrun;
                    push_cigar(eqx_cig, 1, CIG_EQ);
                } else {
                    flush_mrun();
                    md.push_back(rb);
                    push_cigar(eqx_cig, 1, CIG_X);
                }
            }
        } else if (op == CIG_D) {
            flush_mrun();
            md.push_back('^');
            for (uint32_t k = 0; k < len; ++k) {
                uint8_t rb04 = ref_at(ui++);
                md.push_back(BASE_CHAR[rb04 < 4 ? rb04 : 4]);
            }
            push_cigar(eqx_cig, len, CIG_D);
        } else {
            if (op == CIG_N) ui += len;
            push_cigar(eqx_cig, len, op);
        }
    }
    cigar = std::move(eqx_cig);
    flush_mrun();
    return md;
}

inline uint8_t compute_bayesian_mapq(const std::vector<CandAlign>& cands,
                                     uint64_t total_ref_bases, uint32_t qlen,
                                     double beta) noexcept {
    if (cands.empty()) return 0;
    if (cands.size() >= 2 && cands[0].score <= cands[1].score) return 0;

    const double s1 = cands[0].eff_score;
    const double s0 = null_expected_score(total_ref_bases, qlen) + 32.0;
    // Log-sum-exp of competitor weights (null + paralogs 1..K-1) relative to s1
    double sum_other = std::exp(std::clamp(beta * (s0 - s1), -60.0, 20.0));
    for (size_t k = 1; k < cands.size(); ++k) {
        double ds = static_cast<double>(cands[k].score - cands[0].score);
        sum_other += std::exp(std::clamp(beta * ds, -60.0, 0.0));
    }
    // P_wrong = sum_other / (1.0 + sum_other)
    double p_wrong = sum_other / (1.0 + sum_other);
    if (p_wrong >= 0.99) return 0;
    if (p_wrong <= 1e-6) return 60;
    int mq = static_cast<int>(std::llround(-10.0 * std::log10(p_wrong)));
    return static_cast<uint8_t>(std::clamp(mq, 0, 60));
}


inline uint8_t compute_supp_bayesian_mapq(const CandAlign& sa, uint64_t total_ref_bases, double beta) noexcept {
    if (!sa.comp_scores.empty() && sa.score <= sa.comp_scores[0]) return 0;
    uint32_t saln = (sa.q_cov_end > sa.q_cov_beg) ? (sa.q_cov_end - sa.q_cov_beg) : 1u;
    const double s1 = sa.eff_score;
    const double s0 = null_expected_score(total_ref_bases, saln) + 32.0;
    double sum_other = std::exp(std::clamp(beta * (s0 - s1), -60.0, 20.0));
    for (int64_t csc : sa.comp_scores) {
        double ds = static_cast<double>(csc - sa.score);
        sum_other += std::exp(std::clamp(beta * ds, -60.0, 0.0));
    }
    double p_wrong = sum_other / (1.0 + sum_other);
    if (p_wrong >= 0.99) return 0;
    if (p_wrong <= 1e-6) return 60;
    int mq = static_cast<int>(std::llround(-10.0 * std::log10(p_wrong)));
    return static_cast<uint8_t>(std::clamp(mq, 0, 60));
}

inline OutRecord build_sam_record(const StadiaIndex& idx, const ReadRecord& rd,
                                  const CandAlign* ca, uint16_t extra_flag,
                                  int64_t sub_sc) {
    OutRecord rec;
    rec.qname = rd.name;
    if (!ca) {
        rec.flag = static_cast<uint16_t>(extra_flag | 0x4u);
        rec.seq = rd.seq;
        rec.qual = rd.qual.empty() ? std::string(rd.seq.size(), 'I') : rd.qual;
        rec.raw_bam_aux = rd.raw_bam_aux;
        return rec;
    }
    uint16_t flg = extra_flag;
    if (ca->strand != 0) flg |= 0x10u;
    if (ca->is_supp) flg |= 0x800u;
    rec.flag = flg;
    rec.cid = static_cast<int32_t>(ca->cid);
    rec.pos = static_cast<int32_t>(ca->r_start);
    rec.end_pos = static_cast<int32_t>(ca->r_end);
    rec.mapq = ca->mapq;
    rec.cigar = ca->cigar;
    rec.nm = static_cast<int32_t>(ca->nm);
    rec.as_score = static_cast<int32_t>(std::clamp<int64_t>(ca->score, INT32_MIN, INT32_MAX));
    rec.xs_score = static_cast<int32_t>(std::clamp<int64_t>(sub_sc, INT32_MIN, INT32_MAX));

    uint32_t qlen_full = static_cast<uint32_t>(rd.seq.size());
    uint32_t lead_clip = 0, trail_clip = 0;
    if (ca->is_supp && !rec.cigar.empty()) {
        // SAMv1 standard hard-clipping on 0x800 supplementaries (prevents O(N_supp * |Q|) RAM blowup on 64-Mb assemblies!)
        if (cigar_op(rec.cigar.front()) == CIG_S) {
            lead_clip = cigar_len(rec.cigar.front());
            rec.cigar.front() = make_cigar_op(lead_clip, CIG_H);
        }
        if (rec.cigar.size() > 1 && cigar_op(rec.cigar.back()) == CIG_S) {
            trail_clip = cigar_len(rec.cigar.back());
            rec.cigar.back() = make_cigar_op(trail_clip, CIG_H);
        }
    }
    uint32_t sub_beg = std::min(lead_clip, qlen_full);
    uint32_t sub_end = (qlen_full >= trail_clip) ? std::max(sub_beg, qlen_full - trail_clip) : sub_beg;
    uint32_t sub_len = sub_end - sub_beg;

    if (ca->strand == 0) {
        rec.seq.assign(rd.seq.data() + sub_beg, sub_len);
        if (rd.qual.empty()) rec.qual.assign(sub_len, 'I');
        else rec.qual.assign(rd.qual.data() + sub_beg, sub_len);
    } else {
        // Oriented RC slice [sub_beg, sub_end) corresponds to forward read [qlen_full - sub_end, qlen_full - sub_beg) reversed+complemented!
        uint32_t f_beg = qlen_full - sub_end;
        rec.seq.resize(sub_len);
        for (uint32_t i = 0; i < sub_len; ++i) {
            uint8_t b = BASE_LUT[static_cast<uint8_t>(rd.seq[f_beg + sub_len - 1u - i])];
            rec.seq[i] = (b < 4) ? BASE_CHAR[3u - b] : 'N';
        }
        if (rd.qual.empty()) {
            rec.qual.assign(sub_len, 'I');
        } else {
            rec.qual.resize(sub_len);
            for (uint32_t i = 0; i < sub_len; ++i) {
                rec.qual[i] = rd.qual[f_beg + sub_len - 1u - i];
            }
        }
    }
    rec.md_tag = compute_md_and_eqx(idx, ca->cid, ca->r_start, ca->r_end, rec.cigar, rec.seq);
    if (!ca->is_supp) rec.raw_bam_aux = rd.raw_bam_aux;
    return rec;
}

inline void align_single_end(const StadiaIndex& idx, const CalibModel& cal,
                             const ReadRecord& rd, std::vector<OutRecord>& out_recs, int inner_threads = 1) {
    std::vector<CandAlign> pri, supp;
    find_read_candidates(idx, rd.seq, pri, supp, inner_threads);
    if (pri.empty()) {
        out_recs.push_back(build_sam_record(idx, rd, nullptr, 0, 0));
        return;
    }
    uint32_t qlen = static_cast<uint32_t>(rd.seq.size());
    pri[0].mapq = compute_bayesian_mapq(pri, idx.total_bases, qlen, cal.beta_mapq);
    int64_t sub_sc = (pri.size() >= 2) ? pri[1].score : 0;

    for (auto& s : supp) {
        s.mapq = compute_supp_bayesian_mapq(s, idx.total_bases, cal.beta_mapq);
    }

    // Build reciprocal SA:Z tags if supplementaries exist
    std::vector<const CandAlign*> all_segs;
    if (!supp.empty()) {
        all_segs.push_back(&pri[0]);
        for (const auto& s : supp) all_segs.push_back(&s);
    }

    std::vector<OutRecord> built;
    built.reserve(1 + supp.size());
    built.push_back(build_sam_record(idx, rd, &pri[0], 0, sub_sc));
    for (size_t i = 0; i < supp.size(); ++i) {
        built.push_back(build_sam_record(idx, rd, &supp[i], 0, 0));
    }
    if (built.size() > 1) {
        auto fmt_sa_out = [&](const OutRecord& o) {
            char b[64];
            int n = std::snprintf(b, sizeof(b), ",%d,%c,", o.pos + 1, (o.flag & 0x10u) ? '-' : '+');
            std::string s = idx.contigs[o.cid].name;
            s.append(b, static_cast<size_t>(n));
            s += cigar_to_string(o.cigar);
            n = std::snprintf(b, sizeof(b), ",%u,%d;", static_cast<unsigned>(o.mapq), o.nm);
            s.append(b, static_cast<size_t>(n));
            return s;
        };
        for (size_t i = 0; i < built.size(); ++i) {
            for (size_t k = 0; k < built.size(); ++k) {
                if (k != i) built[i].sa_tag += fmt_sa_out(built[k]);
            }
        }
    }
    for (auto& b : built) out_recs.push_back(std::move(b));
}

// Symmetric Mate Rescue: given anchor hits from mate A, try rescuing mate B in expected inward FR window!
inline void rescue_mate_from_anchors(const StadiaIndex& idx, const CalibModel& cal,
                                     const std::vector<CandAlign>& anchor_hits,
                                     std::string_view mate_seq,
                                     std::vector<CandAlign>& mate_hits) {
    const uint32_t qlen = static_cast<uint32_t>(mate_seq.size());
    if (qlen < 25 || anchor_hits.empty()) return;

    std::vector<uint8_t> q_fwd, q_rc;
    encode_bases_04(mate_seq, q_fwd);
    revcomp_04(q_fwd.data(), qlen, q_rc);

    const uint32_t span = static_cast<uint32_t>(std::clamp(cal.pe_mu + 5.0 * cal.pe_sigma, 500.0, 1800.0));
    const size_t max_rescue = std::min<size_t>(4, anchor_hits.size());

    for (size_t k = 0; k < max_rescue; ++k) {
        const auto& ah = anchor_hits[k];
        if (k > 0 && ah.score + 36 < anchor_hits[0].score && !mate_hits.empty()) break;
        const uint8_t target_strand = ah.strand ^ 1u;
        const uint32_t L = idx.contigs[ah.cid].length;

        // Expected inward FR window:
        // If ah is '+', mate is '-' downstream: [ah.r_start, min(L, ah.r_start + span)]
        // If ah is '-', mate is '+' upstream:   [max(0, ah.r_end - span), ah.r_end]
        uint32_t ws = 0, we = 0;
        if (ah.strand == 0) {
            ws = ah.r_start;
            we = std::min<uint32_t>(L, ah.r_start + span);
        } else {
            ws = (ah.r_end > span) ? (ah.r_end - span) : 0u;
            we = ah.r_end;
        }
        if (we <= ws + qlen / 2) continue;

        // Skip if mate_hits already has a hit in [ws, we] on (ah.cid, target_strand)
        bool exists = false;
        for (const auto& mh : mate_hits) {
            if (mh.cid == ah.cid && mh.strand == target_strand &&
                mh.r_end > ws && mh.r_start < we) {
                exists = true;
                break;
            }
        }
        if (exists) continue;

        std::vector<uint8_t> u_win;
        idx.extract_ref_slice(ah.cid, ws, we, u_win);
        const uint8_t* v = (target_strand == 0) ? q_fwd.data() : q_rc.data();
        std::vector<std::pair<uint32_t, uint32_t>> empty_pins;
        AlignResult ar;
        align_window_canonical(u_win.data(), static_cast<uint32_t>(u_win.size()), v, qlen, empty_pins, true, ar);
        if (ar.cigar.empty() || ar.u_end <= ar.u_start) continue;

        CandAlign ca;
        ca.cid = ah.cid;
        ca.strand = target_strand;
        ca.r_start = ws + ar.u_start;
        ca.r_end   = ws + ar.u_end;
        compute_query_cov(ar.cigar, qlen, target_strand, ca.q_cov_beg, ca.q_cov_end);
        ca.score = ar.score;
        ca.nm = ar.nm;
        ca.matches = ar.matches;
        ca.max_del = ar.max_del;
        ca.max_ins = ar.max_ins;
        ca.cigar = std::move(ar.cigar);
        uint32_t cov_len = (ca.q_cov_end > ca.q_cov_beg) ? (ca.q_cov_end - ca.q_cov_beg) : 0u;
        uint32_t o_beg = (target_strand == 0) ? ca.q_cov_beg : (qlen - ca.q_cov_end);
        double h2 = seq_entropy_bits(v + o_beg, cov_len);
        ca.eff_score = static_cast<double>(ca.score) * std::clamp(h2 / 1.72, 0.0, 1.0);
        if (passes_mapping_filter(ca, idx.total_bases, qlen)) {
            mate_hits.push_back(std::move(ca));
        }
    }
    std::sort(mate_hits.begin(), mate_hits.end(), [&](const CandAlign& a, const CandAlign& b) {
        return cand_better_canonical(idx, a, b);
    });
}

// Symmetric Paired-End Alignment (100% R1 <-> R2 swap, RC(ref), RC(read), and contig-order invariant!)
inline void align_paired_end(const StadiaIndex& idx, const CalibModel& cal,
                             const ReadRecord& r1, const ReadRecord& r2,
                             std::vector<OutRecord>& out_recs) {
    std::vector<CandAlign> h1, s1, h2, s2;
    find_read_candidates(idx, r1.seq, h1, s1);
    find_read_candidates(idx, r2.seq, h2, s2);

    bool skip_rescue = false;
    if (h1.size() == 1 && h2.size() == 1 && h1[0].cid == h2[0].cid && h1[0].strand != h2[0].strand) {
        const CandAlign& hp = (h1[0].strand == 0) ? h1[0] : h2[0];
        const CandAlign& hm = (h1[0].strand == 0) ? h2[0] : h1[0];
        if (hm.r_end >= hp.r_start && (hm.r_end - hp.r_start) <= static_cast<uint32_t>(std::max(1000.0, cal.pe_mu + 6.0 * cal.pe_sigma))) {
            skip_rescue = true;
        }
    }
    std::vector<CandAlign> orig_h1 = h1, orig_h2 = h2;
    if (!skip_rescue) {
        rescue_mate_from_anchors(idx, cal, orig_h1, r2.seq, h2);
        rescue_mate_from_anchors(idx, cal, orig_h2, r1.seq, h1);
    }

    const uint32_t q1len = static_cast<uint32_t>(r1.seq.size());
    const uint32_t q2len = static_cast<uint32_t>(r2.seq.size());

    if (h1.empty() && h2.empty()) {
        OutRecord o1 = build_sam_record(idx, r1, nullptr, 0x1u | 0x8u | 0x40u, 0);
        OutRecord o2 = build_sam_record(idx, r2, nullptr, 0x1u | 0x8u | 0x80u, 0);
        out_recs.push_back(std::move(o1));
        out_recs.push_back(std::move(o2));
        return;
    }

    struct PairCand {
        size_t i1;
        size_t i2;
        int64_t pair_score;
        double eff_pair_score;
        uint32_t cid;
        uint32_t frag_start;
        uint32_t frag_end;
        bool proper;
    };
    std::vector<PairCand> pairs;
    const double max_proper_ins = std::max(1000.0, cal.pe_mu + 6.0 * cal.pe_sigma);
    const double var2 = 2.0 * std::max(400.0, cal.pe_sigma * cal.pe_sigma);

    for (size_t i = 0; i < h1.size(); ++i) {
        for (size_t j = 0; j < h2.size(); ++j) {
            if (h1[i].cid != h2[j].cid || h1[i].strand == h2[j].strand) continue;
            const CandAlign& hp = (h1[i].strand == 0) ? h1[i] : h2[j];
            const CandAlign& hm = (h1[i].strand == 0) ? h2[j] : h1[i];
            if (hm.r_end < hp.r_start) continue;
            uint32_t flen = hm.r_end - hp.r_start;
            if (flen > static_cast<uint32_t>(max_proper_ins)) continue;

            double diff = static_cast<double>(flen) - cal.pe_mu;
            int64_t ins_pen = static_cast<int64_t>(std::min<long long>(40LL, std::llround(2.0 * (diff * diff) / var2)));
            int64_t psc = h1[i].score + h2[j].score - ins_pen;
            double epsc = h1[i].eff_score + h2[j].eff_score - static_cast<double>(ins_pen);
            pairs.push_back(PairCand{i, j, psc, epsc, h1[i].cid, hp.r_start, hm.r_end, true});
        }
    }

    auto set_sam_tlen = [](OutRecord& a, OutRecord& b) {
        if (a.cid >= 0 && b.cid >= 0 && a.cid == b.cid) {
            int32_t left = std::min(a.pos, b.pos);
            int32_t right = std::max(a.end_pos, b.end_pos);
            int32_t span = std::max(0, right - left);
            bool a_left = (a.pos < b.pos) || (a.pos == b.pos && !(a.flag & 0x10u));
            a.tlen = a_left ? span : -span;
            b.tlen = -a.tlen;
        }
    };

    auto emit_mate_with_supps = [&](const ReadRecord& rd, OutRecord& prim,
                                    const CandAlign* prim_ca,
                                    const std::vector<CandAlign>& supps,
                                    const std::vector<CandAlign>& orig_pri,
                                    uint16_t mate_base_flg) {
        if (prim.cid < 0 || (prim.flag & 0x4u)) {
            out_recs.push_back(std::move(prim));
            return;
        }
        uint32_t ql = static_cast<uint32_t>(rd.seq.size());
        uint32_t p_qb = 0, p_qe = ql;
        if (prim_ca) { p_qb = prim_ca->q_cov_beg; p_qe = prim_ca->q_cov_end; }
        else compute_query_cov(prim.cigar, ql, (prim.flag & 0x10u) ? 1u : 0u, p_qb, p_qe);

        // Combine explicit supps + any disjoint original hit (e.g. inter-chromosomal split rescued by mate!)
        std::vector<CandAlign> cand_supps = supps;
        const uint32_t min_saln = std::clamp<uint32_t>(ql / 5u, 45u, 200u);
        if (!orig_pri.empty()) {
            const auto& op = orig_pri[0];
            uint32_t opl = (op.q_cov_end > op.q_cov_beg) ? (op.q_cov_end - op.q_cov_beg) : 0u;
            int64_t qov = static_cast<int64_t>(std::min(p_qe, op.q_cov_end)) - static_cast<int64_t>(std::max(p_qb, op.q_cov_beg));
            if (opl >= min_saln && qov <= static_cast<int64_t>(0.25 * opl)) {
                CandAlign promoted = op;
                promoted.comp_scores.clear();
                for (size_t k = 1; k < orig_pri.size(); ++k) promoted.comp_scores.push_back(orig_pri[k].score);
                promoted.is_supp = true;
                cand_supps.push_back(std::move(promoted));
            }
        }
        if (cand_supps.empty()) {
            out_recs.push_back(std::move(prim));
            return;
        }

        // Never carry 0x2 (PROPER_PAIR) onto 0x800 supplementary splits!
        uint16_t supp_base_flg = static_cast<uint16_t>(mate_base_flg & ~(0x2u | 0x10u));
        std::vector<std::pair<uint32_t, uint32_t>> covered = {{p_qb, p_qe}};
        std::vector<OutRecord> segs;
        segs.reserve(1 + cand_supps.size());
        segs.push_back(std::move(prim));

        for (auto sc : cand_supps) {
            if (static_cast<int32_t>(sc.cid) == segs[0].cid &&
                static_cast<int32_t>(sc.r_end) > segs[0].pos && static_cast<int32_t>(sc.r_start) < segs[0].end_pos) continue;
            uint32_t saln = (sc.q_cov_end > sc.q_cov_beg) ? (sc.q_cov_end - sc.q_cov_beg) : 0u;
            if (saln < min_saln) continue;
            bool q_dup = false;
            for (const auto& [cb, ce] : covered) {
                int64_t ov = static_cast<int64_t>(std::min(ce, sc.q_cov_end)) - static_cast<int64_t>(std::max(cb, sc.q_cov_beg));
                if (ov > static_cast<int64_t>(0.25 * saln)) { q_dup = true; break; }
            }
            if (q_dup) continue;
            sc.is_supp = true;
            sc.mapq = compute_supp_bayesian_mapq(sc, idx.total_bases, cal.beta_mapq);
            covered.emplace_back(sc.q_cov_beg, sc.q_cov_end);
            OutRecord sr = build_sam_record(idx, rd, &sc, supp_base_flg, 0);
            sr.next_cid = segs[0].next_cid;
            sr.next_pos = segs[0].next_pos;
            sr.tlen = 0;
            sr.mc_tag = segs[0].mc_tag;
            sr.mq_mate = segs[0].mq_mate;
            segs.push_back(std::move(sr));
        }
        if (segs.size() > 1) {
            auto fmt_sa_out = [&](const OutRecord& o) {
                char b[64];
                int n = std::snprintf(b, sizeof(b), ",%d,%c,", o.pos + 1, (o.flag & 0x10u) ? '-' : '+');
                std::string s = idx.contigs[o.cid].name;
                s.append(b, static_cast<size_t>(n));
                s += cigar_to_string(o.cigar);
                n = std::snprintf(b, sizeof(b), ",%u,%d;", static_cast<unsigned>(o.mapq), o.nm);
                s.append(b, static_cast<size_t>(n));
                return s;
            };
            for (size_t i = 0; i < segs.size(); ++i) {
                for (size_t k = 0; k < segs.size(); ++k) {
                    if (k != i) segs[i].sa_tag += fmt_sa_out(segs[k]);
                }
            }
        }
        for (auto& sg : segs) out_recs.push_back(std::move(sg));
    };

    if (!pairs.empty()) {
        std::sort(pairs.begin(), pairs.end(), [&](const PairCand& a, const PairCand& b) {
            if (a.pair_score != b.pair_score) return a.pair_score > b.pair_score;
            uint32_t ra = idx.contigs[a.cid].canon_rank;
            uint32_t rb = idx.contigs[b.cid].canon_rank;
            if (ra != rb) return ra < rb;
            uint32_t La = idx.contigs[a.cid].length;
            uint32_t sa = std::min(a.frag_start, La - a.frag_end);
            uint32_t sb = std::min(b.frag_start, La - b.frag_end);
            if (sa != sb) return sa < sb;
            return a.frag_start < b.frag_start;
        });

        uint8_t pair_mq = 0;
        if (!(pairs.size() >= 2 && pairs[0].pair_score <= pairs[1].pair_score)) {
            double s1_eff = pairs[0].eff_pair_score;
            double s0 = null_expected_score(idx.total_bases, q1len + q2len) + 42.0;
            double sum_other = std::exp(std::clamp(cal.beta_mapq * (s0 - s1_eff), -60.0, 20.0));
            for (size_t k = 1; k < pairs.size(); ++k) {
                double ds = static_cast<double>(pairs[k].pair_score - pairs[0].pair_score);
                sum_other += std::exp(std::clamp(cal.beta_mapq * ds, -60.0, 0.0));
            }
            double p_wrong = sum_other / (1.0 + sum_other);
            if (p_wrong <= 1e-6) pair_mq = 60;
            else if (p_wrong < 0.99) pair_mq = static_cast<uint8_t>(std::clamp(static_cast<int>(std::llround(-10.0 * std::log10(p_wrong))), 0, 60));
        }

        CandAlign c1 = h1[pairs[0].i1];
        CandAlign c2 = h2[pairs[0].i2];
        c1.mapq = pair_mq;
        c2.mapq = pair_mq;

        uint16_t f1 = 0x1u | 0x2u | 0x40u | (c2.strand ? 0x20u : 0u);
        uint16_t f2 = 0x1u | 0x2u | 0x80u | (c1.strand ? 0x20u : 0u);
        int64_t sub_p = (pairs.size() >= 2) ? pairs[1].pair_score : 0;

        OutRecord o1 = build_sam_record(idx, r1, &c1, f1, sub_p);
        OutRecord o2 = build_sam_record(idx, r2, &c2, f2, sub_p);
        o1.next_cid = o2.cid; o1.next_pos = o2.pos;
        o2.next_cid = o1.cid; o2.next_pos = o1.pos;
        set_sam_tlen(o1, o2);
        o1.mc_tag = cigar_to_string(o2.cigar); o1.mq_mate = o2.mapq;
        o2.mc_tag = cigar_to_string(o1.cigar); o2.mq_mate = o1.mapq;

        emit_mate_with_supps(r1, o1, &c1, s1, orig_h1, f1);
        emit_mate_with_supps(r2, o2, &c2, s2, orig_h2, f2);
        return;
    }

    // Discordant / single-mate mapped fallback (WITH exact SAMv1 §1.4.9 TLEN on same-contig pairs!)
    const CandAlign* p1 = h1.empty() ? nullptr : &h1[0];
    const CandAlign* p2 = h2.empty() ? nullptr : &h2[0];
    CandAlign c1_tmp, c2_tmp;
    if (p1) { c1_tmp = *p1; c1_tmp.mapq = compute_bayesian_mapq(h1, idx.total_bases, q1len, cal.beta_mapq); p1 = &c1_tmp; }
    if (p2) { c2_tmp = *p2; c2_tmp.mapq = compute_bayesian_mapq(h2, idx.total_bases, q2len, cal.beta_mapq); p2 = &c2_tmp; }

    uint16_t f1 = 0x1u | 0x40u | (p2 ? (p2->strand ? 0x20u : 0u) : 0x8u);
    uint16_t f2 = 0x1u | 0x80u | (p1 ? (p1->strand ? 0x20u : 0u) : 0x8u);
    OutRecord o1 = build_sam_record(idx, r1, p1, f1, h1.size() >= 2 ? h1[1].score : 0);
    OutRecord o2 = build_sam_record(idx, r2, p2, f2, h2.size() >= 2 ? h2[1].score : 0);
    if (p1 && p2) {
        o1.next_cid = o2.cid; o1.next_pos = o2.pos;
        o2.next_cid = o1.cid; o2.next_pos = o1.pos;
        set_sam_tlen(o1, o2);
        o1.mc_tag = cigar_to_string(o2.cigar); o1.mq_mate = o2.mapq;
        o2.mc_tag = cigar_to_string(o1.cigar); o2.mq_mate = o1.mapq;
    } else if (p1 && !p2) {
        o2.cid = -1; o2.pos = -1;
        o1.next_cid = -1; o1.next_pos = -1;
        o2.next_cid = o1.cid; o2.next_pos = o1.pos;
    } else if (!p1 && p2) {
        o1.next_cid = o2.cid; o1.next_pos = o2.pos;
    }
    emit_mate_with_supps(r1, o1, p1, s1, orig_h1, f1);
    emit_mate_with_supps(r2, o2, p2, s2, orig_h2, f2);
}

// Self-Calibration from K=4096 Sequence-Canonical Min-Hash Sketch
// Commutative int64_t sufficient statistics -> 100% invariant under read shuffle, mate swap, RC, contig shuffle, and thread count!
struct SketchItem {
    uint64_t canon_key = 0;
    std::string s1;
    std::string s2;
};

inline CalibModel calibrate_from_sketch(const StadiaIndex& idx, const std::vector<SketchItem>& sketch, bool is_pe) {
    CalibModel cal;
    cal.is_pe = is_pe;
    if (sketch.empty()) return cal;

    int64_t sum_bases = 0;
    int64_t sum_nm = 0;
    int64_t n_conf_pe = 0;
    int64_t sum_isize = 0;
    int64_t sum_isize_sq = 0;

    for (const auto& item : sketch) {
        if (!is_pe) {
            std::vector<CandAlign> pri, supp;
            find_read_candidates(idx, item.s1, pri, supp);
            if (!pri.empty() && (pri.size() == 1 || pri[0].score >= pri[1].score + 36)) {
                uint32_t aln = pri[0].q_cov_end - pri[0].q_cov_beg;
                sum_bases += aln;
                sum_nm += pri[0].nm;
            }
        } else {
            std::vector<CandAlign> h1, s1, h2, s2;
            find_read_candidates(idx, item.s1, h1, s1);
            find_read_candidates(idx, item.s2, h2, s2);
            if (!h1.empty() && (h1.size() == 1 || h1[0].score >= h1[1].score + 24) &&
                !h2.empty() && (h2.size() == 1 || h2[0].score >= h2[1].score + 24)) {
                sum_bases += (h1[0].q_cov_end - h1[0].q_cov_beg) + (h2[0].q_cov_end - h2[0].q_cov_beg);
                sum_nm += h1[0].nm + h2[0].nm;
                if (h1[0].cid == h2[0].cid && h1[0].strand != h2[0].strand) {
                    const CandAlign& hp = (h1[0].strand == 0) ? h1[0] : h2[0];
                    const CandAlign& hm = (h1[0].strand == 0) ? h2[0] : h1[0];
                    if (hm.r_end >= hp.r_start) {
                        int64_t flen = static_cast<int64_t>(hm.r_end - hp.r_start);
                        if (flen >= 50 && flen <= 2500) {
                            ++n_conf_pe;
                            sum_isize += flen;
                            sum_isize_sq += flen * flen;
                        }
                    }
                }
            }
        }
    }

    if (sum_bases >= 500) {
        cal.eps_hat = std::clamp(static_cast<double>(sum_nm) / static_cast<double>(sum_bases), 0.0015, 0.12);
        // Log-likelihood ratio per mismatch (Delta S = 12): ln((1 - eps) / (eps / 3))
        double llr = std::log((1.0 - cal.eps_hat) / (cal.eps_hat / 3.0));
        cal.beta_mapq = std::clamp(llr / 12.0, 0.18, 0.50);
    }
    if (is_pe && n_conf_pe >= 8) {
        cal.pe_mu = static_cast<double>(sum_isize) / static_cast<double>(n_conf_pe);
        double var = static_cast<double>(sum_isize_sq) / static_cast<double>(n_conf_pe) - cal.pe_mu * cal.pe_mu;
        cal.pe_sigma = std::clamp(std::sqrt(std::max(100.0, var)), 20.0, 300.0);
    }
    return cal;
}

} // namespace stadia
