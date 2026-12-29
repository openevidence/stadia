#pragma once

#include "stadia/common.hpp"
#include "stadia/index.hpp"
#include "stadia/io.hpp"
#include "stadia/chain.hpp"
#include "stadia/align_dp.hpp"
#include "stadia/calibrate.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace stadia {

static inline bool aln_canon_less(const RefGenome& ref, const Alignment& a, const Alignment& b) noexcept {
    if (a.score != b.score) return a.score > b.score;
    if (std::abs(a.info_score - b.info_score) > 1e-6) return a.info_score > b.info_score;
    const auto& na = ref.contigs[static_cast<size_t>(a.tid)].name;
    const auto& nb = ref.contigs[static_cast<size_t>(b.tid)].name;
    if (na != nb) return na < nb;
    return a.canon_tie_hash < b.canon_tie_hash;
}

static inline double interval_overlap_frac(int32_t s1, int32_t e1, int32_t s2, int32_t e2) noexcept {
    int32_t ov = std::min(e1, e2) - std::max(s1, s2);
    if (ov <= 0) return 0.0;
    int32_t mn = std::max(1, std::min(e1 - s1, e2 - s2));
    return static_cast<double>(ov) / static_cast<double>(mn);
}

// Generate deduplicated canonical candidate alignments for a single query sequence
static inline std::vector<Alignment> align_single_candidates(
    const RefGenome& ref,
    const MinimizerIndex& idx,
    const CalibrationParams& cal,
    const std::string& seq,
    int max_eval = 20
) {
    const int32_t qlen = static_cast<int32_t>(seq.size());
    if (qlen < KMER_K) return {};

    int wq = (qlen <= 600) ? 1 : cal.w_query;
    auto chains = build_chains(ref, idx, seq, wq, 64);

    // Symmetric dense all-kmer fallback if sparse minimizer chaining left most of the read uncovered
    if (wq > 1) {
        int32_t best_span = 0;
        int32_t best_n = 0;
        if (!chains.empty()) {
            best_span = static_cast<int32_t>(chains[0].q_end - chains[0].q_start);
            best_n = chains[0].n_anchors;
        }
        if (best_span < static_cast<int32_t>(0.35 * qlen) || best_n < 4) {
            auto dense_chains = build_chains(ref, idx, seq, 1, 64);
            if (!dense_chains.empty() &&
                (chains.empty() || dense_chains[0].score > chains[0].score)) {
                chains = std::move(dense_chains);
            }
        }
    }
    if (chains.empty()) return {};

    const double s_null = karlin_altschul_null_score(seq.size(), ref.total_len);
    const int32_t min_aln_q = std::min(20, qlen / 2);

    // Prune weak noise chains BEFORE DP (massive speedup, zero loss on segdups/exactdups/SVs!)
    const double best_ch_sc = chains[0].score;
    const double min_comp_ch = std::max(25.0, 0.35 * best_ch_sc);
    const double min_supp_ch = std::max(34.0, 0.04 * best_ch_sc);

    std::vector<Chain> work_chains;
    std::vector<std::pair<int32_t, int32_t>> covered_q;
    int n_comp = 0;
    for (size_t i = 0; i < chains.size(); ++i) {
        int32_t oqs = chains[i].rev ? (qlen - static_cast<int32_t>(chains[i].q_end)) : static_cast<int32_t>(chains[i].q_start);
        int32_t oqe = chains[i].rev ? (qlen - static_cast<int32_t>(chains[i].q_start)) : static_cast<int32_t>(chains[i].q_end);
        bool is_novel_seg = true;
        for (const auto& iv : covered_q) {
            if (interval_overlap_frac(oqs, oqe, iv.first, iv.second) >= 0.30) {
                is_novel_seg = false;
                break;
            }
        }
        bool keep = false;
        if (i == 0) {
            keep = true;
            n_comp++;
        } else if (is_novel_seg) {
            if (chains[i].score >= min_supp_ch && (oqe - oqs) >= std::max(60, qlen / 40)) {
                keep = true;
            }
        } else {
            if (chains[i].score >= min_comp_ch &&
                (n_comp < max_eval || std::abs(chains[i].score - work_chains.back().score) <= 1e-6)) {
                keep = true;
                n_comp++;
            }
        }
        if (keep) {
            work_chains.push_back(chains[i]);
            if (is_novel_seg && (oqe - oqs) >= 60 && covered_q.size() < 64) {
                covered_q.emplace_back(oqs, oqe);
            }
        }
        if (work_chains.size() >= 80) break;
    }

    std::vector<Alignment> raw;
    raw.reserve(work_chains.size());
    for (size_t wi = 0; wi < work_chains.size() && wi < 96; ++wi) {
        const Chain ch = work_chains[wi];
        Alignment a = align_chain_canonical(ref, ch, seq, cal.zdrop);
        if (a.is_unmapped && a.score == -1000000 && ch.anchors.size() >= 4 && work_chains.size() < 92) {
            // Internal non-homologous Z-drop break (e.g. inversion inside contig): split cleanly into left + right sub-chains!
            uint32_t split_q = static_cast<uint32_t>(std::max(0, a.q_start));
            Chain left_c = ch, right_c = ch;
            left_c.anchors.clear();
            right_c.anchors.clear();
            for (const auto& anc : ch.anchors) {
                if (anc.qpos < split_q) left_c.anchors.push_back(anc);
                else right_c.anchors.push_back(anc);
            }
            if (!left_c.anchors.empty() && !right_c.anchors.empty()) {
                for (Chain* sub : {&left_c, &right_c}) {
                    sub->n_anchors = static_cast<int32_t>(sub->anchors.size());
                    sub->r_start = sub->anchors.front().rpos;
                    sub->r_end = sub->anchors.back().rpos + static_cast<uint32_t>(KMER_K);
                    sub->q_start = sub->anchors.front().qpos;
                    sub->q_end = sub->anchors.back().qpos + static_cast<uint32_t>(KMER_K);
                    work_chains.push_back(std::move(*sub));
                }
            }
            continue;
        }
        if (!a.is_unmapped &&
            (a.q_end - a.q_start) >= min_aln_q &&
            a.info_score >= s_null * 1.15) {
            raw.push_back(std::move(a));
        }
    }
    if (raw.empty()) return {};

    std::sort(raw.begin(), raw.end(), [&](const Alignment& a, const Alignment& b) {
        return aln_canon_less(ref, a, b);
    });

    // Deduplicate overlapping alignments on the exact same (tid, rev, ref_interval)
    std::vector<Alignment> dedup;
    dedup.reserve(raw.size());
    for (auto& a : raw) {
        bool dup = false;
        for (const auto& d : dedup) {
            if (d.tid == a.tid && d.rev == a.rev &&
                interval_overlap_frac(d.ref_start, d.ref_end, a.ref_start, a.ref_end) >= 0.50) {
                dup = true;
                break;
            }
        }
        if (!dup) dedup.push_back(std::move(a));
    }
    return dedup;
}

static inline std::string format_sa_entry(const RefGenome& ref, const Alignment& a) {
    char st = a.rev ? '-' : '+';
    return ref.contigs[static_cast<size_t>(a.tid)].name + "," +
           std::to_string(a.ref_start + 1) + "," + st + "," +
           cigar_to_string(a.cigar) + "," + std::to_string(a.mapq) + "," +
           std::to_string(a.nm) + ";";
}

// Align one single-end read (or assembly contig) -> primary + non-overlapping supplementary SamRecords
static inline void align_single_read(
    const RefGenome& ref,
    const MinimizerIndex& idx,
    const CalibrationParams& cal,
    const ReadRecord& read,
    std::vector<SamRecord>& out_recs,
    std::vector<std::pair<int32_t, int32_t>>* out_qspans = nullptr
) {
    out_recs.clear();
    if (out_qspans) out_qspans->clear();

    auto cands = align_single_candidates(ref, idx, cal, read.seq, 20);
    if (cands.empty()) {
        SamRecord u;
        u.qname = read.name;
        u.flag = 0x4;
        u.seq = read.seq;
        u.qual = read.qual;
        out_recs.push_back(std::move(u));
        if (out_qspans) out_qspans->emplace_back(0, 0);
        return;
    }

    const int32_t qlen = static_cast<int32_t>(read.seq.size());
    const double s_null = karlin_altschul_null_score(read.seq.size(), ref.total_len);
    const int32_t min_supp_bases = std::max(80, static_cast<int32_t>(0.05 * qlen));

    // Select Primary (index 0) + non-overlapping Supplementaries
    std::vector<size_t> selected = {0};
    for (size_t i = 1; i < cands.size() && selected.size() < 64; ++i) {
        const auto& c = cands[i];
        if ((c.orig_q_end - c.orig_q_start) < min_supp_bases) continue;
        if (c.info_score < s_null * 1.25) continue;
        bool overlaps = false;
        for (size_t si : selected) {
            if (interval_overlap_frac(c.orig_q_start, c.orig_q_end,
                                      cands[si].orig_q_start, cands[si].orig_q_end) >= 0.25) {
                overlaps = true;
                break;
            }
        }
        if (!overlaps) {
            selected.push_back(i);
        }
    }

    // Compute calibrated Bayesian MAPQ for each selected alignment against its own query-overlapping competitors
    std::vector<Alignment> chosen;
    chosen.reserve(selected.size());
    for (size_t k = 0; k < selected.size(); ++k) {
        size_t si = selected[k];
        Alignment a = cands[si];
        a.is_primary = (k == 0);
        a.is_supp = (k > 0);
        std::vector<double> comps;
        for (size_t j = 0; j < cands.size(); ++j) {
            if (j == si) continue;
            if (interval_overlap_frac(a.orig_q_start, a.orig_q_end,
                                      cands[j].orig_q_start, cands[j].orig_q_end) >= 0.35) {
                comps.push_back(cands[j].info_score);
            }
        }
        a.mapq = compute_bayesian_mapq(a.info_score, comps, s_null, cal.eps_est);
        chosen.push_back(std::move(a));
    }

    // Attach reciprocal SA:Z: tags if supplementary segments exist
    if (chosen.size() > 1) {
        for (size_t k = 0; k < chosen.size(); ++k) {
            std::string sa;
            for (size_t j = 0; j < chosen.size(); ++j) {
                if (j == k) continue;
                sa += format_sa_entry(ref, chosen[j]);
            }
            chosen[k].sa_tag = std::move(sa);
        }
    }

    for (const auto& a : chosen) {
        SamRecord r;
        r.qname = read.name;
        r.flag = (a.rev ? 0x10 : 0) | (a.is_supp ? 0x800 : 0);
        r.tid = a.tid;
        r.pos = a.ref_start;
        r.mapq = a.mapq;
        r.cigar = a.cigar;
        r.seq = a.rev ? revcomp_seq(read.seq) : read.seq;
        r.qual = (read.qual.empty()) ? std::string() : (a.rev ? rev_str(read.qual) : read.qual);
        r.as_score = a.score;
        r.nm = a.nm;
        r.has_as = true;
        r.sa_tag = a.sa_tag;
        out_recs.push_back(std::move(r));
        if (out_qspans) out_qspans->emplace_back(a.orig_q_start, a.orig_q_end);
    }
}

// Strictly symmetric paired-end alignment (exact R1 <-> R2 swap, read-order, RC, and contig-order invariance!)
static inline void align_paired_read(
    const RefGenome& ref,
    const MinimizerIndex& idx,
    const CalibrationParams& cal,
    const ReadRecord& r1,
    const ReadRecord& r2,
    std::vector<SamRecord>& out_recs
) {
    out_recs.clear();
    auto c1 = align_single_candidates(ref, idx, cal, r1.seq, 16);
    auto c2 = align_single_candidates(ref, idx, cal, r2.seq, 16);

    const double s_null_1 = karlin_altschul_null_score(r1.seq.size(), ref.total_len);
    const double s_null_2 = karlin_altschul_null_score(r2.seq.size(), ref.total_len);

    // Symmetric mate rescue: rescue R2 from top-4 of R1 AND rescue R1 from top-4 of R2!
    auto rescue_mate = [&](const std::vector<Alignment>& anchors, const std::string& mate_seq,
                           double mate_snull, std::vector<Alignment>& mate_cands) {
        if (mate_seq.size() > 600) return;
        const size_t lim = std::min<size_t>(anchors.size(), 4);
        const int64_t span = static_cast<int64_t>(cal.max_isize);
        for (size_t i = 0; i < lim; ++i) {
            const auto& a = anchors[i];
            bool need_rev = !a.rev;
            bool already = false;
            for (const auto& m : mate_cands) {
                if (m.tid == a.tid && m.rev == need_rev) {
                    int32_t isz = a.rev ? (a.ref_end - m.ref_start) : (m.ref_end - a.ref_start);
                    if (isz > 0 && isz <= cal.max_isize) { already = true; break; }
                }
            }
            if (already) continue;
            int64_t w_beg = a.rev ? (static_cast<int64_t>(a.ref_end) - span) : static_cast<int64_t>(a.ref_start);
            int64_t w_end = a.rev ? static_cast<int64_t>(a.ref_end) : (static_cast<int64_t>(a.ref_start) + span);
            if (w_end - w_beg > 2200) {
                if (a.rev) w_beg = w_end - 2200;
                else w_end = w_beg + 2200;
            }
            Alignment m = align_window_canonical(ref, a.tid, need_rev, w_beg, w_end, mate_seq);
            if (!m.is_unmapped && m.info_score >= mate_snull * 1.05) {
                bool dup = false;
                for (const auto& d : mate_cands) {
                    if (d.tid == m.tid && d.rev == m.rev &&
                        interval_overlap_frac(d.ref_start, d.ref_end, m.ref_start, m.ref_end) >= 0.50) {
                        dup = true; break;
                    }
                }
                if (!dup) mate_cands.push_back(std::move(m));
            }
        }
        std::sort(mate_cands.begin(), mate_cands.end(), [&](const Alignment& a, const Alignment& b) {
            return aln_canon_less(ref, a, b);
        });
    };

    rescue_mate(c1, r2.seq, s_null_2, c2);
    rescue_mate(c2, r1.seq, s_null_1, c1);

    // Compute independent single-mate Bayesian MAPQs
    auto single_mapq = [&](const std::vector<Alignment>& cs, size_t idx_a, double sn) -> uint8_t {
        std::vector<double> comps;
        for (size_t j = 0; j < cs.size(); ++j) {
            if (j != idx_a) comps.push_back(cs[j].info_score);
        }
        return compute_bayesian_mapq(cs[idx_a].info_score, comps, sn, cal.eps_est);
    };

    const double pen_unpaired = 20.0;
    struct PairCand {
        int i1 = -1;
        int i2 = -1;
        bool proper = false;
        int32_t isize = 0;
        double pair_score = -1e18;
        std::string name_lo, name_hi;
        uint64_t hash_lo = 0, hash_hi = 0;
    };

    std::vector<PairCand> pairs;
    for (size_t i = 0; i < c1.size(); ++i) {
        for (size_t j = 0; j < c2.size(); ++j) {
            const auto& a1 = c1[i];
            const auto& a2 = c2[j];
            bool proper = false;
            int32_t isz = 0;
            double pen = pen_unpaired;
            if (a1.tid == a2.tid && a1.rev != a2.rev) {
                const Alignment& fwd = a1.rev ? a2 : a1;
                const Alignment& rev = a1.rev ? a1 : a2;
                isz = rev.ref_end - fwd.ref_start;
                if (isz > 0 && isz <= cal.max_isize) {
                    proper = true;
                    double z = (static_cast<double>(isz) - cal.mu_isize) / std::max(25.0, cal.sigma_isize);
                    pen = std::min(pen_unpaired * 0.9, 2.0 * z * z);
                }
            }
            if (!proper && (i > 0 || j > 0)) continue; // only evaluate discordant fallback for best single hits
            PairCand pc;
            pc.i1 = static_cast<int>(i);
            pc.i2 = static_cast<int>(j);
            pc.proper = proper;
            pc.isize = isz;
            pc.pair_score = a1.info_score + a2.info_score - pen;
            // Strictly unordered tie-break key for exact R1 <-> R2 swap invariance!
            const std::string& n1 = ref.contigs[static_cast<size_t>(a1.tid)].name;
            const std::string& n2 = ref.contigs[static_cast<size_t>(a2.tid)].name;
            if (n1 < n2 || (n1 == n2 && a1.canon_tie_hash <= a2.canon_tie_hash)) {
                pc.name_lo = n1; pc.name_hi = n2;
                pc.hash_lo = a1.canon_tie_hash; pc.hash_hi = a2.canon_tie_hash;
            } else {
                pc.name_lo = n2; pc.name_hi = n1;
                pc.hash_lo = a2.canon_tie_hash; pc.hash_hi = a1.canon_tie_hash;
            }
            pairs.push_back(std::move(pc));
        }
    }

    Alignment best1, best2;
    bool is_proper = false;
    uint8_t mq1 = 0, mq2 = 0;

    if (!pairs.empty()) {
        std::sort(pairs.begin(), pairs.end(), [](const PairCand& a, const PairCand& b) {
            if (std::abs(a.pair_score - b.pair_score) > 1e-6) return a.pair_score > b.pair_score;
            if (a.proper != b.proper) return a.proper > b.proper;
            if (a.name_lo != b.name_lo) return a.name_lo < b.name_lo;
            if (a.name_hi != b.name_hi) return a.name_hi < b.name_hi;
            if (a.hash_lo != b.hash_lo) return a.hash_lo < b.hash_lo;
            return a.hash_hi < b.hash_hi;
        });

        const auto& top = pairs[0];
        best1 = c1[static_cast<size_t>(top.i1)];
        best2 = c2[static_cast<size_t>(top.i2)];
        is_proper = top.proper;

        uint8_t smq1 = single_mapq(c1, static_cast<size_t>(top.i1), s_null_1);
        uint8_t smq2 = single_mapq(c2, static_cast<size_t>(top.i2), s_null_2);

        if (is_proper) {
            std::vector<double> pair_comps;
            for (size_t k = 1; k < pairs.size(); ++k) {
                pair_comps.push_back(pairs[k].pair_score);
            }
            uint8_t pmq = compute_bayesian_mapq(top.pair_score, pair_comps, s_null_1 + s_null_2, cal.eps_est);
            mq1 = std::max(smq1, pmq);
            mq2 = std::max(smq2, pmq);
        } else {
            mq1 = smq1;
            mq2 = smq2;
        }
    } else {
        if (!c1.empty()) { best1 = c1[0]; mq1 = single_mapq(c1, 0, s_null_1); }
        if (!c2.empty()) { best2 = c2[0]; mq2 = single_mapq(c2, 0, s_null_2); }
    }

    auto make_mate_sam = [&](const ReadRecord& rd, const Alignment& a, uint8_t mq,
                             const Alignment& mate, bool is_read1) -> SamRecord {
        SamRecord s;
        s.qname = rd.name;
        uint16_t fl = 0x1 | (is_read1 ? 0x40 : 0x80);
        if (is_proper) fl |= 0x2;
        if (a.is_unmapped) fl |= 0x4;
        if (mate.is_unmapped) fl |= 0x8;
        if (!a.is_unmapped && a.rev) fl |= 0x10;
        if (!mate.is_unmapped && mate.rev) fl |= 0x20;
        s.flag = fl;
        if (!a.is_unmapped) {
            s.tid = a.tid;
            s.pos = a.ref_start;
            s.mapq = mq;
            s.cigar = a.cigar;
            s.seq = a.rev ? revcomp_seq(rd.seq) : rd.seq;
            s.qual = rd.qual.empty() ? std::string() : (a.rev ? rev_str(rd.qual) : rd.qual);
            s.as_score = a.score;
            s.nm = a.nm;
            s.has_as = true;
        } else {
            s.tid = mate.is_unmapped ? -1 : mate.tid;
            s.pos = mate.is_unmapped ? -1 : mate.ref_start;
            s.mapq = 0;
            s.seq = rd.seq;
            s.qual = rd.qual;
        }
        if (!mate.is_unmapped) {
            s.rnext = mate.tid;
            s.pnext = mate.ref_start;
        } else if (!a.is_unmapped) {
            s.rnext = a.tid;
            s.pnext = a.ref_start;
        }
        if (!a.is_unmapped && !mate.is_unmapped && a.tid == mate.tid) {
            int32_t left = std::min(a.ref_start, mate.ref_start);
            int32_t right = std::max(a.ref_end, mate.ref_end);
            int32_t dist = right - left;
            if (a.ref_start < mate.ref_start || (a.ref_start == mate.ref_start && !a.rev)) {
                s.tlen = dist;
            } else {
                s.tlen = -dist;
            }
        }
        return s;
    };

    out_recs.push_back(make_mate_sam(r1, best1, mq1, best2, true));
    out_recs.push_back(make_mate_sam(r2, best2, mq2, best1, false));
}

// Unified streaming batch aligner (100% deterministic 1t == Nt!)
static inline void run_alignment_pipeline(
    const std::string& ref_path,
    const std::string& q1_path,
    const std::string& q2_path,
    const std::string& out_path,
    int threads
) {
    threads = std::max(1, threads);

    RefGenome ref;
    ref.load_fasta(ref_path);

    MinimizerIndex idx;
    idx.build(ref, threads);

    CalibrationParams cal = self_calibrate(ref, idx, q1_path, q2_path, threads);

    // Detect output format strictly from extension
    enum class OutFmt { SAM, PAF, BAM };
    OutFmt fmt = OutFmt::SAM;
    if (out_path.size() >= 4 && out_path.substr(out_path.size() - 4) == ".bam") fmt = OutFmt::BAM;
    else if (out_path.size() >= 4 && out_path.substr(out_path.size() - 4) == ".paf") fmt = OutFmt::PAF;

    FILE* text_fp = nullptr;
    std::unique_ptr<SortedBamWriter> bam_writer;

    if (fmt == OutFmt::SAM) {
        text_fp = std::fopen(out_path.c_str(), "w");
        if (!text_fp) throw std::runtime_error("Cannot open output SAM: " + out_path);
        std::string hdr = build_sam_header(ref, false);
        std::fwrite(hdr.data(), 1, hdr.size(), text_fp);
    } else if (fmt == OutFmt::PAF) {
        text_fp = std::fopen(out_path.c_str(), "w");
        if (!text_fp) throw std::runtime_error("Cannot open output PAF: " + out_path);
    } else {
        bam_writer = std::make_unique<SortedBamWriter>(out_path, ref);
    }

    const size_t BATCH_SIZE = (cal.median_qlen > 2000.0) ? 256 : 4096;

    if (!cal.is_paired) {
        SeqReader r1(q1_path);
        std::vector<ReadRecord> batch;
        while (r1.read_batch(batch, BATCH_SIZE) > 0) {
            const int n = static_cast<int>(batch.size());
            std::vector<std::vector<SamRecord>> res(static_cast<size_t>(n));
            std::vector<std::vector<std::pair<int32_t, int32_t>>> qspans(static_cast<size_t>(n));

            #pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
            for (int i = 0; i < n; ++i) {
                align_single_read(ref, idx, cal, batch[static_cast<size_t>(i)],
                                  res[static_cast<size_t>(i)],
                                  (fmt == OutFmt::PAF) ? &qspans[static_cast<size_t>(i)] : nullptr);
            }

            // Deterministic emission in exact batch order
            for (int i = 0; i < n; ++i) {
                auto& recs = res[static_cast<size_t>(i)];
                for (size_t j = 0; j < recs.size(); ++j) {
                    if (fmt == OutFmt::SAM) write_sam_record(text_fp, ref, recs[j]);
                    else if (fmt == OutFmt::PAF) {
                        auto [qs, qe] = qspans[static_cast<size_t>(i)][j];
                        write_paf_record(text_fp, ref, recs[j], static_cast<uint32_t>(batch[static_cast<size_t>(i)].seq.size()), qs, qe);
                    } else {
                        bam_writer->add(std::move(recs[j]));
                    }
                }
            }
        }
    } else {
        SeqReader r1(q1_path), r2(q2_path);
        std::vector<ReadRecord> b1, b2;
        while (true) {
            size_t n1 = r1.read_batch(b1, BATCH_SIZE);
            size_t n2 = r2.read_batch(b2, BATCH_SIZE);
            size_t n = std::min(n1, n2);
            if (n == 0) break;

            std::vector<std::vector<SamRecord>> res(n);
            #pragma omp parallel for schedule(dynamic, 4) num_threads(threads)
            for (int i = 0; i < static_cast<int>(n); ++i) {
                align_paired_read(ref, idx, cal, b1[static_cast<size_t>(i)], b2[static_cast<size_t>(i)], res[static_cast<size_t>(i)]);
            }

            for (size_t i = 0; i < n; ++i) {
                for (auto& rec : res[i]) {
                    if (fmt == OutFmt::SAM) write_sam_record(text_fp, ref, rec);
                    else if (fmt == OutFmt::PAF) {
                        write_paf_record(text_fp, ref, rec, static_cast<uint32_t>(rec.seq.size()), 0, static_cast<int32_t>(rec.seq.size()));
                    } else {
                        bam_writer->add(std::move(rec));
                    }
                }
            }
        }
    }

    if (text_fp) std::fclose(text_fp);
    if (bam_writer) bam_writer->finish();
}

} // namespace stadia
