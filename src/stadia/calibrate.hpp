#pragma once

#include "stadia/common.hpp"
#include "stadia/index.hpp"
#include "stadia/io.hpp"
#include "stadia/chain.hpp"
#include "stadia/align_dp.hpp"
#include <algorithm>
#include <cmath>
#include <queue>
#include <string>
#include <vector>

namespace stadia {

struct CalibrationParams {
    double median_qlen = 150.0;
    double eps_est = 0.01;
    int w_query = MINIMIZER_W;
    int32_t zdrop = 250;
    bool is_paired = false;
    bool has_isize = false;
    double mu_isize = 350.0;
    double sigma_isize = 100.0;
    int32_t max_isize = 1500;
};

struct CalSampleItem {
    uint64_t key = 0;
    std::string tie1;
    std::string tie2;
    std::string s1;
    std::string s2;

    bool operator<(const CalSampleItem& o) const {
        if (key != o.key) return key < o.key;
        if (tie1 != o.tie1) return tie1 < o.tie1;
        return tie2 < o.tie2;
    }
};

static inline std::string canon_str_prefix(const std::string& s) {
    // Lexicographically smaller of s vs RC(s) up to 64 bp for deterministic tie-breaking
    const size_t m = std::min<size_t>(s.size(), 64);
    std::string f = s.substr(0, m);
    std::string r(m, 'N');
    for (size_t i = 0; i < m; ++i) r[i] = comp_nt(s[s.size() - 1 - i]);
    return (f < r) ? f : r;
}

// Order-invariant, mate-swap-invariant, RC-invariant, thread-invariant Pass-0 self-calibration
static inline CalibrationParams self_calibrate(
    const RefGenome& ref,
    const MinimizerIndex& idx,
    const std::string& q1_path,
    const std::string& q2_path,
    int threads
) {
    (void)threads;
    CalibrationParams cal;
    cal.is_paired = !q2_path.empty();

    static constexpr size_t MAX_SAMPLE = 2048;
    // Max-heap keeping the MAX_SAMPLE smallest canonical-hash items (100% order-invariant!)
    std::priority_queue<CalSampleItem> pq;

    if (!cal.is_paired) {
        SeqReader r1(q1_path);
        ReadRecord rec;
        while (r1.next(rec)) {
            if (rec.seq.empty()) continue;
            CalSampleItem item;
            item.key = canon_seq_hash(rec.seq);
            item.tie1 = canon_str_prefix(rec.seq);
            item.s1 = std::move(rec.seq);
            if (pq.size() < MAX_SAMPLE) {
                pq.push(std::move(item));
            } else if (item < pq.top()) {
                pq.pop();
                pq.push(std::move(item));
            }
        }
    } else {
        SeqReader r1(q1_path), r2(q2_path);
        ReadRecord rec1, rec2;
        while (r1.next(rec1) && r2.next(rec2)) {
            if (rec1.seq.empty() || rec2.seq.empty()) continue;
            CalSampleItem item;
            item.key = canon_pair_hash(rec1.seq, rec2.seq);
            std::string t1 = canon_str_prefix(rec1.seq);
            std::string t2 = canon_str_prefix(rec2.seq);
            if (t1 > t2) std::swap(t1, t2);
            item.tie1 = std::move(t1);
            item.tie2 = std::move(t2);
            item.s1 = std::move(rec1.seq);
            item.s2 = std::move(rec2.seq);
            if (pq.size() < MAX_SAMPLE) {
                pq.push(std::move(item));
            } else if (item < pq.top()) {
                pq.pop();
                pq.push(std::move(item));
            }
        }
    }

    std::vector<CalSampleItem> sample;
    sample.reserve(pq.size());
    while (!pq.empty()) {
        sample.push_back(std::move(const_cast<CalSampleItem&>(pq.top())));
        pq.pop();
    }
    if (sample.empty()) return cal;
    std::sort(sample.begin(), sample.end());

    // 1. Exact median read length
    std::vector<uint32_t> lens;
    lens.reserve(sample.size() * (cal.is_paired ? 2 : 1));
    for (const auto& it : sample) {
        lens.push_back(static_cast<uint32_t>(it.s1.size()));
        if (cal.is_paired) lens.push_back(static_cast<uint32_t>(it.s2.size()));
    }
    std::sort(lens.begin(), lens.end());
    cal.median_qlen = static_cast<double>(lens[lens.size() / 2]);

    // 2. Rapid pilot alignment on up to 256 deterministic smallest-hash items to infer eps_est & insert size
    const size_t n_pilot = std::min<size_t>(sample.size(), 256);
    std::vector<double> eps_vals(n_pilot, -1.0);
    std::vector<double> isize_vals(n_pilot, -1.0);

    #pragma omp parallel for schedule(dynamic, 4) num_threads(threads)
    for (int i = 0; i < static_cast<int>(n_pilot); ++i) {
        const auto& it = sample[static_cast<size_t>(i)];
        auto quick_best = [&](const std::string& s) -> Alignment {
            int wq = (s.size() <= 600) ? 1 : 7;
            auto chs = build_chains(ref, idx, s, wq, 4);
            if (chs.empty() && wq > 1) chs = build_chains(ref, idx, s, 1, 4);
            if (chs.empty()) return Alignment{};
            Alignment best = align_chain_canonical(ref, chs[0], s, 300);
            if (best.is_unmapped) return best;
            double sn = karlin_altschul_null_score(s.size(), ref.total_len);
            if (best.info_score < sn * 1.35) { best.is_unmapped = true; return best; }
            if (chs.size() > 1) {
                Alignment second = align_chain_canonical(ref, chs[1], s, 300);
                if (!second.is_unmapped && second.info_score > best.info_score - 12.0) {
                    // Ambiguous repeat — skip from clean calibration stats
                    best.is_unmapped = true;
                }
            }
            return best;
        };

        Alignment a1 = quick_best(it.s1);
        if (!cal.is_paired) {
            if (!a1.is_unmapped && (a1.q_end - a1.q_start) >= 30) {
                eps_vals[static_cast<size_t>(i)] = static_cast<double>(a1.nm) / static_cast<double>(a1.q_end - a1.q_start);
            }
        } else {
            Alignment a2 = quick_best(it.s2);
            if (!a1.is_unmapped && !a2.is_unmapped) {
                double e1 = static_cast<double>(a1.nm) / std::max(1.0, static_cast<double>(a1.q_end - a1.q_start));
                double e2 = static_cast<double>(a2.nm) / std::max(1.0, static_cast<double>(a2.q_end - a2.q_start));
                eps_vals[static_cast<size_t>(i)] = 0.5 * (e1 + e2);
                if (a1.tid == a2.tid && a1.rev != a2.rev) {
                    const Alignment& fwd = a1.rev ? a2 : a1;
                    const Alignment& rev = a1.rev ? a1 : a2;
                    int32_t isz = rev.ref_end - fwd.ref_start;
                    if (isz > 0 && isz <= 20000) {
                        isize_vals[static_cast<size_t>(i)] = static_cast<double>(isz);
                    }
                }
            }
        }
    }

    std::vector<double> clean_eps;
    for (double e : eps_vals) if (e >= 0.0) clean_eps.push_back(e);
    if (!clean_eps.empty()) {
        std::sort(clean_eps.begin(), clean_eps.end());
        cal.eps_est = std::max(0.0005, std::min(0.25, clean_eps[clean_eps.size() / 2]));
    } else {
        cal.eps_est = 0.01;
    }

    // Continuous query minimizer window derived smoothly from (median_qlen, eps_est) — zero discrete presets!
    if (cal.median_qlen <= 600.0) {
        cal.w_query = 1;
    } else {
        int wq = static_cast<int>(std::llround(static_cast<double>(MINIMIZER_W) / (1.0 + 25.0 * cal.eps_est)));
        cal.w_query = std::max(1, std::min(MINIMIZER_W, wq));
    }

    // Continuous Z-drop derived smoothly from (median_qlen, eps_est)
    int32_t zd = static_cast<int32_t>(std::llround(
        200.0 + 2000.0 * cal.eps_est + 0.015 * std::min(cal.median_qlen, 30000.0)
    ));
    cal.zdrop = std::max<int32_t>(200, std::min<int32_t>(600, zd));

    // Robust paired-end insert size distribution (median + 1.4826 * MAD)
    if (cal.is_paired) {
        std::vector<double> clean_isz;
        for (double v : isize_vals) if (v > 0.0) clean_isz.push_back(v);
        if (clean_isz.size() >= 8) {
            std::sort(clean_isz.begin(), clean_isz.end());
            double med = clean_isz[clean_isz.size() / 2];
            std::vector<double> devs;
            devs.reserve(clean_isz.size());
            for (double v : clean_isz) devs.push_back(std::abs(v - med));
            std::sort(devs.begin(), devs.end());
            double mad = devs[devs.size() / 2];
            double sig = std::max({25.0, 0.10 * med, 1.4826 * mad});
            cal.has_isize = true;
            cal.mu_isize = med;
            cal.sigma_isize = sig;
            cal.max_isize = static_cast<int32_t>(std::min(20000.0, std::max(med + 6.0 * sig, 2.5 * med)));
        } else {
            cal.has_isize = false;
            cal.mu_isize = std::max(300.0, 2.5 * cal.median_qlen);
            cal.sigma_isize = std::max(100.0, 0.5 * cal.mu_isize);
            cal.max_isize = static_cast<int32_t>(cal.mu_isize + 6.0 * cal.sigma_isize);
        }
    }
    return cal;
}

} // namespace stadia
