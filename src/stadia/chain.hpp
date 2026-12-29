#pragma once

#include "stadia/common.hpp"
#include "stadia/index.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace stadia {

struct Anchor {
    uint32_t rpos; // 0-based on ref contig
    uint32_t qpos; // 0-based on oriented query (Q if !rev, RC(Q) if rev)
    float weight;
};

struct Chain {
    int32_t tid = -1;
    bool rev = false;
    double score = 0.0;
    int32_t n_anchors = 0;
    uint32_t r_start = 0;
    uint32_t r_end = 0;
    uint32_t q_start = 0; // on oriented query
    uint32_t q_end = 0;
    uint64_t canon_hash = 0;
    std::vector<Anchor> anchors;
};

// Collect anchors from query against MinimizerIndex.
// When w_query <= 1, queries EVERY 17-mer symmetrically (100% RC-symmetric).
// When w_query > 1, queries RC-symmetric sliding-window minimizers.
static inline void collect_anchors(
    const RefGenome& ref,
    const MinimizerIndex& idx,
    const std::string& seq,
    int w_query,
    std::vector<std::pair<uint64_t, Anchor>>& raw_hits // key = (cid << 1) | rev
) {
    raw_hits.clear();
    const uint32_t qlen = static_cast<uint32_t>(seq.size());
    if (qlen < static_cast<uint32_t>(KMER_K)) return;

    auto handle_seed = [&](uint64_t h, uint32_t qpos, uint8_t qstrand) {
        auto [p1, p2] = idx.query_hash(h);
        uint32_t occ = static_cast<uint32_t>(p2 - p1);
        if (occ == 0 || occ > idx.occ_hard_cap) return;
        float w = static_cast<float>(idx.seed_weight(occ));
        for (const uint64_t* p = p1; p < p2; ++p) {
            uint64_t val = *p;
            uint8_t rstrand = static_cast<uint8_t>((val & MinimizerIndex::STRAND_BIT) != 0);
            uint64_t gpos = val & MinimizerIndex::POS_MASK;
            auto [cid, rpos] = ref.locate(gpos);
            bool rev = (rstrand != qstrand);
            uint32_t q_oriented = rev ? (qlen - static_cast<uint32_t>(KMER_K) - qpos) : qpos;
            uint64_t key = (static_cast<uint64_t>(cid) << 1) | static_cast<uint64_t>(rev ? 1 : 0);
            raw_hits.push_back({key, Anchor{rpos, q_oriented, w}});
        }
    };

    if (w_query <= 1) {
        const int shift_rc = (KMER_K - 1) * 2;
        uint64_t fwd = 0, rc = 0;
        uint32_t valid = 0;
        for (uint32_t i = 0; i < qlen; ++i) {
            uint8_t b = base2bit(seq[i]);
            if (b >= 4) {
                valid = 0; fwd = 0; rc = 0;
                continue;
            }
            fwd = ((fwd << 2) | static_cast<uint64_t>(b)) & MASK34;
            rc = (rc >> 2) | (static_cast<uint64_t>(3U - b) << shift_rc);
            valid++;
            if (valid >= static_cast<uint32_t>(KMER_K)) {
                uint32_t qpos = i - static_cast<uint32_t>(KMER_K - 1);
                uint8_t strand = (fwd > rc) ? 1U : 0U;
                uint64_t canon = strand ? rc : fwd;
                handle_seed(mix34(canon), qpos, strand);
            }
        }
    } else {
        auto get_base = [&](uint32_t i) -> uint8_t { return base2bit(seq[i]); };
        extract_symmetric_minimizers(qlen, w_query, get_base, handle_seed);
    }
}

// Sparse DP chaining on one sorted anchor vector (all same contig & strand)
static inline void run_sparse_dp_single_dir(
    const std::vector<Anchor>& a,
    uint32_t qlen,
    std::vector<std::pair<double, std::vector<Anchor>>>& out_chains
) {
    const size_t n = a.size();
    if (n == 0) return;

    const int64_t max_dist = std::min<int64_t>(25000, std::max<int64_t>(2500, static_cast<int64_t>(qlen)));
    const int max_lookback = 64;

    std::vector<double> f(n);
    std::vector<int32_t> parent(n, -1);

    for (size_t i = 0; i < n; ++i) {
        double best_sc = static_cast<double>(a[i].weight) * static_cast<double>(KMER_K);
        int32_t best_p = -1;
        const int64_t ri = a[i].rpos;
        const int64_t qi = a[i].qpos;
        const double wi = static_cast<double>(a[i].weight);

        int looked = 0;
        for (int64_t j = static_cast<int64_t>(i) - 1; j >= 0; --j) {
            int64_t dr = ri - static_cast<int64_t>(a[static_cast<size_t>(j)].rpos);
            if (dr > max_dist) break;
            if (dr <= 0) continue;
            int64_t dq = qi - static_cast<int64_t>(a[static_cast<size_t>(j)].qpos);
            if (dq <= 0 || dq > max_dist) continue;

            int64_t dg = std::abs(dr - dq);
            int64_t min_d = std::min(dr, dq);
            double gain = wi * static_cast<double>(std::min<int64_t>(KMER_K, min_d));
            // 2-piece convex chaining gap penalty (handles micro-indels AND multi-kb SVs smoothly)
            double gap = 0.0;
            if (dg > 0) {
                double lin = std::min(0.15 * static_cast<double>(dg), 36.0 + 0.015 * static_cast<double>(dg));
                gap = lin + 0.5 * std::log2(static_cast<double>(dg) + 1.0);
            }
            double sc = f[static_cast<size_t>(j)] + gain - gap;
            if (sc > best_sc) {
                best_sc = sc;
                best_p = static_cast<int32_t>(j);
            }
            if (++looked >= max_lookback) break;
        }
        f[i] = best_sc;
        parent[i] = best_p;
    }

    // Backtrack non-overlapping chains in descending score order
    std::vector<size_t> order(n);
    for (size_t i = 0; i < n; ++i) order[i] = i;
    std::stable_sort(order.begin(), order.end(), [&](size_t x, size_t y) {
        if (f[x] != f[y]) return f[x] > f[y];
        return x < y;
    });

    std::vector<uint8_t> used(n, 0);
    for (size_t idx : order) {
        if (used[idx]) continue;
        std::vector<Anchor> ch;
        int32_t cur = static_cast<int32_t>(idx);
        while (cur >= 0 && !used[static_cast<size_t>(cur)]) {
            used[static_cast<size_t>(cur)] = 1;
            ch.push_back(a[static_cast<size_t>(cur)]);
            cur = parent[static_cast<size_t>(cur)];
        }
        if (ch.empty()) continue;
        std::reverse(ch.begin(), ch.end());
        // Recompute exact score of extracted non-overlapping sub-chain
        double exact_sc = static_cast<double>(ch[0].weight) * static_cast<double>(KMER_K);
        for (size_t k = 1; k < ch.size(); ++k) {
            int64_t dr = static_cast<int64_t>(ch[k].rpos) - static_cast<int64_t>(ch[k - 1].rpos);
            int64_t dq = static_cast<int64_t>(ch[k].qpos) - static_cast<int64_t>(ch[k - 1].qpos);
            int64_t dg = std::abs(dr - dq);
            int64_t min_d = std::min(dr, dq);
            double gain = static_cast<double>(ch[k].weight) * static_cast<double>(std::min<int64_t>(KMER_K, min_d));
            double gap = (dg > 0) ? (std::min(0.15 * static_cast<double>(dg), 36.0 + 0.015 * static_cast<double>(dg)) +
                                     0.5 * std::log2(static_cast<double>(dg) + 1.0)) : 0.0;
            exact_sc += gain - gap;
        }
        if (exact_sc >= static_cast<double>(KMER_K) * 0.5) {
            out_chains.push_back({exact_sc, std::move(ch)});
        }
    }
}

// Z2-canonicalized RC-symmetric chaining across all (contig, strand) groups
static inline std::vector<Chain> build_chains(
    const RefGenome& ref,
    const MinimizerIndex& idx,
    const std::string& seq,
    int w_query,
    int max_chains_out = 48
) {
    const uint32_t qlen = static_cast<uint32_t>(seq.size());
    std::vector<std::pair<uint64_t, Anchor>> raw_hits;
    collect_anchors(ref, idx, seq, w_query, raw_hits);
    if (raw_hits.empty()) return {};

    // Sort by (key, rpos, qpos)
    std::sort(raw_hits.begin(), raw_hits.end(), [](const auto& x, const auto& y) {
        if (x.first != y.first) return x.first < y.first;
        if (x.second.rpos != y.second.rpos) return x.second.rpos < y.second.rpos;
        return x.second.qpos < y.second.qpos;
    });

    std::vector<Chain> all_chains;
    std::vector<Anchor> grp;
    std::vector<Anchor> mir;
    std::vector<std::pair<double, std::vector<Anchor>>> local_chains;

    size_t i = 0;
    while (i < raw_hits.size()) {
        uint64_t key = raw_hits[i].first;
        int32_t cid = static_cast<int32_t>(key >> 1);
        bool rev = ((key & 1ULL) != 0ULL);
        uint32_t clen = ref.contigs[static_cast<size_t>(cid)].len;

        grp.clear();
        while (i < raw_hits.size() && raw_hits[i].first == key) {
            // Deduplicate identical (rpos, qpos)
            if (grp.empty() || grp.back().rpos != raw_hits[i].second.rpos ||
                grp.back().qpos != raw_hits[i].second.qpos) {
                grp.push_back(raw_hits[i].second);
            }
            ++i;
        }

        // Construct Z2 mirror for exact RC(ref) symmetry
        mir.resize(grp.size());
        for (size_t k = 0; k < grp.size(); ++k) {
            const auto& g = grp[grp.size() - 1 - k];
            mir[k] = Anchor{
                clen - static_cast<uint32_t>(KMER_K) - g.rpos,
                qlen - static_cast<uint32_t>(KMER_K) - g.qpos,
                g.weight
            };
        }
        std::sort(mir.begin(), mir.end(), [](const Anchor& a, const Anchor& b) {
            if (a.rpos != b.rpos) return a.rpos < b.rpos;
            return a.qpos < b.qpos;
        });

        bool use_mir = false;
        for (size_t k = 0; k < grp.size(); ++k) {
            if (mir[k].rpos != grp[k].rpos) { use_mir = (mir[k].rpos < grp[k].rpos); break; }
            if (mir[k].qpos != grp[k].qpos) { use_mir = (mir[k].qpos < grp[k].qpos); break; }
        }

        local_chains.clear();
        if (use_mir) {
            run_sparse_dp_single_dir(mir, qlen, local_chains);
        } else {
            run_sparse_dp_single_dir(grp, qlen, local_chains);
        }

        for (auto& [sc, ch_anc] : local_chains) {
            if (use_mir) {
                // Mirror back to forward contig coordinates
                for (auto& a : ch_anc) {
                    a.rpos = clen - static_cast<uint32_t>(KMER_K) - a.rpos;
                    a.qpos = qlen - static_cast<uint32_t>(KMER_K) - a.qpos;
                }
                std::reverse(ch_anc.begin(), ch_anc.end());
            }
            Chain c;
            c.tid = cid;
            c.rev = rev;
            c.score = sc;
            c.n_anchors = static_cast<int32_t>(ch_anc.size());
            c.r_start = ch_anc.front().rpos;
            c.r_end = ch_anc.back().rpos + static_cast<uint32_t>(KMER_K);
            c.q_start = ch_anc.front().qpos;
            c.q_end = ch_anc.back().qpos + static_cast<uint32_t>(KMER_K);
            // Canonical anchor hash invariant to RC(ref) & contig order
            uint64_t hf = 0x517cc1b727220a95ULL;
            uint64_t hr = 0x517cc1b727220a95ULL;
            for (size_t k = 0; k < ch_anc.size(); ++k) {
                hf = splitmix64(hf ^ (static_cast<uint64_t>(ch_anc[k].rpos) << 32 | ch_anc[k].qpos));
                const auto& m = ch_anc[ch_anc.size() - 1 - k];
                uint32_t mr = clen - static_cast<uint32_t>(KMER_K) - m.rpos;
                uint32_t mq = qlen - static_cast<uint32_t>(KMER_K) - m.qpos;
                hr = splitmix64(hr ^ (static_cast<uint64_t>(mr) << 32 | mq));
            }
            c.canon_hash = std::min(hf, hr);
            c.anchors = std::move(ch_anc);
            all_chains.push_back(std::move(c));
        }
    }

    // Canonical sort: score DESC, n_anchors DESC, contig NAME ASC (contig-order invariant!), canon_hash ASC
    std::sort(all_chains.begin(), all_chains.end(), [&](const Chain& a, const Chain& b) {
        if (std::abs(a.score - b.score) > 1e-6) return a.score > b.score;
        if (a.n_anchors != b.n_anchors) return a.n_anchors > b.n_anchors;
        const auto& na = ref.contigs[static_cast<size_t>(a.tid)].name;
        const auto& nb = ref.contigs[static_cast<size_t>(b.tid)].name;
        if (na != nb) return na < nb;
        return a.canon_hash < b.canon_hash;
    });

    if (static_cast<int>(all_chains.size()) > max_chains_out) {
        // Keep all ties at boundary to preserve symmetry
        double cutoff = all_chains[static_cast<size_t>(max_chains_out - 1)].score;
        size_t keep = static_cast<size_t>(max_chains_out);
        while (keep < all_chains.size() && std::abs(all_chains[keep].score - cutoff) <= 1e-6) {
            keep++;
        }
        all_chains.resize(keep);
    }
    return all_chains;
}

} // namespace stadia
