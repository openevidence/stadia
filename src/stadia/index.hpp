#pragma once

#include "stadia/common.hpp"
#include <atomic>
#include <cmath>
#include <cstdio>
#include <deque>
#include <stdexcept>
#include <string>
#include <vector>
#include <zlib.h>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace stadia {

struct ContigInfo {
    std::string name;
    uint64_t offset = 0;
    uint32_t len = 0;
};

struct RefGenome {
    std::vector<ContigInfo> contigs;
    std::vector<uint64_t> contig_offsets; // size = contigs.size() + 1
    std::vector<uint8_t> packed2bit;      // 4 bases/byte (A=0, C=1, G=2, T=3; N stored as 0 + tracked in n_runs)
    std::vector<std::pair<uint64_t, uint64_t>> n_runs; // sorted disjoint [start, end)
    uint64_t total_len = 0;

    inline uint8_t get_base_2bit(uint64_t gpos) const noexcept {
        return (packed2bit[gpos >> 2] >> ((gpos & 3ULL) << 1)) & 3U;
    }

    bool is_n(uint64_t gpos) const noexcept {
        if (n_runs.empty()) return false;
        auto it = std::upper_bound(
            n_runs.begin(), n_runs.end(), gpos,
            [](uint64_t p, const std::pair<uint64_t, uint64_t>& r) { return p < r.second; }
        );
        return (it != n_runs.end() && gpos >= it->first && gpos < it->second);
    }

    void extract_subseq(int32_t cid, int64_t start, int64_t end, std::string& out) const {
        const auto& c = contigs[static_cast<size_t>(cid)];
        if (start < 0) start = 0;
        if (end > static_cast<int64_t>(c.len)) end = c.len;
        if (end <= start) {
            out.clear();
            return;
        }
        const size_t n = static_cast<size_t>(end - start);
        out.resize(n);
        const uint64_t base = c.offset + static_cast<uint64_t>(start);
        for (size_t i = 0; i < n; ++i) {
            out[i] = BIT2NT[get_base_2bit(base + i)];
        }
        if (!n_runs.empty()) {
            const uint64_t gend = base + n;
            auto it = std::upper_bound(
                n_runs.begin(), n_runs.end(), base,
                [](uint64_t p, const std::pair<uint64_t, uint64_t>& r) { return p < r.second; }
            );
            while (it != n_runs.end() && it->first < gend) {
                uint64_t lo = std::max(base, it->first);
                uint64_t hi = std::min(gend, it->second);
                for (uint64_t p = lo; p < hi; ++p) {
                    out[static_cast<size_t>(p - base)] = 'N';
                }
                ++it;
            }
        }
    }

    inline std::pair<int32_t, uint32_t> locate(uint64_t gpos) const noexcept {
        auto it = std::upper_bound(contig_offsets.begin(), contig_offsets.end(), gpos);
        int32_t cid = static_cast<int32_t>(it - contig_offsets.begin()) - 1;
        return {cid, static_cast<uint32_t>(gpos - contig_offsets[static_cast<size_t>(cid)])};
    }

    void load_fasta(const std::string& path) {
        gzFile gz = gzopen(path.c_str(), "rb");
        if (!gz) throw std::runtime_error("Cannot open reference FASTA: " + path);
        gzbuffer(gz, 1 << 20);

        contigs.clear();
        contig_offsets.clear();
        packed2bit.clear();
        n_runs.clear();
        total_len = 0;

        std::vector<char> buf(1 << 20);
        bool in_n = false;
        uint64_t n_start = 0;

        auto flush_n = [&]() {
            if (in_n) {
                n_runs.emplace_back(n_start, total_len);
                in_n = false;
            }
        };

        std::string cur_name;
        uint64_t cur_offset = 0;
        bool has_contig = false;

        auto finish_contig = [&]() {
            if (has_contig) {
                flush_n();
                ContigInfo ci;
                ci.name = std::move(cur_name);
                ci.offset = cur_offset;
                ci.len = static_cast<uint32_t>(total_len - cur_offset);
                contigs.push_back(std::move(ci));
            }
        };

        bool at_line_start = true;
        bool in_header = false;
        bool header_got_space = false;

        while (true) {
            int nread = gzread(gz, buf.data(), static_cast<unsigned>(buf.size()));
            if (nread < 0) {
                gzclose(gz);
                throw std::runtime_error("Error reading reference FASTA: " + path);
            }
            if (nread == 0) break;
            for (int i = 0; i < nread; ++i) {
                char ch = buf[static_cast<size_t>(i)];
                if (ch == '\r') continue;
                if (ch == '\n') {
                    at_line_start = true;
                    in_header = false;
                    header_got_space = false;
                    continue;
                }
                if (at_line_start && ch == '>') {
                    finish_contig();
                    cur_name.clear();
                    cur_offset = total_len;
                    has_contig = true;
                    in_header = true;
                    header_got_space = false;
                    at_line_start = false;
                    continue;
                }
                at_line_start = false;
                if (in_header) {
                    if (ch == ' ' || ch == '\t') {
                        header_got_space = true;
                    } else if (!header_got_space) {
                        cur_name.push_back(ch);
                    }
                    continue;
                }
                if (ch == ' ' || ch == '\t') continue;
                uint8_t b = base2bit(ch);
                if ((total_len & 3ULL) == 0ULL) {
                    packed2bit.push_back(0);
                }
                if (b < 4) {
                    flush_n();
                    packed2bit.back() |= static_cast<uint8_t>(b << ((total_len & 3ULL) << 1));
                } else {
                    if (!in_n) {
                        in_n = true;
                        n_start = total_len;
                    }
                }
                total_len++;
            }
        }
        finish_contig();
        gzclose(gz);

        contig_offsets.resize(contigs.size() + 1);
        for (size_t i = 0; i < contigs.size(); ++i) {
            contig_offsets[i] = contigs[i].offset;
        }
        contig_offsets[contigs.size()] = total_len;
        packed2bit.shrink_to_fit();
        n_runs.shrink_to_fit();
    }
};

struct MinEntry {
    uint64_t h;
    uint32_t pos;
    uint8_t strand;
    bool emitted;
};

// Exact RC-symmetric sliding-window minimizer extractor over any sequence (callback gets (h, pos, strand))
template <typename BaseFn, typename EmitFn>
static inline void extract_symmetric_minimizers(uint32_t len, int w, BaseFn&& get_base, EmitFn&& emit) {
    if (len < static_cast<uint32_t>(KMER_K)) return;
    const uint64_t k_mask = MASK34;
    const int shift_rc = (KMER_K - 1) * 2;

    std::deque<MinEntry> dq;
    uint64_t fwd = 0, rc = 0;
    uint32_t valid = 0;

    auto flush_short = [&]() {
        if (!dq.empty() && valid >= static_cast<uint32_t>(KMER_K) &&
            valid < static_cast<uint32_t>(KMER_K + w - 1)) {
            uint64_t min_h = dq.front().h;
            for (auto& e : dq) {
                if (e.h > min_h) break;
                if (!e.emitted) {
                    emit(e.h, e.pos, e.strand);
                    e.emitted = true;
                }
            }
        }
        dq.clear();
        valid = 0;
        fwd = 0;
        rc = 0;
    };

    for (uint32_t i = 0; i < len; ++i) {
        uint8_t b = get_base(i);
        if (b >= 4) {
            flush_short();
            continue;
        }
        fwd = ((fwd << 2) | static_cast<uint64_t>(b)) & k_mask;
        rc = (rc >> 2) | (static_cast<uint64_t>(3U - b) << shift_rc);
        valid++;
        if (valid >= static_cast<uint32_t>(KMER_K)) {
            uint32_t kpos = i - static_cast<uint32_t>(KMER_K - 1);
            uint8_t strand = (fwd > rc) ? 1U : 0U;
            uint64_t canon = strand ? rc : fwd;
            uint64_t h = mix34(canon);

            while (!dq.empty() && dq.back().h > h) {
                dq.pop_back();
            }
            dq.push_back({h, kpos, strand, false});

            if (valid >= static_cast<uint32_t>(KMER_K + w - 1)) {
                uint32_t wstart = kpos - static_cast<uint32_t>(w - 1);
                while (!dq.empty() && dq.front().pos < wstart) {
                    dq.pop_front();
                }
                uint64_t min_h = dq.front().h;
                for (auto& e : dq) {
                    if (e.h > min_h) break;
                    if (!e.emitted) {
                        emit(e.h, e.pos, e.strand);
                        e.emitted = true;
                    }
                }
            }
        }
    }
    flush_short();
}

// Collision-free exact 17-mer bucketed minimizer index (< 5.2 GiB RAM on 3.1-Gb GRCh38)
struct MinimizerIndex {
    int bucket_bits = 24;
    int rem_bits = 10;
    uint64_t rem_mask = (1ULL << 10) - 1ULL;
    uint32_t occ_hard_cap = 1500;
    std::vector<uint32_t> offsets;
    std::vector<uint64_t> entries; // (rem << 44) | (strand << 43) | global_pos

    static constexpr uint64_t POS_MASK = (1ULL << 43) - 1ULL;
    static constexpr uint64_t STRAND_BIT = (1ULL << 43);

    void build(const RefGenome& ref, int threads) {
        (void)threads;
        // Bucket bits strictly a function of total genome length (invariant to contig order & RC)
        uint64_t target_b = std::max<uint64_t>(1ULL << 14, ref.total_len / 8ULL);
        int bbits = 14;
        while (bbits < 24 && (1ULL << bbits) < target_b) bbits++;
        bucket_bits = bbits;
        rem_bits = 34 - bucket_bits;
        rem_mask = (1ULL << rem_bits) - 1ULL;
        occ_hard_cap = static_cast<uint32_t>(std::max<uint64_t>(256ULL, ref.total_len / 2000000ULL));

        const size_t n_buckets = 1ULL << bucket_bits;
        std::vector<std::atomic<uint32_t>> counts(n_buckets);
        for (size_t i = 0; i < n_buckets; ++i) counts[i].store(0, std::memory_order_relaxed);

        const int n_ctg = static_cast<int>(ref.contigs.size());

        // Helper to scan contig with N-awareness in O(L)
        auto scan_contig = [&](int cid, auto&& on_min) {
            const auto& c = ref.contigs[static_cast<size_t>(cid)];
            const uint64_t base = c.offset;
            const uint64_t gend = base + c.len;
            // Find first N-run overlapping this contig
            size_t n_idx = static_cast<size_t>(
                std::upper_bound(
                    ref.n_runs.begin(), ref.n_runs.end(), base,
                    [](uint64_t p, const std::pair<uint64_t, uint64_t>& r) { return p < r.second; }
                ) - ref.n_runs.begin()
            );
            auto get_base = [&](uint32_t i) -> uint8_t {
                uint64_t gp = base + i;
                while (n_idx < ref.n_runs.size() && ref.n_runs[n_idx].second <= gp) {
                    n_idx++;
                }
                if (n_idx < ref.n_runs.size() && gp >= ref.n_runs[n_idx].first && gp < ref.n_runs[n_idx].second) {
                    return 4U;
                }
                return ref.get_base_2bit(gp);
            };
            extract_symmetric_minimizers(c.len, MINIMIZER_W, get_base, [&](uint64_t h, uint32_t lpos, uint8_t strand) {
                on_min(h, base + lpos, strand);
            });
            (void)gend;
        };

        // Pass 1: Count entries per bucket
        #pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
        for (int cid = 0; cid < n_ctg; ++cid) {
            scan_contig(cid, [&](uint64_t h, uint64_t /*gpos*/, uint8_t /*strand*/) {
                size_t b = static_cast<size_t>(h >> rem_bits);
                counts[b].fetch_add(1, std::memory_order_relaxed);
            });
        }

        // Prefix sum
        offsets.assign(n_buckets + 1, 0);
        uint64_t total = 0;
        for (size_t b = 0; b < n_buckets; ++b) {
            offsets[b] = static_cast<uint32_t>(total);
            total += counts[b].load(std::memory_order_relaxed);
        }
        offsets[n_buckets] = static_cast<uint32_t>(total);

        // Reuse counts as write cursors
        for (size_t b = 0; b < n_buckets; ++b) {
            counts[b].store(offsets[b], std::memory_order_relaxed);
        }

        entries.resize(static_cast<size_t>(total));

        // Pass 2: Scatter entries
        #pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
        for (int cid = 0; cid < n_ctg; ++cid) {
            scan_contig(cid, [&](uint64_t h, uint64_t gpos, uint8_t strand) {
                size_t b = static_cast<size_t>(h >> rem_bits);
                uint64_t rem = h & rem_mask;
                uint64_t val = (rem << 44) | (static_cast<uint64_t>(strand) << 43) | (gpos & POS_MASK);
                uint32_t idx = counts[b].fetch_add(1, std::memory_order_relaxed);
                entries[idx] = val;
            });
        }

        // Pass 3: Sort every bucket by (rem, gpos)
        #pragma omp parallel for schedule(static, 4096) num_threads(threads)
        for (int64_t b = 0; b < static_cast<int64_t>(n_buckets); ++b) {
            uint32_t lo = offsets[static_cast<size_t>(b)];
            uint32_t hi = offsets[static_cast<size_t>(b + 1)];
            if (hi - lo > 1) {
                std::sort(entries.begin() + lo, entries.begin() + hi);
            }
        }
    }

    // Exact lookup: returns pointer range [beg, end) in entries for hash h = mix34(canon17)
    inline std::pair<const uint64_t*, const uint64_t*> query_hash(uint64_t h) const noexcept {
        size_t b = static_cast<size_t>(h >> rem_bits);
        uint64_t rem = h & rem_mask;
        const uint64_t* base = entries.data();
        const uint64_t* lo = base + offsets[b];
        const uint64_t* hi = base + offsets[b + 1];
        if (lo == hi) return {lo, lo};
        uint64_t key_lo = (rem << 44);
        uint64_t key_hi = ((rem + 1ULL) << 44);
        const uint64_t* p1 = std::lower_bound(lo, hi, key_lo);
        if (p1 == hi || (*p1 >> 44) != rem) return {p1, p1};
        const uint64_t* p2 = std::lower_bound(p1, hi, key_hi);
        return {p1, p2};
    }

    // Smooth information-theoretic repeat weight (1.0 for unique, smoothly decaying with log2(occ))
    inline double seed_weight(uint32_t occ) const noexcept {
        if (occ == 0 || occ > occ_hard_cap) return 0.0;
        if (occ == 1) return 1.0;
        return 1.0 / (1.0 + 0.5 * std::log2(static_cast<double>(occ)));
    }
};

} // namespace stadia
