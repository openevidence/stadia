#pragma once
#include "common.hpp"
#include <cerrno>
#include <fcntl.h>
#include <pthread.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <zlib.h>

namespace stadia {

// Strict unified plain + gzip/BGZF stream reader (regular files, stdin "-", and FIFOs).
// Uses raw zlib inflateInit2(16 + MAX_WBITS) so every gzip member MUST reach Z_STREAM_END
// (verifying CRC32 + ISIZE), catching mid-stream/trailer truncation, mid-file corruption,
// trailing non-gzip garbage, and missing BGZF EOF markers on BAM files.
class StrictStreamReader {
public:
    StrictStreamReader() = default;
    ~StrictStreamReader() { close(); }

    StrictStreamReader(const StrictStreamReader&) = delete;
    StrictStreamReader& operator=(const StrictStreamReader&) = delete;

    static bool has_suffix_ci(const std::string& s, const char* suf) {
        size_t sl = std::strlen(suf);
        if (s.size() < sl) return false;
        size_t off = s.size() - sl;
        for (size_t i = 0; i < sl; ++i) {
            unsigned char a = static_cast<unsigned char>(s[off + i]);
            unsigned char b = static_cast<unsigned char>(suf[i]);
            if (a >= 'A' && a <= 'Z') a = static_cast<unsigned char>(a - 'A' + 'a');
            if (b >= 'A' && b <= 'Z') b = static_cast<unsigned char>(b - 'A' + 'a');
            if (a != b) return false;
        }
        return true;
    }

    bool open(const std::string& path) {
        close();
        path_ = path;
        err_ = false;
        err_msg_.clear();
        eof_ = false;
        raw_eof_ = false;
        is_gz_ = false;
        is_bgzf_ = false;
        in_member_ = false;
        plain_pos_ = 0;
        plain_len_ = 0;
        member_in_bytes_ = 0;
        member_out_bytes_ = 0;
        last_member_in_bytes_ = 0;
        last_member_out_bytes_ = 0;

        if (path == "-") {
            fd_ = ::dup(STDIN_FILENO);
        } else {
            fd_ = ::open(path.c_str(), O_RDONLY);
        }
        if (fd_ < 0) {
            set_error("cannot open input file '" + path + "'");
            return false;
        }

        const bool expect_gz = (path != "-") &&
            (has_suffix_ci(path, ".gz") || has_suffix_ci(path, ".bgz") || has_suffix_ci(path, ".bam"));

        // Peek up to 16 bytes (gzip magic 0x1f 0x8b + BGZF FEXTRA "BC" detection, zero lseek!)
        in_buf_.resize(256u << 10);
        size_t npeek = 0;
        while (npeek < 16) {
            ssize_t r = read_fd_eintr(in_buf_.data() + npeek, 16 - npeek);
            if (r < 0) {
                set_error("I/O read error while opening '" + path + "'");
                close();
                return false;
            }
            if (r == 0) {
                raw_eof_ = true;
                break;
            }
            npeek += static_cast<size_t>(r);
            if (npeek >= 2 && !(in_buf_[0] == 0x1fu && in_buf_[1] == 0x8bu)) break;
        }

        if (npeek == 0) {
            if (expect_gz) {
                set_error("truncated or empty gzip/BGZF file '" + path + "'");
                close();
                return false;
            }
            eof_ = true;
            return true;
        }

        if (npeek >= 2 && in_buf_[0] == 0x1fu && in_buf_[1] == 0x8bu) {
            is_gz_ = true;
            if (npeek >= 14 && in_buf_[2] == 0x08u && (in_buf_[3] & 0x04u) != 0 &&
                in_buf_[12] == 'B' && in_buf_[13] == 'C') {
                is_bgzf_ = true;
            }
            std::memset(&zs_, 0, sizeof(zs_));
            if (inflateInit2(&zs_, 16 + MAX_WBITS) != Z_OK) {
                set_error("zlib inflateInit2 failed for '" + path + "'");
                close();
                return false;
            }
            zs_init_ = true;
            zs_.next_in = in_buf_.data();
            zs_.avail_in = static_cast<uInt>(npeek);
            in_member_ = true;
            return true;
        }

        if (expect_gz) {
            set_error("corrupted or truncated gzip/BGZF header in '" + path + "' (missing 0x1f 0x8b magic)");
            close();
            return false;
        }

        is_gz_ = false;
        plain_pos_ = 0;
        plain_len_ = npeek;
        return true;
    }

    void close() {
        if (zs_init_) {
            inflateEnd(&zs_);
            zs_init_ = false;
        }
        if (fd_ >= 0) {
            ::close(fd_);
            fd_ = -1;
        }
    }

    // Returns >0 bytes produced, 0 on verified clean EOF, or -1 on I/O or gzip corruption/truncation.
    ssize_t read_some(void* dst, size_t cap) {
        if (err_) return -1;
        if (eof_ || cap == 0) return 0;

        if (!is_gz_) {
            if (plain_pos_ < plain_len_) {
                size_t take = std::min(cap, plain_len_ - plain_pos_);
                std::memcpy(dst, in_buf_.data() + plain_pos_, take);
                plain_pos_ += take;
                return static_cast<ssize_t>(take);
            }
            if (raw_eof_) {
                eof_ = true;
                return 0;
            }
            ssize_t r = read_fd_eintr(dst, cap);
            if (r < 0) {
                set_error("I/O read error while reading '" + path_ + "'");
                return -1;
            }
            if (r == 0) {
                raw_eof_ = true;
                eof_ = true;
                return 0;
            }
            return r;
        }

        uInt out_cap = static_cast<uInt>(std::min<size_t>(cap, 1u << 30));
        while (true) {
            if (zs_.avail_in == 0 && !raw_eof_) {
                ssize_t r = read_fd_eintr(in_buf_.data(), in_buf_.size());
                if (r < 0) {
                    set_error("I/O read error while reading gzip stream '" + path_ + "'");
                    return -1;
                }
                if (r == 0) {
                    raw_eof_ = true;
                } else {
                    zs_.next_in = in_buf_.data();
                    zs_.avail_in = static_cast<uInt>(r);
                }
            }

            if (!in_member_) {
                if (zs_.avail_in == 0) {
                    if (is_bgzf_ && !(last_member_in_bytes_ == 28 && last_member_out_bytes_ == 0)) {
                        set_error("truncated BGZF stream in '" + path_ + "' (missing 28-byte BGZF EOF marker)");
                        return -1;
                    }
                    eof_ = true;
                    return 0;
                }
                if (inflateReset(&zs_) != Z_OK) {
                    set_error("zlib inflateReset failed on '" + path_ + "'");
                    return -1;
                }
                in_member_ = true;
                member_in_bytes_ = 0;
                member_out_bytes_ = 0;
            }

            if (zs_.avail_in == 0 && raw_eof_) {
                set_error("truncated gzip stream in '" + path_ + "' (unexpected EOF before end of gzip member)");
                return -1;
            }

            zs_.next_out = static_cast<Bytef*>(dst);
            zs_.avail_out = out_cap;
            uInt in_before = zs_.avail_in;
            uInt out_before = zs_.avail_out;
            int ret = inflate(&zs_, Z_NO_FLUSH);
            uint64_t used_in = static_cast<uint64_t>(in_before - zs_.avail_in);
            uint64_t produced = static_cast<uint64_t>(out_before - zs_.avail_out);
            member_in_bytes_ += used_in;
            member_out_bytes_ += produced;

            if (ret == Z_STREAM_END) {
                last_member_in_bytes_ = member_in_bytes_;
                last_member_out_bytes_ = member_out_bytes_;
                in_member_ = false;
                if (produced > 0) return static_cast<ssize_t>(produced);
                continue;
            } else if (ret == Z_OK) {
                if (produced > 0) return static_cast<ssize_t>(produced);
                continue;
            } else if (ret == Z_BUF_ERROR) {
                if (produced > 0) return static_cast<ssize_t>(produced);
                if (zs_.avail_in == 0 && raw_eof_) {
                    set_error("truncated gzip stream in '" + path_ + "' (incomplete deflate block or trailer)");
                    return -1;
                }
                if (zs_.avail_in == 0 && !raw_eof_) continue;
                set_error("corrupted gzip stream in '" + path_ + "' (zlib Z_BUF_ERROR)");
                return -1;
            } else {
                std::string zmsg = zs_.msg ? std::string(zs_.msg) : ("code " + std::to_string(ret));
                set_error("corrupted gzip stream in '" + path_ + "' (zlib: " + zmsg + ")");
                return -1;
            }
        }
    }

    bool has_error() const noexcept { return err_; }
    const std::string& error_msg() const noexcept { return err_msg_; }
    bool eof() const noexcept { return eof_; }
    bool is_gz() const noexcept { return is_gz_; }
    bool is_bgzf() const noexcept { return is_bgzf_; }
    bool ended_with_bgzf_eof() const noexcept {
        return eof_ && !err_ && is_bgzf_ && last_member_in_bytes_ == 28 && last_member_out_bytes_ == 0;
    }

private:
    std::string path_;
    int fd_ = -1;
    bool is_gz_ = false;
    bool is_bgzf_ = false;
    bool zs_init_ = false;
    bool in_member_ = false;
    bool raw_eof_ = false;
    bool eof_ = false;
    bool err_ = false;
    std::string err_msg_;
    z_stream zs_{};
    std::vector<uint8_t> in_buf_;
    size_t plain_pos_ = 0;
    size_t plain_len_ = 0;
    uint64_t member_in_bytes_ = 0;
    uint64_t member_out_bytes_ = 0;
    uint64_t last_member_in_bytes_ = 0;
    uint64_t last_member_out_bytes_ = 0;

    void set_error(const std::string& msg) {
        if (!err_) {
            err_ = true;
            err_msg_ = msg;
        }
    }

    ssize_t read_fd_eintr(void* dst, size_t n) {
        while (true) {
            ssize_t r = ::read(fd_, dst, n);
            if (r < 0 && errno == EINTR) continue;
            return r;
        }
    }
};

// ============================================================================
// Nested (k=19, k_core=15, s=7) Centered Canonical Open-Syncmer SoA Index
// ============================================================================
// - Every seed has exact odd length k=19, centered at offset 9, where the
//   middle canonical 7-mer S_6 (offset 6..12) is the STRICT minimum among all
//   13 canonical 7-mers S_0..S_12.
// - Automatically suppresses all periodic tandem repeats with period P <= 6
//   (A, AT, CAG, GAAA, TTAGGG, etc.) with zero heuristic masking!
// - Exact algebraic bijection under BOTH RC(ref) and RC(read).
// - Packed Structure-of-Arrays (SoA):
//     rem16[N] (2 bytes) + pos32[N] (4 bytes) = 6 BYTES PER POSTING!
//   Full 3.1-Gb human GRCh38 (~225M seeds):
//     0.77 GiB 2-bit genome + 0.125 GiB bucket dir + 1.26 GiB postings = ~2.16 GiB!
//   Built in a two-pass lock-free atomic bucket count + in-place prefix scatter
//   with ZERO temporary seed vector spike.
// ============================================================================

struct ContigInfo {
    std::string name;
    uint64_t global_offset = 0; // start in 2-bit packed genome [0, total_bases)
    uint32_t length = 0;
    uint64_t canon_hash = 0;    // min(hash(seq), hash(RC(seq))) - invariant under RC(ref) & contig shuffle!
    uint32_t canon_rank = 0;    // deterministic rank by (canon_hash, name)
};

struct AmbigRun {
    uint64_t start = 0;
    uint64_t end = 0;
};

struct QuerySeed {
    uint32_t mixed_core30 = 0;
    uint32_t q_center = 0;
    uint8_t flank8 = 0;
    uint8_t sigma = 0;      // 0: forward canonical, 1: RC canonical
    uint8_t is_sync19 = 0;  // 1 if strict min over all 13 7-mers (k=19), 0 if only central 9 (k=15 fallback)
    uint8_t pad = 0;
};

struct RefHit {
    uint32_t cid = 0;
    uint32_t r_center = 0;
    uint8_t sigma = 0;
};

class Smer7Table {
public:
    std::array<uint32_t, 16384> h{};
    Smer7Table() {
        for (uint32_t x = 0; x < 16384; ++x) {
            uint64_t m = mix64(0x9E3779B97F4A7C15ULL ^ x);
            h[x] = static_cast<uint32_t>(m >> 32) | 1u;
        }
    }
};

inline const Smer7Table& smer7_lut() {
    static const Smer7Table tbl;
    return tbl;
}

// Zero-heap-allocation O(n) query syncmer extractor (uses 32-slot L1 stack ring, 0 bytes malloc even on 250-Mb chromosomes!)
inline void extract_query_syncmers(const uint8_t* seq04, uint32_t n, std::vector<QuerySeed>& out) {
    out.clear();
    if (n < 15) return;
    if (out.capacity() < n / 7 + 8) out.reserve(n / 7 + 8);
    const auto& lut = smer7_lut().h;

    uint32_t ring_h[32];
    uint32_t ring_v[32];
    uint64_t ring_f15[32];
    uint64_t ring_r15[32];
    for (int k = 0; k < 32; ++k) {
        ring_h[k] = UINT32_MAX;
        ring_v[k] = 0;
        ring_f15[k] = 0;
        ring_r15[k] = 0;
    }

    uint32_t f7 = 0, r7 = 0, v = 0;
    uint64_t f15 = 0, r15 = 0;
    const uint32_t limit = n + 2; // +2 flush steps so centers c = n-9 and c = n-8 emit their 15-mers!

    for (uint32_t i = 0; i < limit; ++i) {
        uint8_t b = (i < n) ? seq04[i] : 4u;
        const uint32_t slot = i & 31u;
        if (b >= 4) {
            v = 0; f7 = 0; r7 = 0; f15 = 0; r15 = 0;
            ring_h[slot] = UINT32_MAX;
            ring_v[slot] = 0;
        } else {
            f7 = ((f7 << 2) | b) & 0x3FFFu;
            r7 = (r7 >> 2) | (static_cast<uint32_t>(3u ^ b) << 12);
            f15 = ((f15 << 2) | b) & 0x3FFFFFFFULL;
            r15 = (r15 >> 2) | (static_cast<uint64_t>(3u ^ b) << 28);
            ++v;
            ring_v[slot] = v;
            ring_f15[slot] = f15;
            ring_r15[slot] = r15;
            ring_h[slot] = (v >= 7) ? lut[(f7 < r7) ? f7 : r7] : UINT32_MAX;
        }

        if (i >= 9) {
            const uint32_t c = i - 9;
            if (c < 7 || c + 7 >= n) continue;
            const uint32_t e15 = i - 2; // c + 7
            if (ring_v[e15 & 31u] < 15) continue;

            const uint32_t mid = i - 6; // c + 3 (end of middle 7-mer [c-3 .. c+3])
            const uint32_t hc = ring_h[mid & 31u];
            if (hc >= ring_h[(mid - 1) & 31u] || hc >= ring_h[(mid + 1) & 31u]) continue;

            bool ok15 = true;
            for (int d = -4; d <= 4; ++d) {
                if (d == 0) continue;
                if (hc >= ring_h[static_cast<uint32_t>(static_cast<int32_t>(mid) + d) & 31u]) {
                    ok15 = false;
                    break;
                }
            }
            if (!ok15) continue;

            const uint64_t cf15 = ring_f15[e15 & 31u];
            const uint64_t cr15 = ring_r15[e15 & 31u];
            const uint8_t sigma = (cf15 < cr15) ? 0u : 1u;
            const uint32_t core30 = static_cast<uint32_t>((sigma == 0) ? cf15 : cr15);

            bool ok19 = false;
            uint8_t flank8 = 0;
            if (i < n && ring_v[slot] >= 19) {
                if (hc < ring_h[(mid - 6) & 31u] && hc < ring_h[(mid - 5) & 31u] &&
                    hc < ring_h[(mid + 5) & 31u] && hc < ring_h[(mid + 6) & 31u]) {
                    ok19 = true;
                    uint8_t bL0 = seq04[c - 9], bL1 = seq04[c - 8];
                    uint8_t bR0 = seq04[c + 8], bR1 = seq04[c + 9];
                    if (sigma == 0) {
                        flank8 = static_cast<uint8_t>((bL0 << 6) | (bL1 << 4) | (bR0 << 2) | bR1);
                    } else {
                        flank8 = static_cast<uint8_t>(((3u ^ bR1) << 6) | ((3u ^ bR0) << 4) |
                                                      ((3u ^ bL1) << 2) | (3u ^ bL0));
                    }
                }
            }

            out.push_back(QuerySeed{mix30(core30), c, flank8, sigma, static_cast<uint8_t>(ok19 ? 1u : 0u), static_cast<uint8_t>(0u)});
        }
    }
}

class StadiaIndex {
public:
    static constexpr uint64_t MAGIC = 0x3149545344415453ULL; // "STADSTI1"

    uint64_t total_bases = 0;
    uint64_t num_seeds = 0;
    uint32_t bucket_bits = 17; // 17 (<33.5 Mb -> 512 KiB dir) or 25 (>=33.5 Mb -> 128 MiB dir)
    bool is_mmapped = false;

    std::vector<ContigInfo> contigs;
    std::vector<uint64_t> contig_ends; // sorted global end offsets for binary search
    std::vector<AmbigRun> ambig_runs;
    std::vector<uint64_t> ambig_block64_mask; // 1 bit per 64-bp block if block overlaps any N

    // Owned buffers (when built in-memory)
    std::vector<uint8_t> owned_pac;
    std::vector<uint32_t> owned_buckets;
    std::vector<uint16_t> owned_rem16;
    std::vector<uint32_t> owned_pos32;

    // Pointers (point either to owned_* or mmap region!)
    const uint8_t* pac_ptr = nullptr;
    const uint32_t* buckets_ptr = nullptr;
    const uint16_t* rem16_ptr = nullptr;
    const uint32_t* pos32_ptr = nullptr;

    void* mmap_addr = nullptr;
    size_t mmap_len = 0;

    ~StadiaIndex() {
        if (mmap_addr && mmap_addr != MAP_FAILED) {
            munmap(mmap_addr, mmap_len);
        }
    }

    // Unpack 1 base (0..4) at global coordinate gpos
    inline uint8_t get_base_global(uint64_t gpos) const noexcept {
        uint64_t blk = gpos >> 6;
        if ((ambig_block64_mask[blk >> 6] >> (blk & 63u)) & 1ULL) {
            if (is_ambig_slow(gpos)) return 4u;
        }
        uint8_t byte = pac_ptr[gpos >> 2];
        return (byte >> ((gpos & 3u) << 1)) & 3u;
    }

    bool is_ambig_slow(uint64_t gpos) const noexcept {
        auto it = std::upper_bound(
            ambig_runs.begin(), ambig_runs.end(), gpos,
            [](uint64_t p, const AmbigRun& r) { return p < r.start; });
        if (it == ambig_runs.begin()) return false;
        --it;
        return gpos >= it->start && gpos < it->end;
    }

    // Extract reference slice [r_start, r_end) on contig cid into 0..4 buffer (super fast 4-base byte unpack!)
    void extract_ref_slice(uint32_t cid, uint32_t r_start, uint32_t r_end, std::vector<uint8_t>& out) const {
        const uint32_t len = r_end - r_start;
        out.resize(len);
        if (len == 0) return;
        const uint64_t g0 = contigs[cid].global_offset + r_start;
        const uint64_t g1 = g0 + len;
        uint8_t* dst = out.data();

        // Fast unpack 4 bases per byte from pac_ptr
        uint64_t g = g0;
        size_t i = 0;
        while (i < len && (g & 3ULL) != 0) {
            dst[i++] = (pac_ptr[g >> 2] >> ((g & 3ULL) << 1)) & 3u;
            ++g;
        }
        const size_t vec_end = i + ((len - i) & ~size_t(3));
        const uint8_t* p = pac_ptr + (g >> 2);
        for (; i < vec_end; i += 4, ++p) {
            uint8_t b = *p;
            dst[i + 0] = b & 3u;
            dst[i + 1] = (b >> 2) & 3u;
            dst[i + 2] = (b >> 4) & 3u;
            dst[i + 3] = (b >> 6) & 3u;
        }
        g = g0 + i;
        while (i < len) {
            dst[i++] = (pac_ptr[g >> 2] >> ((g & 3ULL) << 1)) & 3u;
            ++g;
        }

        // Overlay any N runs intersecting [g0, g1) — O(1) via 64-bp block mask!
        uint64_t blk_s = g0 >> 6;
        uint64_t blk_e = (g1 - 1) >> 6;
        bool any_n = false;
        for (uint64_t b64 = blk_s; b64 <= blk_e; ++b64) {
            if ((ambig_block64_mask[b64 >> 6] >> (b64 & 63u)) & 1ULL) {
                any_n = true;
                break;
            }
        }
        if (any_n) {
            auto it = std::upper_bound(
                ambig_runs.begin(), ambig_runs.end(), g0,
                [](uint64_t pos, const AmbigRun& r) { return pos < r.end; });
            for (; it != ambig_runs.end() && it->start < g1; ++it) {
                uint64_t s = std::max(g0, it->start);
                uint64_t e = std::min(g1, it->end);
                for (uint64_t x = s; x < e; ++x) dst[x - g0] = 4u;
            }
        }
    }

    inline uint32_t global_to_contig(uint64_t gpos, uint32_t& local_pos) const noexcept {
        if (contigs.size() == 1) {
            local_pos = static_cast<uint32_t>(gpos);
            return 0;
        }
        auto it = std::upper_bound(contig_ends.begin(), contig_ends.end(), gpos);
        uint32_t cid = static_cast<uint32_t>(it - contig_ends.begin());
        local_pos = static_cast<uint32_t>(gpos - contigs[cid].global_offset);
        return cid;
    }

    // Packing specification for (rem16, pos32):
    // Mode Large (bucket_bits == 25, supports total_bases up to 2^34 = 17.18 Gb):
    //   bucket = mixed_core30 >> 5 (25 bits)
    //   core_rem5 = mixed_core30 & 31 (5 bits)
    //   rem_key13 = (core_rem5 << 8) | flank8 (13 bits)
    //   rem16 = (rem_key13 << 3) | (sigma << 2) | ((gpos >> 32) & 3)
    //   pos32 = uint32_t(gpos)
    // Mode Small (bucket_bits == 17, total_bases < 2^25 = 33.55 Mb -> 512 KiB bucket table):
    //   bucket = mixed_core30 >> 13 (17 bits)
    //   core_rem13 = mixed_core30 & 0x1FFF (13 bits)
    //   rem16 = (core_rem13 << 3) | (sigma << 2) | ((flank8 >> 6) & 3)
    //   pos32 = ((uint32_t(flank8 & 0x3F)) << 26) | uint32_t(gpos & 0x03FFFFFFu)
    // Notice: in BOTH modes, rem16 >> 3 is the core_rem (plus flank8 in Large mode), sorted ascending!

    static inline void pack_posting(uint32_t bucket_bits, uint32_t mixed_core30, uint8_t flank8,
                                    uint8_t sigma, uint64_t gpos,
                                    uint32_t& bucket, uint16_t& r16, uint32_t& p32) noexcept {
        if (bucket_bits == 25) {
            bucket = mixed_core30 >> 5;
            uint16_t key13 = static_cast<uint16_t>(((mixed_core30 & 31u) << 8) | flank8);
            r16 = static_cast<uint16_t>((key13 << 3) | ((sigma & 1u) << 2) | ((gpos >> 32) & 3ULL));
            p32 = static_cast<uint32_t>(gpos);
        } else {
            bucket = mixed_core30 >> 13;
            uint16_t core13 = static_cast<uint16_t>(mixed_core30 & 0x1FFFu);
            r16 = static_cast<uint16_t>((core13 << 3) | ((sigma & 1u) << 2) | ((flank8 >> 6) & 3u));
            p32 = (static_cast<uint32_t>(flank8 & 0x3Fu) << 26) | static_cast<uint32_t>(gpos & 0x03FFFFFFu);
        }
    }

    static inline void unpack_posting(uint32_t bucket_bits, uint16_t r16, uint32_t p32,
                                      uint32_t& core_rem, uint8_t& flank8, uint8_t& sigma, uint64_t& gpos) noexcept {
        sigma = (r16 >> 2) & 1u;
        if (bucket_bits == 25) {
            uint16_t key13 = r16 >> 3;
            core_rem = key13 >> 8;
            flank8 = static_cast<uint8_t>(key13 & 0xFFu);
            gpos = (static_cast<uint64_t>(r16 & 3u) << 32) | p32;
        } else {
            core_rem = r16 >> 3;
            flank8 = static_cast<uint8_t>(((r16 & 3u) << 6) | (p32 >> 26));
            gpos = p32 & 0x03FFFFFFu;
        }
    }

    // Count exact occurrences of a 19-mer (or 15-mer if match_15mer_only) using SIMD scan!
    // And retrieve up to max_occ hits into `hits`. Returns total count in index (for IDF weighting!).
    uint32_t query_seed(uint32_t mixed_core30, uint8_t flank8, bool match_19mer,
                        uint32_t max_occ, std::vector<RefHit>& hits) const {
        if (bucket_bits == 25) {
            const uint32_t b = mixed_core30 >> 5;
            const uint32_t beg = buckets_ptr[b];
            const uint32_t end = buckets_ptr[b + 1];
            if (beg == end) return 0;

            const uint32_t core5 = mixed_core30 & 31u;
            if (match_19mer) {
                const uint16_t target_hi13 = static_cast<uint16_t>(((core5 << 8) | flank8) << 3);
                // Binary search / SIMD scan inside tiny bucket (avg 7 elements!)
                uint32_t cnt = 0;
                uint32_t i = beg;
#if defined(__AVX2__)
                if (end - beg >= 16) {
                    const __m256i vmask = _mm256_set1_epi16(static_cast<int16_t>(0xFFF8u));
                    const __m256i vtarg = _mm256_set1_epi16(static_cast<int16_t>(target_hi13));
                    for (; i + 16 <= end; i += 16) {
                        __m256i v = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(rem16_ptr + i));
                        __m256i vm = _mm256_and_si256(v, vmask);
                        __m256i cmp = _mm256_cmpeq_epi16(vm, vtarg);
                        uint32_t m = static_cast<uint32_t>(_mm256_movemask_epi8(cmp));
                        if (m != 0) {
                            while (m) {
                                uint32_t bit = static_cast<uint32_t>(__builtin_ctz(m));
                                uint32_t idx = i + (bit >> 1);
                                ++cnt;
                                if (cnt <= max_occ) {
                                    uint16_t r16 = rem16_ptr[idx];
                                    uint64_t gpos = (static_cast<uint64_t>(r16 & 3u) << 32) | pos32_ptr[idx];
                                    uint32_t lpos = 0;
                                    uint32_t cid = global_to_contig(gpos, lpos);
                                    hits.push_back(RefHit{cid, lpos, static_cast<uint8_t>((r16 >> 2) & 1u)});
                                }
                                m &= ~(3u << bit);
                            }
                        }
                    }
                }
#endif
                for (; i < end; ++i) {
                    uint16_t r16 = rem16_ptr[i];
                    if ((r16 & 0xFFF8u) == target_hi13) {
                        ++cnt;
                        if (cnt <= max_occ) {
                            uint64_t gpos = (static_cast<uint64_t>(r16 & 3u) << 32) | pos32_ptr[i];
                            uint32_t lpos = 0;
                            uint32_t cid = global_to_contig(gpos, lpos);
                            hits.push_back(RefHit{cid, lpos, static_cast<uint8_t>((r16 >> 2) & 1u)});
                        }
                    }
                }
                if (cnt > max_occ) {
                    // Frequency exceeded threshold: discard partial subset so result is permutation-independent!
                    hits.resize(hits.size() - max_occ);
                }
                return cnt;
            } else {
                // 15-mer fallback in the EXACT SAME bucket: match top 5 bits (bits 15..11 of rem16)!
                const uint16_t target_hi5 = static_cast<uint16_t>(core5 << 11);
                uint32_t cnt = 0;
                const size_t orig_sz = hits.size();
                for (uint32_t i = beg; i < end; ++i) {
                    uint16_t r16 = rem16_ptr[i];
                    if ((r16 & 0xF800u) == target_hi5) {
                        ++cnt;
                        if (cnt <= max_occ) {
                            uint64_t gpos = (static_cast<uint64_t>(r16 & 3u) << 32) | pos32_ptr[i];
                            uint32_t lpos = 0;
                            uint32_t cid = global_to_contig(gpos, lpos);
                            hits.push_back(RefHit{cid, lpos, static_cast<uint8_t>((r16 >> 2) & 1u)});
                        }
                    }
                }
                if (cnt > max_occ) hits.resize(orig_sz);
                return cnt;
            }
        } else {
            // Small genome mode (bucket_bits == 17)
            const uint32_t b = mixed_core30 >> 13;
            const uint32_t beg = buckets_ptr[b];
            const uint32_t end = buckets_ptr[b + 1];
            if (beg == end) return 0;
            const uint16_t target_core13 = static_cast<uint16_t>((mixed_core30 & 0x1FFFu) << 3);
            uint32_t cnt = 0;
            const size_t orig_sz = hits.size();
            for (uint32_t i = beg; i < end; ++i) {
                uint16_t r16 = rem16_ptr[i];
                if ((r16 & 0xFFF8u) != target_core13) continue;
                uint32_t p32 = pos32_ptr[i];
                if (match_19mer) {
                    uint8_t fl = static_cast<uint8_t>(((r16 & 3u) << 6) | (p32 >> 26));
                    if (fl != flank8) continue;
                }
                ++cnt;
                if (cnt <= max_occ) {
                    uint64_t gpos = p32 & 0x03FFFFFFu;
                    uint32_t lpos = 0;
                    uint32_t cid = global_to_contig(gpos, lpos);
                    hits.push_back(RefHit{cid, lpos, static_cast<uint8_t>((r16 >> 2) & 1u)});
                }
            }
            if (cnt > max_occ) hits.resize(orig_sz);
            return cnt;
        }
    }

    // Build index in-memory from FASTA (.fa or .fa.gz) with bounded single-pass atomic count + scatter!
    bool build_from_fasta(const std::string& fasta_path, int num_threads) {
        StrictStreamReader stream;
        if (!stream.open(fasta_path)) {
            std::fprintf(stderr, "Error: %s\n", stream.error_msg().c_str());
            return false;
        }

        contigs.clear();
        ambig_runs.clear();
        owned_pac.clear();

        // Pre-reserve pac roughly from file size if uncompressed
        struct stat st{};
        if (stat(fasta_path.c_str(), &st) == 0 && st.st_size > 0) {
            bool is_gz = stream.is_gz();
            size_t est_bases = is_gz ? static_cast<size_t>(st.st_size) * 3 : static_cast<size_t>(st.st_size);
            owned_pac.reserve(est_bases / 4 + 1024);
        }

        uint64_t gpos = 0;
        bool in_ambig = false;
        uint64_t ambig_start = 0;
        std::string cur_name;
        uint64_t cur_start = 0;

        bool bounds_err = false;
        bool fmt_err = false;
        std::string fmt_err_msg;
        auto finish_contig = [&]() {
            if (!cur_name.empty()) {
                uint64_t clen = gpos - cur_start;
                if (clen >= (1ULL << 31) || gpos >= (1ULL << 34)) {
                    bounds_err = true;
                    return;
                }
                ContigInfo ci;
                ci.name = cur_name;
                ci.global_offset = cur_start;
                ci.length = static_cast<uint32_t>(clen);
                contigs.push_back(std::move(ci));
            }
        };

        std::vector<char> chunk_buf(1 << 20);
        uint8_t cur_byte = 0;
        bool at_line_start = true;
        bool in_header = false;
        bool header_got_space = false;

        while (true) {
            ssize_t nr = stream.read_some(chunk_buf.data(), chunk_buf.size());
            if (nr < 0) {
                std::fprintf(stderr, "Error: %s\n", stream.error_msg().c_str());
                return false;
            }
            if (nr == 0) break;
            const char* data = chunk_buf.data();
            const size_t n = static_cast<size_t>(nr);
            for (size_t i = 0; i < n; ++i) {
                unsigned char ch = static_cast<unsigned char>(data[i]);
                if (in_header) {
                    if (ch == '\n') {
                        in_header = false;
                        at_line_start = true;
                        if (cur_name.empty()) {
                            fmt_err = true;
                            fmt_err_msg = "malformed FASTA header (empty contig name) in '" + fasta_path + "'";
                            break;
                        }
                    } else if (ch == '\r' || ch == ' ' || ch == '\t') {
                        header_got_space = true;
                    } else if (!header_got_space) {
                        cur_name.push_back(static_cast<char>(ch));
                    }
                    continue;
                }
                if (at_line_start) {
                    if (ch == '>') {
                        finish_contig();
                        cur_name.clear();
                        cur_start = gpos;
                        in_header = true;
                        header_got_space = false;
                        at_line_start = false;
                        continue;
                    }
                    if (ch == '\n' || ch == '\r') continue;
                    at_line_start = false;
                }
                if (ch == '\n') {
                    at_line_start = true;
                    continue;
                }
                if (ch <= ' ') continue;
                if (cur_name.empty()) {
                    fmt_err = true;
                    fmt_err_msg = "malformed FASTA input (sequence data before any '>' header) in '" + fasta_path + "'";
                    break;
                }
                uint8_t b = BASE_LUT[ch];
                uint8_t b2 = (b < 4) ? b : 0u; // deterministic 'A' placeholder in pac, masked by ambig_runs
                if (b >= 4) {
                    if (!in_ambig) { in_ambig = true; ambig_start = gpos; }
                } else {
                    if (in_ambig) {
                        ambig_runs.push_back(AmbigRun{ambig_start, gpos});
                        in_ambig = false;
                    }
                }
                uint32_t shift = static_cast<uint32_t>((gpos & 3ULL) << 1);
                if (shift == 0) cur_byte = b2;
                else cur_byte |= static_cast<uint8_t>(b2 << shift);
                if ((gpos & 3ULL) == 3ULL) {
                    owned_pac.push_back(cur_byte);
                    cur_byte = 0;
                }
                ++gpos;
            }
            if (fmt_err) break;
        }
        stream.close();
        if (stream.has_error()) {
            std::fprintf(stderr, "Error: %s\n", stream.error_msg().c_str());
            return false;
        }
        if (fmt_err) {
            std::fprintf(stderr, "Error: %s\n", fmt_err_msg.c_str());
            return false;
        }
        if (in_header && cur_name.empty()) {
            std::fprintf(stderr, "Error: malformed FASTA header (empty contig name) in '%s'\n", fasta_path.c_str());
            return false;
        }
        if (in_ambig) ambig_runs.push_back(AmbigRun{ambig_start, gpos});
        if ((gpos & 3ULL) != 0ULL) owned_pac.push_back(cur_byte);
        finish_contig();
        if (bounds_err || gpos >= (1ULL << 34)) {
            std::fprintf(stderr, "Error: reference exceeds STADIA limits (max 17.18 Gb total, max 2.14 Gb per contig)\n");
            return false;
        }

        if (contigs.empty() || gpos == 0) return false;
        total_bases = gpos;
        pac_ptr = owned_pac.data();

        // Build 64-bp block ambiguity bitmask
        uint64_t n_blocks64 = (total_bases + 63ULL) >> 6;
        ambig_block64_mask.assign((n_blocks64 + 63ULL) >> 6, 0ULL);
        for (const auto& ar : ambig_runs) {
            if (ar.end <= ar.start) continue;
            uint64_t b0 = ar.start >> 6;
            uint64_t b1 = (ar.end - 1) >> 6;
            for (uint64_t b = b0; b <= b1; ++b) {
                ambig_block64_mask[b >> 6] |= (1ULL << (b & 63u));
            }
        }

        contig_ends.resize(contigs.size());
        for (size_t i = 0; i < contigs.size(); ++i) {
            contig_ends[i] = contigs[i].global_offset + contigs[i].length;
        }

        // Compute canonical contig hash & rank (for contig-order & RC(ref) invariant tie-breaking!)
        {
            std::vector<uint8_t> tmp;
            for (size_t i = 0; i < contigs.size(); ++i) {
                // Hash first+middle+last up to 64 kb symmetrically if huge, or full contig if <= 256 kb
                uint32_t L = contigs[i].length;
                if (L <= 262144) {
                    extract_ref_slice(static_cast<uint32_t>(i), 0, L, tmp);
                    contigs[i].canon_hash = canonical_seq_hash(tmp.data(), tmp.size());
                } else {
                    std::vector<uint8_t> ends_buf;
                    extract_ref_slice(static_cast<uint32_t>(i), 0, 65536, tmp);
                    ends_buf.insert(ends_buf.end(), tmp.begin(), tmp.end());
                    extract_ref_slice(static_cast<uint32_t>(i), L - 65536, L, tmp);
                    ends_buf.insert(ends_buf.end(), tmp.begin(), tmp.end());
                    contigs[i].canon_hash = canonical_seq_hash(ends_buf.data(), ends_buf.size()) ^ mix64(L);
                }
            }
            std::vector<uint32_t> order(contigs.size());
            for (uint32_t i = 0; i < order.size(); ++i) order[i] = i;
            std::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) {
                if (contigs[a].canon_hash != contigs[b].canon_hash)
                    return contigs[a].canon_hash < contigs[b].canon_hash;
                return contigs[a].name < contigs[b].name;
            });
            for (uint32_t r = 0; r < order.size(); ++r) contigs[order[r]].canon_rank = r;
        }

        bucket_bits = (total_bases >= (1ULL << 25)) ? 25u : 17u;
        const size_t n_buckets = (size_t(1) << bucket_bits);
        owned_buckets.assign(n_buckets + 1, 0u);

        // Partition reference into work chunks across contigs (disjoint ranges of center c in [9, L-10])
        struct SliceTask {
            uint32_t cid;
            uint32_t c_beg; // inclusive center on contig
            uint32_t c_end; // exclusive center on contig
        };
        std::vector<SliceTask> slices;
        const uint32_t CHUNK_BP = 4u * 1024u * 1024u; // 4 Mb chunks
        for (uint32_t cid = 0; cid < contigs.size(); ++cid) {
            uint32_t L = contigs[cid].length;
            if (L < 19) continue;
            for (uint32_t cb = 9; cb <= L - 10; cb += CHUNK_BP) {
                uint32_t ce = std::min(L - 9, cb + CHUNK_BP);
                slices.push_back(SliceTask{cid, cb, ce});
            }
        }

        const int T = std::max(1, num_threads);

        // Helper lambda scanning one SliceTask on 2-bit packed genome directly
        auto scan_slice = [&](const SliceTask& sl, auto&& emit_fn) {
            // Decode [c_beg - 9, c_end + 9) = [c_beg - 9, (c_end - 1) + 10)
            const uint32_t r0 = sl.c_beg - 9;
            const uint32_t r1 = sl.c_end + 9;
            const uint32_t slen = r1 - r0;
            std::vector<uint8_t> buf;
            extract_ref_slice(sl.cid, r0, r1, buf);
            const uint8_t* seq = buf.data();
            const auto& lut = smer7_lut().h;

            // Rolling 16-entry ring buffer of canonical 7-mer hashes! Zero heap alloc!
            uint32_t ring[16];
            for (int k = 0; k < 16; ++k) ring[k] = UINT32_MAX;

            uint64_t f19 = 0, r19 = 0;
            uint32_t f7 = 0, r7 = 0;
            uint32_t v = 0;
            const uint64_t c_global_base = contigs[sl.cid].global_offset + r0;

            for (uint32_t i = 0; i < slen; ++i) {
                uint8_t b = seq[i];
                if (b >= 4) {
                    v = 0; f19 = 0; r19 = 0; f7 = 0; r7 = 0;
                    ring[i & 15u] = UINT32_MAX;
                    continue;
                }
                f19 = ((f19 << 2) | b) & ((1ULL << 38) - 1ULL);
                r19 = (r19 >> 2) | (static_cast<uint64_t>(3u ^ b) << 36);
                f7 = static_cast<uint32_t>(f19) & 0x3FFFu;
                r7 = (r7 >> 2) | (static_cast<uint32_t>(3u ^ b) << 12);
                ++v;
                if (v >= 7) {
                    uint32_t c7 = (f7 < r7) ? f7 : r7;
                    ring[i & 15u] = lut[c7]; // 7-mer ending at i
                } else {
                    ring[i & 15u] = UINT32_MAX;
                }
                if (v >= 19) {
                    // 19-mer ends at i, center is i - 9, 13 7-mers end at i - 12 .. i, middle ends at i - 6!
                    uint32_t hc = ring[(i - 6) & 15u];
                    if (hc < ring[(i - 7) & 15u] && hc < ring[(i - 5) & 15u]) {
                        bool ok = true;
                        for (uint32_t end_j = i - 12; end_j <= i; ++end_j) {
                            if (end_j == i - 6) continue;
                            if (hc >= ring[end_j & 15u]) { ok = false; break; }
                        }
                        if (ok) {
                            uint64_t f15 = (f19 >> 4) & 0x3FFFFFFFULL;
                            uint64_t r15 = (r19 >> 4) & 0x3FFFFFFFULL;
                            uint8_t sigma = (f15 < r15) ? 0u : 1u;
                            uint32_t core30 = static_cast<uint32_t>((sigma == 0) ? f15 : r15);
                            uint64_t src19 = (sigma == 0) ? f19 : r19;
                            uint8_t flank8 = static_cast<uint8_t>(((src19 >> 30) & 0xF0u) | (src19 & 0x0Fu));
                            uint32_t mixed = mix30(core30);
                            uint64_t g_center = c_global_base + (i - 9);
                            emit_fn(mixed, flank8, sigma, g_center);
                        }
                    }
                }
            }
        };

        // Pass 1: Parallel lock-free atomic bucket counting
        {
            std::atomic<size_t> next_idx{0};
            auto worker_p1 = [&](int) {
                while (true) {
                    size_t idx = next_idx.fetch_add(1, std::memory_order_relaxed);
                    if (idx >= slices.size()) break;
                    scan_slice(slices[idx], [&](uint32_t mixed, uint8_t, uint8_t, uint64_t) {
                        uint32_t b = (bucket_bits == 25) ? (mixed >> 5) : (mixed >> 13);
                        std::atomic_ref<uint32_t>(owned_buckets[b]).fetch_add(1u, std::memory_order_relaxed);
                    });
                }
            };
            run_parallel(T, worker_p1);
        }

        // Exclusive prefix sum in-place on owned_buckets
        uint64_t acc = 0;
        for (size_t b = 0; b < n_buckets; ++b) {
            uint32_t c = owned_buckets[b];
            owned_buckets[b] = static_cast<uint32_t>(acc);
            acc += c;
        }
        owned_buckets[n_buckets] = static_cast<uint32_t>(acc);
        num_seeds = acc;

        // Exact single allocation of SoA posting arrays (6 bytes * num_seeds, zero reallocation spike!)
        owned_rem16.resize(num_seeds + 16, 0); // +16 zero tail padding for AVX2 load safety
        owned_pos32.resize(num_seeds);

        // Pass 2: Parallel scatter using owned_buckets[b] as atomic write cursors!
        {
            std::atomic<size_t> next_idx{0};
            auto worker_p2 = [&](int) {
                while (true) {
                    size_t idx = next_idx.fetch_add(1, std::memory_order_relaxed);
                    if (idx >= slices.size()) break;
                    scan_slice(slices[idx], [&](uint32_t mixed, uint8_t flank8, uint8_t sigma, uint64_t g_center) {
                        uint32_t b = 0, p32 = 0;
                        uint16_t r16 = 0;
                        pack_posting(bucket_bits, mixed, flank8, sigma, g_center, b, r16, p32);
                        uint32_t pos_idx = std::atomic_ref<uint32_t>(owned_buckets[b]).fetch_add(1u, std::memory_order_relaxed);
                        owned_rem16[pos_idx] = r16;
                        owned_pos32[pos_idx] = p32;
                    });
                }
            };
            run_parallel(T, worker_p2);
        }

        // Restore owned_buckets[0..n_buckets] by shifting right by 1 element! (Zero extra 128 MiB cursor buffer!)
        for (size_t b = n_buckets; b > 0; --b) {
            owned_buckets[b] = owned_buckets[b - 1];
        }
        owned_buckets[0] = 0u;

        // Pass 3: Parallel canonical intra-bucket sort (average 7 elements/bucket -> L1 insertion sort!)
        // Guarantees:
        //   (1) rem16 >> 3 sorted ascending for SIMD / fast scan
        //   (2) exact 1t == 16t determinism
        //   (3) exact contig-order & RC(ref) canonical ordering inside every bucket!
        {
            std::atomic<size_t> next_blk{0};
            const size_t BLK = 65536;
            struct Entry {
                uint16_t r16;
                uint32_t p32;
                uint32_t sort_hi; // rem_key
                uint32_t crank;   // canonical contig rank
                uint32_t sym_pos; // min(lpos, L - 1 - lpos)
                uint32_t lpos;
            };
            auto worker_sort = [&](int) {
                std::vector<Entry> tmp;
                tmp.reserve(256);
                while (true) {
                    size_t b0 = next_blk.fetch_add(BLK, std::memory_order_relaxed);
                    if (b0 >= n_buckets) break;
                    size_t b1 = std::min(n_buckets, b0 + BLK);
                    for (size_t b = b0; b < b1; ++b) {
                        uint32_t beg = owned_buckets[b];
                        uint32_t end = owned_buckets[b + 1];
                        uint32_t len = end - beg;
                        if (len <= 1) continue;
                        tmp.resize(len);
                        for (uint32_t k = 0; k < len; ++k) {
                            uint16_t r16 = owned_rem16[beg + k];
                            uint32_t p32 = owned_pos32[beg + k];
                            uint32_t crem = 0; uint8_t fl = 0, sig = 0; uint64_t gp = 0;
                            unpack_posting(bucket_bits, r16, p32, crem, fl, sig, gp);
                            uint32_t lp = 0;
                            uint32_t cid = global_to_contig(gp, lp);
                            uint32_t L = contigs[cid].length;
                            uint32_t sp = std::min(lp, L - 1 - lp);
                            tmp[k] = Entry{r16, p32, (crem << 8) | fl, contigs[cid].canon_rank, sp, lp};
                        }
                        std::sort(tmp.begin(), tmp.end(), [](const Entry& a, const Entry& b) {
                            if (a.sort_hi != b.sort_hi) return a.sort_hi < b.sort_hi;
                            if (a.crank != b.crank) return a.crank < b.crank;
                            if (a.sym_pos != b.sym_pos) return a.sym_pos < b.sym_pos;
                            return a.lpos < b.lpos;
                        });
                        for (uint32_t k = 0; k < len; ++k) {
                            owned_rem16[beg + k] = tmp[k].r16;
                            owned_pos32[beg + k] = tmp[k].p32;
                        }
                    }
                }
            };
            run_parallel(T, worker_sort);
        }

        buckets_ptr = owned_buckets.data();
        rem16_ptr = owned_rem16.data();
        pos32_ptr = owned_pos32.data();
        is_mmapped = false;
        return true;
    }

    // Save pointer-free cache-line-aligned mmap index (.sti) atomically via temp + rename
    bool save_sti(const std::string& path) const {
        std::string tmp_path = path + ".tmp." + std::to_string(::getpid());
        FILE* fp = std::fopen(tmp_path.c_str(), "wb");
        if (!fp) return false;

        auto write_exact = [&](const void* p, size_t n) -> bool {
            return n == 0 || std::fwrite(p, 1, n, fp) == n;
        };
        auto align64 = [&]() -> bool {
            long pos = std::ftell(fp);
            if (pos < 0) return false;
            size_t pad = (64 - (static_cast<size_t>(pos) & 63u)) & 63u;
            static const uint8_t zeros[64] = {0};
            return write_exact(zeros, pad);
        };

        uint64_t magic = MAGIC;
        uint32_t n_ctg = static_cast<uint32_t>(contigs.size());
        uint32_t n_amb = static_cast<uint32_t>(ambig_runs.size());
        uint64_t pac_sz = (total_bases + 3ULL) >> 2;
        if (!write_exact(&magic, 8) ||
            !write_exact(&total_bases, 8) ||
            !write_exact(&num_seeds, 8) ||
            !write_exact(&bucket_bits, 4) ||
            !write_exact(&n_ctg, 4) ||
            !write_exact(&n_amb, 4) ||
            !write_exact(&pac_sz, 8)) {
            std::fclose(fp); ::unlink(tmp_path.c_str()); return false;
        }
        for (const auto& c : contigs) {
            uint32_t nlen = static_cast<uint32_t>(c.name.size());
            if (!write_exact(&nlen, 4) || !write_exact(c.name.data(), nlen) ||
                !write_exact(&c.global_offset, 8) || !write_exact(&c.length, 4) ||
                !write_exact(&c.canon_hash, 8) || !write_exact(&c.canon_rank, 4)) {
                std::fclose(fp); ::unlink(tmp_path.c_str()); return false;
            }
        }
        if (!write_exact(ambig_runs.data(), ambig_runs.size() * sizeof(AmbigRun))) {
            std::fclose(fp); ::unlink(tmp_path.c_str()); return false;
        }
        uint64_t n_bmask = ambig_block64_mask.size();
        if (!write_exact(&n_bmask, 8) ||
            !write_exact(ambig_block64_mask.data(), n_bmask * sizeof(uint64_t))) {
            std::fclose(fp); ::unlink(tmp_path.c_str()); return false;
        }

        size_t n_buckets = (size_t(1) << bucket_bits) + 1;
        if (!align64() || !write_exact(pac_ptr, pac_sz) ||
            !align64() || !write_exact(buckets_ptr, n_buckets * sizeof(uint32_t)) ||
            !align64() || !write_exact(rem16_ptr, num_seeds * sizeof(uint16_t)) ||
            !align64() || !write_exact(pos32_ptr, num_seeds * sizeof(uint32_t))) {
            std::fclose(fp); ::unlink(tmp_path.c_str()); return false;
        }
        if (std::fclose(fp) != 0) { ::unlink(tmp_path.c_str()); return false; }
        if (std::rename(tmp_path.c_str(), path.c_str()) != 0) {
            ::unlink(tmp_path.c_str()); return false;
        }
        return true;
    }

    // Zero-copy mmap load of .sti index
    bool load_sti_mmap(const std::string& path) {
        int fd = ::open(path.c_str(), O_RDONLY);
        if (fd < 0) return false;
        struct stat st{};
        if (::fstat(fd, &st) != 0 || st.st_size < 44) { ::close(fd); return false; }
        mmap_len = static_cast<size_t>(st.st_size);
        mmap_addr = ::mmap(nullptr, mmap_len, PROT_READ, MAP_PRIVATE, fd, 0);
        ::close(fd);
        if (mmap_addr == MAP_FAILED) { mmap_addr = nullptr; return false; }
        ::madvise(mmap_addr, mmap_len, MADV_WILLNEED);

        const uint8_t* p = static_cast<const uint8_t*>(mmap_addr);
        size_t off = 0;
        auto read_bytes = [&](void* dst, size_t n) -> bool {
            if (off + n > mmap_len) return false;
            if (n > 0) std::memcpy(dst, p + off, n);
            off += n;
            return true;
        };
        auto skip_align64 = [&]() -> bool {
            off = (off + 63u) & ~size_t(63u);
            return off <= mmap_len;
        };

        uint64_t magic = 0, pac_sz = 0;
        uint32_t n_ctg = 0, n_amb = 0;
        if (!read_bytes(&magic, 8) || magic != MAGIC ||
            !read_bytes(&total_bases, 8) ||
            !read_bytes(&num_seeds, 8) ||
            !read_bytes(&bucket_bits, 4) || (bucket_bits != 17u && bucket_bits != 25u) ||
            !read_bytes(&n_ctg, 4) ||
            !read_bytes(&n_amb, 4) ||
            !read_bytes(&pac_sz, 8)) return false;

        contigs.resize(n_ctg);
        contig_ends.resize(n_ctg);
        for (uint32_t i = 0; i < n_ctg; ++i) {
            uint32_t nlen = 0;
            if (!read_bytes(&nlen, 4) || off + nlen > mmap_len) return false;
            contigs[i].name.assign(reinterpret_cast<const char*>(p + off), nlen);
            off += nlen;
            if (!read_bytes(&contigs[i].global_offset, 8) ||
                !read_bytes(&contigs[i].length, 4) ||
                !read_bytes(&contigs[i].canon_hash, 8) ||
                !read_bytes(&contigs[i].canon_rank, 4)) return false;
            contig_ends[i] = contigs[i].global_offset + contigs[i].length;
        }
        ambig_runs.resize(n_amb);
        if (!read_bytes(ambig_runs.data(), n_amb * sizeof(AmbigRun))) return false;
        uint64_t n_bmask = 0;
        if (!read_bytes(&n_bmask, 8)) return false;
        ambig_block64_mask.resize(n_bmask);
        if (!read_bytes(ambig_block64_mask.data(), n_bmask * sizeof(uint64_t))) return false;

        size_t n_buckets = (size_t(1) << bucket_bits) + 1;
        if (!skip_align64() || off + pac_sz > mmap_len) return false;
        pac_ptr = p + off; off += pac_sz;
        if (!skip_align64() || off + n_buckets * 4 > mmap_len) return false;
        buckets_ptr = reinterpret_cast<const uint32_t*>(p + off); off += n_buckets * 4;
        if (!skip_align64() || off + num_seeds * 2 > mmap_len) return false;
        rem16_ptr = reinterpret_cast<const uint16_t*>(p + off); off += num_seeds * 2;
        if (!skip_align64() || off + num_seeds * 4 > mmap_len) return false;
        pos32_ptr = reinterpret_cast<const uint32_t*>(p + off); off += num_seeds * 4;

        is_mmapped = true;
        return true;
    }

private:
    template <typename Fn>
    static void run_parallel(int T, Fn&& fn) {
        if (T <= 1) {
            fn(0);
            return;
        }
        using FnVal = std::remove_reference_t<Fn>;
        struct Ctx { FnVal* f; int tid; };
        std::vector<pthread_t> ths(T - 1);
        std::vector<Ctx> ctxs(T - 1);
        auto tramp = +[](void* arg) -> void* {
            auto* c = static_cast<Ctx*>(arg);
            (*c->f)(c->tid);
            return nullptr;
        };
        for (int t = 1; t < T; ++t) {
            ctxs[t - 1] = Ctx{&fn, t};
            pthread_create(&ths[t - 1], nullptr, tramp, &ctxs[t - 1]);
        }
        fn(0);
        for (int t = 1; t < T; ++t) pthread_join(ths[t - 1], nullptr);
    }
};

} // namespace stadia
