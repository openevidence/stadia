#pragma once
#include "aligner.hpp"
#include <memory>
#include <queue>

namespace stadia {


// Persistent Reusable Thread Pool (zero per-batch pthread_create/join overhead up to 128 cores!)
class WorkerPool {
public:
    explicit WorkerPool(int num_threads) : n_workers_(std::max(1, num_threads) - 1) {
        if (n_workers_ > 0) {
            pthread_mutex_init(&mu_, nullptr);
            pthread_cond_init(&cv_start_, nullptr);
            pthread_cond_init(&cv_done_, nullptr);
            ths_.resize(n_workers_);
            for (int t = 0; t < n_workers_; ++t) {
                pthread_create(&ths_[t], nullptr, &WorkerPool::thread_main, this);
            }
        }
    }
    ~WorkerPool() {
        if (n_workers_ > 0) {
            pthread_mutex_lock(&mu_);
            stop_ = true;
            ++epoch_;
            pthread_cond_broadcast(&cv_start_);
            pthread_mutex_unlock(&mu_);
            for (pthread_t th : ths_) pthread_join(th, nullptr);
            pthread_cond_destroy(&cv_done_);
            pthread_cond_destroy(&cv_start_);
            pthread_mutex_destroy(&mu_);
        }
    }

    template <typename Fn>
    void parallel_for(size_t n_items, Fn&& fn) {
        if (n_items == 0) return;
        if (n_workers_ == 0 || n_items == 1) {
            for (size_t i = 0; i < n_items; ++i) fn(i);
            return;
        }
        using FnVal = std::remove_reference_t<Fn>;
        FnVal* fp = &fn;
        next_idx_.store(0, std::memory_order_relaxed);
        n_items_ = n_items;
        task_fn_ = +[](void* ctx, size_t idx) { (*static_cast<FnVal*>(ctx))(idx); };
        task_ctx_ = fp;

        pthread_mutex_lock(&mu_);
        active_left_ = n_workers_;
        ++epoch_;
        pthread_cond_broadcast(&cv_start_);
        pthread_mutex_unlock(&mu_);

        // Main thread participates too!
        while (true) {
            size_t i = next_idx_.fetch_add(1, std::memory_order_relaxed);
            if (i >= n_items_) break;
            fn(i);
        }

        pthread_mutex_lock(&mu_);
        while (active_left_ > 0) {
            pthread_cond_wait(&cv_done_, &mu_);
        }
        pthread_mutex_unlock(&mu_);
    }

private:
    int n_workers_ = 0;
    std::vector<pthread_t> ths_;
    pthread_mutex_t mu_{};
    pthread_cond_t cv_start_{};
    pthread_cond_t cv_done_{};
    uint64_t epoch_ = 0;
    int active_left_ = 0;
    bool stop_ = false;
    std::atomic<size_t> next_idx_{0};
    size_t n_items_ = 0;
    void (*task_fn_)(void*, size_t) = nullptr;
    void* task_ctx_ = nullptr;

    static void* thread_main(void* arg) {
        auto* self = static_cast<WorkerPool*>(arg);
        uint64_t seen_epoch = 0;
        while (true) {
            pthread_mutex_lock(&self->mu_);
            while (self->epoch_ == seen_epoch) {
                pthread_cond_wait(&self->cv_start_, &self->mu_);
            }
            seen_epoch = self->epoch_;
            bool should_stop = self->stop_;
            pthread_mutex_unlock(&self->mu_);
            if (should_stop) break;

            while (true) {
                size_t i = self->next_idx_.fetch_add(1, std::memory_order_relaxed);
                if (i >= self->n_items_) break;
                self->task_fn_(self->task_ctx_, i);
            }

            pthread_mutex_lock(&self->mu_);
            if (--self->active_left_ == 0) {
                pthread_cond_signal(&self->cv_done_);
            }
            pthread_mutex_unlock(&self->mu_);
        }
        return nullptr;
    }
};

// High-speed zero-copy block reader supporting:
//   1. Plain FASTA / FASTQ (4 MiB ::read + memchr, zero zlib overhead -> >4 GB/s!)
//   2. Gzipped FASTA / FASTQ (.gz)
//   3. Native Unaligned BAM (uBAM / .bam) with verbatim binary aux tags (MM, ML, rq, ec, RG, ...)
//   4. stdin streaming ("-")
class FastxReader {
public:
    explicit FastxReader(const std::string& path, bool strip_mate_suffix = false)
        : path_(path), strip_mate_(strip_mate_suffix) {
        if (!stream_.open(path)) {
            set_error(stream_.error_msg());
            return;
        }
        if (stream_.eof()) {
            ok_ = true;
            eof_ = true;
            return;
        }
        buf_.resize(4 << 20);
        fill_buf();
        if (err_) return;

        if (ensure_bytes(4) && std::memcmp(buf_.data() + pos_, "BAM\1", 4) == 0) {
            is_ubam_ = true;
            if (!parse_ubam_header()) return;
        } else if (err_) {
            return;
        } else if (StrictStreamReader::has_suffix_ci(path, ".bam") && path != "-") {
            set_error("invalid or truncated BAM file '" + path + "' (missing BAM\1 magic)");
            return;
        }
        ok_ = true;
    }

    ~FastxReader() { stream_.close(); }

    bool ok() const noexcept { return ok_ && !err_; }
    bool has_error() const noexcept { return err_; }
    const std::string& error_msg() const noexcept { return err_msg_; }
    const std::vector<std::string>& ubam_rg_headers() const noexcept { return ubam_rg_lines_; }

    bool next(ReadRecord& rec) {
        if (!ok_ || err_ || eof_) return false;
        rec.raw_bam_aux.clear();
        if (is_ubam_) return next_ubam(rec);

        // Skip leading whitespace / blank lines
        int c = peek_byte();
        while (c >= 0 && c <= ' ') {
            ++pos_;
            c = peek_byte();
        }
        if (err_) return false;
        if (c < 0) return false;

        const bool is_fq = (c == '@');
        if (c != '@' && c != '>') {
            set_error("malformed FASTA/FASTQ record in '" + path_ + "' (expected '@' or '>')");
            return false;
        }
        ++pos_; // skip '@' or '>'

        // Read header line via fast memchr('\n')
        line_tmp_.clear();
        read_until_nl(line_tmp_);
        if (err_) return false;
        size_t p = 0;
        while (p < line_tmp_.size() && static_cast<unsigned char>(line_tmp_[p]) > ' ') ++p;
        rec.name.assign(line_tmp_.data(), p);
        if (rec.name.empty()) {
            set_error("malformed FASTA/FASTQ record in '" + path_ + "' (empty read name)");
            return false;
        }
        if (strip_mate_ && rec.name.size() > 2 && rec.name[rec.name.size() - 2] == '/' &&
            (rec.name.back() == '1' || rec.name.back() == '2')) {
            rec.name.resize(rec.name.size() - 2);
        }
        rec.seq.clear();
        rec.qual.clear();

        if (!is_fq) {
            while (true) {
                int pk = peek_byte();
                if (err_) return false;
                if (pk < 0 || pk == '>') break;
                read_seq_line(rec.seq);
                if (err_) return false;
            }
            rec.qual.assign(rec.seq.size(), 'I');
            rec.read_id = next_id_++;
            return true;
        } else {
            // FASTQ (supports both single-line fast-path and multi-line wrapped FASTQ!)
            while (true) {
                int pk = peek_byte();
                if (err_) return false;
                if (pk < 0 || pk == '+') break;
                read_seq_line(rec.seq);
                if (err_) return false;
            }
            if (peek_byte() != '+') {
                if (!err_) {
                    set_error("truncated FASTQ record '" + rec.name + "' (missing '+' separator line) in '" + path_ + "'");
                }
                return false;
            }
            bool saw_plus_nl = skip_until_nl();
            if (err_) return false;
            if (!saw_plus_nl) {
                set_error("truncated FASTQ record '" + rec.name + "' (EOF on '+' separator line) in '" + path_ + "'");
                return false;
            }
            while (rec.qual.size() < rec.seq.size()) {
                int pk = peek_byte();
                if (err_) return false;
                if (pk < 0) break;
                read_qual_line(rec.qual);
                if (err_) return false;
            }
            if (err_) return false;
            if (rec.qual.size() != rec.seq.size()) {
                set_error("truncated or malformed FASTQ record '" + rec.name + "' (QUAL length " +
                          std::to_string(rec.qual.size()) + " != SEQ length " +
                          std::to_string(rec.seq.size()) + ") in '" + path_ + "'");
                return false;
            }
            rec.read_id = next_id_++;
            return true;
        }
    }

private:
    std::string path_;
    bool strip_mate_ = false;
    bool ok_ = false;
    bool eof_ = false;
    bool err_ = false;
    std::string err_msg_;
    bool is_ubam_ = false;
    StrictStreamReader stream_;
    std::vector<char> buf_;
    size_t pos_ = 0;
    size_t len_ = 0;
    uint64_t next_id_ = 0;
    std::string line_tmp_;
    std::vector<std::string> ubam_rg_lines_;

    void set_error(const std::string& msg) {
        if (!err_) {
            err_ = true;
            err_msg_ = msg;
        }
    }

    void fill_buf() {
        if (pos_ < len_) {
            size_t rem = len_ - pos_;
            std::memmove(buf_.data(), buf_.data() + pos_, rem);
            len_ = rem;
            pos_ = 0;
        } else {
            pos_ = 0;
            len_ = 0;
        }
        if (err_ || eof_) return;
        while (len_ < buf_.size()) {
            ssize_t r = stream_.read_some(buf_.data() + len_, buf_.size() - len_);
            if (r < 0) {
                set_error(stream_.error_msg());
                eof_ = true;
                break;
            }
            if (r == 0) {
                if (len_ == 0) eof_ = true;
                break;
            }
            len_ += static_cast<size_t>(r);
            if (stream_.is_gz() || len_ >= 65536) break; // yield promptly on pipes!
        }
    }

    inline int peek_byte() {
        if (err_) return -1;
        if (pos_ >= len_) {
            fill_buf();
            if (err_ || len_ == 0) return -1;
        }
        return static_cast<unsigned char>(buf_[pos_]);
    }

    bool ensure_bytes(size_t need) {
        if (err_) return false;
        while (len_ - pos_ < need) {
            if (need > buf_.size()) buf_.resize(need + (1 << 20));
            size_t prev_avail = len_ - pos_;
            fill_buf();
            if (err_) return false;
            if (len_ - pos_ == prev_avail) return (len_ - pos_) >= need;
        }
        return true;
    }

    void read_until_nl(std::string& dst) {
        while (true) {
            if (pos_ >= len_) {
                fill_buf();
                if (err_ || len_ == 0) break;
            }
            const char* start = buf_.data() + pos_;
            size_t avail = len_ - pos_;
            const void* nl = std::memchr(start, '\n', avail);
            if (nl) {
                size_t n = static_cast<const char*>(nl) - start;
                size_t trim = (n > 0 && start[n - 1] == '\r') ? (n - 1) : n;
                dst.append(start, trim);
                pos_ += n + 1;
                return;
            } else {
                dst.append(start, avail);
                pos_ = len_;
            }
        }
        if (!dst.empty() && dst.back() == '\r') dst.pop_back();
    }

    bool skip_until_nl() {
        while (true) {
            if (pos_ >= len_) {
                fill_buf();
                if (err_ || len_ == 0) return false;
            }
            const char* start = buf_.data() + pos_;
            size_t avail = len_ - pos_;
            const void* nl = std::memchr(start, '\n', avail);
            if (nl) {
                pos_ += static_cast<size_t>(static_cast<const char*>(nl) - start) + 1;
                return true;
            }
            pos_ = len_;
        }
    }

    void read_seq_line(std::string& dst) {
        while (true) {
            if (pos_ >= len_) {
                fill_buf();
                if (err_ || len_ == 0) return;
            }
            const char* start = buf_.data() + pos_;
            size_t avail = len_ - pos_;
            const void* nl = std::memchr(start, '\n', avail);
            size_t span = nl ? static_cast<size_t>(static_cast<const char*>(nl) - start) : avail;
            size_t trim = (span > 0 && start[span - 1] == '\r') ? (span - 1) : span;
            bool has_ws = false;
            for (size_t k = 0; k < trim; ++k) {
                if (static_cast<unsigned char>(start[k]) <= 32u) { has_ws = true; break; }
            }
            if (!has_ws) {
                dst.append(start, trim);
            } else {
                for (size_t k = 0; k < trim; ++k) {
                    if (static_cast<unsigned char>(start[k]) > 32u) dst.push_back(start[k]);
                }
            }
            pos_ += nl ? (span + 1) : avail;
            if (nl) return;
        }
    }

    void read_qual_line(std::string& dst) { read_seq_line(dst); }

    bool parse_ubam_header() {
        static constexpr uint32_t MAX_HDR_TEXT = 256u << 20;
        static constexpr uint32_t MAX_REF_NAME = 4u << 20;
        if (!ensure_bytes(8)) {
            if (!err_) set_error("truncated BAM header in '" + path_ + "'");
            return false;
        }
        pos_ += 4; // skip "BAM\1"
        uint32_t l_text = 0;
        std::memcpy(&l_text, buf_.data() + pos_, 4);
        pos_ += 4;
        if (l_text > MAX_HDR_TEXT || !ensure_bytes(static_cast<size_t>(l_text) + 4u)) {
            if (!err_) set_error("truncated or corrupted BAM header text in '" + path_ + "'");
            return false;
        }
        std::string htxt(buf_.data() + pos_, l_text);
        pos_ += l_text;
        // Extract @RG lines from uBAM header
        size_t s = 0;
        while (s < htxt.size()) {
            size_t e = htxt.find('\n', s);
            if (e == std::string::npos) e = htxt.size();
            std::string_view ln(htxt.data() + s, e - s);
            if (!ln.empty() && ln.back() == '\r') ln.remove_suffix(1);
            if (ln.size() >= 4 && ln.substr(0, 4) == "@RG\t") {
                ubam_rg_lines_.emplace_back(ln);
            }
            s = e + 1;
        }
        uint32_t n_ref = 0;
        std::memcpy(&n_ref, buf_.data() + pos_, 4);
        pos_ += 4;
        for (uint32_t i = 0; i < n_ref; ++i) {
            if (!ensure_bytes(4)) {
                if (!err_) set_error("truncated BAM reference dictionary in '" + path_ + "'");
                return false;
            }
            uint32_t l_name = 0;
            std::memcpy(&l_name, buf_.data() + pos_, 4);
            pos_ += 4;
            if (l_name == 0 || l_name > MAX_REF_NAME || !ensure_bytes(static_cast<size_t>(l_name) + 4u)) {
                if (!err_) set_error("truncated or corrupted BAM reference entry in '" + path_ + "'");
                return false;
            }
            pos_ += l_name + 4;
        }
        return true;
    }

    static void filter_bam_aux(const uint8_t* src, size_t len, std::vector<uint8_t>& dst) {
        size_t p = 0;
        while (p + 3 <= len) {
            char t0 = static_cast<char>(src[p]), t1 = static_cast<char>(src[p + 1]);
            char vt = static_cast<char>(src[p + 2]);
            size_t tag_beg = p;
            p += 3;
            auto scalar_sz = [](char c) -> size_t {
                switch (c) {
                    case 'A': case 'c': case 'C': return 1;
                    case 's': case 'S': return 2;
                    case 'i': case 'I': case 'f': return 4;
                    default: return 0;
                }
            };
            size_t sz = scalar_sz(vt);
            if (sz > 0) {
                if (p + sz > len) break;
                p += sz;
            } else if (vt == 'Z' || vt == 'H') {
                const void* nul = std::memchr(src + p, 0, len - p);
                if (!nul) break;
                p = static_cast<size_t>(static_cast<const uint8_t*>(nul) - src) + 1;
            } else if (vt == 'B') {
                if (p + 5 > len) break;
                char sub = static_cast<char>(src[p]);
                uint32_t cnt = 0;
                std::memcpy(&cnt, src + p + 1, 4);
                p += 5;
                size_t esz = scalar_sz(sub);
                if (esz == 0 || p + cnt * esz > len) break;
                p += cnt * esz;
            } else {
                break;
            }
            // Strip only stale alignment-computed tags; keep MM, ML, rq, ec, RG, np, zm, bc, etc. verbatim!
            bool is_stale_aln = (t0 == 'N' && t1 == 'M') || (t0 == 'M' && t1 == 'D') ||
                                (t0 == 'A' && t1 == 'S') || (t0 == 'X' && t1 == 'S') ||
                                (t0 == 'S' && t1 == 'A') || (t0 == 'M' && t1 == 'C') ||
                                (t0 == 'M' && t1 == 'Q') || (t0 == 'C' && t1 == 'G');
            if (!is_stale_aln) {
                dst.insert(dst.end(), src + tag_beg, src + p);
            }
        }
    }

    bool next_ubam(ReadRecord& rec) {
        static constexpr uint32_t MAX_BAM_REC = 512u << 20;
        while (true) {
            if (!ensure_bytes(4)) {
                if (err_) return false;
                if (len_ - pos_ > 0) {
                    set_error("truncated BAM record header in '" + path_ + "' (" +
                              std::to_string(len_ - pos_) + " trailing bytes)");
                    return false;
                }
                if (stream_.is_bgzf() && !stream_.ended_with_bgzf_eof()) {
                    set_error("truncated BGZF BAM file '" + path_ + "' (missing 28-byte BGZF EOF marker)");
                    return false;
                }
                eof_ = true;
                return false;
            }
            uint32_t bsz = 0;
            std::memcpy(&bsz, buf_.data() + pos_, 4);
            pos_ += 4;
            if (bsz < 32 || bsz > MAX_BAM_REC || !ensure_bytes(bsz)) {
                if (!err_) {
                    set_error("truncated or corrupted BAM record in '" + path_ + "' (block_size=" +
                              std::to_string(bsz) + ")");
                }
                eof_ = true;
                return false;
            }
            const uint8_t* rp = reinterpret_cast<const uint8_t*>(buf_.data() + pos_);
            pos_ += bsz;

            uint32_t bin_mq_nl = 0, flag_nc = 0;
            int32_t l_seq = 0;
            std::memcpy(&bin_mq_nl, rp + 8, 4);
            std::memcpy(&flag_nc, rp + 12, 4);
            std::memcpy(&l_seq, rp + 16, 4);
            uint8_t l_rn = static_cast<uint8_t>(bin_mq_nl & 0xFFu);
            uint16_t flag = static_cast<uint16_t>((flag_nc >> 16) & 0xFFFFu);
            uint16_t n_cig = static_cast<uint16_t>(flag_nc & 0xFFFFu);
            if (l_rn == 0 || l_seq < 0) {
                set_error("corrupted BAM record fields in '" + path_ + "'");
                eof_ = true;
                return false;
            }
            size_t off = 32;
            size_t seq_bytes = static_cast<size_t>((static_cast<uint64_t>(l_seq) + 1ULL) / 2ULL);
            size_t need_rec = off + static_cast<size_t>(l_rn) + static_cast<size_t>(n_cig) * 4u +
                              seq_bytes + static_cast<size_t>(l_seq);
            if (need_rec > bsz) {
                set_error("corrupted BAM record bounds in '" + path_ + "'");
                eof_ = true;
                return false;
            }
            if (flag & 0x900u) continue; // skip secondary/supplementary if input was aligned BAM
            rec.name.assign(reinterpret_cast<const char*>(rp + off), l_rn > 0 ? (l_rn - 1) : 0);
            off += l_rn + static_cast<size_t>(n_cig) * 4;

            static constexpr char SEQ_DEC[16] = {'=', 'A', 'C', 'M', 'G', 'R', 'S', 'V', 'T', 'W', 'Y', 'H', 'K', 'D', 'B', 'N'};
            rec.seq.resize(static_cast<size_t>(l_seq));
            const uint8_t* sp = rp + off;
            for (int32_t i = 0; i < l_seq; ++i) {
                uint8_t nib = (i & 1) ? (sp[i >> 1] & 0xFu) : ((sp[i >> 1] >> 4) & 0xFu);
                rec.seq[static_cast<size_t>(i)] = SEQ_DEC[nib];
            }
            off += static_cast<size_t>((l_seq + 1) / 2);

            rec.qual.resize(static_cast<size_t>(l_seq));
            const uint8_t* qp = rp + off;
            for (int32_t i = 0; i < l_seq; ++i) {
                rec.qual[static_cast<size_t>(i)] = (qp[i] == 0xFFu) ? 'I' : static_cast<char>(std::min<int>(126, qp[i] + 33));
            }
            off += static_cast<size_t>(l_seq);

            // If input BAM record had reverse flag (0x10) AND wasn't unmapped (0x4), restore original read orientation!
            if ((flag & 0x10u) && !(flag & 0x4u)) {
                rec.seq = revcomp_ascii(rec.seq);
                std::reverse(rec.qual.begin(), rec.qual.end());
            }

            if (off < bsz) {
                filter_bam_aux(rp + off, bsz - off, rec.raw_bam_aux);
            }
            rec.read_id = next_id_++;
            return true;
        }
    }
};

// Exact RC-symmetric bounded center slice (<= 4,096 bp) for calibration so 64-Mb assemblies never copy/align twice!
inline std::string calib_center_slice(const std::string& seq) {
    static constexpr size_t MAX_CAL_BP = 4096;
    const size_t n = seq.size();
    if (n <= MAX_CAL_BP) return seq;
    const size_t len = MAX_CAL_BP - (n & 1u); // matches parity of n -> n - (off + len) == off -> exact RC symmetry!
    const size_t off = (n - len) / 2;
    return seq.substr(off, len);
}

// Build K=1024 sequence-canonical min-hash sketch over input stream(s)
inline bool build_minhash_sketch(const std::string& q1_path, const std::string& q2_path,
                                 size_t K, std::vector<SketchItem>& out_sketch) {
    out_sketch.clear();
    const bool is_pe = !q2_path.empty();
    FastxReader f1(q1_path, is_pe);
    if (!f1.ok()) {
        if (!f1.error_msg().empty()) std::fprintf(stderr, "Error: %s\n", f1.error_msg().c_str());
        return false;
    }
    std::unique_ptr<FastxReader> f2;
    if (is_pe) {
        f2 = std::make_unique<FastxReader>(q2_path, true);
        if (!f2->ok()) {
            if (!f2->error_msg().empty()) std::fprintf(stderr, "Error: %s\n", f2->error_msg().c_str());
            return false;
        }
    }

    auto cmp = [](const SketchItem& a, const SketchItem& b) {
        if (a.canon_key != b.canon_key) return a.canon_key < b.canon_key; // max-heap keeps smallest K!
        if (a.s1 != b.s1) return a.s1 < b.s1;
        return a.s2 < b.s2;
    };
    std::priority_queue<SketchItem, std::vector<SketchItem>, decltype(cmp)> heap(cmp);

    ReadRecord r1, r2;
    while (true) {
        bool ok1 = f1.next(r1);
        if (f1.has_error()) {
            std::fprintf(stderr, "Error: %s\n", f1.error_msg().c_str());
            return false;
        }
        if (is_pe) {
            bool ok2 = f2->next(r2);
            if (f2->has_error()) {
                std::fprintf(stderr, "Error: %s\n", f2->error_msg().c_str());
                return false;
            }
            if (ok1 != ok2) {
                std::fprintf(stderr, "Error: paired-end read count mismatch between '%s' and '%s'\n",
                             q1_path.c_str(), q2_path.c_str());
                return false;
            }
            if (!ok1) break;
            if (r1.name != r2.name) {
                std::fprintf(stderr, "Error: paired-end QNAME mismatch ('%s' vs '%s')\n",
                             r1.name.c_str(), r2.name.c_str());
                return false;
            }
            uint64_t h1 = canonical_ascii_hash(r1.seq);
            uint64_t h2 = canonical_ascii_hash(r2.seq);
            // Symmetric combination of {h1, h2} -> R1 <-> R2 swap invariant!
            uint64_t lo = std::min(h1, h2), hi = std::max(h1, h2);
            uint64_t key = mix64(lo ^ mix64(hi + 0x9E3779B97F4A7C15ULL));
            if (heap.size() < K || key < heap.top().canon_key) {
                // Canonicalize mate order inside SketchItem so R1<->R2 produces identical strings!
                std::string ca = calib_center_slice((h1 <= h2) ? r1.seq : r2.seq);
                std::string cb = calib_center_slice((h1 <= h2) ? r2.seq : r1.seq);
                heap.push(SketchItem{key, std::move(ca), std::move(cb)});
                if (heap.size() > K) heap.pop();
            }
        } else {
            if (!ok1) break;
            uint64_t key = canonical_ascii_hash(r1.seq);
            if (heap.size() < K || key < heap.top().canon_key) {
                heap.push(SketchItem{key, calib_center_slice(r1.seq), {}});
                if (heap.size() > K) heap.pop();
            }
        }
    }

    out_sketch.reserve(heap.size());
    while (!heap.empty()) {
        out_sketch.push_back(std::move(const_cast<SketchItem&>(heap.top())));
        heap.pop();
    }
    std::sort(out_sketch.begin(), out_sketch.end(), [](const SketchItem& a, const SketchItem& b) {
        if (a.canon_key != b.canon_key) return a.canon_key < b.canon_key;
        return a.s1 < b.s1;
    });
    return true;
}


// Format binary BAM aux bytes as SAM tab-separated tags (preserves MM/ML/rq/ec/RG in SAM output too!)
inline void append_raw_bam_aux_as_sam(const std::vector<uint8_t>& raw, const std::string& override_rg, std::string& buf) {
    const uint8_t* s = raw.data();
    const size_t n = raw.size();
    size_t p = 0;
    char tmp[64];
    while (p + 3 <= n) {
        char t0 = static_cast<char>(s[p]), t1 = static_cast<char>(s[p + 1]);
        char vt = static_cast<char>(s[p + 2]);
        p += 3;
        bool skip = (!override_rg.empty() && t0 == 'R' && t1 == 'G');
        auto emit_prefix = [&](char out_type) {
            if (!skip) {
                buf.push_back('\t'); buf.push_back(t0); buf.push_back(t1);
                buf.push_back(':'); buf.push_back(out_type); buf.push_back(':');
            }
        };
        if (vt == 'A' && p + 1 <= n) {
            emit_prefix('A');
            if (!skip) buf.push_back(static_cast<char>(s[p]));
            p += 1;
        } else if ((vt == 'c' || vt == 'C') && p + 1 <= n) {
            emit_prefix('i');
            int v = (vt == 'c') ? static_cast<int>(static_cast<int8_t>(s[p])) : static_cast<int>(s[p]);
            if (!skip) { int k = std::snprintf(tmp, sizeof(tmp), "%d", v); buf.append(tmp, static_cast<size_t>(k)); }
            p += 1;
        } else if ((vt == 's' || vt == 'S') && p + 2 <= n) {
            emit_prefix('i');
            int16_t sv; uint16_t uv;
            std::memcpy(&sv, s + p, 2); std::memcpy(&uv, s + p, 2);
            int v = (vt == 's') ? static_cast<int>(sv) : static_cast<int>(uv);
            if (!skip) { int k = std::snprintf(tmp, sizeof(tmp), "%d", v); buf.append(tmp, static_cast<size_t>(k)); }
            p += 2;
        } else if ((vt == 'i' || vt == 'I') && p + 4 <= n) {
            emit_prefix('i');
            int32_t iv; uint32_t uv;
            std::memcpy(&iv, s + p, 4); std::memcpy(&uv, s + p, 4);
            if (!skip) {
                int k = (vt == 'i') ? std::snprintf(tmp, sizeof(tmp), "%d", iv)
                                    : std::snprintf(tmp, sizeof(tmp), "%u", uv);
                buf.append(tmp, static_cast<size_t>(k));
            }
            p += 4;
        } else if (vt == 'f' && p + 4 <= n) {
            emit_prefix('f');
            float fv; std::memcpy(&fv, s + p, 4);
            if (!skip) { int k = std::snprintf(tmp, sizeof(tmp), "%g", static_cast<double>(fv)); buf.append(tmp, static_cast<size_t>(k)); }
            p += 4;
        } else if (vt == 'Z' || vt == 'H') {
            emit_prefix(vt);
            size_t b = p;
            while (p < n && s[p] != 0) ++p;
            if (!skip) buf.append(reinterpret_cast<const char*>(s + b), p - b);
            if (p < n) ++p;
        } else if (vt == 'B' && p + 5 <= n) {
            char sub = static_cast<char>(s[p]);
            uint32_t cnt = 0; std::memcpy(&cnt, s + p + 1, 4);
            p += 5;
            size_t esz = (sub == 'c' || sub == 'C') ? 1 : ((sub == 's' || sub == 'S') ? 2 : 4);
            if (p + cnt * esz > n) break;
            emit_prefix('B');
            if (!skip) buf.push_back(sub);
            for (uint32_t j = 0; j < cnt; ++j) {
                if (!skip) {
                    buf.push_back(',');
                    int k = 0;
                    if (sub == 'c') k = std::snprintf(tmp, sizeof(tmp), "%d", static_cast<int>(static_cast<int8_t>(s[p])));
                    else if (sub == 'C') k = std::snprintf(tmp, sizeof(tmp), "%u", static_cast<unsigned>(s[p]));
                    else if (sub == 's') { int16_t v; std::memcpy(&v, s + p, 2); k = std::snprintf(tmp, sizeof(tmp), "%d", v); }
                    else if (sub == 'S') { uint16_t v; std::memcpy(&v, s + p, 2); k = std::snprintf(tmp, sizeof(tmp), "%u", v); }
                    else if (sub == 'i') { int32_t v; std::memcpy(&v, s + p, 4); k = std::snprintf(tmp, sizeof(tmp), "%d", v); }
                    else if (sub == 'I') { uint32_t v; std::memcpy(&v, s + p, 4); k = std::snprintf(tmp, sizeof(tmp), "%u", v); }
                    else if (sub == 'f') { float v; std::memcpy(&v, s + p, 4); k = std::snprintf(tmp, sizeof(tmp), "%g", static_cast<double>(v)); }
                    buf.append(tmp, static_cast<size_t>(k));
                }
                p += esz;
            }
        } else {
            break;
        }
    }
}

// Format SAM line into text buffer
inline void append_sam_record(const StadiaIndex& idx, const OutRecord& r, std::string& buf) {
    char tmp[128];
    const char* rname = (r.cid >= 0) ? idx.contigs[r.cid].name.c_str() : "*";
    int32_t pos1 = (r.cid >= 0 && r.pos >= 0) ? (r.pos + 1) : 0;
    std::string cig_str = (r.cid >= 0 && !r.cigar.empty()) ? cigar_to_string(r.cigar) : "*";
    const char* rnext = "*";
    if (r.next_cid >= 0) {
        rnext = (r.next_cid == r.cid) ? "=" : idx.contigs[r.next_cid].name.c_str();
    }
    int32_t pnext1 = (r.next_cid >= 0 && r.next_pos >= 0) ? (r.next_pos + 1) : 0;

    buf += r.qname; buf.push_back('\t');
    int n = std::snprintf(tmp, sizeof(tmp), "%u\t", static_cast<unsigned>(r.flag));
    buf.append(tmp, static_cast<size_t>(n));
    buf += rname; buf.push_back('\t');
    n = std::snprintf(tmp, sizeof(tmp), "%d\t%u\t", pos1, static_cast<unsigned>(r.mapq));
    buf.append(tmp, static_cast<size_t>(n));
    buf += cig_str; buf.push_back('\t');
    buf += rnext; buf.push_back('\t');
    n = std::snprintf(tmp, sizeof(tmp), "%d\t%d\t", pnext1, r.tlen);
    buf.append(tmp, static_cast<size_t>(n));
    buf += r.seq.empty() ? "*" : r.seq; buf.push_back('\t');
    buf += r.qual.empty() ? "*" : r.qual;

    if (r.cid >= 0 && !(r.flag & 0x4u)) {
        n = std::snprintf(tmp, sizeof(tmp), "\tNM:i:%d\tMD:Z:", r.nm);
        buf.append(tmp, static_cast<size_t>(n));
        buf += r.md_tag;
        n = std::snprintf(tmp, sizeof(tmp), "\tAS:i:%d\tXS:i:%d", r.as_score, r.xs_score);
        buf.append(tmp, static_cast<size_t>(n));
        if (!r.mc_tag.empty()) {
            buf += "\tMC:Z:" + r.mc_tag;
            n = std::snprintf(tmp, sizeof(tmp), "\tMQ:i:%d", r.mq_mate);
            buf.append(tmp, static_cast<size_t>(n));
        }
        if (!r.sa_tag.empty()) {
            buf += "\tSA:Z:" + r.sa_tag;
        }
    }
    if (!r.rg_id.empty()) {
        buf += "\tRG:Z:" + r.rg_id;
    }
    if (!r.raw_bam_aux.empty()) {
        append_raw_bam_aux_as_sam(r.raw_bam_aux, r.rg_id, buf);
    }
    buf.push_back('\n');
}

// Format PAF line into text buffer
inline void append_paf_record(const StadiaIndex& idx, const OutRecord& r, std::string& buf) {
    if (r.cid < 0 || (r.flag & 0x4u)) return;
    uint32_t lead_h = (!r.cigar.empty() && cigar_op(r.cigar.front()) == CIG_H) ? cigar_len(r.cigar.front()) : 0u;
    uint32_t trail_h = (r.cigar.size() > 1 && cigar_op(r.cigar.back()) == CIG_H) ? cigar_len(r.cigar.back()) : 0u;
    uint32_t qlen = static_cast<uint32_t>(r.seq.size()) + lead_h + trail_h;
    uint8_t strand = (r.flag & 0x10u) ? 1u : 0u;
    uint32_t qbeg = 0, qend = qlen;
    compute_query_cov(r.cigar, qlen, strand, qbeg, qend);
    uint32_t aln_blen = cigar_ref_span(r.cigar);
    uint32_t matches = (aln_blen > static_cast<uint32_t>(r.nm)) ? (aln_blen - static_cast<uint32_t>(r.nm)) : 0u;
    char tmp[256];
    int n = std::snprintf(tmp, sizeof(tmp), "\t%u\t%u\t%u\t%c\t",
                          qlen, qbeg, qend, strand ? '-' : '+');
    buf += r.qname;
    buf.append(tmp, static_cast<size_t>(n));
    buf += idx.contigs[r.cid].name;
    n = std::snprintf(tmp, sizeof(tmp), "\t%u\t%d\t%d\t%u\t%u\t%u\tNM:i:%d\tAS:i:%d\tcg:Z:",
                      idx.contigs[r.cid].length, r.pos, r.end_pos, matches, aln_blen,
                      static_cast<unsigned>(r.mapq), r.nm, r.as_score);
    buf.append(tmp, static_cast<size_t>(n));
    buf += cigar_to_string(r.cigar);
    buf.push_back('\n');
}

// Standard SAMv1 reg2bin([beg, end)) for BAM & BAI
inline uint16_t bam_reg2bin(int32_t beg, int32_t end) noexcept {
    if (beg < 0) return 4680u;
    if (end <= beg) end = beg + 1;
    --end;
    if ((beg >> 14) == (end >> 14)) return static_cast<uint16_t>(((1 << 15) - 1) / 7 + (beg >> 14));
    if ((beg >> 17) == (end >> 17)) return static_cast<uint16_t>(((1 << 12) - 1) / 7 + (beg >> 17));
    if ((beg >> 20) == (end >> 20)) return static_cast<uint16_t>(((1 << 9)  - 1) / 7 + (beg >> 20));
    if ((beg >> 23) == (end >> 23)) return static_cast<uint16_t>(((1 << 6)  - 1) / 7 + (beg >> 23));
    if ((beg >> 26) == (end >> 26)) return static_cast<uint16_t>(((1 << 3)  - 1) / 7 + (beg >> 26));
    return 0u;
}

// Encode binary BAM record (starting with 4-byte block_size LE)
inline void encode_bam_record(const OutRecord& r, std::vector<uint8_t>& out) {
    out.clear();
    const bool mapped = (r.cid >= 0 && !(r.flag & 0x4u));
    const int32_t refID = mapped ? r.cid : -1;
    const int32_t pos = mapped ? r.pos : -1;
    const uint8_t l_read_name = static_cast<uint8_t>(std::min<size_t>(254, r.qname.size()) + 1);
    const uint16_t bin = mapped ? bam_reg2bin(r.pos, r.end_pos) : 4680u;

    const bool use_cg_tag = mapped && (r.cigar.size() > 65535);
    const uint16_t n_cigar_op = mapped ? (use_cg_tag ? 2u : static_cast<uint16_t>(r.cigar.size())) : 0u;
    const int32_t l_seq = static_cast<int32_t>(r.seq.size());

    auto push_u8 = [&](uint8_t v) { out.push_back(v); };
    auto push_u16 = [&](uint16_t v) {
        out.push_back(static_cast<uint8_t>(v & 0xFFu));
        out.push_back(static_cast<uint8_t>((v >> 8) & 0xFFu));
    };
    auto push_i32 = [&](int32_t v) {
        uint32_t u = static_cast<uint32_t>(v);
        out.push_back(static_cast<uint8_t>(u & 0xFFu));
        out.push_back(static_cast<uint8_t>((u >> 8) & 0xFFu));
        out.push_back(static_cast<uint8_t>((u >> 16) & 0xFFu));
        out.push_back(static_cast<uint8_t>((u >> 24) & 0xFFu));
    };

    push_i32(0); // placeholder for block_size
    push_i32(refID);
    push_i32(pos);
    push_u8(l_read_name);
    push_u8(r.mapq);
    push_u16(bin);
    push_u16(n_cigar_op);
    push_u16(r.flag);
    push_i32(l_seq);
    push_i32(r.next_cid);
    push_i32(r.next_pos);
    push_i32(r.tlen);

    // read_name + NUL
    out.insert(out.end(), r.qname.begin(), r.qname.begin() + (l_read_name - 1));
    push_u8(0);

    // CIGAR
    if (mapped) {
        if (!use_cg_tag) {
            for (uint32_t c : r.cigar) push_i32(static_cast<int32_t>(c));
        } else {
            // SAMv1 §4.2.2 mandatory 2-op placeholder kSmN (real CIGAR incl. any H ops lives in CG:B:I)
            uint32_t rspan = (r.end_pos > r.pos) ? static_cast<uint32_t>(r.end_pos - r.pos) : 1u;
            push_i32(static_cast<int32_t>(make_cigar_op(static_cast<uint32_t>(l_seq), CIG_S)));
            push_i32(static_cast<int32_t>(make_cigar_op(rspan, CIG_N)));
        }
    }

    // 4-bit packed seq
    const size_t seq_bytes = static_cast<size_t>((l_seq + 1) / 2);
    const uint8_t* sp = reinterpret_cast<const uint8_t*>(r.seq.data());
    for (size_t i = 0; i < seq_bytes; ++i) {
        uint8_t hi = BAM_SEQ_LUT[sp[2 * i]];
        uint8_t lo = (2 * i + 1 < static_cast<size_t>(l_seq)) ? BAM_SEQ_LUT[sp[2 * i + 1]] : 0u;
        push_u8(static_cast<uint8_t>((hi << 4) | lo));
    }

    // Phred qual (ASCII - 33)
    for (int32_t i = 0; i < l_seq; ++i) {
        uint8_t q = (i < static_cast<int32_t>(r.qual.size()) && r.qual[i] >= 33)
                        ? static_cast<uint8_t>(r.qual[i] - 33)
                        : 40u;
        push_u8(q);
    }

    auto push_tag_i32 = [&](char c0, char c1, int32_t val) {
        push_u8(static_cast<uint8_t>(c0)); push_u8(static_cast<uint8_t>(c1)); push_u8('i'); push_i32(val);
    };
    auto push_tag_str = [&](char c0, char c1, const std::string& val) {
        push_u8(static_cast<uint8_t>(c0)); push_u8(static_cast<uint8_t>(c1)); push_u8('Z');
        out.insert(out.end(), val.begin(), val.end()); push_u8(0);
    };
    if (mapped) {
        push_tag_i32('N', 'M', r.nm);
        if (!r.md_tag.empty()) push_tag_str('M', 'D', r.md_tag);
        push_tag_i32('A', 'S', r.as_score);
        push_tag_i32('X', 'S', r.xs_score);
        if (!r.mc_tag.empty()) {
            push_tag_str('M', 'C', r.mc_tag);
            push_tag_i32('M', 'Q', r.mq_mate);
        }
        if (!r.sa_tag.empty()) push_tag_str('S', 'A', r.sa_tag);
        if (use_cg_tag) {
            push_u8('C'); push_u8('G'); push_u8('B'); push_u8('I');
            push_i32(static_cast<int32_t>(r.cigar.size()));
            for (uint32_t c : r.cigar) push_i32(static_cast<int32_t>(c));
        }
    }
    if (!r.rg_id.empty()) push_tag_str('R', 'G', r.rg_id);
    if (!r.raw_bam_aux.empty()) {
        if (r.rg_id.empty()) {
            out.insert(out.end(), r.raw_bam_aux.begin(), r.raw_bam_aux.end());
        } else {
            // Skip input RG tag so CLI -R overrides cleanly without duplicate RG!
            const uint8_t* s = r.raw_bam_aux.data();
            size_t n = r.raw_bam_aux.size(), p = 0;
            while (p + 3 <= n) {
                size_t b = p;
                bool is_rg = (s[p] == 'R' && s[p + 1] == 'G');
                char vt = static_cast<char>(s[p + 2]);
                p += 3;
                if (vt == 'A' || vt == 'c' || vt == 'C') p += 1;
                else if (vt == 's' || vt == 'S') p += 2;
                else if (vt == 'i' || vt == 'I' || vt == 'f') p += 4;
                else if (vt == 'Z' || vt == 'H') {
                    while (p < n && s[p] != 0) ++p;
                    if (p < n) ++p;
                } else if (vt == 'B' && p + 5 <= n) {
                    char sub = static_cast<char>(s[p]);
                    uint32_t cnt = 0; std::memcpy(&cnt, s + p + 1, 4); p += 5;
                    size_t esz = (sub == 'c' || sub == 'C') ? 1 : ((sub == 's' || sub == 'S') ? 2 : 4);
                    p += cnt * esz;
                } else break;
                if (!is_rg && p <= n) out.insert(out.end(), s + b, s + p);
            }
        }
    }

    // Patch block_size (everything after the first 4 bytes)
    uint32_t bsz = static_cast<uint32_t>(out.size() - 4);
    out[0] = static_cast<uint8_t>(bsz & 0xFFu);
    out[1] = static_cast<uint8_t>((bsz >> 8) & 0xFFu);
    out[2] = static_cast<uint8_t>((bsz >> 16) & 0xFFu);
    out[3] = static_cast<uint8_t>((bsz >> 24) & 0xFFu);
}


// Compress <= 65000 uncompressed bytes into a single valid RFC1952 BGZF block
inline void compress_bgzf_block(const uint8_t* src, uint32_t len, std::vector<uint8_t>& dst, int level = 5) {
    assert(len <= 65280u);
    dst.resize(18 + len + 128 + 8);
    z_stream zs{};
    deflateInit2(&zs, level, Z_DEFLATED, -15, 8, Z_DEFAULT_STRATEGY);
    zs.next_in = const_cast<Bytef*>(src);
    zs.avail_in = len;
    zs.next_out = dst.data() + 18;
    zs.avail_out = static_cast<uInt>(dst.size() - 26);
    int ret = deflate(&zs, Z_FINISH);
    if (ret != Z_STREAM_END) {
        // Fallback store uncompressed deflate block if incompressible chunk approached 64K
        deflateEnd(&zs);
        z_stream zs0{};
        deflateInit2(&zs0, 0, Z_DEFLATED, -15, 8, Z_DEFAULT_STRATEGY);
        dst.resize(18 + len + 64 + 8);
        zs0.next_in = const_cast<Bytef*>(src);
        zs0.avail_in = len;
        zs0.next_out = dst.data() + 18;
        zs0.avail_out = static_cast<uInt>(dst.size() - 26);
        deflate(&zs0, Z_FINISH);
        uint32_t csize = static_cast<uint32_t>(zs0.total_out);
        deflateEnd(&zs0);
        dst.resize(18 + csize + 8);
    } else {
        uint32_t csize = static_cast<uint32_t>(zs.total_out);
        deflateEnd(&zs);
        dst.resize(18 + csize + 8);
    }

    const uint16_t bsize = static_cast<uint16_t>(dst.size() - 1);
    static const uint8_t hdr[16] = {
        0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02, 0x00
    };
    std::memcpy(dst.data(), hdr, 16);
    dst[16] = static_cast<uint8_t>(bsize & 0xFFu);
    dst[17] = static_cast<uint8_t>((bsize >> 8) & 0xFFu);

    uint32_t crc = static_cast<uint32_t>(crc32(0L, src, len));
    size_t tr = dst.size() - 8;
    dst[tr + 0] = static_cast<uint8_t>(crc & 0xFFu);
    dst[tr + 1] = static_cast<uint8_t>((crc >> 8) & 0xFFu);
    dst[tr + 2] = static_cast<uint8_t>((crc >> 16) & 0xFFu);
    dst[tr + 3] = static_cast<uint8_t>((crc >> 24) & 0xFFu);
    dst[tr + 4] = static_cast<uint8_t>(len & 0xFFu);
    dst[tr + 5] = static_cast<uint8_t>((len >> 8) & 0xFFu);
    dst[tr + 6] = static_cast<uint8_t>((len >> 16) & 0xFFu);
    dst[tr + 7] = static_cast<uint8_t>((len >> 24) & 0xFFu);
}

// On-the-fly SAMv1 BAI (.bam.bai) index builder
class BaiIndexBuilder {
public:
    struct Chunk { uint64_t beg, end; };
    struct RefIdx {
        std::vector<std::pair<uint32_t, std::vector<Chunk>>> bins;
        std::vector<uint64_t> ioffset;
        uint64_t ref_beg = UINT64_MAX;
        uint64_t ref_end = 0;
        uint64_t n_mapped = 0;
        uint64_t n_unmapped = 0;
    };

    explicit BaiIndexBuilder(size_t n_ref) : refs_(n_ref), bin_slot_(37450, -1) {}

    void add_record(int32_t cid, int32_t pos, int32_t end_pos, uint16_t flag,
                    uint64_t v_beg, uint64_t v_end) {
        const bool unmapped = (flag & 0x4u) != 0;
        if (cid < 0 || static_cast<size_t>(cid) >= refs_.size()) {
            if (unmapped) ++n_no_coor_;
            return;
        }
        auto& rf = refs_[cid];
        if (unmapped) {
            ++rf.n_unmapped;
            return;
        }
        if (cid != active_cid_) {
            for (uint32_t b : touched_bins_) bin_slot_[b] = -1;
            touched_bins_.clear();
            active_cid_ = cid;
            // Re-populate bin_slot_ if returning to a previously seen contig (defensive)
            for (size_t i = 0; i < rf.bins.size(); ++i) {
                uint32_t b = rf.bins[i].first;
                if (b < 37450u) { bin_slot_[b] = static_cast<int32_t>(i); touched_bins_.push_back(b); }
            }
        }
        ++rf.n_mapped;
        rf.ref_beg = std::min(rf.ref_beg, v_beg);
        rf.ref_end = std::max(rf.ref_end, v_end);

        int32_t ep = std::max(pos + 1, end_pos);
        uint32_t bin = bam_reg2bin(pos, ep);
        if (bin >= 37450u) bin = 0u;
        // O(1) bin lookup (zero linear scan on 30x WGS!)
        int32_t slot = bin_slot_[bin];
        std::vector<Chunk>* vec = nullptr;
        if (slot >= 0) {
            vec = &rf.bins[static_cast<size_t>(slot)].second;
        } else {
            bin_slot_[bin] = static_cast<int32_t>(rf.bins.size());
            touched_bins_.push_back(bin);
            rf.bins.emplace_back(bin, std::vector<Chunk>{});
            vec = &rf.bins.back().second;
        }
        if (!vec->empty() && (v_beg <= vec->back().end || (v_beg >> 16) == (vec->back().end >> 16))) {
            vec->back().end = std::max(vec->back().end, v_end);
        } else {
            vec->push_back(Chunk{v_beg, v_end});
        }

        uint32_t w0 = static_cast<uint32_t>(pos) >> 14;
        uint32_t w1 = static_cast<uint32_t>(ep - 1) >> 14;
        if (rf.ioffset.size() <= w1) rf.ioffset.resize(w1 + 1, 0ULL);
        for (uint32_t w = w0; w <= w1; ++w) {
            if (rf.ioffset[w] == 0ULL) rf.ioffset[w] = v_beg;
        }
    }

    bool write_bai(const std::string& bai_path) {
        std::string tmp = bai_path + ".tmp." + std::to_string(::getpid());
        FILE* fp = std::fopen(tmp.c_str(), "wb");
        if (!fp) return false;
        auto wr = [&](const void* p, size_t n) { return n == 0 || std::fwrite(p, 1, n, fp) == n; };
        auto wr_i32 = [&](int32_t v) { return wr(&v, 4); };
        auto wr_u32 = [&](uint32_t v) { return wr(&v, 4); };
        auto wr_u64 = [&](uint64_t v) { return wr(&v, 8); };

        if (!wr("BAI\1", 4) || !wr_i32(static_cast<int32_t>(refs_.size()))) {
            std::fclose(fp); ::unlink(tmp.c_str()); return false;
        }
        for (auto& rf : refs_) {
            std::sort(rf.bins.begin(), rf.bins.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
            bool has_meta = (rf.n_mapped > 0 || rf.n_unmapped > 0);
            int32_t n_bin = static_cast<int32_t>(rf.bins.size()) + (has_meta ? 1 : 0);
            if (!wr_i32(n_bin)) { std::fclose(fp); ::unlink(tmp.c_str()); return false; }
            for (const auto& [b, chs] : rf.bins) {
                if (!wr_u32(b) || !wr_i32(static_cast<int32_t>(chs.size()))) {
                    std::fclose(fp); ::unlink(tmp.c_str()); return false;
                }
                for (const auto& c : chs) {
                    if (!wr_u64(c.beg) || !wr_u64(c.end)) { std::fclose(fp); ::unlink(tmp.c_str()); return false; }
                }
            }
            if (has_meta) {
                uint64_t rbeg = (rf.ref_beg == UINT64_MAX) ? 0ULL : rf.ref_beg;
                if (!wr_u32(37450u) || !wr_i32(2) ||
                    !wr_u64(rbeg) || !wr_u64(rf.ref_end) ||
                    !wr_u64(rf.n_mapped) || !wr_u64(rf.n_unmapped)) {
                    std::fclose(fp); ::unlink(tmp.c_str()); return false;
                }
            }
            // Forward-fill linear index slots (exact HTSlib convention)
            for (size_t i = 1; i < rf.ioffset.size(); ++i) {
                if (rf.ioffset[i] == 0ULL) rf.ioffset[i] = rf.ioffset[i - 1];
            }
            if (!wr_i32(static_cast<int32_t>(rf.ioffset.size()))) {
                std::fclose(fp); ::unlink(tmp.c_str()); return false;
            }
            for (uint64_t v : rf.ioffset) {
                if (!wr_u64(v)) { std::fclose(fp); ::unlink(tmp.c_str()); return false; }
            }
        }
        if (!wr_u64(n_no_coor_) || std::fclose(fp) != 0) { ::unlink(tmp.c_str()); return false; }
        return std::rename(tmp.c_str(), bai_path.c_str()) == 0;
    }

private:
    std::vector<RefIdx> refs_;
    uint64_t n_no_coor_ = 0;
    int32_t active_cid_ = -1;
    std::vector<int32_t> bin_slot_;
    std::vector<uint32_t> touched_bins_;
};

// Parallel BGZF Buffered Writer with exact virtual-offset tracking for on-the-fly BAI!
class ParallelBgzfBamWriter {
public:
    ParallelBgzfBamWriter(FILE* fp, size_t n_ref, int threads)
        : fp_(fp), bai_(n_ref), threads_(std::max(1, threads)) {
        cur_uncomp_.reserve(65536);
    }

    bool write_bam_header(const StadiaIndex& idx, const std::string& rg_line = "") {
        std::string sam_hdr = "@HD\tVN:1.6\tSO:coordinate\n";
        char lbuf[64];
        for (const auto& c : idx.contigs) {
            sam_hdr += "@SQ\tSN:" + c.name + "\tLN:";
            int n = std::snprintf(lbuf, sizeof(lbuf), "%u\n", c.length);
            sam_hdr.append(lbuf, static_cast<size_t>(n));
        }
        if (!rg_line.empty()) sam_hdr += rg_line + "\n";
        sam_hdr += "@PG\tID:stadia\tPN:stadia\tVN:0.1.1\n";

        std::vector<uint8_t> hbytes;
        auto push_i32 = [&](int32_t v) {
            uint32_t u = static_cast<uint32_t>(v);
            hbytes.push_back(static_cast<uint8_t>(u & 0xFFu));
            hbytes.push_back(static_cast<uint8_t>((u >> 8) & 0xFFu));
            hbytes.push_back(static_cast<uint8_t>((u >> 16) & 0xFFu));
            hbytes.push_back(static_cast<uint8_t>((u >> 24) & 0xFFu));
        };
        hbytes.insert(hbytes.end(), {'B', 'A', 'M', '\1'});
        push_i32(static_cast<int32_t>(sam_hdr.size()));
        hbytes.insert(hbytes.end(), sam_hdr.begin(), sam_hdr.end());
        push_i32(static_cast<int32_t>(idx.contigs.size()));
        for (const auto& c : idx.contigs) {
            push_i32(static_cast<int32_t>(c.name.size() + 1));
            hbytes.insert(hbytes.end(), c.name.begin(), c.name.end());
            hbytes.push_back(0);
            push_i32(static_cast<int32_t>(c.length));
        }

        // Write header into its own clean BGZF block(s) so record 0 starts cleanly at uoff=0!
        size_t p = 0;
        while (p < hbytes.size()) {
            uint32_t chunk = static_cast<uint32_t>(std::min<size_t>(64000, hbytes.size() - p));
            std::vector<uint8_t> comp;
            compress_bgzf_block(hbytes.data() + p, chunk, comp);
            if (std::fwrite(comp.data(), 1, comp.size(), fp_) != comp.size()) return false;
            file_off_ += comp.size();
            p += chunk;
        }
        return true;
    }

    bool add_sorted_record(const uint8_t* bam_rec, uint32_t rec_len,
                           int32_t cid, int32_t pos, int32_t end_pos, uint16_t flag) {
        // Thread-count-independent BGZF block boundary & flush cadence -> 100% bit-exact 1t == 16t == 60t == 128t BAM & BAI!
        static constexpr size_t FLUSH_BLOCKS = 256;
        if (!cur_uncomp_.empty() && cur_uncomp_.size() + rec_len > 64000) {
            if (!queue_current_block()) return false;
            if (pending_blocks_.size() >= FLUSH_BLOCKS) {
                if (!flush_pending(true)) return false;
            }
        }
        RecMeta rm{cid, pos, end_pos, flag,
                   pending_blocks_.size(), static_cast<uint32_t>(cur_uncomp_.size()),
                   0, 0};
        size_t rem = rec_len;
        size_t roff = 0;
        while (rem > 0) {
            size_t room = 64000 - cur_uncomp_.size();
            size_t take = std::min(rem, room);
            cur_uncomp_.insert(cur_uncomp_.end(), bam_rec + roff, bam_rec + roff + take);
            roff += take;
            rem -= take;
            if (rem > 0) {
                if (!queue_current_block()) return false;
            }
        }
        rm.end_blk_idx = pending_blocks_.size();
        rm.end_uoff = static_cast<uint32_t>(cur_uncomp_.size());
        pending_recs_.push_back(rm);
        return true;
    }

    bool finish(const std::string& bai_path) {
        if (!cur_uncomp_.empty()) {
            if (!queue_current_block()) return false;
        }
        if (!flush_pending(true)) return false;
        static const uint8_t eof_blk[28] = {
            0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0x00, 0x42, 0x43,
            0x02, 0x00, 0x1b, 0x00, 0x03, 0x00, 0, 0, 0, 0, 0, 0, 0, 0
        };
        if (std::fwrite(eof_blk, 1, 28, fp_) != 28) return false;
        file_off_ += 28;
        return bai_.write_bai(bai_path);
    }

private:
    struct RecMeta {
        int32_t cid, pos, end_pos;
        uint16_t flag;
        size_t beg_blk_idx;
        uint32_t beg_uoff;
        size_t end_blk_idx;
        uint32_t end_uoff;
    };

    FILE* fp_;
    BaiIndexBuilder bai_;
    int threads_;
    uint64_t file_off_ = 0;
    std::vector<uint8_t> cur_uncomp_;
    std::vector<std::vector<uint8_t>> pending_blocks_;
    std::vector<RecMeta> pending_recs_;

    bool queue_current_block() {
        pending_blocks_.push_back(std::move(cur_uncomp_));
        cur_uncomp_.clear();
        cur_uncomp_.reserve(65536);
        return true;
    }

    bool flush_pending(bool flush_all_recs) {
        if (!cur_uncomp_.empty()) {
            if (!queue_current_block()) return false;
        }
        const size_t nb = pending_blocks_.size();
        if (nb == 0 && !flush_all_recs) return true;

        std::vector<std::vector<uint8_t>> comp_blks(nb);
        if (nb > 0) {
            std::atomic<size_t> next_b{0};
            auto worker = [&]() {
                while (true) {
                    size_t b = next_b.fetch_add(1, std::memory_order_relaxed);
                    if (b >= nb) break;
                    compress_bgzf_block(pending_blocks_[b].data(),
                                        static_cast<uint32_t>(pending_blocks_[b].size()),
                                        comp_blks[b]);
                }
            };
            int T = std::min<int>(threads_, static_cast<int>(nb));
            std::vector<pthread_t> ths(T - 1);
            auto tramp = +[](void* arg) -> void* { (*static_cast<decltype(worker)*>(arg))(); return nullptr; };
            for (int t = 1; t < T; ++t) pthread_create(&ths[t - 1], nullptr, tramp, &worker);
            worker();
            for (int t = 1; t < T; ++t) pthread_join(ths[t - 1], nullptr);
        }

        std::vector<uint64_t> blk_foff(nb + 1, 0);
        for (size_t b = 0; b < nb; ++b) {
            blk_foff[b] = file_off_;
            if (std::fwrite(comp_blks[b].data(), 1, comp_blks[b].size(), fp_) != comp_blks[b].size()) return false;
            file_off_ += comp_blks[b].size();
        }
        blk_foff[nb] = file_off_;

        // All pending_recs_ ended inside queued blocks (cur_uncomp_ was queued above), so end_blk_idx <= nb strictly!
        for (const auto& r : pending_recs_) {
            if (r.beg_blk_idx > nb || r.end_blk_idx > nb) return false;
            uint64_t v_beg = (blk_foff[r.beg_blk_idx] << 16) | r.beg_uoff;
            uint64_t v_end = (blk_foff[r.end_blk_idx] << 16) | r.end_uoff;
            bai_.add_record(r.cid, r.pos, r.end_pos, r.flag, v_beg, v_end);
        }
        pending_blocks_.clear();
        pending_recs_.clear();
        return true;
    }
};


// Bounded-Memory External Coordinate Sorter for Binary BAM (<= 1.2 GiB arena, k-way spill merge)
class BoundedBamSorter {
public:
    struct SortItem {
        uint64_t coord_key; // ((uint64_t(tid_order) << 33) | (uint64_t(pos + 1) << 1) | is_rev)
        uint64_t tie_hash;  // deterministic hash of (qname, flag, pos, as_score) -> order-invariant!
        int32_t cid;
        int32_t pos;
        int32_t end_pos;
        uint16_t flag;
        uint32_t rec_len;
        uint64_t arena_off;
    };

    BoundedBamSorter(const std::string& out_bam_path, size_t max_arena_bytes = (size_t(1200) << 20))
        : base_path_(out_bam_path), max_arena_(max_arena_bytes) {
        arena_.reserve(std::min<size_t>(max_arena_, size_t(64) << 20));
    }

    ~BoundedBamSorter() {
        for (const auto& p : spill_files_) ::unlink(p.c_str());
    }

    bool push(const OutRecord& r, uint32_t n_contigs) {
        encode_bam_record(r, tmp_rec_);
        const bool mapped = (r.cid >= 0 && !(r.flag & 0x4u));
        const uint32_t tid_ord = mapped ? static_cast<uint32_t>(r.cid) : n_contigs;
        const uint32_t pos_ord = mapped ? static_cast<uint32_t>(r.pos + 1) : 0u;
        const uint64_t ckey = (static_cast<uint64_t>(tid_ord) << 33) |
                              (static_cast<uint64_t>(pos_ord) << 1) |
                              ((r.flag & 0x10u) ? 1ULL : 0ULL);
        uint64_t th = mix64(0x517CC1B727220A95ULL ^ r.flag ^ (static_cast<uint64_t>(r.cigar.size()) << 16));
        th = mix64(th ^ static_cast<uint64_t>(static_cast<uint32_t>(r.cid)));
        th = mix64(th ^ static_cast<uint64_t>(static_cast<uint32_t>(r.pos)));
        th = mix64(th ^ static_cast<uint64_t>(static_cast<uint32_t>(r.end_pos)));
        th = mix64(th ^ static_cast<uint64_t>(static_cast<uint32_t>(r.as_score)));
        for (uint32_t cop : r.cigar) th = mix64(th ^ cop);
        for (unsigned char ch : r.qname) th = mix64(th ^ ch);

        if (!items_.empty() && arena_.size() + tmp_rec_.size() > max_arena_) {
            if (!spill_current_run()) return false;
        }
        uint64_t off = arena_.size();
        arena_.insert(arena_.end(), tmp_rec_.begin(), tmp_rec_.end());
        items_.push_back(SortItem{ckey, th, mapped ? r.cid : -1, mapped ? r.pos : -1,
                                  mapped ? r.end_pos : -1, r.flag,
                                  static_cast<uint32_t>(tmp_rec_.size()), off});
        return true;
    }

    bool finalize(const StadiaIndex& idx, int threads, const std::string& rg_line = "") {
        std::string tmp_bam = base_path_ + ".tmp." + std::to_string(::getpid());
        FILE* fp = std::fopen(tmp_bam.c_str(), "wb");
        if (!fp) return false;

        ParallelBgzfBamWriter writer(fp, idx.contigs.size(), threads);
        if (!writer.write_bam_header(idx, rg_line)) {
            std::fclose(fp); ::unlink(tmp_bam.c_str()); return false;
        }

        auto cmp_item = [](const SortItem& a, const SortItem& b) {
            if (a.coord_key != b.coord_key) return a.coord_key < b.coord_key;
            if (a.tie_hash != b.tie_hash) return a.tie_hash < b.tie_hash;
            return a.flag < b.flag;
        };

        if (spill_files_.empty()) {
            // Fast path: 100% in-RAM sort (zero temporary disk I/O!)
            std::sort(items_.begin(), items_.end(), cmp_item);
            for (const auto& it : items_) {
                if (!writer.add_sorted_record(arena_.data() + it.arena_off, it.rec_len,
                                              it.cid, it.pos, it.end_pos, it.flag)) {
                    std::fclose(fp); ::unlink(tmp_bam.c_str()); return false;
                }
            }
            items_.clear();
            arena_.clear();
        } else {
            // Spill final partial run and perform k-way tournament merge!
            if (!items_.empty() && !spill_current_run()) {
                std::fclose(fp); ::unlink(tmp_bam.c_str()); return false;
            }
            static constexpr uint32_t SPILL_MAGIC = 0x50535453u; // "STSP"
            struct RunStream {
                gzFile gz = nullptr;
                uint64_t expected_recs = 0;
                uint64_t read_recs = 0;
                bool clean_eof = false;
                SortItem hdr{};
                std::vector<uint8_t> payload;
                ~RunStream() { if (gz) { gzclose(gz); gz = nullptr; } }
                bool open(const std::string& path) {
                    gz = gzopen(path.c_str(), "rb");
                    if (!gz) return false;
                    gzbuffer(gz, 1 << 18);
                    uint32_t mag = 0;
                    if (gzread(gz, &mag, 4) != 4 || mag != SPILL_MAGIC) return false;
                    if (gzdirect(gz) != 0) return false;
                    if (gzread(gz, &expected_recs, 8) != 8 || expected_recs == 0) return false;
                    return true;
                }
                bool next() {
                    clean_eof = false;
                    int nr = gzread(gz, &hdr, sizeof(SortItem));
                    if (nr != static_cast<int>(sizeof(SortItem))) {
                        clean_eof = (nr == 0 && read_recs == expected_recs);
                        return false;
                    }
                    payload.resize(hdr.rec_len);
                    if (hdr.rec_len > 0 && gzread(gz, payload.data(), hdr.rec_len) != static_cast<int>(hdr.rec_len)) {
                        clean_eof = false;
                        return false;
                    }
                    ++read_recs;
                    return true;
                }
                bool close_and_verify() {
                    if (!gz) return false;
                    int gerr = Z_OK;
                    gzerror(gz, &gerr);
                    bool ok = clean_eof && (read_recs == expected_recs) &&
                              (gzeof(gz) != 0) && (gerr == Z_OK || gerr == Z_STREAM_END);
                    int crc = gzclose(gz);
                    gz = nullptr;
                    return ok && (crc == Z_OK);
                }
            };
            // Multi-pass bounded fan-in merge (<= 32 open files at once, exact record-count & magic verified!)
            while (spill_files_.size() > 32) {
                std::vector<std::string> next_spills;
                auto cleanup_fail = [&](gzFile og, std::vector<std::unique_ptr<RunStream>>& ms, const std::string& mp_cur) -> bool {
                    ms.clear(); // RAII closes all open gz handles exactly once
                    if (og) gzclose(og);
                    if (!mp_cur.empty()) ::unlink(mp_cur.c_str());
                    for (const auto& p : next_spills) ::unlink(p.c_str());
                    std::fclose(fp);
                    ::unlink(tmp_bam.c_str());
                    return false;
                };
                for (size_t g = 0; g < spill_files_.size(); g += 32) {
                    size_t ge = std::min(spill_files_.size(), g + 32);
                    std::string mpath = base_path_ + ".tmp." + std::to_string(::getpid()) + ".m" + std::to_string(next_spills.size()) + "_" + std::to_string(spill_files_.size()) + ".gz";
                    gzFile out_gz = gzopen(mpath.c_str(), "wb1");
                    std::vector<std::unique_ptr<RunStream>> mstreams;
                    if (!out_gz) return cleanup_fail(nullptr, mstreams, mpath);
                    uint64_t group_expected = 0;
                    for (size_t idx_s = g; idx_s < ge; ++idx_s) {
                        auto rs = std::make_unique<RunStream>();
                        if (!rs->open(spill_files_[idx_s]) || !rs->next()) {
                            return cleanup_fail(out_gz, mstreams, mpath);
                        }
                        group_expected += rs->expected_recs;
                        mstreams.push_back(std::move(rs));
                    }
                    uint32_t mag = SPILL_MAGIC;
                    if (gzwrite(out_gz, &mag, 4) != 4 || gzwrite(out_gz, &group_expected, 8) != 8) {
                        return cleanup_fail(out_gz, mstreams, mpath);
                    }
                    auto mcmp = [&](size_t a, size_t b) { return cmp_item(mstreams[b]->hdr, mstreams[a]->hdr); };
                    std::priority_queue<size_t, std::vector<size_t>, decltype(mcmp)> mpq(mcmp);
                    for (size_t k = 0; k < mstreams.size(); ++k) mpq.push(k);
                    uint64_t written = 0;
                    while (!mpq.empty()) {
                        size_t k = mpq.top(); mpq.pop();
                        auto& s = *mstreams[k];
                        if (gzwrite(out_gz, &s.hdr, sizeof(SortItem)) != static_cast<int>(sizeof(SortItem)) ||
                            (s.hdr.rec_len > 0 && gzwrite(out_gz, s.payload.data(), s.hdr.rec_len) != static_cast<int>(s.hdr.rec_len))) {
                            return cleanup_fail(out_gz, mstreams, mpath);
                        }
                        ++written;
                        if (s.next()) mpq.push(k);
                        else if (!s.close_and_verify()) return cleanup_fail(out_gz, mstreams, mpath);
                    }
                    if (written != group_expected) return cleanup_fail(out_gz, mstreams, mpath);
                    if (gzclose(out_gz) != Z_OK) {
                        out_gz = nullptr;
                        return cleanup_fail(nullptr, mstreams, mpath);
                    }
                    out_gz = nullptr;
                    for (size_t idx_s = g; idx_s < ge; ++idx_s) ::unlink(spill_files_[idx_s].c_str());
                    next_spills.push_back(mpath);
                }
                spill_files_ = std::move(next_spills);
            }
            std::vector<std::unique_ptr<RunStream>> streams;
            auto fail_final_merge = [&]() -> bool {
                streams.clear();
                std::fclose(fp);
                ::unlink(tmp_bam.c_str());
                return false;
            };
            for (const auto& sp : spill_files_) {
                auto rs = std::make_unique<RunStream>();
                if (!rs->open(sp) || !rs->next()) return fail_final_merge();
                streams.push_back(std::move(rs));
            }
            auto heap_cmp = [&](size_t a, size_t b) {
                return cmp_item(streams[b]->hdr, streams[a]->hdr); // min-heap!
            };
            std::priority_queue<size_t, std::vector<size_t>, decltype(heap_cmp)> pq(heap_cmp);
            for (size_t k = 0; k < streams.size(); ++k) pq.push(k);

            while (!pq.empty()) {
                size_t k = pq.top();
                pq.pop();
                auto& s = *streams[k];
                if (!writer.add_sorted_record(s.payload.data(), s.hdr.rec_len,
                                              s.hdr.cid, s.hdr.pos, s.hdr.end_pos, s.hdr.flag)) {
                    return fail_final_merge();
                }
                if (s.next()) pq.push(k);
                else if (!s.close_and_verify()) return fail_final_merge();
            }
            for (const auto& sp : spill_files_) ::unlink(sp.c_str());
            spill_files_.clear();
        }

        std::string bai_path = base_path_ + ".bai";
        if (!writer.finish(bai_path)) {
            std::fclose(fp);
            ::unlink(tmp_bam.c_str());
            ::unlink(bai_path.c_str());
            return false;
        }
        if (std::fclose(fp) != 0) {
            ::unlink(tmp_bam.c_str());
            ::unlink(bai_path.c_str());
            return false;
        }
        if (std::rename(tmp_bam.c_str(), base_path_.c_str()) != 0) {
            ::unlink(tmp_bam.c_str());
            ::unlink(bai_path.c_str());
            return false;
        }
        return true;
    }

private:
    std::string base_path_;
    size_t max_arena_;
    std::vector<uint8_t> arena_;
    std::vector<SortItem> items_;
    std::vector<uint8_t> tmp_rec_;
    std::vector<std::string> spill_files_;

    bool spill_current_run() {
        std::sort(items_.begin(), items_.end(), [](const SortItem& a, const SortItem& b) {
            if (a.coord_key != b.coord_key) return a.coord_key < b.coord_key;
            if (a.tie_hash != b.tie_hash) return a.tie_hash < b.tie_hash;
            return a.flag < b.flag;
        });
        std::string sp = base_path_ + ".tmp." + std::to_string(::getpid()) + ".run" + std::to_string(spill_files_.size()) + ".gz";
        gzFile gz = gzopen(sp.c_str(), "wb1"); // fast level-1 spill compression
        if (!gz) return false;
        gzbuffer(gz, 1 << 20);
        uint32_t mag = 0x50535453u;
        uint64_t n_items = static_cast<uint64_t>(items_.size());
        if (gzwrite(gz, &mag, 4) != 4 || gzwrite(gz, &n_items, 8) != 8) {
            gzclose(gz); ::unlink(sp.c_str()); return false;
        }
        for (const auto& it : items_) {
            if (gzwrite(gz, &it, sizeof(SortItem)) != static_cast<int>(sizeof(SortItem)) ||
                gzwrite(gz, arena_.data() + it.arena_off, it.rec_len) != static_cast<int>(it.rec_len)) {
                gzclose(gz); ::unlink(sp.c_str()); return false;
            }
        }
        if (gzclose(gz) != Z_OK) { ::unlink(sp.c_str()); return false; }
        spill_files_.push_back(sp);
        items_.clear();
        arena_.clear();
        return true;
    }
};

// Deterministic Order-Preserving Parallel Alignment Pipeline (1t == Nt bit-exact!)
inline bool run_alignment_pipeline(const StadiaIndex& idx,
                                   const std::string& q1_path,
                                   const std::string& q2_path,
                                   const std::string& out_path,
                                   int num_threads, const std::string& rg_raw = "") {
    const bool is_pe = !q2_path.empty();
    const int T = std::max(1, num_threads);
    std::string rg_line, rg_id;
    if (!rg_raw.empty()) {
        for (size_t i = 0; i < rg_raw.size(); ++i) {
            if (rg_raw[i] == '\\' && i + 1 < rg_raw.size() && rg_raw[i + 1] == 't') { rg_line.push_back('\t'); ++i; }
            else rg_line.push_back(rg_raw[i]);
        }
        if (rg_line.size() < 4 || rg_line.substr(0, 4) != "@RG\t") return false;
        size_t pos_id = rg_line.find("\tID:");
        if (pos_id != std::string::npos) {
            pos_id += 4;
            size_t e = rg_line.find_first_of("\t\r\n", pos_id);
            rg_id = rg_line.substr(pos_id, (e == std::string::npos) ? std::string::npos : (e - pos_id));
        }
    }

    FastxReader f1(q1_path, is_pe);
    if (!f1.ok()) {
        if (!f1.error_msg().empty()) std::fprintf(stderr, "Error: %s\n", f1.error_msg().c_str());
        return false;
    }
    std::unique_ptr<FastxReader> f2;
    if (is_pe) {
        f2 = std::make_unique<FastxReader>(q2_path, true);
        if (!f2->ok()) {
            if (!f2->error_msg().empty()) std::fprintf(stderr, "Error: %s\n", f2->error_msg().c_str());
            return false;
        }
    }

    // Merge uBAM @RG header lines if CLI -R was not passed
    if (rg_line.empty() && !f1.ubam_rg_headers().empty()) {
        for (size_t i = 0; i < f1.ubam_rg_headers().size(); ++i) {
            if (i > 0) rg_line.push_back('\n');
            rg_line += f1.ubam_rg_headers()[i];
        }
    }

    enum class OutFmt { SAM, PAF, BAM };
    OutFmt fmt = OutFmt::SAM;
    if (out_path.size() >= 4 && out_path.substr(out_path.size() - 4) == ".bam") fmt = OutFmt::BAM;
    else if (out_path.size() >= 4 && out_path.substr(out_path.size() - 4) == ".paf") fmt = OutFmt::PAF;

    const bool to_stdout = (out_path == "-" || out_path.empty());
    std::string tmp_text_path;
    FILE* text_fp = nullptr;
    std::unique_ptr<BoundedBamSorter> bam_sorter;

    if (fmt == OutFmt::BAM) {
        bam_sorter = std::make_unique<BoundedBamSorter>(out_path);
    } else {
        if (to_stdout) {
            text_fp = stdout;
        } else {
            tmp_text_path = out_path + ".tmp." + std::to_string(::getpid());
            text_fp = std::fopen(tmp_text_path.c_str(), "wb");
            if (!text_fp) return false;
        }
        if (fmt == OutFmt::SAM) {
            std::string hdr = "@HD\tVN:1.6\tSO:unsorted\n";
            char lbuf[64];
            for (const auto& c : idx.contigs) {
                hdr += "@SQ\tSN:" + c.name + "\tLN:";
                int n = std::snprintf(lbuf, sizeof(lbuf), "%u\n", c.length);
                hdr.append(lbuf, static_cast<size_t>(n));
            }
            if (!rg_line.empty()) hdr += rg_line + "\n";
            hdr += "@PG\tID:stadia\tPN:stadia\tVN:0.1.1\n";
            if (std::fwrite(hdr.data(), 1, hdr.size(), text_fp) != hdr.size()) {
                if (!to_stdout) { std::fclose(text_fp); ::unlink(tmp_text_path.c_str()); }
                return false;
            }
        }
    }

    WorkerPool pool(T);
    const size_t BATCH_MAX_ITEMS = 16384;
    const size_t BATCH_MAX_BASES = (size_t(64) << 20);
    struct ReadBatch {
        std::vector<ReadRecord> b1, b2;
        bool eof = false;
        bool pe_err = false;
        bool io_err = false;
        std::string err_msg;
    };
    auto fill_batch = [&](ReadBatch& rb) {
        rb.b1.clear();
        rb.b2.clear();
        rb.eof = false;
        rb.pe_err = false;
        rb.io_err = false;
        rb.err_msg.clear();
        size_t batch_bases = 0;
        ReadRecord r1, r2;
        while (rb.b1.size() < BATCH_MAX_ITEMS && batch_bases < BATCH_MAX_BASES) {
            bool ok1 = f1.next(r1);
            if (f1.has_error()) {
                rb.io_err = true;
                rb.err_msg = f1.error_msg();
                rb.eof = true;
                break;
            }
            if (is_pe) {
                bool ok2 = f2->next(r2);
                if (f2->has_error()) {
                    rb.io_err = true;
                    rb.err_msg = f2->error_msg();
                    rb.eof = true;
                    break;
                }
                if (ok1 != ok2) {
                    rb.pe_err = true;
                    rb.err_msg = "paired-end read count mismatch between '" + q1_path + "' and '" + q2_path + "'";
                    rb.eof = true;
                    break;
                }
                if (!ok1) { rb.eof = true; break; }
                if (r1.name != r2.name) {
                    rb.pe_err = true;
                    rb.err_msg = "paired-end QNAME mismatch ('" + r1.name + "' vs '" + r2.name + "')";
                    rb.eof = true;
                    break;
                }
                batch_bases += r1.seq.size() + r2.seq.size();
                rb.b1.push_back(std::move(r1));
                rb.b2.push_back(std::move(r2));
            } else {
                if (!ok1) { rb.eof = true; break; }
                batch_bases += r1.seq.size();
                rb.b1.push_back(std::move(r1));
            }
        }
    };

    ReadBatch cur_rb, next_rb;
    cur_rb.b1.reserve(BATCH_MAX_ITEMS); next_rb.b1.reserve(BATCH_MAX_ITEMS);
    if (is_pe) { cur_rb.b2.reserve(BATCH_MAX_ITEMS); next_rb.b2.reserve(BATCH_MAX_ITEMS); }
    auto close_text_on_err = [&]() {
        if (!to_stdout && text_fp) {
            std::fclose(text_fp);
            text_fp = nullptr;
            ::unlink(tmp_text_path.c_str());
        }
    };

    auto is_seekable_reg = [](const std::string& p) -> bool {
        if (p.empty() || p == "-") return false;
        struct stat st{};
        return (::stat(p.c_str(), &st) == 0) && S_ISREG(st.st_mode);
    };

    // Global full-file sequence-canonical min-hash sketch for ALL seekable regular files
    // (guarantees 0 diffs under read-order permutation at ANY dataset size N, e.g. 20k-600M reads!).
    // Non-seekable stdin/FIFOs fall back cleanly to single-pass Batch-0 streaming sketch.
    std::vector<SketchItem> sketch;
    const bool use_global_sketch = is_seekable_reg(q1_path) && (!is_pe || is_seekable_reg(q2_path));
    if (use_global_sketch) {
        if (!build_minhash_sketch(q1_path, q2_path, 512, sketch)) {
            close_text_on_err();
            return false;
        }
    }

    fill_batch(cur_rb);
    if (cur_rb.pe_err || cur_rb.io_err) {
        if (!cur_rb.err_msg.empty()) std::fprintf(stderr, "Error: %s\n", cur_rb.err_msg.c_str());
        close_text_on_err();
        return false;
    }

    if (!use_global_sketch && !cur_rb.b1.empty()) {
        const size_t N0 = cur_rb.b1.size();
        std::vector<uint64_t> keys(N0);
        pool.parallel_for(N0, [&](size_t i) {
            if (is_pe) {
                uint64_t h1 = canonical_ascii_hash(cur_rb.b1[i].seq);
                uint64_t h2 = canonical_ascii_hash(cur_rb.b2[i].seq);
                uint64_t lo = std::min(h1, h2), hi = std::max(h1, h2);
                keys[i] = mix64(lo ^ mix64(hi + 0x9E3779B97F4A7C15ULL));
            } else {
                keys[i] = canonical_ascii_hash(cur_rb.b1[i].seq);
            }
        });
        std::vector<size_t> ord(N0);
        for (size_t i = 0; i < N0; ++i) ord[i] = i;
        size_t take_k = std::min<size_t>(512, N0);
        std::partial_sort(ord.begin(), ord.begin() + take_k, ord.end(), [&](size_t a, size_t b) {
            if (keys[a] != keys[b]) return keys[a] < keys[b];
            return cur_rb.b1[a].seq < cur_rb.b1[b].seq;
        });
        sketch.resize(take_k);
        for (size_t k = 0; k < take_k; ++k) {
            size_t idx_i = ord[k];
            if (is_pe) {
                uint64_t h1 = canonical_ascii_hash(cur_rb.b1[idx_i].seq);
                uint64_t h2 = canonical_ascii_hash(cur_rb.b2[idx_i].seq);
                sketch[k] = SketchItem{keys[idx_i],
                                       calib_center_slice((h1 <= h2) ? cur_rb.b1[idx_i].seq : cur_rb.b2[idx_i].seq),
                                       calib_center_slice((h1 <= h2) ? cur_rb.b2[idx_i].seq : cur_rb.b1[idx_i].seq)};
            } else {
                sketch[k] = SketchItem{keys[idx_i], calib_center_slice(cur_rb.b1[idx_i].seq), {}};
            }
        }
    }

    // Parallel deterministic calibration over sketch (sums exact int64_t per-item stats in index order -> 1t == Nt!)
    CalibModel cal;
    cal.is_pe = is_pe;
    if (!sketch.empty()) {
        const size_t ns = sketch.size();
        std::vector<int64_t> item_bases(ns, 0), item_nm(ns, 0), item_pe_cnt(ns, 0), item_isz(ns, 0), item_isz2(ns, 0);
        pool.parallel_for(ns, [&](size_t k) {
            const auto& item = sketch[k];
            if (!is_pe) {
                std::vector<CandAlign> pri, supp;
                find_read_candidates(idx, item.s1, pri, supp, 1);
                if (!pri.empty() && (pri.size() == 1 || pri[0].score >= pri[1].score + 36)) {
                    item_bases[k] = static_cast<int64_t>(pri[0].q_cov_end - pri[0].q_cov_beg);
                    item_nm[k] = static_cast<int64_t>(pri[0].nm);
                }
            } else {
                std::vector<CandAlign> h1, s1, h2, s2;
                find_read_candidates(idx, item.s1, h1, s1, 1);
                find_read_candidates(idx, item.s2, h2, s2, 1);
                if (!h1.empty() && (h1.size() == 1 || h1[0].score >= h1[1].score + 24) &&
                    !h2.empty() && (h2.size() == 1 || h2[0].score >= h2[1].score + 24)) {
                    item_bases[k] = static_cast<int64_t>((h1[0].q_cov_end - h1[0].q_cov_beg) + (h2[0].q_cov_end - h2[0].q_cov_beg));
                    item_nm[k] = static_cast<int64_t>(h1[0].nm + h2[0].nm);
                    if (h1[0].cid == h2[0].cid && h1[0].strand != h2[0].strand) {
                        const CandAlign& hp = (h1[0].strand == 0) ? h1[0] : h2[0];
                        const CandAlign& hm = (h1[0].strand == 0) ? h2[0] : h1[0];
                        if (hm.r_end >= hp.r_start) {
                            int64_t flen = static_cast<int64_t>(hm.r_end - hp.r_start);
                            if (flen >= 50 && flen <= 2500) {
                                item_pe_cnt[k] = 1;
                                item_isz[k] = flen;
                                item_isz2[k] = flen * flen;
                            }
                        }
                    }
                }
            }
        });
        int64_t sum_bases = 0, sum_nm = 0, n_conf_pe = 0, sum_isize = 0, sum_isize_sq = 0;
        for (size_t k = 0; k < ns; ++k) {
            sum_bases += item_bases[k];
            sum_nm += item_nm[k];
            n_conf_pe += item_pe_cnt[k];
            sum_isize += item_isz[k];
            sum_isize_sq += item_isz2[k];
        }
        if (sum_bases >= 500) {
            cal.eps_hat = std::clamp(static_cast<double>(sum_nm) / static_cast<double>(sum_bases), 0.0015, 0.12);
            double llr = std::log((1.0 - cal.eps_hat) / (cal.eps_hat / 3.0));
            cal.beta_mapq = std::clamp(llr / 12.0, 0.18, 0.50);
        }
        if (is_pe && n_conf_pe >= 8) {
            cal.pe_mu = static_cast<double>(sum_isize) / static_cast<double>(n_conf_pe);
            double var = static_cast<double>(sum_isize_sq) / static_cast<double>(n_conf_pe) - cal.pe_mu * cal.pe_mu;
            cal.pe_sigma = std::clamp(std::sqrt(std::max(100.0, var)), 20.0, 300.0);
        }
    }

    std::vector<std::vector<OutRecord>> results;
    while (!cur_rb.b1.empty()) {
        // Overlap next-batch FASTQ/gzip read asynchronously while pool aligns cur_rb!
        pthread_t io_th{};
        bool launched_io = (!cur_rb.eof && T > 1);
        struct IoCtx { decltype(fill_batch)* fn; ReadBatch* dst; } io_ctx{&fill_batch, &next_rb};
        if (launched_io) {
            auto io_tramp = +[](void* a) -> void* {
                auto* c = static_cast<IoCtx*>(a);
                (*c->fn)(*c->dst);
                return nullptr;
            };
            pthread_create(&io_th, nullptr, io_tramp, &io_ctx);
        } else if (!cur_rb.eof) {
            fill_batch(next_rb);
        } else {
            next_rb.b1.clear(); next_rb.b2.clear(); next_rb.eof = true;
        }

        const size_t N = cur_rb.b1.size();
        results.resize(N);
        for (size_t i = 0; i < N; ++i) results[i].clear();

        const int inner_t = (!is_pe && T > 1 && N < static_cast<size_t>(T)) ? std::max(1, T / static_cast<int>(N)) : 1;
        pool.parallel_for(N, [&](size_t i) {
            if (is_pe) align_paired_end(idx, cal, cur_rb.b1[i], cur_rb.b2[i], results[i]);
            else align_single_end(idx, cal, cur_rb.b1[i], results[i], inner_t);
            if (!rg_id.empty()) for (auto& r : results[i]) r.rg_id = rg_id;
        });

        if (launched_io) { pthread_join(io_th, nullptr); }
        if (next_rb.pe_err || next_rb.io_err) {
            if (!next_rb.err_msg.empty()) std::fprintf(stderr, "Error: %s\n", next_rb.err_msg.c_str());
            close_text_on_err();
            return false;
        }

        // Retire results in strict canonical input order 0..N-1!
        if (fmt == OutFmt::BAM) {
            const uint32_t n_ctg = static_cast<uint32_t>(idx.contigs.size());
            for (size_t i = 0; i < N; ++i) {
                for (const auto& rec : results[i]) {
                    if (!bam_sorter->push(rec, n_ctg)) return false;
                }
            }
        } else {
            std::string out_buf;
            out_buf.reserve(N * 256);
            for (size_t i = 0; i < N; ++i) {
                for (const auto& rec : results[i]) {
                    if (fmt == OutFmt::SAM) append_sam_record(idx, rec, out_buf);
                    else append_paf_record(idx, rec, out_buf);
                }
            }
            if (!out_buf.empty() && std::fwrite(out_buf.data(), 1, out_buf.size(), text_fp) != out_buf.size()) {
                if (!to_stdout) { std::fclose(text_fp); ::unlink(tmp_text_path.c_str()); }
                return false;
            }
        }
        std::swap(cur_rb.b1, next_rb.b1);
        std::swap(cur_rb.b2, next_rb.b2);
        cur_rb.eof = next_rb.eof;
    }

    if (f1.has_error()) {
        std::fprintf(stderr, "Error: %s\n", f1.error_msg().c_str());
        close_text_on_err();
        return false;
    }
    if (is_pe && f2->has_error()) {
        std::fprintf(stderr, "Error: %s\n", f2->error_msg().c_str());
        close_text_on_err();
        return false;
    }

    if (fmt == OutFmt::BAM) {
        return bam_sorter->finalize(idx, T, rg_line);
    } else {
        if (!to_stdout) {
            if (std::fclose(text_fp) != 0) { ::unlink(tmp_text_path.c_str()); return false; }
            if (std::rename(tmp_text_path.c_str(), out_path.c_str()) != 0) {
                ::unlink(tmp_text_path.c_str()); return false;
            }
        }
        return true;
    }
}

} // namespace stadia
