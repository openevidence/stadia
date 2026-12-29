#pragma once

#include "stadia/common.hpp"
#include "stadia/index.hpp"
#include <cstdio>
#include <cstring>
#include <fstream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>
#include <zlib.h>

namespace stadia {

// Streaming FASTA/FASTQ(.gz) reader
class SeqReader {
public:
    explicit SeqReader(const std::string& path) : path_(path) {
        gz_ = gzopen(path.c_str(), "rb");
        if (!gz_) throw std::runtime_error("Cannot open query file: " + path);
        gzbuffer(gz_, 1 << 20);
        buf_.resize(1 << 20);
        fill_buf();
    }

    ~SeqReader() {
        if (gz_) gzclose(gz_);
    }

    SeqReader(const SeqReader&) = delete;
    SeqReader& operator=(const SeqReader&) = delete;

    bool next(ReadRecord& rec) {
        rec.name.clear();
        rec.seq.clear();
        rec.qual.clear();

        // Skip whitespace / blank lines
        int c = peek_char();
        while (c == '\r' || c == '\n' || c == ' ' || c == '\t') {
            get_char();
            c = peek_char();
        }
        if (c < 0) return false;

        if (c == '>') {
            // FASTA
            get_char();
            read_header_name(rec.name);
            while (true) {
                int p = peek_char();
                if (p < 0 || p == '>') break;
                read_seq_line(rec.seq);
            }
            return true;
        } else if (c == '@') {
            // FASTQ
            get_char();
            read_header_name(rec.name);
            read_seq_line(rec.seq);
            // '+' line
            skip_line();
            // quality line(s) matching seq length
            while (rec.qual.size() < rec.seq.size()) {
                int p = peek_char();
                if (p < 0) break;
                read_raw_line(rec.qual);
            }
            if (rec.qual.size() > rec.seq.size()) rec.qual.resize(rec.seq.size());
            return true;
        } else {
            throw std::runtime_error("Unsupported sequence format in: " + path_);
        }
    }

    size_t read_batch(std::vector<ReadRecord>& batch, size_t max_reads) {
        batch.clear();
        batch.reserve(max_reads);
        ReadRecord rec;
        while (batch.size() < max_reads && next(rec)) {
            batch.push_back(std::move(rec));
        }
        return batch.size();
    }

private:
    std::string path_;
    gzFile gz_ = nullptr;
    std::vector<char> buf_;
    size_t pos_ = 0;
    size_t len_ = 0;

    void fill_buf() {
        pos_ = 0;
        int n = gzread(gz_, buf_.data(), static_cast<unsigned>(buf_.size()));
        if (n < 0) throw std::runtime_error("Read error in: " + path_);
        len_ = static_cast<size_t>(n);
    }

    inline int peek_char() {
        if (pos_ >= len_) {
            fill_buf();
            if (len_ == 0) return -1;
        }
        return static_cast<unsigned char>(buf_[pos_]);
    }

    inline int get_char() {
        int c = peek_char();
        if (c >= 0) pos_++;
        return c;
    }

    void read_header_name(std::string& name) {
        bool seen_ws = false;
        while (true) {
            int c = get_char();
            if (c < 0 || c == '\n') break;
            if (c == '\r') continue;
            if (c == ' ' || c == '\t') {
                seen_ws = true;
            } else if (!seen_ws) {
                name.push_back(static_cast<char>(c));
            }
        }
        // Strip /1 or /2 mate suffix if present for clean SAM QNAME matching
        if (name.size() > 2 && name[name.size() - 2] == '/' &&
            (name.back() == '1' || name.back() == '2')) {
            name.resize(name.size() - 2);
        }
    }

    void read_seq_line(std::string& seq) {
        while (true) {
            int c = get_char();
            if (c < 0 || c == '\n') break;
            if (c == '\r' || c == ' ' || c == '\t') continue;
            seq.push_back(upper_nt(static_cast<char>(c)));
        }
    }

    void read_raw_line(std::string& dst) {
        while (true) {
            int c = get_char();
            if (c < 0 || c == '\n') break;
            if (c == '\r') continue;
            dst.push_back(static_cast<char>(c));
        }
    }

    void skip_line() {
        while (true) {
            int c = get_char();
            if (c < 0 || c == '\n') break;
        }
    }
};

// Native BGZF writer (RFC 1952 + SAMv1 BGZF BC subfield)
class BgzfWriter {
public:
    explicit BgzfWriter(const std::string& path) {
        fp_ = std::fopen(path.c_str(), "wb");
        if (!fp_) throw std::runtime_error("Cannot open output BGZF file: " + path);
        buf_.reserve(MAX_BLOCK);
        comp_.resize(MAX_BLOCK + 1024);
    }

    ~BgzfWriter() {
        if (fp_) {
            try { close(); } catch (...) {}
        }
    }

    uint64_t virtual_offset() const noexcept {
        return (coffset_ << 16) | (buf_.size() & 0xFFFFULL);
    }

    void write(const void* data, size_t n) {
        const uint8_t* p = static_cast<const uint8_t*>(data);
        while (n > 0) {
            size_t avail = MAX_BLOCK - buf_.size();
            size_t take = std::min(avail, n);
            buf_.insert(buf_.end(), p, p + take);
            p += take;
            n -= take;
            if (buf_.size() == MAX_BLOCK) {
                flush_block();
            }
        }
    }

    void flush_block() {
        if (buf_.empty()) return;
        write_block(buf_.data(), buf_.size());
        buf_.clear();
    }

    void close() {
        if (!fp_) return;
        flush_block();
        // Write standard 28-byte BGZF EOF block
        static constexpr uint8_t EOF_BLOCK[28] = {
            0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff,
            0x06, 0x00, 0x42, 0x43, 0x02, 0x00, 0x1b, 0x00, 0x03, 0x00,
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00
        };
        if (std::fwrite(EOF_BLOCK, 1, 28, fp_) != 28) {
            std::fclose(fp_);
            fp_ = nullptr;
            throw std::runtime_error("Failed writing BGZF EOF block");
        }
        coffset_ += 28;
        std::fclose(fp_);
        fp_ = nullptr;
    }

private:
    static constexpr size_t MAX_BLOCK = 65280;
    FILE* fp_ = nullptr;
    std::vector<uint8_t> buf_;
    std::vector<uint8_t> comp_;
    uint64_t coffset_ = 0;

    void write_block(const uint8_t* src, size_t len) {
        z_stream zs{};
        if (deflateInit2(&zs, Z_DEFAULT_COMPRESSION, Z_DEFLATED, -15, 8, Z_DEFAULT_STRATEGY) != Z_OK) {
            throw std::runtime_error("zlib deflateInit2 failed");
        }
        zs.next_in = const_cast<Bytef*>(src);
        zs.avail_in = static_cast<uInt>(len);
        zs.next_out = comp_.data() + 18;
        zs.avail_out = static_cast<uInt>(comp_.size() - 26);
        int rc = deflate(&zs, Z_FINISH);
        size_t clen = zs.total_out;
        deflateEnd(&zs);
        if (rc != Z_STREAM_END) throw std::runtime_error("zlib deflate failed");

        size_t total = 18 + clen + 8;
        uint16_t bsize = static_cast<uint16_t>(total - 1);
        uint8_t* h = comp_.data();
        h[0] = 0x1f; h[1] = 0x8b; h[2] = 0x08; h[3] = 0x04;
        h[4] = 0; h[5] = 0; h[6] = 0; h[7] = 0; h[8] = 0; h[9] = 0xff;
        h[10] = 6; h[11] = 0;
        h[12] = 'B'; h[13] = 'C'; h[14] = 2; h[15] = 0;
        h[16] = static_cast<uint8_t>(bsize & 0xFF);
        h[17] = static_cast<uint8_t>((bsize >> 8) & 0xFF);

        uint32_t crc = static_cast<uint32_t>(crc32(0L, src, static_cast<uInt>(len)));
        uint32_t isize = static_cast<uint32_t>(len);
        uint8_t* tr = comp_.data() + 18 + clen;
        std::memcpy(tr, &crc, 4);
        std::memcpy(tr + 4, &isize, 4);

        if (std::fwrite(comp_.data(), 1, total, fp_) != total) {
            throw std::runtime_error("BGZF block write failed");
        }
        coffset_ += total;
    }
};

// SAMv1 reg2bin
static inline int bam_reg2bin(int beg, int end) noexcept {
    --end;
    if (beg >> 14 == end >> 14) return ((1 << 15) - 1) / 7 + (beg >> 14);
    if (beg >> 17 == end >> 17) return ((1 << 12) - 1) / 7 + (beg >> 17);
    if (beg >> 20 == end >> 20) return ((1 << 9) - 1) / 7 + (beg >> 20);
    if (beg >> 23 == end >> 23) return ((1 << 6) - 1) / 7 + (beg >> 23);
    if (beg >> 26 == end >> 26) return ((1 << 3) - 1) / 7 + (beg >> 26);
    return 0;
}

static inline uint8_t bam_nt16(char c) noexcept {
    switch (c) {
        case '=': return 0;
        case 'A': case 'a': return 1;
        case 'C': case 'c': return 2;
        case 'M': case 'm': return 3;
        case 'G': case 'g': return 4;
        case 'R': case 'r': return 5;
        case 'S': case 's': return 6;
        case 'V': case 'v': return 7;
        case 'T': case 't': return 8;
        case 'W': case 'w': return 9;
        case 'Y': case 'y': return 10;
        case 'H': case 'h': return 11;
        case 'K': case 'k': return 12;
        case 'D': case 'd': return 13;
        case 'B': case 'b': return 14;
        default: return 15; // N
    }
}

static inline std::string build_sam_header(const RefGenome& ref, bool coord_sorted) {
    std::string hdr = coord_sorted
        ? "@HD\tVN:1.6\tSO:coordinate\n"
        : "@HD\tVN:1.6\tSO:unsorted\n";
    for (const auto& c : ref.contigs) {
        hdr += "@SQ\tSN:" + c.name + "\tLN:" + std::to_string(c.len) + "\n";
    }
    hdr += "@PG\tID:stadia\tPN:stadia\tVN:0.1.0\n";
    return hdr;
}

static inline void write_sam_record(FILE* fp, const RefGenome& ref, const SamRecord& r) {
    const char* rname = (r.tid >= 0) ? ref.contigs[static_cast<size_t>(r.tid)].name.c_str() : "*";
    int32_t pos1 = (r.tid >= 0 && r.pos >= 0) ? (r.pos + 1) : 0;
    std::string cig = r.cigar.empty() ? "*" : cigar_to_string(r.cigar);
    const char* rnext = "*";
    if (r.rnext >= 0) {
        rnext = (r.rnext == r.tid) ? "=" : ref.contigs[static_cast<size_t>(r.rnext)].name.c_str();
    }
    int32_t pnext1 = (r.rnext >= 0 && r.pnext >= 0) ? (r.pnext + 1) : 0;
    const char* seq = r.seq.empty() ? "*" : r.seq.c_str();
    const char* qual = r.qual.empty() ? "*" : r.qual.c_str();

    std::fprintf(fp, "%s\t%u\t%s\t%d\t%u\t%s\t%s\t%d\t%d\t%s\t%s",
                 r.qname.c_str(), static_cast<unsigned>(r.flag), rname, pos1,
                 static_cast<unsigned>(r.mapq), cig.c_str(), rnext, pnext1, r.tlen, seq, qual);
    if (r.has_as) {
        std::fprintf(fp, "\tAS:i:%d\tNM:i:%d", r.as_score, r.nm);
    }
    if (!r.sa_tag.empty()) {
        std::fprintf(fp, "\tSA:Z:%s", r.sa_tag.c_str());
    }
    std::fputc('\n', fp);
}

static inline void write_paf_record(FILE* fp, const RefGenome& ref, const SamRecord& r, uint32_t qlen_orig, int32_t qs, int32_t qe) {
    if (r.flag & 0x4) return;
    const auto& c = ref.contigs[static_cast<size_t>(r.tid)];
    uint32_t rlen = cigar_ref_len(r.cigar);
    uint32_t blen = std::max(rlen, static_cast<uint32_t>(std::max(0, qe - qs)));
    uint32_t nmatch = (blen > static_cast<uint32_t>(r.nm)) ? (blen - static_cast<uint32_t>(r.nm)) : 0U;
    char strand = (r.flag & 0x10) ? '-' : '+';
    std::string cig = cigar_to_string(r.cigar);
    std::fprintf(fp, "%s\t%u\t%d\t%d\t%c\t%s\t%u\t%d\t%d\t%u\t%u\t%u\tcg:Z:%s\n",
                 r.qname.c_str(), qlen_orig, qs, qe, strand,
                 c.name.c_str(), c.len, r.pos, static_cast<int>(r.pos + static_cast<int32_t>(rlen)),
                 nmatch, blen, static_cast<unsigned>(r.mapq), cig.c_str());
}

static inline void serialize_bam_record(const SamRecord& r, std::vector<uint8_t>& out) {
    out.clear();
    const uint32_t l_qname = static_cast<uint32_t>(r.qname.size() + 1);
    const uint32_t n_cigar = static_cast<uint32_t>(r.cigar.size());
    const uint32_t l_seq = static_cast<uint32_t>(r.seq.size());
    const uint32_t seq_bytes = (l_seq + 1) >> 1;

    uint32_t rlen = (r.flag & 0x4) ? 1U : std::max(1U, cigar_ref_len(r.cigar));
    int32_t pos = (r.tid >= 0 && r.pos >= 0) ? r.pos : -1;
    uint16_t bin = (pos >= 0) ? static_cast<uint16_t>(bam_reg2bin(pos, pos + static_cast<int32_t>(rlen)))
                              : static_cast<uint16_t>(bam_reg2bin(-1, 0));

    // Aux buffer
    std::vector<uint8_t> aux;
    if (r.has_as) {
        aux.push_back('A'); aux.push_back('S'); aux.push_back('i');
        const uint8_t* p = reinterpret_cast<const uint8_t*>(&r.as_score);
        aux.insert(aux.end(), p, p + 4);
        aux.push_back('N'); aux.push_back('M'); aux.push_back('i');
        const uint8_t* q = reinterpret_cast<const uint8_t*>(&r.nm);
        aux.insert(aux.end(), q, q + 4);
    }
    if (!r.sa_tag.empty()) {
        aux.push_back('S'); aux.push_back('A'); aux.push_back('Z');
        aux.insert(aux.end(), r.sa_tag.begin(), r.sa_tag.end());
        aux.push_back('\0');
    }

    const uint32_t block_size = 32 + l_qname + n_cigar * 4 + seq_bytes + l_seq + static_cast<uint32_t>(aux.size());
    out.resize(4 + block_size);
    uint8_t* d = out.data();
    auto put32 = [&](uint32_t v) { std::memcpy(d, &v, 4); d += 4; };
    auto puti32 = [&](int32_t v) { std::memcpy(d, &v, 4); d += 4; };

    put32(block_size);
    puti32(r.tid);
    puti32(pos);
    uint32_t bin_mq_nl = (static_cast<uint32_t>(bin) << 16) | (static_cast<uint32_t>(r.mapq) << 8) | (l_qname & 0xFFU);
    put32(bin_mq_nl);
    uint32_t flag_nc = (static_cast<uint32_t>(r.flag) << 16) | (n_cigar & 0xFFFFU);
    put32(flag_nc);
    puti32(static_cast<int32_t>(l_seq));
    puti32(r.rnext);
    puti32(r.rnext >= 0 ? r.pnext : -1);
    puti32(r.tlen);

    std::memcpy(d, r.qname.c_str(), l_qname);
    d += l_qname;
    if (n_cigar > 0) {
        std::memcpy(d, r.cigar.data(), n_cigar * 4);
        d += n_cigar * 4;
    }
    for (uint32_t i = 0; i < seq_bytes; ++i) {
        uint8_t hi = bam_nt16(r.seq[2 * i]);
        uint8_t lo = (2 * i + 1 < l_seq) ? bam_nt16(r.seq[2 * i + 1]) : 0;
        *d++ = static_cast<uint8_t>((hi << 4) | lo);
    }
    if (r.qual.size() == l_seq) {
        for (uint32_t i = 0; i < l_seq; ++i) {
            int qv = static_cast<int>(r.qual[i]) - 33;
            *d++ = static_cast<uint8_t>(std::max(0, std::min(93, qv)));
        }
    } else {
        std::memset(d, 0xFF, l_seq);
        d += l_seq;
    }
    if (!aux.empty()) {
        std::memcpy(d, aux.data(), aux.size());
    }
}

// Coordinate-sorted BGZF BAM + native BAI writer (with automatic disk chunk merge if large)
class SortedBamWriter {
public:
    SortedBamWriter(const std::string& bam_path, const RefGenome& ref, size_t max_mem_records = 400000)
        : bam_path_(bam_path), ref_(ref), max_mem_records_(max_mem_records) {}

    void add(SamRecord&& r) {
        buf_.push_back(std::move(r));
        if (buf_.size() >= max_mem_records_) {
            flush_chunk();
        }
    }

    void finish() {
        auto rec_less = [](const SamRecord& a, const SamRecord& b) {
            int32_t ta = (a.tid >= 0) ? a.tid : std::numeric_limits<int32_t>::max();
            int32_t tb = (b.tid >= 0) ? b.tid : std::numeric_limits<int32_t>::max();
            if (ta != tb) return ta < tb;
            int32_t pa = (a.pos >= 0) ? a.pos : std::numeric_limits<int32_t>::max();
            int32_t pb = (b.pos >= 0) ? b.pos : std::numeric_limits<int32_t>::max();
            if (pa != pb) return pa < pb;
            if (a.qname != b.qname) return a.qname < b.qname;
            return a.flag < b.flag;
        };

        BgzfWriter bgzf(bam_path_);
        write_bam_header(bgzf);

        // BAI state per ref
        struct BinChunks {
            std::vector<std::pair<uint64_t, uint64_t>> chunks;
        };
        const size_t n_ref = ref_.contigs.size();
        std::vector<std::vector<std::pair<uint32_t, BinChunks>>> ref_bins(n_ref);
        std::vector<std::vector<uint64_t>> ref_ioff(n_ref);
        std::vector<uint64_t> ref_mapped(n_ref, 0), ref_unmapped(n_ref, 0);
        uint64_t n_no_coor = 0;

        // Track active bin per ref using simple map-like array
        int32_t cur_tid = -2;
        std::vector<std::pair<uint32_t, std::vector<std::pair<uint64_t, uint64_t>>>> cur_bins;
        std::vector<int32_t> bin_idx_map(37450, -1);

        auto flush_ref_bins = [&](int32_t tid) {
            if (tid < 0 || tid >= static_cast<int32_t>(n_ref)) return;
            for (auto& kv : cur_bins) {
                ref_bins[static_cast<size_t>(tid)].push_back({kv.first, {std::move(kv.second)}});
                bin_idx_map[kv.first] = -1;
            }
            cur_bins.clear();
        };

        std::vector<uint8_t> raw;
        auto emit_sorted_rec = [&](const SamRecord& r) {
            if (r.tid != cur_tid) {
                flush_ref_bins(cur_tid);
                cur_tid = r.tid;
            }
            uint64_t vo_beg = bgzf.virtual_offset();
            serialize_bam_record(r, raw);
            bgzf.write(raw.data(), raw.size());
            uint64_t vo_end = bgzf.virtual_offset();

            if (r.tid >= 0 && r.tid < static_cast<int32_t>(n_ref)) {
                if (r.flag & 0x4) {
                    ref_unmapped[static_cast<size_t>(r.tid)]++;
                } else {
                    ref_mapped[static_cast<size_t>(r.tid)]++;
                }
                int32_t pos = std::max(0, r.pos);
                uint32_t rlen = (r.flag & 0x4) ? 1U : std::max(1U, cigar_ref_len(r.cigar));
                uint32_t bin = static_cast<uint32_t>(bam_reg2bin(pos, pos + static_cast<int32_t>(rlen)));
                if (bin >= 37450) bin = 0;
                int32_t bi = bin_idx_map[bin];
                if (bi < 0) {
                    bi = static_cast<int32_t>(cur_bins.size());
                    bin_idx_map[bin] = bi;
                    cur_bins.push_back({bin, {{vo_beg, vo_end}}});
                } else {
                    auto& ch = cur_bins[static_cast<size_t>(bi)].second;
                    if (!ch.empty() && (ch.back().second >> 16) == (vo_beg >> 16)) {
                        ch.back().second = vo_end;
                    } else {
                        ch.emplace_back(vo_beg, vo_end);
                    }
                }
                // Linear index (16384 bp windows)
                uint32_t w0 = static_cast<uint32_t>(pos >> 14);
                uint32_t w1 = static_cast<uint32_t>((pos + static_cast<int32_t>(rlen) - 1) >> 14);
                auto& ioff = ref_ioff[static_cast<size_t>(r.tid)];
                if (ioff.size() <= w1) ioff.resize(w1 + 1, 0);
                for (uint32_t w = w0; w <= w1; ++w) {
                    if (ioff[w] == 0) ioff[w] = vo_beg;
                }
            } else {
                n_no_coor++;
            }
        };

        if (chunk_files_.empty()) {
            std::sort(buf_.begin(), buf_.end(), rec_less);
            for (const auto& r : buf_) emit_sorted_rec(r);
            buf_.clear();
        } else {
            if (!buf_.empty()) flush_chunk();
            // K-way merge from temporary chunk files
            struct ChunkStream {
                FILE* fp = nullptr;
                SamRecord cur;
                bool has = false;
                bool read_exact(void* dst, size_t sz, size_t cnt) {
                    return cnt == 0 || std::fread(dst, sz, cnt, fp) == cnt;
                }
                bool read_next() {
                    uint32_t qn_len = 0;
                    if (std::fread(&qn_len, 4, 1, fp) != 1) { has = false; return false; }
                    cur.qname.resize(qn_len);
                    uint32_t nc = 0, sl = 0, ql = 0, sal = 0;
                    uint8_t ha = 0;
                    bool ok = read_exact(cur.qname.data(), 1, qn_len)
                        && read_exact(&cur.flag, 2, 1)
                        && read_exact(&cur.tid, 4, 1)
                        && read_exact(&cur.pos, 4, 1)
                        && read_exact(&cur.mapq, 1, 1)
                        && read_exact(&nc, 4, 1);
                    if (ok) { cur.cigar.resize(nc); ok = read_exact(cur.cigar.data(), 4, nc); }
                    ok = ok && read_exact(&cur.rnext, 4, 1)
                        && read_exact(&cur.pnext, 4, 1)
                        && read_exact(&cur.tlen, 4, 1)
                        && read_exact(&sl, 4, 1);
                    if (ok) { cur.seq.resize(sl); ok = read_exact(cur.seq.data(), 1, sl); }
                    ok = ok && read_exact(&ql, 4, 1);
                    if (ok) { cur.qual.resize(ql); ok = read_exact(cur.qual.data(), 1, ql); }
                    ok = ok && read_exact(&cur.as_score, 4, 1)
                        && read_exact(&cur.nm, 4, 1)
                        && read_exact(&ha, 1, 1)
                        && read_exact(&sal, 4, 1);
                    if (ok) { cur.sa_tag.resize(sal); ok = read_exact(cur.sa_tag.data(), 1, sal); }
                    cur.has_as = (ha != 0);
                    has = ok;
                    return ok;
                }
            };
            std::vector<ChunkStream> streams(chunk_files_.size());
            for (size_t i = 0; i < chunk_files_.size(); ++i) {
                streams[i].fp = std::fopen(chunk_files_[i].c_str(), "rb");
                streams[i].read_next();
            }
            while (true) {
                int best = -1;
                for (size_t i = 0; i < streams.size(); ++i) {
                    if (!streams[i].has) continue;
                    if (best < 0 || rec_less(streams[i].cur, streams[static_cast<size_t>(best)].cur)) {
                        best = static_cast<int>(i);
                    }
                }
                if (best < 0) break;
                emit_sorted_rec(streams[static_cast<size_t>(best)].cur);
                streams[static_cast<size_t>(best)].read_next();
            }
            for (size_t i = 0; i < streams.size(); ++i) {
                if (streams[i].fp) std::fclose(streams[i].fp);
                std::remove(chunk_files_[i].c_str());
            }
            chunk_files_.clear();
        }
        flush_ref_bins(cur_tid);
        bgzf.close();

        // Write native .bai file
        FILE* bfp = std::fopen((bam_path_ + ".bai").c_str(), "wb");
        if (bfp) {
            const char magic[4] = {'B', 'A', 'I', 1};
            std::fwrite(magic, 1, 4, bfp);
            int32_t nr = static_cast<int32_t>(n_ref);
            std::fwrite(&nr, 4, 1, bfp);
            for (size_t i = 0; i < n_ref; ++i) {
                auto& bins = ref_bins[i];
                bool has_meta = (ref_mapped[i] + ref_unmapped[i]) > 0;
                int32_t nb = static_cast<int32_t>(bins.size() + (has_meta ? 1 : 0));
                std::fwrite(&nb, 4, 1, bfp);
                uint64_t ref_beg_vo = std::numeric_limits<uint64_t>::max();
                uint64_t ref_end_vo = 0;
                for (auto& kv : bins) {
                    uint32_t bnum = kv.first;
                    auto& chs = kv.second.chunks;
                    std::fwrite(&bnum, 4, 1, bfp);
                    int32_t nch = static_cast<int32_t>(chs.size());
                    std::fwrite(&nch, 4, 1, bfp);
                    for (auto& pr : chs) {
                        ref_beg_vo = std::min(ref_beg_vo, pr.first);
                        ref_end_vo = std::max(ref_end_vo, pr.second);
                        std::fwrite(&pr.first, 8, 1, bfp);
                        std::fwrite(&pr.second, 8, 1, bfp);
                    }
                }
                if (has_meta) {
                    uint32_t meta_bin = 37450;
                    int32_t nch = 2;
                    std::fwrite(&meta_bin, 4, 1, bfp);
                    std::fwrite(&nch, 4, 1, bfp);
                    std::fwrite(&ref_beg_vo, 8, 1, bfp);
                    std::fwrite(&ref_end_vo, 8, 1, bfp);
                    std::fwrite(&ref_mapped[i], 8, 1, bfp);
                    std::fwrite(&ref_unmapped[i], 8, 1, bfp);
                }
                auto& ioff = ref_ioff[i];
                // Fill any empty linear windows with previous non-zero offset
                uint64_t last_vo = 0;
                for (auto& v : ioff) {
                    if (v == 0) v = last_vo;
                    else last_vo = v;
                }
                int32_t n_intv = static_cast<int32_t>(ioff.size());
                std::fwrite(&n_intv, 4, 1, bfp);
                if (n_intv > 0) std::fwrite(ioff.data(), 8, static_cast<size_t>(n_intv), bfp);
            }
            std::fwrite(&n_no_coor, 8, 1, bfp);
            std::fclose(bfp);
        }
    }

private:
    std::string bam_path_;
    const RefGenome& ref_;
    size_t max_mem_records_;
    std::vector<SamRecord> buf_;
    std::vector<std::string> chunk_files_;

    void write_bam_header(BgzfWriter& bgzf) {
        const char magic[4] = {'B', 'A', 'M', 1};
        bgzf.write(magic, 4);
        std::string htxt = build_sam_header(ref_, true);
        uint32_t l_text = static_cast<uint32_t>(htxt.size());
        bgzf.write(&l_text, 4);
        bgzf.write(htxt.data(), l_text);
        int32_t n_ref = static_cast<int32_t>(ref_.contigs.size());
        bgzf.write(&n_ref, 4);
        for (const auto& c : ref_.contigs) {
            uint32_t l_name = static_cast<uint32_t>(c.name.size() + 1);
            bgzf.write(&l_name, 4);
            bgzf.write(c.name.c_str(), l_name);
            uint32_t l_ref = c.len;
            bgzf.write(&l_ref, 4);
        }
        bgzf.flush_block();
    }

    void flush_chunk() {
        auto rec_less = [](const SamRecord& a, const SamRecord& b) {
            int32_t ta = (a.tid >= 0) ? a.tid : std::numeric_limits<int32_t>::max();
            int32_t tb = (b.tid >= 0) ? b.tid : std::numeric_limits<int32_t>::max();
            if (ta != tb) return ta < tb;
            int32_t pa = (a.pos >= 0) ? a.pos : std::numeric_limits<int32_t>::max();
            int32_t pb = (b.pos >= 0) ? b.pos : std::numeric_limits<int32_t>::max();
            if (pa != pb) return pa < pb;
            if (a.qname != b.qname) return a.qname < b.qname;
            return a.flag < b.flag;
        };
        std::sort(buf_.begin(), buf_.end(), rec_less);
        std::string cpath = bam_path_ + ".tmp_chunk_" + std::to_string(chunk_files_.size());
        FILE* fp = std::fopen(cpath.c_str(), "wb");
        if (!fp) throw std::runtime_error("Cannot open temp sort chunk: " + cpath);
        for (const auto& r : buf_) {
            uint32_t qn_len = static_cast<uint32_t>(r.qname.size());
            std::fwrite(&qn_len, 4, 1, fp);
            std::fwrite(r.qname.data(), 1, qn_len, fp);
            std::fwrite(&r.flag, 2, 1, fp);
            std::fwrite(&r.tid, 4, 1, fp);
            std::fwrite(&r.pos, 4, 1, fp);
            std::fwrite(&r.mapq, 1, 1, fp);
            uint32_t nc = static_cast<uint32_t>(r.cigar.size());
            std::fwrite(&nc, 4, 1, fp);
            if (nc) std::fwrite(r.cigar.data(), 4, nc, fp);
            std::fwrite(&r.rnext, 4, 1, fp);
            std::fwrite(&r.pnext, 4, 1, fp);
            std::fwrite(&r.tlen, 4, 1, fp);
            uint32_t sl = static_cast<uint32_t>(r.seq.size());
            std::fwrite(&sl, 4, 1, fp);
            if (sl) std::fwrite(r.seq.data(), 1, sl, fp);
            uint32_t ql = static_cast<uint32_t>(r.qual.size());
            std::fwrite(&ql, 4, 1, fp);
            if (ql) std::fwrite(r.qual.data(), 1, ql, fp);
            std::fwrite(&r.as_score, 4, 1, fp);
            std::fwrite(&r.nm, 4, 1, fp);
            uint8_t ha = r.has_as ? 1 : 0;
            std::fwrite(&ha, 1, 1, fp);
            uint32_t sal = static_cast<uint32_t>(r.sa_tag.size());
            std::fwrite(&sal, 4, 1, fp);
            if (sal) std::fwrite(r.sa_tag.data(), 1, sal, fp);
        }
        std::fclose(fp);
        chunk_files_.push_back(cpath);
        buf_.clear();
    }
};

} // namespace stadia
