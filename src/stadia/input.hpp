// Reads and contigs: FASTA, FASTQ (plain, gzip, BGZF) and unaligned BAM, from files or from a pipe.
// A file is taken in pieces. Any thread can fetch and unpack a piece; the pieces are then joined in their order, and
// records are views into them: nothing is copied. Records may be of any length and may cross any number of pieces.
#pragma once
#include "bgzf.hpp"
#include <cctype>
#include <cerrno>
#include <deque>
#include <fcntl.h>
#include <map>
#include <sys/stat.h>
#ifdef __AVX2__
#include <immintrin.h>
#endif
namespace stadia {

struct Rec {
    std::string_view name, seq, qual;  // empty qual: none given
    std::string_view keep;             // of a BAM record: its tags as they are stored
};
struct Item {  // a record of text, or the bytes of a BAM record
    Rec r;
    const u8* bam = nullptr;
    u32 size = 0;
};
struct Block {  // some records of a file, or of two files of mates
    u64 no = 0, load = 0;
    std::vector<Item> r[2];
    std::vector<std::shared_ptr<Bytes>> hold;         // where the views point to
    std::vector<std::unique_ptr<std::string>> joined;  // records that were spread over several lines
};

namespace bam {
using bgzf::get;
inline size_t width(char type) {  // bytes of a value; 0: not of fixed size
    switch (type) {
        case 'A':
        case 'c':
        case 'C': return 1;
        case 's':
        case 'S': return 2;
        case 'i':
        case 'I':
        case 'f': return 4;
        default: return 0;
    }
}
// Calls f(tag as stored) for each tag; stops at the first one that makes no sense.
template <class F>
inline void tags(std::string_view t, F&& f) {
    while (t.size() > 3) {
        size_t n = 0;
        const char type = t[2];
        if (type == 'Z' || type == 'H') {
            const size_t z = t.find('\0', 3);
            if (z == t.npos) return;
            n = z + 1;
        } else if (type == 'B') {
            if (t.size() < 8 || !width(t[3])) return;
            n = 8 + size_t(get<u32>(t.data() + 4)) * width(t[3]);
        } else if (width(type)) n = 3 + width(type);
        if (!n || n > t.size()) return;
        f(t.substr(0, n));
        t.remove_prefix(n);
    }
}
// Bases of a stored read as letters.
inline void letters(const u8* s, size_t n, char* out) {
    static constexpr char L[17] = "=ACMGRSVTWYHKDBN";
    size_t i = 0;
#ifdef __AVX2__
    const __m256i t = _mm256_broadcastsi128_si256(_mm_loadu_si128(reinterpret_cast<const __m128i*>(L))), low = _mm256_set1_epi8(15);
    for (; i + 32 <= n; i += 32) {
        const __m256i x = _mm256_cvtepu8_epi16(_mm_loadu_si128(reinterpret_cast<const __m128i*>(s + i / 2)));
        const __m256i y = _mm256_and_si256(_mm256_or_si256(_mm256_srli_epi16(x, 4), _mm256_slli_epi16(x, 8)), low);
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(out + i), _mm256_shuffle_epi8(t, y));
    }
#endif
    for (; i < n; ++i) out[i] = L[i & 1 ? s[i / 2] & 15 : s[i / 2] >> 4];
}
inline char comp(char c) {
    static constexpr auto T = [] {
        std::array<char, 256> t{};
        for (int i = 0; i < 256; ++i) t[size_t(i)] = char(i);
        const char a[] = "ACGTRYKMBVDHUacgtrykmbvdhu", b[] = "TGCAYRMKVBHDAtgcayrmkvbhda";
        for (size_t i = 0; i + 1 < sizeof a; ++i) t[u8(a[i])] = b[i];
        return t;
    }();
    return T[u8(c)];
}
// Unpacks a BAM record. `text` holds bases and qualities; reads that were stored as aligned to the reverse strand are
// turned back into the direction in which they were sequenced.
inline Rec unpack(const u8* p, u32 size, std::string& text) {
    const size_t name = p[8], ops = get<u16>(p + 12), n = get<u32>(p + 16);
    const u16 flag = get<u16>(p + 14);
    const u8* const s = p + 32 + name + 4 * ops;
    const u8* const q = s + (n + 1) / 2;
    Rec r;
    r.name = {reinterpret_cast<const char*>(p + 32), name ? name - 1 : 0};
    r.keep = {reinterpret_cast<const char*>(q + n), size_t(p + size - (q + n))};
    text.resize(2 * n);
    char* const b = text.data();
    letters(s, n, b);
    const bool has = n && q[0] != 255;
    if (has)
        for (size_t i = 0; i < n; ++i) b[n + i] = char(std::min<int>(q[i], 93) + 33);
    if (flag & 16 && !(flag & 4)) {
        std::reverse(b, b + n);
        for (size_t i = 0; i < n; ++i) b[i] = comp(b[i]);
        std::reverse(b + n, b + 2 * n);
    }
    r.seq = {b, n};
    if (has) r.qual = {b + n, n};
    return r;
}
}  // namespace bam

// A gzip file, or plain text, read from front to back; for pipes and for gzip files that are not BGZF. It ends where a
// member ends whose length and check sum are right, and nowhere else.
class Gunzip {
    const int fd_;
    const std::string& path_;
    z_stream z_{};
    std::vector<u8> in_ = std::vector<u8>(1 << 20);
    bool first_ = true, plain_ = false, inside_ = false, over_ = false;
    bool block_ = false;  // the last member is a BGZF block that holds something: the end mark has to follow

    [[noreturn]] void bad(const char* what) const { die("cannot read " + path_ + ": " + what); }
    void more(size_t want) {  // at least `want` bytes, unless the file is over
        if (z_.avail_in >= want || over_) return;
        std::memmove(in_.data(), z_.next_in, z_.avail_in);
        z_.next_in = in_.data();
        while (z_.avail_in < want) {
            const ssize_t r = ::read(fd_, in_.data() + z_.avail_in, in_.size() - z_.avail_in);
            if (r < 0 && errno == EINTR) continue;
            if (r < 0) bad(std::strerror(errno));
            if (!r) {
                over_ = true;
                return;
            }
            z_.avail_in += uInt(r);
        }
    }

public:
    Gunzip(int fd, const std::string& path) : fd_(fd), path_(path) {
        z_.next_in = in_.data();
        if (::inflateInit2(&z_, 15 + 16) != Z_OK) die("not enough memory");
    }
    ~Gunzip() { ::inflateEnd(&z_); }
    Gunzip(const Gunzip&) = delete;
    Gunzip& operator=(const Gunzip&) = delete;

    size_t read(char* to, size_t n) {  // less than n only at the end
        size_t got = 0;
        while (got < n) {
            if (plain_) {
                more(1);
                const size_t k = std::min<size_t>(z_.avail_in, n - got);
                if (!k) break;
                std::memcpy(to + got, z_.next_in, k);
                z_.next_in += k;
                z_.avail_in -= uInt(k);
                got += k;
                continue;
            }
            if (!inside_) {  // between two members
                more(64);
                const bool zip = z_.avail_in > 1 && z_.next_in[0] == 0x1f && z_.next_in[1] == 0x8b;
                if (std::exchange(first_, false) && !zip) {
                    plain_ = true;
                    continue;
                }
                if (!zip) {
                    for (; z_.avail_in; more(1))  // zeros are padding, as on tapes
                        for (; z_.avail_in; ++z_.next_in, --z_.avail_in)
                            if (*z_.next_in) bad("damaged");
                    if (block_) bad("cut off, its end mark is missing");
                    break;
                }
                ::inflateReset(&z_);
                block_ = bgzf::frame(z_.next_in, z_.avail_in).size != 0;
                inside_ = true;
            }
            more(1);
            if (!z_.avail_in) bad("cut off");
            z_.next_out = reinterpret_cast<Bytef*>(to + got);
            z_.avail_out = uInt(std::min<size_t>(n - got, 1 << 30));
            const uInt room = z_.avail_out;
            const int e = ::inflate(&z_, Z_NO_FLUSH);
            got += room - z_.avail_out;
            if (e == Z_STREAM_END) {
                inside_ = false;
                block_ = block_ && z_.total_out;
            } else if (e != Z_OK && e != Z_BUF_ERROR) bad("damaged");
        }
        return got;
    }
};

class Stream {
public:
    struct Piece {
        u64 no = 0;
        std::shared_ptr<Bytes> buf;
        size_t beg = 0;
        u64 from = 0, to = 0;  // BGZF: file offsets of the first block and behind the last one
        bool last = false;
    };
    static constexpr size_t PLAIN = 4 << 20, PACKED = 1 << 20, FRONT = 256 << 10;  // bytes of a piece; space in front of it

    explicit Stream(const std::string& path) : path_(path) {
        fd_ = path == "-" ? ::dup(0) : ::open(path.c_str(), O_RDONLY | O_CLOEXEC);
        if (fd_ < 0) die("cannot open " + path);
        struct stat st {};
        const bool file = path != "-" && !::fstat(fd_, &st) && S_ISREG(st.st_mode);
        u8 h[64];
        const ssize_t got = file ? ::pread(fd_, h, sizeof h, 0) : 0;
        if (file && !got) {
            ended_ = done_ = true;
            return;
        }
        if (file && got > 1 && h[0] == 0x1f && h[1] == 0x8b) kind_ = bgzf::frame(h, size_t(got)).size ? BGZF : GZIP;
        else kind_ = file ? TEXT : GZIP;  // zlib passes plain text from a pipe on as it is
        if (kind_ == GZIP) {
            zip_ = std::make_unique<Gunzip>(fd_, path_);
        } else {
            size_ = u64(st.st_size);
            pieces_ = (size_ + step() - 1) / step();
            constexpr size_t MARK = sizeof bgzf::END;
            if (kind_ == BGZF && (size_ < MARK || (pull(reinterpret_cast<char*>(h), MARK, size_ - MARK), std::memcmp(h, bgzf::END, MARK))))
                die("cannot read " + path_ + ": cut off, its end mark is missing");
        }
#ifdef POSIX_FADV_SEQUENTIAL
        if (file) ::posix_fadvise(fd_, 0, 0, POSIX_FADV_SEQUENTIAL);
#endif
    }
    ~Stream() {
        if (fd_ >= 0) ::close(fd_);
    }
    Stream(const Stream&) = delete;
    Stream& operator=(const Stream&) = delete;

    const std::string& path() const { return path_; }
    const std::string& header() const { return header_; }  // of a BAM file, once its first piece has been parsed
    bool ended() const { return ended_; }                  // no records are left
    bool sequential() const { return kind_ == GZIP; }      // only one piece can be fetched at a time
    u64 bytes() const { return kind_ == TEXT ? size_ : 0; }

    // The three functions below are called by one thread at a time.
    bool open(size_t ahead) const { return !done_ && !(kind_ == GZIP && busy_) && claimed_ < joined_ + ahead; }  // is there a piece to fetch?
    u64 claimed() const { return claimed_; }
    u64 claim() {
        const u64 no = claimed_++;
        if (kind_ == GZIP) busy_ = true;
        else if (claimed_ == pieces_) done_ = true;
        return no;
    }
    void deliver(Piece&& p) {
        if (kind_ == GZIP) {
            busy_ = false;
            done_ |= p.last;
        }
        const u64 no = p.no;
        wait_.emplace(no, std::move(p));
    }
    bool ready() const { return !wait_.empty() && wait_.begin()->first == joined_; }  // the next piece in line is here
    Piece take() {
        Piece p = std::move(wait_.begin()->second);
        wait_.erase(wait_.begin());
        ++joined_;
        if (kind_ == BGZF) {
            if (p.from < p.to ? p.from != next_ : next_ < p.to) die("cannot read " + path_ + ": damaged");
            next_ = std::max(next_, p.to);
        }
        return p;
    }

    // Fetches and unpacks piece `no`; may run in many threads.
    Piece fetch(u64 no, bgzf::Codec& codec) {
        Piece p;
        p.no = no;
        p.buf = buffer();
        Bytes& b = *p.buf;
        b.n = p.beg = FRONT;
        if (kind_ == GZIP) {
            b.reserve(FRONT + PLAIN + 64);
            b.n += zip_->read(b.data() + b.n, PLAIN);
            p.last = b.n < FRONT + PLAIN;
            return p;
        }
        const u64 at = no * step(), end = std::min(size_, at + step());
        p.last = end == size_;
        if (kind_ == TEXT) {
            b.reserve(FRONT + (end - at) + 64);
            pull(b.data() + b.n, end - at, at);
            b.n += end - at;
            return p;
        }
        // blocks that start in [at,end)
        thread_local Bytes raw;
        const size_t have = size_t(std::min(size_, end + 3 * bgzf::MOST) - at);
        raw.reserve(have);
        pull(raw.data(), have, at);
        const u8* const s = reinterpret_cast<const u8*>(raw.data());
        size_t i = 0;
        if (no)
            for (; i < end - at; ++i) {  // the first place that looks like a block and is followed by one, or by the end
                const u8* const z = static_cast<const u8*>(std::memchr(s + i, 0x1f, size_t(end - at) - i));
                if (!z) {
                    i = size_t(end - at);
                    break;
                }
                i = size_t(z - s);
                size_t j = i;
                int links = 0;
                for (; links < 2 && j < have; ++links) {
                    const size_t k = bgzf::frame(s + j, have - j).size;
                    if (!k) break;
                    j += k;
                }
                if (links == 2 || (links && j == have && at + have == size_)) break;
            }
        p.from = at + i;
        b.reserve(FRONT + 4 * step());
        while (i < end - at) {
            const auto f = bgzf::frame(s + i, have - i);
            if (!f.size || i + f.size > have || !codec.open(s + i, f, b)) die("cannot read " + path_ + ": damaged or cut off");
            i += f.size;
        }
        p.to = at + i;
        return p;
    }

    // Appends the records that are complete to `out`, until they weigh `load`; at most `most` of them. Returns true if
    // it needs another piece to go on. One thread at a time.
    bool parse(Block& out, int side, u64 load, size_t most) {
        auto& R = out.r[side];
        bool used = false;
        const auto hold = [&] {
            if (used) out.hold.push_back(cur_);
        };
        while (R.size() < most && out.load < load) {
            if (ended_) return hold(), false;
            Item it;
            size_t n = 0;
            if (const size_t have = cur_ ? cur_->n - at_ : 0; cur_ && have >= need_) {
                n = bam_ || (!known_ && looks_bam()) ? stored(it) : text(it, out);
                if (!n && need_ <= have) need_ = 2 * have;  // a long record: not worth another look before
            }
            if (!n) {
                if (whole_) {
                    if (cur_ && (bam_ ? at_ < cur_->n : !blank())) die("incomplete record at the end of " + path_);
                    ended_ = true;
                    continue;
                }
                return hold(), true;
            }
            at_ += n;
            need_ = 0;
            used = true;
            if (it.bam || it.r.name.data()) {
                out.load += (it.bam ? get_length(it) : it.r.seq.size()) + 300;
                R.push_back(it);
            }
        }
        return hold(), false;
    }
    // Joins the next piece to what is left of the pieces before it.
    void join(Piece&& p) {
        whole_ = p.last;
        const size_t left = cur_ ? cur_->n - at_ : 0, more = p.buf->n - p.beg;
        if (left <= p.beg) {
            if (left) std::memcpy(p.buf->data() + p.beg - left, cur_->data() + at_, left);
            at_ = p.beg - left;
            cur_ = std::move(p.buf);
        } else {                       // a long record: its buffer doubles
            if (cur_.use_count() == 1) {
                cur_->put(p.buf->data() + p.beg, more);
            } else {
                auto b = std::make_shared<Bytes>();
                b->reserve(2 * (left + more));
                b->put(cur_->data() + at_, left);
                b->put(p.buf->data() + p.beg, more);
                cur_ = std::move(b);
                at_ = 0;
            }
        }
        if (whole_) need_ = 0;
    }

private:
    enum Kind { TEXT, BGZF, GZIP } kind_ = TEXT;
    std::string path_, header_;
    int fd_ = -1;
    std::unique_ptr<Gunzip> zip_;
    u64 size_ = 0, pieces_ = 0, claimed_ = 0, joined_ = 0, next_ = 0;
    bool busy_ = false, done_ = false, ended_ = false, whole_ = false, bam_ = false, known_ = false;
    std::mutex m_;
    std::vector<std::unique_ptr<Bytes>> spare_;  // buffers whose reads have been aligned; what holds such a buffer comes after them
    std::map<u64, Piece> wait_;
    std::shared_ptr<Bytes> cur_;
    size_t at_ = 0, need_ = 0;

    // A buffer that has served before, if there is one: getting megabytes from the system and giving them back stops all
    // threads for a moment.
    std::shared_ptr<Bytes> buffer() {
        std::unique_ptr<Bytes> b;
        {
            const std::lock_guard<std::mutex> l(m_);
            if (!spare_.empty()) {
                b = std::move(spare_.back());
                spare_.pop_back();
            }
        }
        if (!b) b = std::make_unique<Bytes>();
        return {b.release(), [this](Bytes* x) {
                    if (x->capacity() > 8 * PLAIN) return delete x;  // it has held a chromosome
                    const std::lock_guard<std::mutex> l(m_);
                    spare_.emplace_back(x);
                }};
    }

    u64 step() const { return kind_ == BGZF ? PACKED : PLAIN; }
    void pull(char* to, size_t n, u64 at) const {
        while (n) {
            const ssize_t r = ::pread(fd_, to, n, off_t(at));
            if (r < 0 && errno == EINTR) continue;
            if (r <= 0) die("cannot read " + path_);
            to += r;
            n -= size_t(r);
            at += u64(r);
        }
    }
    bool blank() const {
        for (size_t i = at_; i < cur_->n; ++i)
            if (!std::isspace(u8(cur_->data()[i]))) return false;
        return true;
    }
    static u64 get_length(const Item& i) { return bgzf::get<u32>(i.bam + 16); }
    bool looks_bam() {
        if (cur_->n - at_ < 4 && !whole_) return false;
        known_ = true;
        return bam_ = cur_->n - at_ >= 4 && !std::memcmp(cur_->data() + at_, "BAM\1", 4);
    }
    // Bytes of the next BAM record; 0: it is not complete yet. The header counts as a record without a name.
    size_t stored(Item& it) {
        const char* const p = cur_->data() + at_;
        const size_t have = cur_->n - at_;
        if (header_.empty()) {
            if (have < 12) return 0;
            const size_t t = bgzf::get<u32>(p + 4);
            if (have < 12 + t) return need_ = 12 + t, 0;
            size_t i = 12 + t;
            for (u32 n = bgzf::get<u32>(p + 8 + t); n--;) {
                if (have < i + 4) return 0;
                const size_t k = 8 + size_t(bgzf::get<u32>(p + i));
                if (have < i + k) return 0;
                i += k;
            }
            header_.assign(p + 8, t);
            if (header_.empty()) header_ = "\n";
            return i;
        }
        if (have < 4) return 0;
        const size_t n = bgzf::get<u32>(p);
        if (have < 4 + n) return need_ = 4 + n, 0;
        const u8* const b = reinterpret_cast<const u8*>(p) + 4;
        const u64 len = n < 32 ? 0 : bgzf::get<u32>(b + 16);
        if (n < 32 || 32 + u64(b[8]) + 4 * u64(bgzf::get<u16>(b + 12)) + (len + 1) / 2 + len > n) die("cannot read " + path_ + ": damaged record");
        if (!(bgzf::get<u16>(b + 14) & 0x900)) {
            it.bam = b;
            it.size = u32(n);
        }
        return 4 + n;
    }
    // The same for FASTA and FASTQ. Sequence and qualities may be spread over several lines.
    size_t text(Item& it, Block& out) {
        const char *const b = cur_->data() + at_, *const e = cur_->data() + cur_->n, *p = b;
        if (!known_ && !whole_) return 0;
        const auto line = [&](std::string_view& v) {  // false: the line is not complete yet
            const char* n = p < e ? static_cast<const char*>(std::memchr(p, '\n', size_t(e - p))) : nullptr;
            if (!n) {
                if (!whole_ || p >= e) return false;
                n = e;
            }
            v = {p, size_t(n - p)};
            if (!v.empty() && v.back() == '\r') v.remove_suffix(1);
            p = n < e ? n + 1 : e;
            return true;
        };
        std::string_view h, x;
        do {
            if (!line(h)) return 0;
        } while (h.empty());
        const char kind = h[0];
        if (kind != '@' && kind != '>') die("neither FASTA, FASTQ nor BAM: " + path_);
        // one line, or several joined; more(length so far): is there another one? 1 yes, 0 no, -1 not known yet
        const auto lines = [&](std::string_view& v, auto&& more) {
            std::string* j = nullptr;
            size_t n = 0, have = 0;
            for (int k; (k = more(have));) {
                if (k < 0 || !line(x)) return false;
                if (x.find_first_of(" \t") != x.npos) {  // spaces inside a sequence mean nothing
                    out.joined.push_back(std::make_unique<std::string>(x));
                    std::erase_if(*out.joined.back(), [](char c) { return c == ' ' || c == '\t'; });
                    x = *out.joined.back();
                }
                if (!n++) v = x;
                else {
                    if (!j) {
                        out.joined.push_back(std::make_unique<std::string>(v));
                        j = out.joined.back().get();
                    }
                    j->append(x);
                }
                have += x.size();
            }
            if (j) v = *j;
            return true;
        };
        const size_t made = out.joined.size();
        const auto open = [&] {
            out.joined.resize(made);
            return size_t(0);
        };
        std::string_view s, q;
        const char stop = kind == '@' ? '+' : '>';
        if (!lines(s, [&](size_t) { return p < e ? *p != stop : whole_ ? (kind == '@' ? -1 : 0) : -1; })) return open();
        if (kind == '@') {
            if (!line(x)) return open();
            bool first = true;
            if (!lines(q, [&](size_t have) { return std::exchange(first, false) || have < s.size() ? 1 : 0; })) return open();
            if (q.size() != s.size()) die("sequence and quality differ in length: read " + std::string(h.substr(1)) + " in " + path_);
        }
        it.r.name = h.substr(1, std::min(h.find_first_of(" \t"), h.size()) - 1);
        it.r.seq = s;
        it.r.qual = q;
        return size_t(p - b);
    }
};
}  // namespace stadia
