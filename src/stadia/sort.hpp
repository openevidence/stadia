// BAM records in the order of the reference, with an index, in bounded memory.
// Records are collected in slabs, one per thread. If they outgrow the memory they are given, all threads together write
// them to a temporary file as a sorted run, and the runs are merged at the end. The order of the records and the
// borders of the compressed blocks depend on the records alone, so the file is the same, byte for byte, whatever the
// number of threads and whatever went through the temporary file.
// A long record is compressed by the thread that has just made it and gets blocks of its own. Such records take a third of
// the memory, and in the end they are only put in their place. Repeats between neighbouring reads are lost to them, which
// makes the file about 1 % larger.
// Before the file is written, MAPQ is looked at once more, now that all reads of a place are at hand (see look.hpp).
#pragma once
#include "look.hpp"
namespace stadia {

struct Slab {  // records of one thread, back to back
    static constexpr size_t SIZE = 16 << 20;
    std::unique_ptr<Table<char>> b;
    size_t n = 0;
    std::vector<Entry> e;
};

// The index: which parts of the file hold the records of each window of the reference.
class FileIndex {
    struct Chunk {
        u64 beg, end;
    };
    struct Ref {
        std::map<u32, std::vector<Chunk>> bins;
        std::vector<u64> first;  // offset of the first record of each 16 kb
        u64 beg = ~0ULL, end = 0, placed = 0, other = 0;
        u32 last_bin = ~0u;
        std::vector<Chunk>* last_v = nullptr;
    };
    std::vector<Ref> ref_;
    u64 nowhere_ = 0;
    int depth_ = 5;

public:
    struct Mark {
        i32 ctg;
        i32 pos, end;
        u16 flag;
        u64 beg, fin;
    };
    explicit FileIndex(const Genome& g) : ref_(g.ctg.size()) {
        u64 most = 0;
        for (const auto& c : g.ctg) most = std::max(most, c.len);
        while (most > 1ULL << (14 + 3 * depth_)) ++depth_;
    }
    bool wide() const { return depth_ > 5; }  // contigs beyond 512 Mb do not fit into a BAI
    void add(const Mark& m) {
        if (m.ctg < 0) {
            ++nowhere_;
            return;
        }
        Ref& r = ref_[size_t(m.ctg)];
        ++(m.flag & 4 ? r.other : r.placed);
        r.beg = std::min(r.beg, m.beg);
        r.end = std::max(r.end, m.fin);
        const i64 end = std::max(m.pos + 1, m.end);
        const u32 bn = Writer::bin(m.pos, end, depth_);
        if (bn != r.last_bin) {
            r.last_bin = bn;
            r.last_v = &r.bins[bn];
        }
        auto& v = *r.last_v;
        if (!v.empty() && v.back().end >> 16 >= m.beg >> 16) v.back().end = m.fin;
        else v.push_back({m.beg, m.fin});
        const size_t a = size_t(m.pos >> 14), z = size_t((end - 1) >> 14);
        if (r.first.size() <= z) r.first.resize(z + 1, ~0ULL);
        for (size_t i = z + 1; i-- > a && r.first[i] == ~0ULL;) r.first[i] = m.beg;
    }
    Bytes bytes(bgzf::Codec& codec) {
        Bytes o;
        const u32 meta = u32(((1ULL << (3 * (depth_ + 1))) - 1) / 7 + 1);
        o.put(wide() ? "CSI\1" : "BAI\1", 4);
        if (wide()) {
            o.pod(i32(14));
            o.pod(i32(depth_));
            o.pod(i32(0));
        }
        o.pod(u32(ref_.size()));
        for (Ref& r : ref_) {
            const bool any = r.placed || r.other;
            for (size_t i = r.first.size(); i-- > 0;)  // a window without a start: where the next one starts
                if (r.first[i] == ~0ULL) r.first[i] = i + 1 < r.first.size() ? r.first[i + 1] : 0;
            o.pod(u32(r.bins.size() + any));
            const auto low = [&](u32 bin) {  // offset of the first record that overlaps the window of a bin
                int l = 0;
                u32 t = 0;
                while (l < depth_ && bin >= t + (1u << (3 * l))) t += 1u << (3 * l++);
                const size_t i = size_t(bin - t) << (3 * (depth_ - l));
                return i < r.first.size() ? r.first[i] : 0;
            };
            for (const auto& [bin, v] : r.bins) {
                o.pod(bin);
                if (wide()) o.pod(low(bin));
                o.pod(u32(v.size()));
                for (const Chunk& c : v) o.pod(c);
            }
            if (any) {
                o.pod(meta);
                if (wide()) o.pod(u64(0));
                o.pod(u32(2));
                o.pod(Chunk{r.beg, r.end});
                o.pod(Chunk{r.placed, r.other});
            }
            if (!wide()) {
                o.pod(u32(r.first.size()));
                o.put(r.first.data(), 8 * r.first.size());
            }
        }
        o.pod(nowhere_);
        if (!wide()) return o;
        Bytes z;
        for (size_t i = 0; i < o.n; i += bgzf::FILL) codec.block(o.data() + i, std::min(bgzf::FILL, o.n - i), z);
        z.put(bgzf::END, sizeof bgzf::END);
        return z;
    }
};

// Cuts a stream of records into blocks. A block ends when it is full and wherever the records enter another window of
// the reference, so that the windows can be written independently of each other, and before and behind a packed record.
struct Cutter {
    static constexpr int WINDOW = 20;
    static constexpr size_t LONG = 8192;  // bytes from which on a record has blocks of its own
    static u64 window(const Entry& e) { return e.contig() < 0 ? 1ULL << 62 | e.tie >> 56 : e.at >> WINDOW; }
};

class Sorter {
    const Genome& g_;
    Team& team_;
    std::string path_, tmp_;
    size_t budget_;
    std::vector<Slab> open_;  // one per thread
    std::vector<Slab> full_;
    std::vector<std::unique_ptr<Table<char>>> spare_;  // slabs to be used again
    std::mutex m_;
    std::atomic<size_t> used_{0};
    std::vector<bgzf::Codec> codec_;
    struct Made {
        Bytes packed, trace;
        std::vector<u64> differ;
    };
    std::vector<Made> made_;  // by each thread, of the record at hand
    // the temporary file
    struct Stored {
        u64 at = 0;
        u32 size = 0, raw = 0;
    };
    struct Lump : Look::Extent {
        u64 window = 0;
        Stored rec, trace;
        u32 n = 0;
        void lies(u64 at, size_t size) {  // the records there, and the traces behind `size` bytes of them
            rec.at += at;
            trace.at += at + size;
        }
    };  // sorted records of one window of one run, and their traces
    struct Head {
        u64 key, tie, at;
        u32 size;
        i32 end;
        u16 flag;
        u8 packed, mapq;
        float odds;
    };
    std::vector<std::vector<Lump>> run_;
    int spill_ = -1;
    u64 spilled_ = 0, records_ = 0;
    Look look_;
    std::mutex shed_;  // one thread at a time writes a run while others add records
    static constexpr size_t LUMP = 256 << 10;

    void open_spill() {
        if (spill_ >= 0) return;
        const std::string p = tmp_ + ".run";
        spill_ = ::open(p.c_str(), O_RDWR | O_CREAT | O_TRUNC | O_CLOEXEC, 0600);
        if (spill_ < 0) die("cannot write " + p);
        ::unlink(p.c_str());  // it disappears with the program
    }

    static u64 hash(const char* p, size_t n) {
        u64 h = 0x9E3779B97F4A7C15ULL ^ n, k = 0;
        for (; n >= 8; p += 8, n -= 8) {
            std::memcpy(&k, p, 8);
            h = (std::rotl(h, 23) ^ k) * 0xD6E8FEB86659FD93ULL;
        }
        k = 0;
        if (n) std::memcpy(&k, p, n);
        return mix64(h ^ k);
    }
    void put(int fd, const char* p, size_t n, u64 at) const {
        while (n) {
            const ssize_t w = ::pwrite(fd, p, n, off_t(at));
            if (w < 0 && errno == EINTR) continue;
            if (w <= 0) die("cannot write " + path_ + ": " + std::strerror(errno));
            p += w;
            n -= size_t(w);
            at += u64(w);
        }
    }
    void close_slab(Slab& s) {
        const std::lock_guard<std::mutex> l(m_);
        if (s.b) full_.push_back(std::move(s));
        s = Slab();
    }
    const char* keep(int t, const char* p, size_t n, const char* q = nullptr, size_t m = 0) {  // a copy of both that lasts until the next release
        Slab& s = open_[size_t(t)];
        if (!s.b || s.n + n + m > s.b->size()) {
            close_slab(s);
            {
                const std::lock_guard<std::mutex> l(m_);
                if (n + m <= Slab::SIZE && !spare_.empty()) {
                    s.b = std::move(spare_.back());
                    spare_.pop_back();
                }
            }
            if (!s.b) {
                s.b = std::make_unique<Table<char>>();
                s.b->create(std::max(n + m, Slab::SIZE));
            }
            used_ += s.b->size();
        }
        char* const to = s.b->data() + s.n;
        std::memcpy(to, p, n);
        if (m) std::memcpy(to + n, q, m);
        s.n += n + m;
        return to;
    }
    // All collected records in their final order, sorted by all threads. The table is not cleared first: one thread would do that.
    void collect(Table<Entry>& all) {
        for (Slab& s : open_) close_slab(s);
        size_t n = 0;
        for (const Slab& s : full_) n += s.e.size();
        all.create(n);
        if (!n) return;
        const size_t parts = team_.size() > 1 ? std::max<size_t>(1, std::min<size_t>(n / 1024, size_t(team_.size()) * 8)) : 1;
        if (parts == 1) {
            size_t i = 0;
            for (const Slab& s : full_) {
                if (!s.e.empty()) std::memcpy(all.data() + i, s.e.data(), s.e.size() * sizeof(Entry));
                i += s.e.size();
            }
            std::sort(all.data(), all.data() + n);
            return;
        }
        std::vector<Entry> pick;  // borders between the parts, from a sample
        const size_t step = std::max<size_t>(1, n / (parts * 32));
        size_t k = 0;
        for (const Slab& s : full_)
            for (const Entry& e : s.e)
                if (k++ % step == 0) pick.push_back(e);
        std::sort(pick.begin(), pick.end());
        std::vector<Entry> border;
        std::vector<u64> border_key;
        border.reserve(parts - 1);
        border_key.reserve(parts - 1);
        for (size_t i = 1; i < parts; ++i) {
            border.push_back(pick[i * pick.size() / parts]);
            border_key.push_back(border.back().key);
        }

        // Slabs are counted in groups, so that the table of counts stays small.
        const size_t n_slabs = full_.size();
        const size_t G = std::max<size_t>(1, std::min<size_t>(n_slabs, size_t(team_.size()) * 2));
        std::vector<std::vector<u32>> where(n_slabs);
        std::vector<size_t> count_bm(parts * G, 0);  // records of group g in part b: count_bm[b * G + g]
        team_.each(G, [&](size_t g, int) {
            const size_t s0 = n_slabs * g / G, s1 = n_slabs * (g + 1) / G;
            std::vector<size_t> loc(parts, 0);
            const u64* const bk = border_key.data();
            const size_t nb = border_key.size();
            for (size_t s = s0; s < s1; ++s) {
                auto& w = where[s];
                w.resize(full_[s].e.size());
                for (size_t i = 0; i < full_[s].e.size(); ++i) {
                    const Entry& ei = full_[s].e[i];
                    size_t b = size_t(std::lower_bound(bk, bk + nb, ei.key) - bk);
                    while (b < nb && bk[b] == ei.key && !(ei < border[b])) ++b;
                    w[i] = u32(b);
                    ++loc[b];
                }
            }
            for (size_t b = 0; b < parts; ++b) count_bm[b * G + g] = loc[b];
        });
        std::vector<size_t> start(parts + 1, 0);
        size_t at = 0;
        for (size_t b = 0; b < parts; ++b) {
            start[b] = at;
            size_t* row = count_bm.data() + b * G;
            for (size_t g = 0; g < G; ++g) at += std::exchange(row[g], at);
        }
        start[parts] = at;
        team_.each(G, [&](size_t g, int) {
            const size_t s0 = n_slabs * g / G, s1 = n_slabs * (g + 1) / G;
            std::vector<size_t> dst(parts);
            for (size_t b = 0; b < parts; ++b) dst[b] = count_bm[b * G + g];
            for (size_t s = s0; s < s1; ++s) {
                const auto& w = where[s];
                const auto& es = full_[s].e;
                for (size_t i = 0; i < w.size(); ++i) all[dst[w[i]]++] = es[i];
            }
        });
        team_.each(parts, [&](size_t b, int) { std::sort(all.data() + start[b], all.data() + start[b + 1]); });
    }
    static std::vector<size_t> lumps(const Entry* all, size_t n) {  // borders of the lumps, and n behind them
        std::vector<size_t> cut;
        size_t load = 0;
        for (size_t i = 0; i < n; ++i) {
            if (!i || load > LUMP || Cutter::window(all[i]) != Cutter::window(all[i - 1])) {
                cut.push_back(i);
                load = 0;
            }
            load += all[i].size + sizeof(Head);
        }
        cut.push_back(n);
        return cut;
    }
    struct Press {
        Bytes raw, trace, z, y;  // records and their traces, and both compressed
    };
    Lump lump(const Entry* a, const Entry* b, int t, Press& w) {  // appended to z and y; noted by thread t
        Lump l;
        l.window = Cutter::window(*a);
        l.rec.at = w.z.n;
        l.trace.at = w.y.n;
        l.n = u32(b - a);
        w.raw.n = w.trace.n = 0;
        size_t packed = 0;
        for (const Entry* e = a; e < b; ++e) {
            if (e->packed) packed += e->size;
            const Head h{e->key, e->tie, e->at, e->size, e->end, e->flag, e->packed, e->mapq, e->odds};
            w.raw.pod(h);
            w.raw.put(e->p, e->size);
            l.take(*e);
            look_.note(*e, t);
            if (!e->tells()) continue;
            w.trace.pod(h);
            w.trace.put(e->p + e->size, Look::Trace::size(e->p + e->size));
        }
        bgzf::Codec& c = codec_[size_t(t)];
        for (size_t i = 0; i < w.raw.n; i += bgzf::FILL) c.block(w.raw.data() + i, std::min(bgzf::FILL, w.raw.n - i), w.z, 2 * packed > w.raw.n);
        for (size_t i = 0; i < w.trace.n; i += bgzf::FILL) c.block(w.trace.data() + i, std::min(bgzf::FILL, w.trace.n - i), w.y);
        if (w.raw.n >> 32 || w.trace.n >> 32) die("record too long");
        l.rec.size = u32(w.z.n - l.rec.at);
        l.rec.raw = u32(w.raw.n);
        l.trace.size = u32(w.y.n - l.trace.at);
        l.trace.raw = u32(w.trace.n);
        return l;
    }
    void release(bool keep = true) {
        team_.each(full_.size(), [&](size_t i, int) {
            full_[i].e = {};
            if (!keep || full_[i].b->size() > Slab::SIZE) full_[i].b.reset();
        });
        if (keep) {
            for (Slab& s : full_)
                if (s.b) spare_.push_back(std::move(s.b));
        } else {
            team_.each(spare_.size(), [&](size_t i, int) { spare_[i].reset(); });
            spare_.clear();
        }
        full_.clear();
        used_ = 0;
    }

    // Blocks that follow each other in the file: made by one thread, moved to their place when it is known.
    struct Piece {
        Bytes z;
        std::vector<FileIndex::Mark> mark;  // offsets relative to the start of the piece
        size_t memory() const { return z.n + mark.size() * sizeof(FileIndex::Mark); }
    };
    class Maker {  // a stream of records becomes blocks
        bgzf::Codec& codec_;
        Bytes raw_;

    public:
        Piece out;
        explicit Maker(bgzf::Codec& c) : codec_(c) { raw_.reserve(bgzf::FILL); }
        void flush() {
            if (!raw_.n) return;
            codec_.block(raw_.data(), raw_.n, out.z);
            raw_.n = 0;
        }
        void add(const Entry& e, const char* p) {
            if (e.packed) {
                flush();
                const u64 beg = u64(out.z.n) << 16;
                out.z.put(p, e.size);
                out.mark.push_back({e.contig(), i32(e.pos()), e.end, e.flag, beg, u64(out.z.n) << 16});
                return;
            }
            if (raw_.n && raw_.n + e.size > bgzf::FILL) flush();
            const u64 beg = u64(out.z.n) << 16 | raw_.n;
            for (size_t i = 0; i < e.size;) {
                if (raw_.n == bgzf::FILL) flush();
                const size_t k = std::min(e.size - i, bgzf::FILL - raw_.n);
                raw_.put(p + i, k);
                i += k;
            }
            out.mark.push_back({e.contig(), i32(e.pos()), e.end, e.flag, beg, u64(out.z.n) << 16 | raw_.n});
        }
    };
    // Pieces of a file, finished by many threads in any order. Where a piece goes is known once all before it have their
    // length; whoever brings the missing one also writes those that waited for it. Nobody waits, unless those that wait for
    // their place take up all the memory that they are given. The work is taken up in order, so there is always a thread
    // whose turn it is.
    class Ordered {
        struct Slot {
            Piece p;
            bool ready = false;
        };
        const Sorter& s_;
        const int fd_;
        std::mutex m_;
        std::condition_variable room_;
        std::vector<Slot> slot_;
        size_t next_ = 0, held_ = 0;
        int asleep_ = 0;
        std::vector<Bytes> spare_;  // memory of pieces that have been written, where it is asked for
        size_t reuse_ = 0;
        struct Ready {
            Bytes z;
            u64 to;
            size_t size;
        };
        void write(std::vector<Ready>& go) {  // they count as waiting until they are written: a disk may be slower than all threads
            for (Ready& x : go) {
                s_.put(fd_, x.z.data(), x.z.n, x.to);
                const std::lock_guard<std::mutex> l(m_);
                held_ -= x.size;
                if (spare_.size() < reuse_) spare_.push_back(std::move(x.z));
                else Bytes().swap(x.z);
                if (asleep_) room_.notify_all();
            }
        }
        void take(std::vector<Ready>& go, auto& placed) {  // the pieces whose place is known now
            while (slot_[next_ % slot_.size()].ready) {
                Slot& x = slot_[next_ % slot_.size()];
                x.ready = false;
                const size_t size = x.p.memory();
                placed(next_, x.p, at);
                go.push_back({std::move(x.p.z), at, size});
                at += go.back().z.n;
                ++next_;
            }
        }
        void sleep(std::unique_lock<std::mutex>& l, const auto& until) {
            ++asleep_;
            room_.wait(l, until);
            --asleep_;
        }

    public:
        u64 at;
        Ordered(const Sorter& s, int fd, u64 start) : s_(s), fd_(fd), slot_(size_t(s.team_.size()) * 16 + 16), at(start) {}
        template <class F>
        void put(size_t no, Piece&& p, F&& placed) {  // placed(number, piece, its offset): called in the order of the pieces
            std::vector<Ready> go;
            {
                std::unique_lock<std::mutex> l(m_);
                const size_t size = p.memory();
                sleep(l, [&] { return no == next_ || (no < next_ + slot_.size() && held_ + size <= s_.budget_); });
                Slot& mine = slot_[no % slot_.size()];
                mine.p = std::move(p);
                mine.ready = true;
                held_ += size;
                take(go, placed);
                if (asleep_ && !go.empty()) room_.notify_all();
            }
            write(go);
        }
        Bytes memory() {
            const std::lock_guard<std::mutex> l(m_);
            reuse_ = size_t(s_.team_.size());
            if (spare_.empty()) return {};
            Bytes z = std::move(spare_.back());
            spare_.pop_back();
            z.n = 0;
            return z;
        }
        // The beginning of piece `no`, which has grown too long to be held as a whole; waits for its turn.
        template <class F>
        void begin(size_t no, Piece& p, F&& placed) {
            u64 to;
            {
                std::unique_lock<std::mutex> l(m_);
                sleep(l, [&] { return no == next_; });
                placed(no, p, at);
                to = at;
                at += p.z.n;
            }
            s_.put(fd_, p.z.data(), p.z.n, to);
            p.z.n = 0;
            p.mark.clear();
        }
    };

public:
    Sorter(const Genome& g, Team& team, const std::string& path, size_t budget)
        : g_(g), team_(team), path_(path), tmp_(path + ".tmp." + std::to_string(::getpid())), budget_(budget), open_(size_t(team.size())), codec_(size_t(team.size())), made_(size_t(team.size())), look_(g, team) {
        for (const auto& c : g.ctg)
            if (c.len >> 31) die("contig " + c.name + " is longer than 2^31 - 1 bases, which BAM cannot hold: write SAM or PAF");
    }
    ~Sorter() {
        if (spill_ >= 0) ::close(spill_);
    }

    bool full() const { return used_.load(std::memory_order_relaxed) > budget_; }
    size_t runs() const { return run_.size(); }
    void add(int t, const char* const rec, const size_t len, const Claim& claim = {}) {  // a record in BAM form
        using bgzf::get;
        const i32 ctg = get<i32>(rec + 4), pos = get<i32>(rec + 8);
        const u16 ops = get<u16>(rec + 16);
        Entry e;
        e.flag = get<u16>(rec + 18);
        e.key = Entry::NOWHERE;
        e.at = 0;
        i64 end = i64(pos) + 1;
        if (ctg >= 0) {
            e.at = g_.ctg[size_t(ctg)].off + u64(pos);
            e.key = (u64(ctg) + 1) << 33 | u64(pos + 1) << 1 | u64(e.flag >> 4 & 1);
            i64 k = 0;
            const char* c = rec + 36 + u8(rec[12]);
            for (u32 i = 0; i < ops; ++i, c += 4)
                if (const u32 v = get<u32>(c); 0x18Du >> (v & 15) & 1) k += v >> 4;  // M, D, N, = and X
            end = pos + std::max<i64>(k, 1);
        }
        e.tie = hash(rec, len);
        e.end = i32(end);
        e.mapq = claim.mapq;
        e.odds = claim.odds;
        auto& [packed, trace, differ] = made_[size_t(t)];
        Look::Trace::make(e, rec, differ, trace);
        e.packed = len >= Cutter::LONG;
        if (e.packed) Entry::pack(rec, len, codec_[size_t(t)], packed);
        e.size = u32(e.packed ? packed.n : len);
        e.p = keep(t, e.packed ? packed.data() : rec, e.size, trace.data(), trace.n);
        open_[size_t(t)].e.push_back(e);
    }

    // Writes what has been collected to the temporary file. Called while no other thread adds records.
    void spill() {
        open_spill();
        Table<Entry> all;
        collect(all);
        const std::vector<size_t> cut = lumps(all.data(), all.size());
        std::vector<Lump> L(cut.size() - 1);
        std::atomic<u64> at{spilled_};
        // Lumps written at once: a file takes large pieces much faster. All threads together hold a quarter of the memory given.
        const size_t together = std::clamp<size_t>(budget_ / (4 * LUMP * size_t(team_.size())), 1, 16);
        team_.each((L.size() + together - 1) / together, [&](size_t g, int t) {
            thread_local Press w;
            w.z.n = w.y.n = 0;
            const size_t from = g * together, to = std::min(L.size(), from + together);
            for (size_t k = from; k < to; ++k) L[k] = lump(all.data() + cut[k], all.data() + cut[k + 1], t, w);
            const u64 where = at.fetch_add(w.z.n + w.y.n);
            for (size_t k = from; k < to; ++k) L[k].lies(where, w.z.n);
            put(spill_, w.z.data(), w.z.n, where);
            put(spill_, w.y.data(), w.y.n, where + w.z.n);
        });
        spilled_ = at;
        records_ += all.size();
        Look::reach(L);
        run_.push_back(std::move(L));
        release();
    }
    // The same by thread t alone, while the others go on adding records: what one contig gives can outgrow the memory given long
    // before all threads have come to the end of theirs. Slabs that are still open stay, and a run is worth its while.
    void shed(int t) {
        if (!full()) return;
        const std::lock_guard<std::mutex> one(shed_);
        std::vector<Slab> take;
        size_t size = 0;
        {
            const std::lock_guard<std::mutex> l(m_);
            for (const Slab& s : full_) size += s.b->size();
            if (!full() || size < std::max(2 * Slab::SIZE, budget_ / 4)) return;
            take.swap(full_);
        }
        std::vector<Entry> all;
        for (const Slab& s : take) all.insert(all.end(), s.e.begin(), s.e.end());
        std::sort(all.begin(), all.end());
        open_spill();
        const std::vector<size_t> cut = lumps(all.data(), all.size());
        std::vector<Lump> L;
        Press w;
        for (size_t k = 0; k + 1 < cut.size(); ++k) {
            w.z.n = w.y.n = 0;
            L.push_back(lump(all.data() + cut[k], all.data() + cut[k + 1], t, w));
            L.back().lies(spilled_, w.z.n);
            put(spill_, w.z.data(), w.z.n, spilled_);
            put(spill_, w.y.data(), w.y.n, spilled_ + w.z.n);
            spilled_ += w.z.n + w.y.n;
        }
        records_ += all.size();
        Look::reach(L);
        run_.push_back(std::move(L));
        used_ -= size;
    }
    void slim(int t) {
        if (made_[size_t(t)].packed.capacity() > KEPT) made_[size_t(t)] = Made();
    }

    void finish(const std::string& header) {
        Temporary::add(tmp_);
        const int fd = ::open(tmp_.c_str(), O_RDWR | O_CREAT | O_TRUNC | O_CLOEXEC, 0666);
        if (fd < 0) die("cannot write " + path_);
        FileIndex index(g_);
        u64 start = 0;
        {
            Bytes h, z;
            h.put("BAM\1", 4);
            h.pod(u32(header.size()));
            h.put(header.data(), header.size());
            h.pod(u32(g_.ctg.size()));
            for (const auto& c : g_.ctg) {
                h.pod(u32(c.name.size() + 1));
                h.put(c.name.c_str(), c.name.size() + 1);
                h.pod(u32(c.len));
            }
            for (size_t i = 0; i < h.n; i += bgzf::FILL) codec_[0].block(h.data() + i, std::min(bgzf::FILL, h.n - i), z);
            put(fd, z.data(), z.n, 0);
            start = z.n;
        }
        u64 end;
        if (run_.empty()) end = from_memory(fd, start, index);
        else {
            spill();
            look_.look(run_, [&](size_t r, size_t k, Look::Part& p, int t) {
                thread_local Bytes z, raw;
                unpack(run_[r][k].trace, codec_[size_t(t)], z, raw);
                for (size_t i = 0; i < raw.n; i += Look::Trace::size(raw.data() + i)) {
                    const Entry e = entry(bgzf::get<Head>(raw.data() + i), nullptr);
                    i += sizeof(Head);
                    p.add(e, raw.data() + i);
                }
            });
            end = from_file(fd, start, index);
            release(false);
        }
        put(fd, reinterpret_cast<const char*>(bgzf::END), sizeof bgzf::END, end);
        if (::close(fd)) die("cannot write " + path_);
        const std::string name = path_ + (index.wide() ? ".csi" : ".bai"), half = tmp_ + ".idx";
        Temporary::add(half);
        const Bytes b = index.bytes(codec_[0]);
        const int fi = ::open(half.c_str(), O_WRONLY | O_CREAT | O_TRUNC | O_CLOEXEC, 0666);
        if (fi < 0) die("cannot write " + name);
        put(fi, b.data(), b.n, 0);
        // An earlier file of this name goes first: replacing it in one step makes ext4 write all of the new one to disk at once.
        if (::close(fi)) die("cannot write " + name);
        for (const char* const e : {"", ".bai", ".csi"}) ::unlink((path_ + e).c_str());
        if (::rename(tmp_.c_str(), path_.c_str()) || ::rename(half.c_str(), name.c_str())) die("cannot write " + path_);
        Temporary::keep(tmp_);
        Temporary::keep(half);
    }

private:
    // Everything is in memory. The borders of all blocks follow from the lengths of the records alone, so any number of
    // threads can work on one deep window.
    u64 from_memory(int fd, u64 start, FileIndex& index) {
        Table<Entry> all;
        collect(all);
        if (!all.size()) {
            release(false);
            return start;
        }
        // The second look, at 32 neighbouring records at once.
        constexpr size_t SOME = 32, TURN = 128;
        std::vector<std::vector<Look::Extent>> some(1);
        some[0].resize((all.size() + SOME - 1) / SOME);
        const auto each = [&](size_t k, auto&& f) {
            for (size_t i = SOME * k; i < std::min(all.size(), SOME * (k + 1)); ++i) f(all[i]);
        };
        team_.each((some[0].size() + TURN - 1) / TURN, [&](size_t w, int t) {
            for (size_t k = TURN * w; k < std::min(some[0].size(), TURN * (w + 1)); ++k)
                each(k, [&](const Entry& e) {
                    some[0][k].take(e);
                    look_.note(e, t);
                });
        });
        Look::reach(some[0]);
        look_.look(some, [&](size_t, size_t k, Look::Part& p, int) { each(k, [&](const Entry& e) { p.add(e, e.p + e.size); }); });
        team_.each((some[0].size() + 7) / 8, [&](size_t g, int t) {
            Look::Pen pen(look_);
            for (size_t k = 8 * g; k < std::min(some[0].size(), 8 * (g + 1)); ++k)
                each(k, [&](Entry& e) {
                    if (pen.write(e, codec_[size_t(t)])) e.p = keep(t, e.p, e.size);
                });
        });
        struct Start {
            size_t i;      // first record that has a part in the block
            u32 skip, n;   // bytes of it that lie before the block, bytes in the block; a packed record: 0, 0
        };
        static constexpr u32 PACKED_MARK = 1u << 31;
        // Stretches of records that begin with a new block, so that all threads can find the borders.
        const size_t want_chunks = std::min<size_t>(size_t(team_.size()) * 4, all.size());
        std::vector<size_t> seg{0};
        for (size_t c = 1; c < want_chunks; ++c) {
            size_t p = all.size() * c / want_chunks;
            if (p <= seg.back()) continue;
            while (p < all.size() && !all[p].packed && Cutter::window(all[p]) == Cutter::window(all[p - 1])) ++p;
            if (p < all.size()) seg.push_back(p);
        }
        const size_t n_seg = seg.size();
        seg.push_back(all.size());
        std::vector<std::vector<Start>> sub_blk(n_seg);
        std::vector<u64> sub_load(n_seg, 0);
        team_.each(n_seg, [&](size_t s, int) {
            auto& sb = sub_blk[s];
            const size_t i0 = seg[s], i1 = seg[s + 1];
            sb.reserve(i1 - i0);
            u64 ld = 0;
            for (size_t i = i0; i < i1; ++i) {
                const u32 size = all[i].size;
                if (all[i].packed) {
                    sb.push_back({i, PACKED_MARK, size});
                    ld += size;
                    continue;
                }
                if (i == i0 || all[i - 1].packed || sb.back().n + size > bgzf::FILL || Cutter::window(all[i]) != Cutter::window(all[i - 1]))
                    sb.push_back({i, 0, 0});
                for (u32 k = 0; k < size;) {
                    if (sb.back().n == bgzf::FILL) sb.push_back({i, k, 0});
                    const u32 m = u32(std::min<size_t>(size - k, bgzf::FILL - sb.back().n));
                    sb.back().n += m;
                    k += m;
                }
            }
            for (const Start& b : sb)
                if (!all[b.i].packed) ld += b.n / 3;
            sub_load[s] = ld;
        });
        std::vector<size_t> blk_off(n_seg + 1, 0);
        u64 total = 0;
        for (size_t s = 0; s < n_seg; ++s) {
            blk_off[s + 1] = blk_off[s] + sub_blk[s].size();
            total += sub_load[s];
        }
        Table<Start> blk;
        blk.create(blk_off[n_seg]);
        const size_t n_blk = blk_off[n_seg];
        team_.each(n_seg, [&](size_t s, int) {
            if (!sub_blk[s].empty()) std::memcpy(blk.data() + blk_off[s], sub_blk[s].data(), sub_blk[s].size() * sizeof(Start));
            sub_blk[s] = {};
        });

        // Pieces of the file: large ones, since a file takes its data from one thread at a time, but enough of them for all.
        const u64 most = std::clamp<u64>(total / (size_t(team_.size()) * 4), 256 << 10, 16 << 20);
        std::vector<size_t> cut{0};
        u64 held = 0;
        for (size_t j = 0; j < n_blk; ++j) {
            if (held >= most) {
                cut.push_back(j);
                held = 0;
            }
            Start& bj = blk[j];
            if (bj.skip & PACKED_MARK) {
                held += bj.n;
                bj.skip = bj.n = 0;
            } else {
                held += bj.n / 3;
            }
        }
        const size_t groups = n_blk ? cut.size() : 0;
        cut.push_back(n_blk);

        // First what is not packed yet is compressed. Then the length of every piece is known, and so is its place.
        Table<u64> off;
        off.create(n_blk + 1);
        std::vector<Bytes> made_z(groups);
        std::vector<u64> group_len(groups, 0);
        std::atomic<size_t> next_comp{0};
        team_.run([&](int t) {
            Bytes raw;
            for (size_t k; (k = next_comp.fetch_add(1, std::memory_order_relaxed)) < groups;) {
                const size_t a = cut[k], b = cut[k + 1];
                Bytes& pz = made_z[k];
                u64 n = 0, packed = 0;
                for (size_t j = a; j < b; ++j) {
                    off[j] = n;
                    if (const Entry& e = all[blk[j].i]; e.packed) {
                        n += e.size;
                        packed += e.size;
                        continue;
                    }
                    raw.n = 0;
                    size_t i = blk[j].i, skip = blk[j].skip;
                    while (raw.n < blk[j].n) {
                        const size_t m = std::min<size_t>(all[i].size - skip, blk[j].n - raw.n);
                        raw.put(all[i].p + skip, m);
                        ++i;
                        skip = 0;
                    }
                    codec_[size_t(t)].block(raw.data(), raw.n, pz);
                    n = packed + pz.n;
                }
                group_len[k] = n;
            }
        });

        std::vector<u64> group_at(groups + 1, start);
        for (size_t k = 0; k < groups; ++k) group_at[k + 1] = group_at[k] + group_len[k];
        const u64 total_end = group_at[groups];
        off[n_blk] = total_end;
        team_.each(groups, [&](size_t k, int) {
            const u64 base = group_at[k];
            for (size_t j = cut[k]; j < cut[k + 1]; ++j) off[j] += base;
        });
        if (total_end > start) {
#ifdef __linux__
            if (::fallocate(fd, 0, off_t(start), off_t(total_end - start)) != 0)
#endif
                if (::ftruncate(fd, off_t(total_end))) {}  // only for speed: writing extends the file as well
        }

        // The index, contig by contig.
        std::vector<size_t> part;
        for (size_t i = 0; i < all.size();) {
            part.push_back(i);
            const u64 last = all[i].key == Entry::NOWHERE ? Entry::NOWHERE : (all[i].key >> 33 << 33 | ((1ULL << 33) - 1));
            i = size_t(std::upper_bound(all.data() + i, all.data() + all.size(), last, [](u64 k, const Entry& e) { return k < e.key; }) - all.data());
        }
        part.push_back(all.size());
        const size_t n_parts = part.size() - 1;

        auto build_part = [&](size_t c) {
            size_t i = part[c];
            size_t j = size_t(std::upper_bound(blk.data(), blk.data() + n_blk, i, [](size_t x, const Start& s) { return x < s.i; }) - blk.data()) - 1;
            while (blk[j].i == i && blk[j].skip) --j;
            u32 in = 0;
            for (size_t r = blk[j].i; r < i; ++r) in += all[r].size - (r == blk[j].i ? blk[j].skip : 0);
            for (; i < part[c + 1]; ++i) {
                const Entry& e = all[i];
                if (j + 1 < n_blk && blk[j + 1].i == i && !blk[j + 1].skip) {
                    ++j;
                    in = 0;
                }
                if (e.packed) {
                    index.add({e.contig(), i32(e.pos()), e.end, e.flag, off[j] << 16, (off[j] + e.size) << 16});
                    continue;
                }
                const u64 beg = off[j] << 16 | in;
                for (u32 k = e.size; k;) {
                    if (in == bgzf::FILL) {
                        ++j;
                        in = 0;
                    }
                    const u32 m = std::min(k, blk[j].n - in);
                    in += m;
                    k -= m;
                }
                index.add({e.contig(), i32(e.pos()), e.end, e.flag, beg, off[j] << 16 | in});
            }
        };

        // A file takes data three times as fast from the thread's own cache as from memory. So records that are packed already
        // are brought together at the last moment, by the thread that writes them. Few threads keep the file busy; the others
        // make the index meanwhile.
        const int max_writers = int(std::clamp<size_t>(budget_ / (32 << 20), 2, 16));
        std::atomic<size_t> next_write{0}, next_idx{0};
        team_.run([&](int t) {
            if (t >= max_writers) {
                for (size_t c; (c = next_idx.fetch_add(1, std::memory_order_relaxed)) < n_parts;) build_part(c);
                return;
            }
            Bytes whole;
            for (size_t k; (k = next_write.fetch_add(1, std::memory_order_relaxed)) < groups;) {
                const size_t a = cut[k], b = cut[k + 1];
                const u64 to = group_at[k], n = group_len[k];
                Bytes& pz = made_z[k];
                if (pz.n == n) {
                    put(fd, pz.data(), pz.n, to);
                    pz = {};
                    continue;
                }
                whole.n = 0;
                whole.reserve(n);
                const char* made = pz.data();
                for (size_t j = a; j < b; ++j)
                    if (const Entry& e = all[blk[j].i]; e.packed) whole.put(e.p, e.size);
                    else {
                        const size_t m = size_t((j + 1 < b ? off[j + 1] : to + n) - off[j]);
                        whole.put(made, m);
                        made += m;
                    }
                pz = {};
                put(fd, whole.data(), whole.n, to);
            }
            for (size_t c; (c = next_idx.fetch_add(1, std::memory_order_relaxed)) < n_parts;) build_part(c);
        });
        release(false);
        team_.each(3, [&](size_t k, int) {
            if (k == 0) all.clear();
            else if (k == 1) blk.clear();
            else off.clear();
        });
        return total_end;
    }

    static Entry entry(const Head& h, const char* p) { return {h.key, h.tie, h.at, p, h.size, h.end, h.flag, h.packed != 0, h.mapq, h.odds}; }
    void unpack(const Stored& l, bgzf::Codec& c, Bytes& z, Bytes& raw) const {
        z.n = raw.n = 0;
        z.reserve(l.size);
        for (size_t k = 0; k < l.size;) {
            const ssize_t r = ::pread(spill_, z.data() + k, l.size - k, off_t(l.at + k));
            if (r < 0 && errno == EINTR) continue;
            if (r <= 0) die("cannot read the temporary file of " + path_);
            k += size_t(r);
        }
        const u8* const p = reinterpret_cast<const u8*>(z.data());
        for (size_t k = 0; k < l.size;) {
            const auto f = bgzf::frame(p + k, l.size - k);
            if (!f.size || k + f.size > l.size || !c.open(p + k, f, raw)) die("the temporary file of " + path_ + " is damaged");
            k += f.size;
        }
        if (raw.n != l.raw) die("the temporary file of " + path_ + " is damaged");
    }
    class Cursor {  // the records of one window of one run, in order
        const Sorter& s_;
        bgzf::Codec& c_;
        const Lump *l_, *end_;
        Bytes z_, raw_;
        size_t at_ = 0;
        u32 left_ = 0;

    public:
        Entry e{};
        Cursor(const Sorter& s, bgzf::Codec& c, const Lump* a, const Lump* b) : s_(s), c_(c), l_(a), end_(b) {}
        bool next() {
            if (!left_) {
                if (l_ == end_) return false;
                const Lump& l = *l_++;
                at_ = 0;
                s_.unpack(l.rec, c_, z_, raw_);
                left_ = l.n;
            }
            const Head h = bgzf::get<Head>(raw_.data() + at_);
            e = entry(h, raw_.data() + at_ + sizeof(Head));
            at_ += sizeof(Head) + h.size;
            --left_;
            return true;
        }
    };
    u64 from_file(int fd, u64 start, FileIndex& index) {
        std::vector<u64> win;
        for (const auto& r : run_)
            for (const Lump& l : r) win.push_back(l.window);
        std::sort(win.begin(), win.end());
        win.erase(std::unique(win.begin(), win.end()), win.end());
        std::atomic<size_t> next{0};
        std::atomic<u64> done{0};
        Ordered file(*this, fd, start);
        spare_.clear();  // the memory in which records were collected is for the finished pieces now
        const size_t share = std::max<size_t>(budget_ / size_t(team_.size()), 1 << 20);
        const auto placed = [&](size_t, Piece& p, u64 at) {
            for (auto& x : p.mark) {
                x.beg += at << 16;
                x.fin += at << 16;
                index.add(x);
            }
            p.mark = {};
        };
        team_.run([&](int t) {
            for (size_t k; (k = next.fetch_add(1)) < win.size();) {
                std::vector<std::unique_ptr<Cursor>> c;
                for (const auto& r : run_) {
                    const auto lo = std::lower_bound(r.begin(), r.end(), win[k], [](const Lump& l, u64 w) { return l.window < w; });
                    auto hi = lo;
                    while (hi != r.end() && hi->window == win[k]) ++hi;
                    if (lo == hi) continue;
                    c.push_back(std::make_unique<Cursor>(*this, codec_[size_t(t)], &*lo, &*lo + (hi - lo)));
                    c.back()->next();
                }
                const auto later = [](const auto& a, const auto& b) { return b->e < a->e; };
                std::make_heap(c.begin(), c.end(), later);
                Maker made(codec_[size_t(t)]);
                made.out.z = file.memory();
                Look::Pen pen(look_);
                u64 n = 0;
                for (; !c.empty(); ++n) {
                    std::pop_heap(c.begin(), c.end(), later);
                    pen.write(c.back()->e, codec_[size_t(t)]);
                    made.add(c.back()->e, c.back()->e.p);
                    if (made.out.memory() > share) file.begin(k, made.out, placed);
                    if (c.back()->next()) std::push_heap(c.begin(), c.end(), later);
                    else c.pop_back();
                }
                made.flush();
                done += n;
                file.put(k, std::move(made.out), placed);
            }
        });
        if (done != records_) die("records were lost in the temporary file of " + path_);
        return file.at;
    }
};
}  // namespace stadia
