// BAM records in the order of the reference, with an index, in bounded memory.
// Records are collected in slabs, one per thread. If they outgrow the memory they are given, all threads together write
// them to a temporary file as a sorted run, and the runs are merged at the end. The order of the records and the
// borders of the compressed blocks depend on the records alone, so the file is the same, byte for byte, whatever the
// number of threads and whatever went through the temporary file.
#pragma once
#include "record.hpp"
namespace stadia {

struct Entry {  // a record and what its place in the file depends on
    u64 key, tie;  // contig, position, strand; a hash of the record
    u64 at;        // position on the reference with all contigs in a row
    const char* p;
    u32 size;
    i32 end;
    u16 flag;
    bool operator<(const Entry& o) const {
        if (key != o.key) return key < o.key;
        if (tie != o.tie) return tie < o.tie;
        return size != o.size ? size < o.size : std::memcmp(p, o.p, size) < 0;
    }
    static constexpr u64 NOWHERE = ~0ULL;  // behind all places
    i32 contig() const { return key == NOWHERE ? -1 : i32(i64(key >> 33) - 1); }
    i64 pos() const { return key == NOWHERE ? -1 : i64(key >> 1 & 0xFFFFFFFF) - 1; }
};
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
        auto& v = r.bins[Writer::bin(m.pos, end, depth_)];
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
// the reference, so that the windows can be written independently of each other.
struct Cutter {
    static constexpr int WINDOW = 20;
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
    // the temporary file
    struct Lump {
        u64 window, at;
        u32 size, raw, n;
    };  // sorted records of one window of one run
    struct Head {
        u64 key, tie, at;
        u32 size;
        i32 end;
        u16 flag, pad = 0;
        u32 pad2 = 0;
    };
    std::vector<std::vector<Lump>> run_;
    int spill_ = -1;
    u64 spilled_ = 0, records_ = 0;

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
        if (!s.e.empty()) full_.push_back(std::move(s));
        s = Slab();
    }
    // All collected records in their final order, sorted by all threads.
    std::vector<Entry> collect() {
        for (Slab& s : open_) close_slab(s);
        size_t n = 0;
        for (const Slab& s : full_) n += s.e.size();
        const size_t parts = team_.size() > 1 ? std::max<size_t>(1, std::min<size_t>(n / 1024, size_t(team_.size()) * 8)) : 1;
        std::vector<Entry> all(n);
        if (parts == 1) {
            size_t i = 0;
            for (const Slab& s : full_) i = size_t(std::copy(s.e.begin(), s.e.end(), all.begin() + i64(i)) - all.begin());
            std::sort(all.begin(), all.end());
            return all;
        }
        std::vector<Entry> pick;  // borders between the parts, from a sample
        const size_t step = std::max<size_t>(1, n / (parts * 32));
        size_t k = 0;
        for (const Slab& s : full_)
            for (const Entry& e : s.e)
                if (k++ % step == 0) pick.push_back(e);
        std::sort(pick.begin(), pick.end());
        std::vector<Entry> border;
        for (size_t i = 1; i < parts; ++i) border.push_back(pick[i * pick.size() / parts]);
        std::vector<std::vector<u32>> where(full_.size());
        std::vector<std::vector<size_t>> count(full_.size(), std::vector<size_t>(parts + 1, 0));
        team_.each(full_.size(), [&](size_t s, int) {
            where[s].reserve(full_[s].e.size());
            for (const Entry& e : full_[s].e) {
                const size_t b = size_t(std::upper_bound(border.begin(), border.end(), e) - border.begin());
                where[s].push_back(u32(b));
                ++count[s][b];
            }
        });
        std::vector<size_t> start(parts + 1, 0);
        size_t at = 0;
        for (size_t b = 0; b < parts; ++b) {
            start[b] = at;
            for (auto& c : count) at += std::exchange(c[b], at);
        }
        start[parts] = at;
        team_.each(full_.size(), [&](size_t s, int) {
            for (size_t i = 0; i < where[s].size(); ++i) all[count[s][where[s][i]]++] = full_[s].e[i];
        });
        team_.each(parts, [&](size_t b, int) { std::sort(all.begin() + i64(start[b]), all.begin() + i64(start[b + 1])); });
        return all;
    }
    void release() {
        team_.each(full_.size(), [&](size_t i, int) {
            full_[i].e = {};
            if (full_[i].b->size() > Slab::SIZE) full_[i].b.reset();
        });
        for (Slab& s : full_)
            if (s.b) spare_.push_back(std::move(s.b));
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
            std::vector<std::pair<Bytes, u64>> go;
            {
                std::unique_lock<std::mutex> l(m_);
                const size_t size = p.memory();
                sleep(l, [&] { return no == next_ || (no < next_ + slot_.size() && held_ + size <= s_.budget_); });
                Slot& mine = slot_[no % slot_.size()];
                mine.p = std::move(p);
                mine.ready = true;
                held_ += size;
                while (slot_[next_ % slot_.size()].ready) {
                    Slot& x = slot_[next_ % slot_.size()];
                    x.ready = false;
                    held_ -= x.p.memory();
                    placed(next_, x.p, at);
                    go.emplace_back(std::move(x.p.z), at);
                    at += go.back().first.n;
                    ++next_;
                }
                if (asleep_ && !go.empty()) room_.notify_all();
            }
            for (const auto& [z, to] : go) s_.put(fd_, z.data(), z.n, to);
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
        : g_(g), team_(team), path_(path), tmp_(path + ".tmp." + std::to_string(::getpid())), budget_(budget), open_(size_t(team.size())), codec_(size_t(team.size())) {
        for (const auto& c : g.ctg)
            if (c.len >> 31) die("contig " + c.name + " is longer than 2^31 - 1 bases, which BAM cannot hold: write SAM or PAF");
    }
    ~Sorter() {
        if (spill_ >= 0) ::close(spill_);
    }

    bool full() const { return used_.load(std::memory_order_relaxed) > budget_; }
    void add(int t, const char* p, size_t n) {  // a record in BAM form
        Slab& s = open_[size_t(t)];
        if (!s.b || s.n + n > s.b->size()) {
            close_slab(s);
            {
                const std::lock_guard<std::mutex> l(m_);
                if (n <= Slab::SIZE && !spare_.empty()) {
                    s.b = std::move(spare_.back());
                    spare_.pop_back();
                }
            }
            if (!s.b) {
                s.b = std::make_unique<Table<char>>();
                s.b->create(std::max(n, Slab::SIZE));
            }
            used_ += s.b->size();
        }
        char* const to = s.b->data() + s.n;
        std::memcpy(to, p, n);
        s.n += n;
        using bgzf::get;
        const i32 ctg = get<i32>(p + 4), pos = get<i32>(p + 8);
        const u16 ops = get<u16>(p + 16);
        Entry e;
        e.flag = get<u16>(p + 18);
        e.key = Entry::NOWHERE;
        e.at = 0;
        i64 end = i64(pos) + 1;
        if (ctg >= 0) {
            e.at = g_.ctg[size_t(ctg)].off + u64(pos);
            e.key = (u64(ctg) + 1) << 33 | u64(pos + 1) << 1 | u64(e.flag >> 4 & 1);
            i64 k = 0;
            const char* c = p + 36 + u8(p[12]);
            for (u32 i = 0; i < ops; ++i, c += 4)
                if (const u32 v = get<u32>(c); 0x18Du >> (v & 15) & 1) k += v >> 4;  // M, D, N, = and X
            end = pos + std::max<i64>(k, 1);
        }
        e.tie = hash(p, n);
        e.p = to;
        e.size = u32(n);
        e.end = i32(end);
        s.e.push_back(e);
    }

    // Writes what has been collected to the temporary file. Called while no other thread adds records.
    void spill() {
        if (spill_ < 0) {
            const std::string p = tmp_ + ".run";
            spill_ = ::open(p.c_str(), O_RDWR | O_CREAT | O_TRUNC | O_CLOEXEC, 0600);
            if (spill_ < 0) die("cannot write " + p);
            ::unlink(p.c_str());  // it disappears with the program
        }
        const std::vector<Entry> all = collect();
        constexpr size_t LUMP = 256 << 10;
        std::vector<size_t> cut;  // borders of the lumps
        size_t load = 0;
        for (size_t i = 0; i < all.size(); ++i) {
            if (!i || load > LUMP || Cutter::window(all[i]) != Cutter::window(all[i - 1])) {
                cut.push_back(i);
                load = 0;
            }
            load += all[i].size + sizeof(Head);
        }
        std::vector<Lump> L(cut.size());
        cut.push_back(all.size());
        std::atomic<u64> at{spilled_};
        team_.each(L.size(), [&](size_t k, int t) {
            thread_local Bytes raw, z;
            raw.n = z.n = 0;
            for (size_t i = cut[k]; i < cut[k + 1]; ++i) {
                const Entry& e = all[i];
                raw.pod(Head{e.key, e.tie, e.at, e.size, e.end, e.flag});
                raw.put(e.p, e.size);
            }
            for (size_t i = 0; i < raw.n; i += bgzf::FILL) codec_[size_t(t)].block(raw.data() + i, std::min(bgzf::FILL, raw.n - i), z);
            if (raw.n >> 32) die("record too long");
            L[k] = {Cutter::window(all[cut[k]]), at.fetch_add(z.n), u32(z.n), u32(raw.n), u32(cut[k + 1] - cut[k])};
            put(spill_, z.data(), z.n, L[k].at);
        });
        spilled_ = at;
        records_ += all.size();
        run_.push_back(std::move(L));
        release();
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
            end = from_file(fd, start, index);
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
        const std::vector<Entry> all = collect();
        struct Start {
            size_t i;      // first record that has a part in the block
            u32 skip, n;   // bytes of it that lie before the block, bytes in the block
        };
        std::vector<Start> blk;
        for (size_t i = 0; i < all.size(); ++i) {
            const u32 size = all[i].size;
            if (!i || blk.back().n + size > bgzf::FILL || Cutter::window(all[i]) != Cutter::window(all[i - 1])) blk.push_back({i, 0, 0});
            for (u32 k = 0; k < size;) {
                if (blk.back().n == bgzf::FILL) blk.push_back({i, k, 0});
                const u32 m = u32(std::min<size_t>(size - k, bgzf::FILL - blk.back().n));
                blk.back().n += m;
                k += m;
            }
        }
        constexpr size_t GROUP = 32;
        const size_t groups = (blk.size() + GROUP - 1) / GROUP;
        std::vector<u64> off(blk.size() + 1, 0);
        std::atomic<size_t> next{0};
        Ordered file(*this, fd, start);
        team_.run([&](int t) {
            Bytes raw;
            for (size_t k; (k = next.fetch_add(1)) < groups;) {
                const size_t a = k * GROUP, b = std::min(blk.size(), a + GROUP);
                Piece p;
                for (size_t j = a; j < b; ++j) {
                    raw.n = 0;
                    size_t i = blk[j].i, skip = blk[j].skip;
                    while (raw.n < blk[j].n) {
                        const size_t m = std::min<size_t>(all[i].size - skip, blk[j].n - raw.n);
                        raw.put(all[i].p + skip, m);
                        ++i;
                        skip = 0;
                    }
                    off[j] = p.z.n;
                    codec_[size_t(t)].block(raw.data(), raw.n, p.z);
                }
                file.put(k, std::move(p), [&](size_t g, const Piece&, u64 at) {
                    for (size_t j = g * GROUP; j < std::min(blk.size(), (g + 1) * GROUP); ++j) off[j] += at;
                });
            }
        });
        // The index, contig by contig.
        std::vector<size_t> part;
        for (size_t i = 0; i < all.size();) {
            part.push_back(i);
            const u64 last = all[i].key == Entry::NOWHERE ? Entry::NOWHERE : (all[i].key >> 33 << 33 | ((1ULL << 33) - 1));
            i = size_t(std::upper_bound(all.begin() + i64(i), all.end(), last, [](u64 k, const Entry& e) { return k < e.key; }) - all.begin());
        }
        part.push_back(all.size());
        team_.each(part.size() - 1, [&](size_t c, int) {
            size_t i = part[c], j = size_t(std::upper_bound(blk.begin(), blk.end(), i, [](size_t x, const Start& s) { return x < s.i; }) - blk.begin()) - 1;
            while (blk[j].i == i && blk[j].skip) --j;  // where the record begins
            u32 in = 0;
            for (size_t r = blk[j].i; r < i; ++r) in += all[r].size - (r == blk[j].i ? blk[j].skip : 0);
            for (; i < part[c + 1]; ++i) {
                const Entry& e = all[i];
                if (j + 1 < blk.size() && blk[j + 1].i == i && !blk[j + 1].skip) {
                    ++j;
                    in = 0;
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
        });
        release();
        return file.at;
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
                z_.n = raw_.n = at_ = 0;
                z_.reserve(l.size);
                for (size_t k = 0; k < l.size;) {
                    const ssize_t r = ::pread(s_.spill_, z_.data() + k, l.size - k, off_t(l.at + k));
                    if (r < 0 && errno == EINTR) continue;
                    if (r <= 0) die("cannot read the temporary file of " + s_.path_);
                    k += size_t(r);
                }
                const u8* const p = reinterpret_cast<const u8*>(z_.data());
                for (size_t k = 0; k < l.size;) {
                    const auto f = bgzf::frame(p + k, l.size - k);
                    if (!f.size || k + f.size > l.size || !c_.open(p + k, f, raw_)) die("the temporary file of " + s_.path_ + " is damaged");
                    k += f.size;
                }
                if (raw_.n != l.raw) die("the temporary file of " + s_.path_ + " is damaged");
                left_ = l.n;
            }
            const Head h = bgzf::get<Head>(raw_.data() + at_);
            e = {h.key, h.tie, h.at, raw_.data() + at_ + sizeof(Head), h.size, h.end, h.flag};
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
                u64 n = 0;
                for (; !c.empty(); ++n) {
                    std::pop_heap(c.begin(), c.end(), later);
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
