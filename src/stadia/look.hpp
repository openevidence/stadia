// The second look at MAPQ: once all records are known, every place is looked at with all of its reads (what they tell: room.hpp).
//
// The records are in order, in memory or in a temporary file, and are read in parts: some neighbours at once. Only their
// traces are read, which are made when a record is at hand and are far shorter. The tags MQ and SA repeat the MAPQ of other
// records of the same read; they follow it.
#pragma once
#include "record.hpp"
#include "room.hpp"
namespace stadia {

struct Entry {  // a record and what its place in the file depends on
    u64 key, tie;  // contig, position, strand; a hash of the record
    u64 at;        // position on the reference with all contigs in a row
    const char* p;
    u32 size;
    i32 end;
    u16 flag;
    bool packed = false;  // p holds finished blocks; the first one is not compressed, and has the front of the record
    u8 mapq = 0;          // see Claim
    float odds = -99;
    bool operator<(const Entry& o) const {
        if (key != o.key) return key < o.key;
        if (tie != o.tie) return tie < o.tie;
        return size != o.size ? size < o.size : std::memcmp(p, o.p, size) < 0;
    }
    static constexpr u64 NOWHERE = ~0ULL;  // behind all places
    i32 contig() const { return key == NOWHERE ? -1 : i32(i64(key >> 33) - 1); }
    i64 pos() const { return key == NOWHERE ? -1 : i64(key >> 1 & 0xFFFFFFFF) - 1; }
    u64 to() const { return at + u64(end - pos()); }
    bool placed() const { return key != NOWHERE && !(flag & 4); }
    bool tells() const { return placed() && odds != Claim::CONTIG; }  // does it take part in the second look?
    bool open() const { return placed() && Room::open({odds, mapq}); }  // is its place in doubt?

    static size_t front(const char* rec) { return 36 + size_t(u8(rec[12])); }  // bytes up to the end of the name
    const char* front() const { return p + (packed ? bgzf::HEAD + 5 : 0); }
    static void pack(const char* rec, size_t n, bgzf::Codec& c, Bytes& z) {
        const size_t k = front(rec);
        z.n = 0;
        c.block(rec, k, z, true);
        for (size_t i = k; i < n; i += bgzf::FILL) c.block(rec + i, std::min(bgzf::FILL, n - i), z);
    }
    const char* whole(bgzf::Codec& c, Bytes& raw) const {  // the record in one piece
        if (!packed) return p;
        const u8* const z = reinterpret_cast<const u8*>(p);
        raw.n = 0;
        for (size_t i = 0; i < size;) {
            const auto f = bgzf::frame(z + i, size - i);
            if (!f.size || !c.open(z + i, f, raw)) die("a record in memory is damaged");
            i += f.size;
        }
        return raw.data();
    }
    void set_mapq(u8 q) const {
        char* const x = const_cast<char*>(front());
        x[13] = char(q);
        if (!packed) return;
        const size_t k = front(x);
        const u32 sum = bgzf::Codec::crc(x, k);
        std::memcpy(x + k, &sum, 4);
    }
};

class Look {
public:
    struct Extent {  // of a part: where its first record begins, how far its records reach, and how far those before them do, too
        u64 from = ~0ULL, own = 0, reach = 0;
        void take(const Entry& e) {
            if (from == ~0ULL && e.key != Entry::NOWHERE) from = e.at;
            if (e.tells()) own = std::max(own, e.to());
        }
    };
    // What is needed of a record, behind it in memory and in lumps of its own in the temporary file: its differences from the
    // reference, each by its distance from the one before, and for a read in doubt what it takes to find its name elsewhere.
    struct Trace {
        u8 mapq = 0;     // as it is written
        u8 told = 0;     // do other records repeat it?
        u16 none = 0;
        u32 first = 0;   // first operation of the CIGAR
        u64 name = 0;    // hash of the name

        static void make(const Entry& e, const char* rec, std::vector<u64>& differ, Bytes& o) {
            using bgzf::get;
            o.n = 0;
            o.pod(u32(0));
            if (!e.tells()) return;
            size_t ops = get<u16>(rec + 16);
            const size_t n = get<u32>(rec + 20);
            const char *c = rec + Entry::front(rec), *const seq = c + 4 * ops, *const qual = seq + (n + 1) / 2;
            const bool elsewhere = ops == 2 && (get<u32>(c) & 15) == 4 && (get<u32>(c + 4) & 15) == 3;  // the CIGAR is too long for its place
            Trace t{u8(rec[13]), u8(e.flag & 1)};
            if (elsewhere || e.open())
                bam::tags({qual + n, size_t(rec + 4 + get<u32>(rec) - (qual + n))}, [&](std::string_view v) {
                    if (v.substr(0, 3) == "SAZ") t.told = 1;
                    if (elsewhere && v.substr(0, 4) == "CGBI") {
                        ops = get<u32>(v.data() + 4);
                        c = v.data() + 8;
                    }
                });
            if (e.open()) {
                t.first = ops ? get<u32>(c) : 0;
                t.name = named(rec);
                o.pod(t);
            }
            differ.clear();
            const auto put = [&](u64 at, u64 what) {
                differ.push_back(at << 3 | what);
                for (size_t j = differ.size() - 1; j && differ[j] < differ[j - 1]; --j) std::swap(differ[j], differ[j - 1]);
            };
            u64 x = e.at;
            for (size_t i = 0; ops--; c += 4) {
                const u32 v = get<u32>(c), m = v >> 4;
                switch (v & 15) {
                    case 8:  // other bases
                        for (size_t k = i; k < i + m; ++k)
                            if (const u32 b = u8(seq[k / 2]) >> (k & 1 ? 0 : 4) & 15; std::has_single_bit(b) && u8(qual[k]) >= Room::SURE) put(x + (k - i), u64(std::countr_zero(b)));
                        [[fallthrough]];
                    case 7:
                        x += m;
                        i += m;
                        break;
                    case 1:
                        if (m >= Room::GAP) put(x, 5);
                        [[fallthrough]];
                    case 4: i += m; break;
                    case 2:
                        if (m >= Room::GAP) put(x, 4);
                        x += m;
                        break;
                    default: break;
                }
            }
            u64 last = e.at << 3;
            for (const u64 v : differ) {
                u64 d = v - std::exchange(last, v);
                for (; d > 127; d >>= 7) o.pod(u8(d | 128));
                o.pod(u8(d));
            }
            const u32 size = u32(o.n - 4);
            std::memcpy(o.data(), &size, 4);
        }
        static size_t size(const char* p) { return 4 + bgzf::get<u32>(p); }
    };
    struct Part {  // some neighbours
        struct Seen {
            Entry e;
            Trace t;
            u32 from, to;  // its differences
        };
        std::vector<Seen> read;
        std::vector<u64> differ;  // as in Room
        void add(const Entry& e, const char* p) {
            if (!e.tells()) return;
            const char* const end = p + Trace::size(p);
            p += 4;
            Seen s{e, {}, u32(differ.size()), 0};
            if (e.open()) {
                s.t = bgzf::get<Trace>(p);
                p += sizeof(Trace);
            }
            for (u64 last = e.at << 3; p < end;) {
                u64 d = 0;
                for (int k = 0;; k += 7) {
                    const u8 b = u8(*p++);
                    d |= u64(b & 127) << k;
                    if (b < 128) break;
                }
                differ.push_back(last += d);
            }
            s.to = u32(differ.size());
            read.push_back(s);
        }
    };

private:
    static constexpr int TILE = 15;
    const Genome& g_;
    Team& team_;
    Depth depth_;
    struct alignas(128) Length {
        u64 sum = 0, square = 0;  // of the lengths of reads
        void add(u64 n) {
            sum += n;
            square += n * n;
        }
    };
    std::vector<Length> length_;  // by each thread
    std::vector<std::atomic<u32>> asked_;  // for each 2^TILE bases: how many reads begin there whose place is in doubt?
    struct Fix {
        u64 key, tie;
        u8 mapq;
        bool operator<(const Fix& o) const { return key != o.key ? key < o.key : tie < o.tie; }
    };
    struct News {
        u64 name, key;
        u32 first;
        u16 flag;
        u8 mapq;
        bool operator<(const News& o) const { return name < o.name; }
    };
    std::vector<Fix> fix_;
    std::vector<News> news_;
    std::vector<u64> named_;  // a bit for each name in the news: most records need no search
#ifdef STADIA_TUNE
    struct Heard {
        u64 key, tie;
        float answer;
    };
    std::vector<Heard> heard_;  // all answers, for tests
#endif

    size_t word(u64 name) const { return size_t(name >> (64 - std::countr_zero(named_.size()))); }
    // Puts together and in order what the threads have found. bucket(x) < n: rises with x
    template <class Found, class T, class F>
    void order(std::vector<Found>& in, std::vector<T> Found::* what, std::vector<T>& out, size_t n, F&& bucket) {
        std::vector<std::vector<size_t>> at(in.size());
        team_.each(in.size(), [&](size_t i, int) {
            at[i].resize(n);
            for (const T& x : in[i].*what) ++at[i][bucket(x)];
        });
        std::vector<size_t> from(n + 1);
        for (size_t b = 0; b < n; ++b) {
            size_t k = from[b];
            for (auto& a : at) k += std::exchange(a[b], k);
            from[b + 1] = k;
        }
        out.resize(from[n]);
        team_.each(in.size(), [&](size_t i, int) {
            for (const T& x : in[i].*what) out[at[i][bucket(x)]++] = x;
        });
        team_.each(n, [&](size_t b, int) { std::sort(out.begin() + i64(from[b]), out.begin() + i64(from[b + 1])); });
    }

    static u64 named(const char* rec) {
        u64 h = 0x9E3779B97F4A7C15ULL;
        for (const char *p = rec + 36, *const e = rec + Entry::front(rec); p < e; p += 8) {
            u64 k = 0;
            std::memcpy(&k, p, size_t(std::min<i64>(8, e - p)));
            h = mix64(h ^ k);
        }
        return h;
    }

    template <class Runs, class Load>
    class Window {  // what lies on a stretch of the reference; the stretches are mostly asked for from left to right
        const Runs& run_;
        Load load_;
        u64 lo_ = 0;
        std::map<std::pair<size_t, size_t>, Part> part_;

    public:
        struct Seen {
            const typename Part::Seen* r;
            const u64* differ;  // those of its part
        };
        Window(const Runs& run, Load load) : run_(run), load_(std::move(load)) {}
        void forget(u64 lo) {  // what ends before, or all if the next stretch lies to the left
            if (lo < std::exchange(lo_, lo)) part_.clear();
            std::erase_if(part_, [&](const auto& x) { return run_[x.first.first][x.first.second].own <= lo; });
        }
        void gather(u64 lo, u64 hi, std::vector<Seen>& out) {
            out.clear();
            for (size_t r = 0; r < run_.size(); ++r) {
                const auto& L = run_[r];
                for (size_t k = size_t(std::upper_bound(L.begin(), L.end(), lo, [](u64 x, const auto& l) { return x < l.reach; }) - L.begin()); k < L.size() && L[k].from < hi; ++k) {
                    if (L[k].own <= lo) continue;
                    const auto [at, fresh] = part_.try_emplace({r, k});
                    if (fresh) load_(r, k, at->second);
                    for (const auto& s : at->second.read)
                        if (s.e.at < hi && s.e.to() > lo) out.push_back({&s, at->second.differ.data()});
                }
            }
            std::sort(out.begin(), out.end(), [](const Seen& a, const Seen& b) { return a.r->e.key != b.r->e.key ? a.r->e.key < b.r->e.key : a.r->e.tie < b.r->e.tie; });
        }
    };
    bool deep(u64 a, u64 b) const {  // fewer than three reads over a base show nothing
        size_t c = size_t(std::upper_bound(g_.ctg.begin(), g_.ctg.end(), a, [](u64 x, const auto& k) { return x < k.off + k.len; }) - g_.ctg.begin());
        for (; c < g_.ctg.size() && g_.ctg[c].off < b; ++c)
            if (g_.ctg[c].len && depth_.usual(c, std::clamp((a + b) / 2, g_.ctg[c].off, g_.ctg[c].off + g_.ctg[c].len - 1)).depth >= 3) return true;
        return false;
    }

public:
    Look(const Genome& g, Team& team) : g_(g), team_(team), depth_(g.G), length_(size_t(team.size())), asked_((g.G >> TILE) + 1) {}

    void note(const Entry& e, int t) {  // thread t has come upon a record. In their order, so that no two threads count at one place
        if (!e.tells()) return;
        const bool open = e.open();
        length_[size_t(t)].add(e.to() - e.at);
        depth_.read(e.at, std::min(e.to(), g_.G), open);
        if (open) asked_[e.at >> TILE].fetch_add(1, std::memory_order_relaxed);
    }
    static void reach(auto& run) {  // when all parts of a run have their extent
        for (size_t k = 0; k < run.size(); ++k) run[k].reach = std::max(run[k].own, k ? run[k - 1].reach : 0);
    }

    // run[r][k]: extent of part k of run r; load(r, k, part, thread) reads it. Stretches of the reference are taken up one by
    // one. Each answers for the reads in doubt that begin in it, and looks at all reads that reach into their surroundings.
    void look(const auto& run, auto&& load) {
        Length all;
        for (const Length& l : length_) all.sum += l.sum, all.square += l.square;
        const u64 side = std::max<u64>(all.square / std::max<u64>(all.sum, 1), 64);
        depth_.finish(g_, team_, double(side));
        const int s = std::clamp(int(std::bit_width(16 * side)), TILE, 20);
        // Neighbours share records, so a thread takes some tiles at once. Crowded ones come first, in parts. At the worst places,
        // satellites with thousands of reads and more than VAST differences, all threads answer together once it has been solved.
        constexpr size_t TURN = 16, MANY = 2048, PARTS = 8, SHARE = 256, VAST = size_t(1) << 18;
        struct Turn {
            u64 from, to, step;
        };
        std::vector<Turn> turn, few;
        for (u64 i = 0, reads = 0; i < asked_.size();) {
            const u64 tile = i >> (s - TILE);
            size_t n = 0;
            for (; i < asked_.size() && i >> (s - TILE) == tile; ++i) n += asked_[i];
            if (!n) continue;
            const u64 a = tile << s, b = (tile + 1) << s;
            if (n > MANY) {
                for (u64 k = 0, step = (b - a) / PARTS; k < PARTS; ++k) turn.push_back({a + k * step, a + (k + 1) * step, step});
                reads = MANY;  // no turn reaches across it
            } else if (!few.empty() && a < few.back().from + (TURN << s) && reads + n <= MANY) {
                few.back().to = b;
                reads += n;
            } else {
                few.push_back({a, b, b - a});
                reads = n;
            }
        }
        turn.insert(turn.end(), few.begin(), few.end());
        struct Ask {
            Entry e;
            Trace t;
            size_t i;  // in the room
        };
        struct Place {
            Room room;
            std::vector<Ask> ask;
        };
        struct alignas(128) Found {  // by one thread
            std::vector<Fix> fix;
            std::vector<News> news;
#ifdef STADIA_TUNE
            std::vector<Heard> heard;
#endif
            void answer(const Place& p, size_t a, size_t b) {
                for (const Ask* x = p.ask.data() + a; x != p.ask.data() + b; ++x) {
                    const float odds = p.room.answer(x->i);
                    const u8 q = Claim{x->e.odds, x->e.mapq}.judged(odds, p.room.seen());
#ifdef STADIA_TUNE
                    heard.push_back({x->e.key, x->e.tie, odds});
#endif
                    if (q == x->t.mapq) continue;
                    fix.push_back({x->e.key, x->e.tie, q});
                    if (x->t.told) news.push_back({x->t.name, x->e.key, x->t.first, x->e.flag, q});
                }
            }
        };
        std::vector<Found> found(size_t(team_.size()));
        std::vector<Place> shared;
        std::atomic<size_t> next{0};
        std::mutex m;
        team_.run([&](int t) {
            const auto mine = [&load, t](size_t r, size_t k, Part& p) { load(r, k, p, t); };
            Window<std::remove_cvref_t<decltype(run)>, decltype(mine)> from(run, mine);
            std::vector<typename decltype(from)::Seen> e, near;
            Place p;
            Room& room = p.room;
            for (size_t r; (r = next.fetch_add(1)) < turn.size(); room.slim())
                for (u64 a = turn[r].from; a < turn[r].to; a += turn[r].step) {
                    const u64 b = a + turn[r].step;
                    if (!deep(a, b)) continue;
                    from.forget(a - std::min(a, side));
                    from.gather(a, b, e);
                    std::erase_if(e, [&](const auto& x) { return x.r->e.at < a || !x.r->e.open(); });
                    for (size_t i = 0, j; i < e.size(); i = j) {
                        const Entry& one = e[i].r->e;
                        u64 to = one.to(), last = one.at;
                        for (j = i + 1; j < e.size() && e[j].r->e.at <= to + 2 * side && e[j].r->e.contig() == one.contig(); ++j) {
                            last = e[j].r->e.at;
                            to = std::max(to, e[j].r->e.to());
                        }
                        const Depth::Usual usual = depth_.usual(size_t(one.contig()), (one.at + to) / 2);
                        if (usual.depth < 3) continue;
                        const u64 lo = one.at - std::min(side, one.at), hi = to + side;
                        from.gather(lo, hi, near);
                        room.clear();
                        p.ask.clear();
                        for (const auto& [x, differ] : near) {
                            const size_t n = room.read.size();
                            const u32 first = u32(room.differ.size());
                            for (const u64* d = std::lower_bound(differ + x->from, differ + x->to, lo << 3); d < differ + x->to && *d >> 3 < hi; ++d) room.differ.push_back(*d);
                            room.read.push_back({x->e.at, x->e.to(), x->e.odds, (x->e.flag & 2048) != 0, u32(x->e.tie >> 32), first, u32(room.differ.size())});
                            if (!x->e.open() || x->e.at < one.at || x->e.at > last) continue;
                            const bool twice = !p.ask.empty() && p.ask.back().e.key == x->e.key && p.ask.back().e.tie == x->e.tie;  // the same record
                            p.ask.push_back({x->e, x->t, twice ? p.ask.back().i : n});
                        }
                        room.solve(lo, hi, usual);
                        if (p.ask.size() <= SHARE || room.differ.size() < VAST) {
                            found[size_t(t)].answer(p, 0, p.ask.size());
                            continue;
                        }
                        room.settle();
                        const std::lock_guard<std::mutex> l(m);
                        shared.push_back(std::move(p));
                        p = Place();
                    }
                }
        });
        constexpr size_t SOME = 16;
        std::vector<std::array<size_t, 2>> part;
        for (size_t i = 0; i < shared.size(); ++i)
            for (size_t a = 0; a < shared[i].ask.size(); a += SOME) part.push_back({i, a});
        team_.each(part.size(), [&](size_t k, int t) {
            const Place& p = shared[part[k][0]];
            found[size_t(t)].answer(p, part[k][1], std::min(part[k][1] + SOME, p.ask.size()));
        });
#ifdef STADIA_TUNE
        for (const Found& f : found) heard_.insert(heard_.end(), f.heard.begin(), f.heard.end());
#endif
        order(found, &Found::fix, fix_, (g_.G >> 20) + 1, [&](const Fix& x) { return size_t((g_.ctg[size_t(x.key >> 33) - 1].off + (x.key >> 1 & 0xFFFFFFFF) - 1) >> 20); });
        order(found, &Found::news, news_, size_t(1) << 12, [](const News& x) { return size_t(x.name >> 52); });
        named_.assign(size_t(1) << 12 << std::bit_width(news_.size() >> 15), 0);
        team_.each(64, [&](size_t k, int) {  // names that begin alike are in the same words
            for (auto x = std::lower_bound(news_.begin(), news_.end(), News{u64(k) << 58, 0, 0, 0, 0}); x != news_.end() && x->name >> 58 == k; ++x) named_[word(x->name)] |= u64(1) << (x->name & 63);
        });
    }

    // The records that come from now on, in order, get what has been found.
    class Pen {
        const Look& l_;
        size_t at_ = 0;
        bool any_ = false;
        Bytes whole_, made_, packed_;

        // Tags that repeat the MAPQ of other records: MQ that of the mate, SA those of the other parts of the read.
        bool follow(Entry& e, bgzf::Codec& c) {
            const u64 name = named(e.front());
            if (!(l_.named_[l_.word(name)] >> (name & 63) & 1)) return false;
            const auto [a, b] = std::equal_range(l_.news_.begin(), l_.news_.end(), News{name, 0, 0, 0, 0});
            if (a == b) return false;
            using bgzf::get;
            const char* const rec = e.whole(c, whole_);
            const size_t n = get<u32>(rec + 20), tags = Entry::front(rec) + 4 * get<u16>(rec + 16) + (n + 1) / 2 + n;
            bool other = false;
            made_.n = 0;
            made_.put(rec, tags);
            bam::tags({rec + tags, 4 + get<u32>(rec) - tags}, [&](std::string_view t) {
                const std::string_view k = t.substr(0, 3);
                if (k == "MQi") {
                    i32 q = get<i32>(t.data() + 3);
                    for (auto x = a; x != b; ++x)
                        if (!(x->flag & 0x900) && (x->flag ^ e.flag) & 0xC0) {
                            q = x->mapq;
                            other = true;
                        }
                    made_.put(t.data(), 3);
                    made_.pod(q);
                } else if (k == "SAZ") {
                    std::string v = ";" + std::string(t.substr(3, t.size() - 4));
                    for (auto x = a; x != b; ++x) {
                        if ((x->flag ^ e.flag) & 0xC0) continue;
                        const std::string place = ";" + l_.g_.ctg[(x->key >> 33) - 1].name + "," + std::to_string(x->key >> 1 & 0xFFFFFFFF) + (x->key & 1 ? ",-," : ",+,") + std::to_string(x->first >> 4) + "MIDNSHP=X"[x->first & 15];
                        const size_t z = v.find(place);
                        if (z == v.npos) continue;
                        const size_t q = v.find(',', z + place.size()) + 1;
                        v.replace(q, v.find(',', q) - q, std::to_string(x->mapq));
                        other = true;
                    }
                    made_.put("SAZ", 3);
                    made_.put(v.c_str() + 1, v.size());
                } else made_.put(t.data(), t.size());
            });
            if (!other) return false;
            const u32 size = u32(made_.n - 4);
            std::memcpy(made_.data(), &size, 4);
            Bytes& o = e.packed ? packed_ : made_;
            if (e.packed) Entry::pack(made_.data(), made_.n, c, packed_);
            e.p = o.data();
            e.size = u32(o.n);
            return true;
        }

    public:
        explicit Pen(const Look& l) : l_(l) {}
        // True: the record has been made again, and lies here until the next one comes.
        bool write(Entry& e, bgzf::Codec& c) {
            if (!any_) at_ = size_t(std::lower_bound(l_.fix_.begin(), l_.fix_.end(), Fix{e.key, e.tie, 0}) - l_.fix_.begin());
            any_ = true;
            while (at_ < l_.fix_.size() && l_.fix_[at_] < Fix{e.key, e.tie, 0}) ++at_;
            if (at_ < l_.fix_.size() && l_.fix_[at_].key == e.key && l_.fix_[at_].tie == e.tie) e.set_mapq(l_.fix_[at_].mapq);
            return !l_.news_.empty() && follow(e, c);
        }
    };
};
}  // namespace stadia
