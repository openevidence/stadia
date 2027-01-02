// Parts of the program that are hard to reach from outside: coordinates beyond 2^30 and 2^34, and sorting in little memory.
#include "../src/stadia/pipeline.hpp"
#include <fstream>
#include <random>
#include <set>
using namespace stadia;

static int failed = 0;
#define CHECK(x)                                               \
    do {                                                       \
        if (!(x)) {                                            \
            std::printf("FAILED line %d: %s\n", __LINE__, #x); \
            ++failed;                                          \
        }                                                      \
    } while (0)

using Rng = std::mt19937_64;
static std::string dna(Rng& r, size_t n) {
    std::string s(n, 'A');
    for (char& c : s) c = "ACGT"[r() & 3];
    return s;
}
static std::string turned(std::string s) {
    std::reverse(s.begin(), s.end());
    for (char& c : s) c = bam::comp(c);
    return s;
}

// A genome of 39 Gb with contigs of 3 Gb, nearly all of it N: every coordinate has to survive 32 and 34 bits.
// The sum over all paths through the places of a read is the same from either end, also for a contig of 240 million bases.
static void mosaics() {
    Rng r(3);
    for (int round = 0; round < 400; ++round) {
        const i32 L = round % 2 ? 240'000'000 : 20'000;
        const size_t N = 2 + r() % 12;
        const double base = r() % 3 ? 2 : 0.1;  // bits of a base that no place explains
        Mosaic m;
        std::vector<std::vector<Ev>> ev(N);
        for (size_t j = 0; j < N; ++j) {
            const i32 a = r() % 3 ? i32(r() % u64(L - 100)) : 0, b = r() % 3 ? a + 100 + i32(r() % u64(L - a - 99)) : L;
            for (int k = int(r() % 6); k--;) {
                const i32 q = a + i32(r() % u64(b - a));
                ev[j].push_back({q, q + 1, double(1 + r() % 20), true});
            }
            std::sort(ev[j].begin(), ev[j].end(), [](const Ev& x, const Ev& y) { return x.q < y.q; });
            m.p.push_back({a, b, a * base, (L - b) * base, nullptr});
        }
        for (size_t j = 0; j < N; ++j) {
            m.p[j].ev = &ev[j];
            for (size_t k = 0; k < N; ++k)
                if (m.p[j].q0 - m.p[k].q0 >= 20 && m.p[j].q1 - m.p[k].q1 >= 20 && r() % 4)
                    m.into.add(i32(k), double(20 + r() % 30) + std::max(0, m.p[j].q0 - m.p[k].q1) * base);
            m.into.next();
        }
        std::vector<Mosaic::Step> way;
        const double best = m.best(way);
        m.sum(way);
        double most = 0;
        for (const auto& s : m.share) {
            double x = 0;
            for (const auto& o : s) x += o.second;
            most = std::max(most, x);
        }
        CHECK(best <= m.Z + 1e-3);
        CHECK(std::abs(m.Z - m.Zback) < 1e-3);
        CHECK(most < 1.001);
    }
    // Two parts of a contig with 60 million bases of something else between them are still one contig.
    std::vector<Ev> none;
    Mosaic m;
    m.p = {{0, 60'000'000, 0, 2.4e8, &none}, {120'000'000, 180'000'000, 2.4e8, 0, &none}};
    m.into.next();
    m.into.add(0, 1.2e8 + 30);
    m.into.next();
    std::vector<Mosaic::Step> way;
    m.best(way);
    CHECK(way.size() == 2);
    // Nor do parts end where a count of a billion bases ends.
    m.p = {{0, 900'000'000, 0, 3.2e9, &none}, {900'000'000, 1'300'000'000, 1.8e9, 1.6e9, &none}, {1'300'000'000, 1'700'000'000, 2.6e9, 0, &none}};
    m.into.clear();
    m.into.next();
    m.into.add(0, 30);
    m.into.next();
    m.into.add(1, 30);
    m.into.next();
    m.best(way);
    CHECK(way.size() == 3 && way.back().to == 1'700'000'000);
}

namespace stadia {
struct Inside {
    // Fragments of short reads in and around repeats: the quick way finds the same chains as the other, in the same order.
    static void chains(Aligner& al) {
        Rng r(13);
        struct Seen {
            double f;
            size_t hidden;
            std::vector<std::array<i64, 4>> fr;
        };
        const auto seen = [&] {
            std::vector<Seen> v;
            for (const auto& c : al.chain_) {
                Seen s{c.f, size_t(al.hidden_), {{c.q0, c.q1, c.o0, c.o1}}};
                for (const i32 z : al.fr_of(c)) {
                    const Frag& f = al.frag_[size_t(z)];
                    s.fr.push_back({f.q, f.n, f.o, f.txt});
                }
                v.push_back(std::move(s));
            }
            return v;
        };
        size_t most = 0, hidden = 0;
        for (int round = 0; round < 3000; ++round) {
            const i32 n = 60 + i32(r() % 960), k = al.ix_.k;
            const u64 places = 1 + r() % (round % 7 ? 12 : 400), texts = 1 + r() % 4, spread = round % 5 ? 30 : 3000;
            std::set<std::tuple<u32, i32, i64>> had;
            std::vector<Frag> fr;
            for (u64 p = 0; p < places; ++p) {
                const u32 txt = u32(r() % (2 * texts));
                i64 d = i64(2000 + r() % (round % 3 ? 60000 : 9000));
                for (i32 q = i32(r() % u64(n)); q + k <= n;) {
                    Frag f{};
                    f.txt = txt, f.q = q, f.n = std::min(n - q, k + i32(r() % 40)), f.o = d + q;
                    if (f.o >= 0 && had.insert({txt, q, f.o}).second) fr.push_back(f);
                    q += r() % 4 ? f.n + i32(r() % 20) : 1 + i32(r() % u64(f.n));
                    if (r() % 3 == 0) d += i64(r() % (2 * spread)) - i64(spread);
                }
            }
            for (size_t i = fr.size(); i > 1; --i) std::swap(fr[i - 1], fr[r() % i]);
            if (fr.size() < 3) continue;
            al.Q_.n = n;
            al.reach_ = Aligner::MAXGAP;
            al.frag_ = fr;
            const bool quick = al.quick_chains();
            const auto a = seen();
            const size_t lost = size_t(al.hidden_);
            al.frag_ = fr;
            al.any_chains();
            const auto b = seen();
            CHECK(quick && lost == size_t(al.hidden_) && a.size() == b.size());
            for (size_t i = 0; i < std::min(a.size(), b.size()); ++i) CHECK(a[i].f == b[i].f && a[i].fr == b[i].fr);
            most = std::max(most, fr.size());
            hidden += lost > 0;
        }
        CHECK(most > 1000 && hidden > 20);
    }
    // The same of the prices of a jump and of a turn.
    static void far_along(const Aligner& al) {
        constexpr i32 SHIFT = 1'900'000'000;
        const auto piece = [](u32 txt, i32 q0, i32 q1, i64 o, i64 shift) {
            Aln a;
            a.txt = txt, a.q0 = q0, a.q1 = q1, a.o0 = o, a.o1 = o + (q1 - q0) + shift;
            a.run = {{q0, o}, {q0 + 1000, o + 1000 + shift}};
            return a;
        };
        for (const u32 txt : {0u, 1u}) {
            double price[2][2];
            for (int s = 0; s < 2; ++s) {
                const i32 by = s ? SHIFT : 0;
                const Aln a = piece(0, by + 1000, by + 9000, 50000, 0), b = piece(txt, by + 5000, by + 15000, txt ? 3000000000LL - 58000 : 54000, 3);
                CHECK(!Aligner::apart({a, b}));
                CHECK(Aligner::apart({a, piece(txt, by + 1005, by + 15000, 54000, 0)}));
                price[s][0] = al.jump(a, b);
                price[s][1] = al.turn(a, b);
            }
            CHECK(price[0][0] == price[1][0] && price[0][1] == price[1][1]);
        }
        CHECK(Aligner::apart({}));
    }
};
}  // namespace stadia

// A contig keeps less for each of its bases than a read, and gets the same places with the same scores.
static void contigs() {
    Rng r(4);
    const auto changed = [&](std::string s, u64 one_of) {
        std::string o;
        for (const char c : s)
            if (const u64 x = r() % (4 * one_of); x > 3) o += c;
            else if (x > 1) o += "ACGT"[r() % 4];
            else if (x) o += c, o += "ACGT"[r() % 4];
        return o;
    };
    Reference ref;
    Genome& g = ref.g;
    std::vector<std::string> text;
    for (u32 c = 0; c < 4; ++c) {
        std::string s = dna(r, 40000);
        const std::string unit = dna(r, 170), few = dna(r, 7);
        for (int k = 0; k < 60; ++k) s += changed(unit, 40);
        for (int k = 0; k < 200; ++k) s += few;
        s += dna(r, 20000);
        if (c) s += changed(text[0].substr(20000, 9000), 60);
        text.push_back(s);
        g.ctg.push_back({"c" + std::to_string(c), g.G, s.size(), 0});
        g.seg.push_back({g.G, g.G + s.size(), c});
        g.G += s.size();
    }
    g.pac.create(g.words());
    for (size_t c = 0; c < text.size(); ++c)
        for (size_t i = 0; i < text[c].size(); ++i) g.set(g.ctg[c].off + i, code_table()[u8(text[c][i])]);
    g.finish();
    Team team(4);
    ref.ix.build(g, team);
    ref.td.build(g, team);
    ref.cx.build(g, team);
    Aligner al(g, ref.ix, ref.td, ref.cx);
    {
        Aligner other(g, ref.ix, ref.td, ref.cx);
        Inside::chains(other);
    }
    const size_t most = Query::most;
    size_t shown = 0;
    for (int round = 0; round < 120; ++round) {
        std::string q;
        for (int k = 0; k < 1 + round % 3; ++k) {
            const std::string& s = text[r() % 4];
            const size_t n = 500 + r() % 12000;
            std::string x = changed(s.substr(r() % (s.size() - n), n), round % 2 ? 300 : 12);
            q += r() & 1 ? turned(x) : x;
            if (k) q += dna(r, r() % 1500);
        }
        if (round % 5 == 0) q.replace(r() % q.size(), 1 + r() % 70, std::string(1 + r() % 70, 'N'));
        std::string w;
        if (round % 4 == 1)
            for (size_t i = 0; i < q.size(); ++i) w += char(33 + 5 + r() % 36);
        Query::most = most;
        const auto a = al.single(q, w);
        Query::most = 300;
        const auto b = al.single(q, w);
        CHECK(a.size() == b.size());
        for (size_t i = 0; i < std::min(a.size(), b.size()); ++i) {
            const Aln &x = a[i].a, &y = b[i].a;
            CHECK(x.txt == y.txt && x.q0 == y.q0 && x.q1 == y.q1 && x.o0 == y.o0 && x.S == y.S && x.ops.size() == y.ops.size());
            CHECK(a[i].err == b[i].err && a[i].odds == b[i].odds && a[i].second == b[i].second);
        }
        shown += a.size();
    }
    Query::most = most;
    CHECK(shown > 120);
}

// A query of more than 2^30 bases: the same pieces far along it give the same path and the same prices as near its start.
static void long_queries() {
    constexpr i32 SHIFT = 1'900'000'000;
    Rng r(11);
    int joined = 0;
    for (int round = 0; round < 200; ++round) {
        const size_t N = 2 + r() % 8;
        std::vector<std::array<i32, 2>> at(N);
        std::vector<std::vector<Ev>> ev(N);
        for (size_t j = 0; j < N; ++j) {
            const i32 a = i32(j) * 3000 + i32(r() % 2000), b = a + 2000 + i32(r() % 6000);
            at[j] = {a, b};
            for (int k = int(r() % 5); k--;) {
                const i32 q = a + 1 + i32(r() % u64(b - a - 2));
                ev[j].push_back({q, q + 1, double(1 + r() % 80), true});
            }
            std::sort(ev[j].begin(), ev[j].end(), [](const Ev& x, const Ev& y) { return x.q < y.q; });
        }
        Mosaic::Links into;
        for (size_t j = 0; j < N; ++j) {
            for (size_t k = 0; k < N; ++k)
                if (at[j][0] - at[k][0] >= 20 && at[j][1] - at[k][1] >= 20) into.add(k, double(20 + r() % 30));
            into.next();
        }
        std::vector<Mosaic::Step> way[2];
        std::vector<i32> when[2];
        double best[2], Z[2];
        const i32 anchor = round % 3 ? -1 : i32(r() % N);
        for (int s = 0; s < 2; ++s) {
            const i32 by = s ? SHIFT : 0;
            Mosaic m;
            auto e = ev;
            for (size_t j = 0; j < N; ++j) {
                for (Ev& x : e[j]) x.q += by, x.e += by;
                m.p.push_back({at[j][0] + by, at[j][1] + by, double(at[j][0]) / 10, double(40000 - at[j][1]) / 10, &e[j]});
            }
            m.into = into;
            best[s] = m.best(way[s], anchor);
            m.sum(way[s]);
            Z[s] = m.Z;
            when[s] = m.when;
            for (auto& w : way[s]) w.from -= by, w.to -= by;
            for (i32& w : when[s]) w -= by;
        }
        joined += way[0].size() > 1;
        CHECK(best[0] == best[1] && Z[0] == Z[1] && when[0] == when[1] && way[0].size() == way[1].size());
        for (size_t i = 0; i < std::min(way[0].size(), way[1].size()); ++i)
            CHECK(way[0][i].piece == way[1][i].piece && way[0][i].from == way[1][i].from && way[0][i].to == way[1][i].to);
    }
    CHECK(joined > 100);
}

static void wide_coordinates() {
    Rng r(1);
    Reference ref;
    Genome& g = ref.g;
    constexpr u64 LEN = 3000000000ULL;
    struct Island {
        u32 ctg;
        u64 at;
        std::string s;
    };
    std::vector<Island> isle;
    for (u32 c = 0; c < 13; ++c) {
        g.ctg.push_back({"chr" + std::to_string(c + 1), g.G, LEN, 0});
        g.G += LEN;
        for (const u64 at : {u64(1000), u64((1ULL << 31) + 12345), u64(LEN - 60000)})
            isle.push_back({c, at, dna(r, 50000)});
    }
    isle[38].s = isle[1].s;  // a second copy on the last contig, 2 % different
    for (size_t i = 25; i < isle[38].s.size(); i += 50) isle[38].s[i] = isle[38].s[i] == 'A' ? 'C' : 'A';
    g.pac.create(g.words());
    for (const auto& x : isle) {
        const u64 o = g.ctg[x.ctg].off + x.at;
        for (size_t i = 0; i < x.s.size(); ++i) g.set(o + i, code_table()[u8(x.s[i])]);
        g.seg.push_back({o, o + x.s.size(), x.ctg});
    }
    g.finish();
    Team team(4);
    ref.ix.build(g, team);
    ref.td.build(g, team);
    ref.cx.build(g, team);
    CHECK(g.G > 1ULL << 35);
    CHECK(ref.ix.tb == 37 && 2 * ref.ix.kb + ref.ix.tb <= 64);
    Aligner al(g, ref.ix, ref.td, ref.cx);
    for (int k = 0; k < 300; ++k) {
        const auto& x = isle[size_t(k) % isle.size()];
        const size_t n = k % 3 ? 5000 : 150, at = r() % (x.s.size() - n);
        std::string q = x.s.substr(at, n);
        q[n / 2] = q[n / 2] == 'G' ? 'T' : 'G';
        const bool rev = r() & 1;
        const auto seg = al.single(rev ? turned(q) : q, "");
        CHECK(seg.size() == 1);
        if (seg.size() != 1) continue;
        const Placed p = place(al, g, al.query(), seg[0]);
        CHECK(p.ctg == x.ctg && p.pos == i64(x.at + at) && p.end == p.pos + i64(n) && p.rev == rev && p.nm <= 1);
        CHECK(p.mapq >= 20);
    }
    long_queries();
    Inside::far_along(al);
}

// Records of all sizes, some much larger than a block, many at one place, through memory and through the temporary
// file.
static std::string file(const std::string& p) {
    std::string s;
    FILE* f = std::fopen(p.c_str(), "rb");
    if (!f) return "missing";
    char b[1 << 16];
    for (size_t n; (n = std::fread(b, 1, sizeof b, f));) s.append(b, n);
    std::fclose(f);
    return s;
}
static void sorting() {
    Rng r(2);
    Genome g;
    for (u32 c = 0; c < 40; ++c) {
        const u64 n = c < 3 ? 100000000 : 1000 + 500 * c;
        g.ctg.push_back({"c" + std::to_string(c), g.G, n, 0});
        g.G += n;
    }
    std::vector<Bytes> rec;
    Writer w(g, "");
    std::vector<Placed> none;
    size_t total = 0;
    for (int i = 0; i < 30000; ++i) {
        const size_t n = i % 5000 == 77 ? 3000000 : i % 100 == 3 ? 70000 + r() % 60000 : i % 9 == 4 ? 4000 + r() % 3000 : r() % 3000;  // around LONG, too
        const std::string s = dna(r, n), q(n, 'I'), name = "read" + std::to_string(i);
        Placed p;
        p.main = true;
        p.ctg = u32(r() % 40);
        p.pos = i % 7 == 0 ? 500 : i64(r() % (g.ctg[p.ctg].len - 1));
        if (i % 7 == 0) p.ctg = 1;
        p.end = p.pos + i64(n);
        p.rev = r() & 1;
        push(p.cigar, '=', i64(n));
        const Rec x{name, s, q, {}};
        Bytes b;
        w.bam(b, i % 11 == 0 ? Row{&x, 4, nullptr, nullptr, &none} : Row{&x, p.rev ? 16 : 0, &p, nullptr, &none});
        total += b.n;
        rec.push_back(std::move(b));
    }
    const std::string dir = std::string(std::getenv("TMPDIR") ? std::getenv("TMPDIR") : "."),
                      path = dir + "/sorted.bam";
    std::string want, index;
    int round = 0;
    for (const auto& [threads, budget] :
         {std::pair<int, size_t>{1, 1ULL << 40}, {4, 1ULL << 40}, {1, 40 << 20}, {3, 60 << 20}, {5, 1 << 20}, {4, 60 << 20}}) {
        const bool alone = ++round == 6;  // each thread writes to the temporary file by itself
        {
            Team team(threads);
            Sorter s(g, team, path, budget);
            std::vector<size_t> v(rec.size());
            std::iota(v.begin(), v.end(), size_t(0));
            std::shuffle(v.begin(), v.end(), r);
            std::atomic<size_t> next{0};
            int runs = 0;
            if (alone) {
                team.run([&](int t) {
                    for (size_t i; (i = next.fetch_add(1)) < v.size();) {
                        s.add(t, rec[v[i]].data(), rec[v[i]].n);
                        s.shed(t);
                    }
                });
                runs = int(s.runs());
                CHECK(size_t(runs) * (32 << 20) < 2 * total);  // not one for every few records
            }
            while (next < v.size()) {
                team.run([&](int t) {
                    for (size_t i; !s.full() && (i = next.fetch_add(1)) < v.size();)
                        s.add(t, rec[v[i]].data(), rec[v[i]].n);
                });
                if (next < v.size()) {
                    s.spill();
                    ++runs;
                }
            }
            CHECK((budget > total) == (runs == 0));
            s.finish("@HD\tVN:1.6\tSO:coordinate\n");
        }
        const std::string b = file(path), i = file(path + ".bai");
        if (want.empty()) {
            want = b;
            index = i;
            CHECK(b.size() > total / 8 && i.size() > 1000);
        }
        CHECK(b == want);
        CHECK(i == index);
    }
    ::rename(path.c_str(), (dir + "/check.bam").c_str());  // for tests with other programs
    ::rename((path + ".bai").c_str(), (dir + "/check.bam.bai").c_str());
}

// Two haplotypes that differ from the reference, and at one place a third one: only its reads lose MAPQ. At another place lie
// 50 times as many reads as usual, with many differences: several threads share it. Through memory and through the temporary
// file, by any number of threads.
static void second_look() {
    Rng r(3);
    Genome g;
    for (const char* c : {"a", "b"}) {
        g.ctg.push_back({c, g.G, 400000, 0});
        g.G += 400000;
    }
    Writer w(g, "");
    std::vector<Placed> none;
    struct In {
        Bytes rec;
        Claim claim;
    };
    std::vector<In> in;
    size_t total = 0;
    const auto reads = [&](char name, u32 ctg, i64 from, i64 to, size_t n, size_t len, u32 apart, u32 seed, float odds) {  // of a haplotype with a difference at about every so many bases
        for (size_t i = 0; i < n; ++i) {
            const i64 at = from + i64(r() % u64(to - from - i64(len)));
            const std::string q(len, 'I'), id = name + std::to_string(i);
            std::string s = dna(r, len);
            Placed p;
            p.main = true;
            p.ctg = ctg;
            p.pos = at;
            p.end = at + i64(len);
            p.mapq = 60;
            p.claim = {odds, 60};
            for (size_t k = 0; k < len; ++k) {
                const u64 h = mix64(u64(at) + k + (u64(seed) << 40));
                const bool x = h % apart == 0;
                if (x) s[k] = "ACGT"[h >> 40 & 3];
                push(p.cigar, x ? 'X' : '=', 1);
            }
            const Rec x{id, s, q, {}};
            in.push_back({{}, p.claim});
            w.bam(in.back().rec, Row{&x, 0, &p, nullptr, &none});
            total += in.back().rec.n;
        }
    };
    for (u32 c = 0; c < 2; ++c) {
        reads('1', c, 0, 400000, 1000, 6000, 1200, 1, -99);
        reads('2', c, 0, 400000, 1000, 6000, 1200, 2, -99);
    }
    reads('3', 0, 100000, 140000, 100, 6000, 120, 3, 1.5f);
    reads('4', 1, 200000, 212000, 1500, 6000, 15, 4, 1.5f);
    const std::string path = std::string(std::getenv("TMPDIR") ? std::getenv("TMPDIR") : ".") + "/look.bam";
    std::string want;
    std::map<std::string, int> alone;  // MAPQ of each record
    int round = 0;
    for (const auto& [threads, budget] : {std::pair<int, size_t>{1, 1ULL << 40}, {4, 1ULL << 40}, {1, 8 << 20}, {5, 1 << 20}, {4, 1ULL << 40}, {3, 8 << 20}}) {
        // At last contigs lie over all of them, in numbers: they change nothing, and keep what they have.
        const bool contigs = ++round > 4;
        if (round == 5) reads('5', 0, 0, 400000, 100, 100000, 1200, 5, Claim::CONTIG);
        {
            Team team(threads);
            Sorter s(g, team, path, budget);
            std::vector<size_t> v(in.size());
            std::iota(v.begin(), v.end(), size_t(0));
            std::shuffle(v.begin(), v.end(), r);
            std::atomic<size_t> next{0};
            while (next < v.size()) {
                team.run([&](int t) {
                    for (size_t i; !s.full() && (i = next.fetch_add(1)) < v.size();) s.add(t, in[v[i]].rec.data(), in[v[i]].rec.n, in[v[i]].claim);
                });
                if (next < v.size()) s.spill();
            }
            s.finish("@HD\tVN:1.6\tSO:coordinate\n");
        }
        const std::string b = file(path);
        if (!want.empty() && !contigs) {
            CHECK(b == want);
            continue;
        }
        want = b;
        Bytes raw;
        bgzf::Codec codec;
        for (size_t k = 0; k < b.size();) {
            const auto f = bgzf::frame(reinterpret_cast<const u8*>(b.data()) + k, b.size() - k);
            if (!f.size || !codec.open(reinterpret_cast<const u8*>(b.data()) + k, f, raw)) break;
            k += f.size;
        }
        std::map<char, std::array<int, 2>> n;
        std::map<std::string, int> all;
        size_t at = 8 + bgzf::get<u32>(raw.data() + 4);
        for (u32 c = bgzf::get<u32>(raw.data() + std::exchange(at, at + 4)); c; --c) at += 8 + bgzf::get<u32>(raw.data() + at);
        for (; at < raw.n; at += 4 + bgzf::get<u32>(raw.data() + at)) {
            const char* const x = raw.data() + at;
            const int q = u8(x[13]);
            ++n[x[36]][q < 5];
            if (x[36] == '5') CHECK(q == 60);
            else all[std::string(x + 4, 8) + (x + 36)] = q;
        }
        if (!contigs) alone = all;
        CHECK(all == alone);
        CHECK(n['1'][1] == 0 && n['2'][1] == 0 && n['1'][0] == 2000 && n['2'][0] == 2000);
        CHECK(n['3'][1] > 85 && n['3'][0] + n['3'][1] == 100 && n['4'][0] + n['4'][1] == 1500);
    }
    ::unlink(path.c_str());
    ::unlink((path + ".bai").c_str());
}

// The vector kernels against the plain recurrences.
static std::vector<u64> packed(const std::string& s) {
    std::vector<u64> v(s.size() / 32 + 4, 0);
    for (size_t i = 0; i < s.size(); ++i) v[i / 32] |= u64(code_table()[u8(s[i])]) << (2 * (i % 32));
    return v;
}
static int gap(const Pen& P, int n) { return n ? std::min(P.o1 + P.e1 * n, P.o2 + P.e2 * n) : 0; }
static int cost(const Pen& P, const std::string& q, const std::string& t, const Ops& ops, size_t& i, size_t& j) {
    int c = 0;
    i = j = 0;
    for (const auto& e : ops) {
        if (e.c == 'M')
            for (u32 k = 0; k < e.n; ++k) c += q[i++] == t[j++] ? 0 : P.x;
        else {
            c += gap(P, int(e.n));
            (e.c == 'I' ? i : j) += e.n;
        }
    }
    return c;
}
static void kernels() {
    Rng r(3);
    Grid grid;
    Reach reach;
    const Pen two{10, 12, 5, 52, 3}, one{10, 12, 5, 1 << 28, 1};
    for (int round = 0; round < 3000; ++round) {
        const std::string t = dna(r, 1 + r() % (round % 10 ? 120 : 700));
        std::string q;
        for (size_t i = 0; i < t.size(); ++i) {
            const u64 x = r() % 100;
            if (x < 4) q += "ACGT"[r() & 3];
            else if (x < 6) q += dna(r, 1 + r() % (x == 4 ? 60 : 3));
            else if (x < 8) i += r() % (x == 6 ? 60 : 3);
            else q += t[i];
        }
        if (q.empty()) q = "A";
        const int n = int(q.size()), m = int(t.size()), INF = 1 << 28;
        const auto Q = packed(q), T = packed(t);
        const View v{Q.data(), n, T.data(), m};
        // end to end, both kinds of gaps
        std::vector<std::vector<int>> H(size_t(n) + 1, std::vector<int>(size_t(m) + 1, INF)), I1 = H, I2 = H, D1 = H,
                                                                                              D2 = H;
        for (int i = 0; i <= n; ++i)
            for (int j = 0; j <= m; ++j) {
                const size_t a = size_t(i), b = size_t(j);
                if (i) {
                    I1[a][b] = std::min(H[a - 1][b] + two.o1, I1[a - 1][b]) + two.e1;
                    I2[a][b] = std::min(H[a - 1][b] + two.o2, I2[a - 1][b]) + two.e2;
                }
                if (j) {
                    D1[a][b] = std::min(H[a][b - 1] + two.o1, D1[a][b - 1]) + two.e1;
                    D2[a][b] = std::min(H[a][b - 1] + two.o2, D2[a][b - 1]) + two.e2;
                }
                H[a][b] =
                    std::min({i || j ? INF : 0, i && j ? H[a - 1][b - 1] + (q[a - 1] == t[b - 1] ? 0 : two.x) : INF,
                              I1[a][b], I2[a][b], D1[a][b], D2[a][b]});
            }
        const int best = H[size_t(n)][size_t(m)];
        Ops ops;
        const int got = grid.global(v, two, best + 1 + int(r() % 200), ops);
        size_t i = 0, j = 0;
        CHECK(got == best);
        CHECK(cost(two, q, t, ops, i, j) == best && i == q.size() && j == t.size());
        // from one corner on, to the end of the query or to anywhere
        std::vector<std::vector<int>> S(size_t(n) + 1, std::vector<int>(size_t(m) + 1, -INF)), E = S, F = S;
        int top = 0, end = -INF;
        const int o = one.o1, e = one.e1 - 1;
        for (int a = 0; a <= n; ++a)
            for (int b = 0; b <= m; ++b) {
                const size_t x = size_t(a), y = size_t(b);
                if (a) E[x][y] = std::max(S[x - 1][y] - o, E[x - 1][y]) - e;
                if (b) F[x][y] = std::max(S[x][y - 1] - o, F[x][y - 1]) - e;
                S[x][y] = std::max({a || b ? -INF : 0,
                                    a && b ? S[x - 1][y - 1] + (q[x - 1] == t[y - 1] ? 2 : 2 - one.x) : -INF, E[x][y],
                                    F[x][y]});
                top = std::max(top, S[x][y]);
                if (a == n) end = std::max(end, S[x][y]);
            }
        const int clip = 10;
        ops.clear();
        const auto ext = reach.extend(v, one, clip, 1 << 13, 0, ops);
        const int want = std::max(end, top - clip);
        if (want > 0) {
            CHECK(ext.score == (end >= top - clip ? end : top));
            size_t i2 = 0, j2 = 0;
            const int c = cost(one, q, t, ops, i2, j2);
            CHECK(i64(i2) == ext.v && i64(j2) == ext.h && int(i2 + j2) - c == ext.score);
        }
    }
}

// The same inside tandem repeats, by the law for them: end to end, and to the end of the query wherever in the text that is.
static void repeats() {
    Rng r(6);
    Grid grid;
    const auto pick = [&](u64 n) { return int(r() % n); };
    for (int round = 0; round < 3000; ++round) {
        const std::string unit = dna(r, 1 + r() % 60);
        std::string t;
        for (const size_t len = 20 + r() % (round % 10 ? 300 : 2500); t.size() < len;)
            for (char c : unit) t += pick(25) ? c : "ACGT"[r() & 3];
        const size_t a = r() % t.size(), b = std::min(t.size(), a + r() % (3 * unit.size() + 3));
        std::string q = r() & 1 ? t.substr(0, a) + t.substr(b) : t.substr(0, b) + t.substr(a);
        for (char& c : q)
            if (!pick(60)) c = "ACGT"[r() & 3];
        const bool open = round % 2;
        if (open) {
            q = q.substr(0, 1 + r() % std::max<size_t>(1, q.size()));
            t += dna(r, r() % 400);
        }
        if (q.empty()) q = "A";
        Pen P{40, 78, 7, 162, 3, 2};
        if (round % 3 == 0) P.x = 20, P.o1 = 36;  // in noisy reads
        const size_t n = q.size(), m = t.size();
        std::vector<int> H(m + 1), D1(m + 1, 1 << 28), D2 = D1;
        for (size_t j = 0; j <= m; ++j) H[j] = gap(P, int(j));
        for (size_t i = 1; i <= n; ++i) {
            int corner = H[0], I1 = 1 << 28, I2 = 1 << 28;
            H[0] = gap(P, int(i));
            for (size_t j = 1; j <= m; ++j) {
                I1 = std::min(I1, H[j - 1] + P.o1) + P.e1;
                I2 = std::min(I2, H[j - 1] + P.o2) + P.e2;
                D1[j] = std::min(D1[j], H[j] + P.o1) + P.e1;
                D2[j] = std::min(D2[j], H[j] + P.o2) + P.e2;
                const int s = corner + (q[i - 1] == t[j - 1] ? 0 : P.x);
                corner = H[j];
                H[j] = std::min({s, I1, I2, D1[j], D2[j]});
            }
        }
        int best = H[m];
        if (open) {  // what is lost against a query that matches throughout
            best = 1 << 28;
            for (size_t j = 0; j <= m; ++j) best = std::min(best, H[j] + int(n) - int(j));
        }
        const auto Q = packed(q), T = packed(t);
        const View v{Q.data(), int(n), T.data(), int(m)};
        Ops ops;
        size_t i = 0, j = 0;
        if (open) {
            i32 used = 0;
            CHECK(grid.open_end(v, P, best + 1 + pick(200), ops, used) == best);
            const int c = cost(P, q, t, ops, i, j);
            CHECK(i == n && int(j) == used && c + int(n) - int(j) == best);
        } else {
            CHECK(grid.global(v, P, best + 1 + pick(200), ops) == best);
            CHECK(cost(P, q, t, ops, i, j) == best && i == n && j == m);
        }
    }
}

// A record that is longer than a piece of the file is found once its text is there, not when the file ends.
static void long_records() {
    const std::string path = std::string(std::getenv("TMPDIR") ? std::getenv("TMPDIR") : ".") + "/long.fq";
    Rng r(15);
    const std::string few = dna(r, 9000);
    std::vector<size_t> sizes{20, 7'000'000, 300, 2'600'000, 5'300'000, 9000};
    for (int k = 0; k < 4000; ++k) sizes.push_back(9000);
    {
        std::ofstream f(path);
        for (size_t k = 0; k < sizes.size(); ++k) {
            std::string s;
            while (s.size() < sizes[k]) s += few;
            s.resize(sizes[k]);
            f << '@' << k << '\n' << s << "\n+\n" << std::string(s.size(), 'I') << '\n';
        }
    }
    bgzf::Codec codec;
    Stream s(path);
    size_t text = 0, seen = 0, used = 0, most = 0;
    for (;;) {
        Block b;
        const bool more = s.parse(b, 0, ~0ULL, ~size_t(0));
        for (const Item& i : b.r[0]) {
            CHECK(i.r.name == std::to_string(seen) && i.r.seq.size() == sizes[seen] && i.r.qual.size() == sizes[seen]);
            used += 2 * sizes[seen++];
        }
        most = std::max(most, text - std::min(text, used));
        if (!more) break;
        auto p = s.fetch(s.claim(), codec);
        text += p.buf->n - p.beg;
        s.deliver(std::move(p));
        s.join(s.take());
    }
    CHECK(seen == sizes.size());
    CHECK(most < 2 * 14'000'000 + 2 * Stream::PLAIN);
    ::unlink(path.c_str());
}

// Paths that begin with a long gap, and limits just above what they cost: a search is given up only when no path is left.
static void borders() {
    Rng r(12);
    Grid grid;
#if defined(__x86_64__) && defined(__GNUC__)
    const bool wide = wide_vectors;
#endif
    const auto pick = [&](u64 n) { return int(r() % n); };
    for (int round = 0; round < 4000; ++round) {
        std::string t = dna(r, 120 + r() % 500), q = t;
        for (char& c : q)
            if (!pick(80)) c = "ACGT"[r() & 3];
        const size_t g = 50 + r() % (round % 8 ? 150 : 900), at = r() % q.size();
        if (round % 4 > 1) {  // and come back later, in part
            const std::string more = dna(r, 1 + r() % g);
            if (round & 1) q.insert(at, more);
            else t.insert(at, more);
        }
        (round & 1 ? t : q).insert(0, dna(r, g));
        Pen P = round % 3 ? Pen{40, 78, 7, 162, 3, 2} : Pen{10, 12, 5, 52, 3};
        if (round % 5 == 0) P.o2 = 1 << 26;
        const size_t n = q.size(), m = t.size();
        std::vector<int> H(m + 1), D1(m + 1, 1 << 28), D2 = D1;
        for (size_t j = 0; j <= m; ++j) H[j] = gap(P, int(j));
        for (size_t i = 1; i <= n; ++i) {
            int corner = H[0], I1 = 1 << 28, I2 = 1 << 28;
            H[0] = gap(P, int(i));
            for (size_t j = 1; j <= m; ++j) {
                I1 = std::min(I1, H[j - 1] + P.o1) + P.e1;
                I2 = std::min(I2, H[j - 1] + P.o2) + P.e2;
                D1[j] = std::min(D1[j], H[j] + P.o1) + P.e1;
                D2[j] = std::min(D2[j], H[j] + P.o2) + P.e2;
                const int s = corner + (q[i - 1] == t[j - 1] ? 0 : P.x);
                corner = H[j];
                H[j] = std::min({s, I1, I2, D1[j], D2[j]});
            }
        }
        int end = 1 << 28;  // of the paths that reach the text at all
        for (size_t j = 1; j <= m; ++j) end = std::min(end, H[j] + int(n) - int(j));
        const auto Q = packed(q), T = packed(t);
        const View v{Q.data(), int(n), T.data(), int(m)};
        const int more = 1 + pick(round & 8 ? 4 : 100);
        for (int k = 0; k < 2; ++k) {
#if defined(__x86_64__) && defined(__GNUC__)
            wide_vectors = wide && k;
#endif
            Ops ops;
            i32 used = 0;
            CHECK(grid.global(v, P, H[m] + more, ops) == H[m]);
            ops.clear();
            CHECK(grid.open_end(v, P, end + more, ops, used) == end);
        }
    }
#if defined(__x86_64__) && defined(__GNUC__)
    wide_vectors = wide;
#endif
}

// What says that a place is hopeless never claims more than the side of a match really costs.
#if defined(__x86_64__) && defined(__GNUC__) && defined(__AVX2__) && !defined(STADIA_PORTABLE)
static void sieves() {
    Rng r(14);
    Glance glance;
    int ruled = 0;
    for (int round = 0; round < 20000 && wide_vectors; ++round) {
        const i32 n = 30 + i32(r() % (round % 4 ? 220 : 480));
        std::string t = dna(r, size_t(n) + 400), q;
        const u64 some = 4 + r() % 40, gaps = 20 + r() % 200;
        const size_t at = 150 + r() % 50;
        const i32 from = i32(r() % u64(n)), k = std::min(n - from, 12);  // the match is at [from, from + k)
        for (size_t i = 0; i < size_t(n); ++i) q += t[at + i];
        const auto change = [&](size_t i) {
            if (!(r() % some)) q[i] = "ACGT"[r() & 3];
            if (!(r() % gaps)) (r() & 1) ? void(q.insert(i, dna(r, 1 + r() % 24))) : void(q.erase(i, 1 + r() % 9));
        };
        std::string head = q.substr(0, size_t(from)), mid = q.substr(size_t(from), size_t(k)), tail = q.substr(size_t(from + k));
        const size_t h = head.size(), l = tail.size();
        q = tail;
        for (size_t i = 0; i < q.size(); ++i) change(i);
        q += dna(r, l);
        tail = q.substr(0, l);
        q = std::string(head.rbegin(), head.rend());
        for (size_t i = 0; i < q.size(); ++i) change(i);
        q += dna(r, h);
        head = q.substr(0, h);
        std::reverse(head.begin(), head.end());
        q = head + mid + tail;
        std::vector<u8> code(q.size());
        std::vector<double> miss(q.size()), upto(q.size() + 1, 0.0);
        for (size_t i = 0; i < size_t(n); ++i) {
            code[i] = code_table()[u8(q[i])];
            miss[i] = 1 + double(r() % 120) / 8;
            upto[i + 1] = upto[i] + double(round & 1 ? r() % 17 : 1) / 8;
        }
        glance.read(n, 2 + double(r() % 90) / 8, 0.25 + double(r() % 30) / 8, code.data(), [&](i32 i) { return miss[size_t(i)]; }, upto.data(), double(r() % 160) / 8);
        CHECK(glance.sieve_ready());
        const auto text = [&](i32 i) {
            u64 w = 0;
            for (i32 b = 0; b < 32; ++b) w |= u64(code_table()[u8(t[size_t(i64(at) + i + b)])]) << (2 * b);
            return w;
        };
        for (const bool behind : {false, true}) {
            const i32 edge = behind ? from + k : from, bases = behind ? n - edge : edge;
            if (bases <= 0) continue;
            for (i32 i = 0; i < bases + 32; ++i) glance.text()[i] = i16(code_table()[u8(t[size_t(i64(at) + (behind ? edge + i : edge - 1 - i))])]);
            const i32 cost = glance.run(behind, bases, 1 << 28).cost, limit = round % 3 ? 8000 : i32(r() % 800), enough = i32(r() % u64(std::min(limit, 400) + 1));
            const i32 least = glance.at_least(behind, edge, limit, enough, text);
            CHECK(least <= cost);
            ruled += least > 0;
        }
    }
    CHECK(!wide_vectors || ruled > 2000);
}
#else
static void sieves() {}
#endif

// Windows that are nearly too large, or too large: both widths find the same path, or none.
#if defined(__x86_64__) && defined(__GNUC__)
static void large_windows() {
    Rng r(7);
    Grid grid;
    const Pen P{40, 78, 7, 162, 3, 2};
    const bool wide = wide_vectors;
    for (int round = 0; round < 60; ++round) {
        const std::string t = dna(r, 7000 + r() % 3000);
        std::string q;
        const u64 some = 10 + r() % 100;
        for (size_t i = 0; i < t.size(); ++i) {
            q += r() % some ? t[i] : "ACGT"[r() & 3];
            if (r() % (8 * some) == 0) (r() & 1) ? void(i += r() % 300) : void(q += dna(r, r() % 300));
        }
        const auto Q = packed(q), T = packed(t);
        const View v{Q.data(), int(q.size()), T.data(), int(t.size())};
        int got[2];
        for (int k = 0; k < 2; ++k) {
            wide_vectors = wide && k;
            Ops ops;
            got[k] = grid.global(v, P, 1 << 26, ops);
            size_t i = 0, j = 0;
            CHECK(got[k] == 1 << 26 || cost(P, q, t, ops, i, j) == got[k]);
        }
        CHECK(got[0] == got[1]);
    }
    wide_vectors = wide;
}
#else
static void large_windows() {}
#endif

// Damage to the temporary file, or a file that lost its end, stops the program; the records are not silently fewer.
#ifdef __linux__
#include <sys/wait.h>
static void damaged_runs() {
    Rng r(4);
    Genome g;
    g.ctg.push_back({"c", 0, 50000000, 0});
    g.G = 50000000;
    Writer w(g, "");
    std::vector<Placed> none;
    const std::string path = std::string(std::getenv("TMPDIR") ? std::getenv("TMPDIR") : ".") + "/damaged.bam";
    for (int mode = 0; mode < 3; ++mode) {  // 0: untouched, 1: overwritten, 2: cut
        std::fflush(nullptr);
        const pid_t child = ::fork();
        if (!child) {
            if (!std::freopen("/dev/null", "w", stderr)) ::_exit(9);
            {
                Team team(2);
                Sorter s(g, team, path, 1 << 20);
                for (int turn = 0; turn < 3; ++turn) {
                    for (int i = 0; i < 300; ++i) {
                        const std::string b = dna(r, 5000), q(5000, 'I'),
                                          name = "r" + std::to_string(turn * 1000 + i);
                        Placed p;
                        p.main = true;
                        p.pos = i64(r() % 40000000);
                        p.end = p.pos + 5000;
                        push(p.cigar, '=', 5000);
                        const Rec x{name, b, q, {}};
                        Bytes z;
                        w.bam(z, Row{&x, 0, &p, nullptr, &none});
                        s.add(0, z.data(), z.n);
                    }
                    s.spill();
                }
                bool found = false;
                for (int fd = 3; fd < 64; ++fd) {
                    char to[4096];
                    const ssize_t n = ::readlink(("/proc/self/fd/" + std::to_string(fd)).c_str(), to, sizeof to);
                    if (n <= 0 || std::string(to, size_t(n)).find("damaged.bam.tmp") == std::string::npos ||
                        std::string(to, size_t(n)).find(".run") == std::string::npos)
                        continue;
                    found = true;
                    struct stat st{};
                    if (::fstat(fd, &st) || st.st_size < 1000) ::_exit(8);
                    const std::string junk(64, 'x');
                    if (mode == 1 && ::pwrite(fd, junk.data(), junk.size(), st.st_size / 2) != 64) ::_exit(7);
                    if (mode == 2 && ::ftruncate(fd, st.st_size / 2)) ::_exit(7);
                }
                if (!found) ::_exit(6);
                s.finish("@HD\tVN:1.6\tSO:coordinate\n");
            }
            ::_exit(0);
        }
        int state = 0;
        ::waitpid(child, &state, 0);
        CHECK(WIFEXITED(state));
        CHECK(mode ? WEXITSTATUS(state) == 2 && ::access(path.c_str(), F_OK)
                   : WEXITSTATUS(state) == 0 && !::access(path.c_str(), F_OK));
        ::unlink(path.c_str());
        ::unlink((path + ".bai").c_str());
    }
}

// Finished parts of the file wait for the one before them. However they are spread over the genome, together they
// take no more than the memory that the sorter was given, also while a slow disk takes its time to write them.
#include <sys/resource.h>
#include <sys/syscall.h>
static std::atomic<bool> slow_disk{false};
extern "C" ssize_t pwrite(int fd, const void* p, size_t n, off_t at) {
    if (slow_disk) std::this_thread::sleep_for(std::chrono::nanoseconds(n * 5));  // 200 MB a second for each thread
    return ::syscall(SYS_pwrite64, fd, p, n, at);
}
static void waiting_output(bool slow) {
    std::fflush(nullptr);
    const pid_t child = ::fork();
    if (!child) {
        {
            constexpr size_t BUDGET = 64 << 20, BASES = 6000, RECORDS = 60000;
            Rng r(5);
            Genome g;
            g.ctg.push_back({"c", 0, 200000000, 0});
            g.G = 200000000;
            Writer w(g, "");
            std::vector<Placed> none;
            Team team(slow ? 16 : 4);
            slow_disk = slow;
            Sorter s(g, team, std::string(std::getenv("TMPDIR") ? std::getenv("TMPDIR") : ".") + "/waiting.bam",
                     BUDGET);
            for (size_t i = 0; i < RECORDS; ++i) {
                std::string b = dna(r, BASES), q(BASES, '!');
                for (char& c : q) c = char('!' + r() % 60);
                Placed p;
                p.main = true;
                p.pos = i64(i % 3 ? r() % 190000000 : r() % 1000000);  // a third of all lies in the first megabase
                p.end = p.pos + i64(BASES);
                push(p.cigar, '=', i64(BASES));
                const std::string name = std::to_string(i);
                const Rec x{name, b, q, {}};
                Bytes z;
                w.bam(z, Row{&x, 0, &p, nullptr, &none});
                s.add(0, z.data(), z.n);
                if (s.full()) s.spill();
            }
            s.finish("@HD\tVN:1.6\tSO:coordinate\n");
        }
        struct rusage u{};
        ::getrusage(RUSAGE_SELF, &u);
        std::printf("most memory while sorting 550 MB with 64%s: %ld MB\n", slow ? ", slow disk" : "", u.ru_maxrss >> 10);
        std::fflush(stdout);
#if defined(__SANITIZE_ADDRESS__)
        constexpr long MOST = 1 << 20;  // the sanitizer keeps freed memory for itself
#elif defined(__has_feature)
#if __has_feature(address_sanitizer)
        constexpr long MOST = 1 << 20;
#else
        constexpr long MOST = 200;
#endif
#else
        constexpr long MOST = 200;  // without the limit about 350
#endif
        ::_exit(u.ru_maxrss >> 10 < MOST ? 0 : 1);
    }
    int state = 0;
    ::waitpid(child, &state, 0);
    CHECK(WIFEXITED(state) && !WEXITSTATUS(state));
    ::unlink((std::string(std::getenv("TMPDIR") ? std::getenv("TMPDIR") : ".") + "/waiting.bam").c_str());
    ::unlink((std::string(std::getenv("TMPDIR") ? std::getenv("TMPDIR") : ".") + "/waiting.bam.bai").c_str());
}

// BAM has 28 bits for the length of an operation. Longer ones, clips among them, are refused; they do not come out as
// others.
static void long_operations() {
    for (const auto& [n, fits] : {std::pair<i64, bool>{(1 << 28) - 1, true}, {1 << 28, false}}) {
        std::fflush(nullptr);
        const pid_t child = ::fork();
        if (!child) {
            if (!fits) ::close(2);  // the message
            Genome g;
            g.ctg.push_back({"c", 0, 1000, 0});
            g.G = 1000;
            const std::string b(size_t(n) + 100, 'A');
            Placed p;
            p.end = 100;
            push(p.cigar, 'H', n);
            push(p.cigar, '=', 100);
            Writer w(g, "");
            const Rec x{"r", b, {}, {}};
            Bytes z;
            const std::vector<Placed> none;
            w.bam(z, Row{&x, 2048, &p, nullptr, &none});
            u32 first;
            std::memcpy(&first, z.data() + 4 + 32 + 2, 4);
            ::_exit(i64(first >> 4) == n && (first & 15) == 5 ? 0 : 3);
        }
        int state = 0;
        ::waitpid(child, &state, 0);
        CHECK(WIFEXITED(state) && WEXITSTATUS(state) == (fits ? 0 : 2));
    }
}
#else
static void damaged_runs() {}
static void waiting_output(bool) {}
static void long_operations() {}
#endif

// What the encoder writes is read by zlib, whatever the block looks like, and it never leaves the space it was given.
static void compressing() {
    std::mt19937_64 rng(11);
    Deflate pack;
    std::vector<unsigned char> in, out, back(70000);
    size_t small = 0, large = 0;
    auto test = [&](const char* what) {
        const size_t n = in.size(), full = n + 700;
        out.assign(full + 16, 0xA5);
        const size_t m = pack(in.data(), n, out.data(), full);
        z_stream z{};
        inflateInit2(&z, -15);
        z.next_in = out.data();
        z.avail_in = uInt(m);
        z.next_out = back.data();
        z.avail_out = uInt(back.size());
        const int r = inflate(&z, Z_FINISH);
        const bool good = m && r == Z_STREAM_END && z.total_out == n && z.total_in == m &&
                          std::equal(in.begin(), in.end(), back.begin());
        inflateEnd(&z);
        if (!good) std::printf("compressing %s, %zu bytes\n", what, n);
        failed += !good;
        small += m;
        large += n;
        for (const size_t room : {m, m - 1, m / 2, size_t(rng() % (m + 1)), size_t(0)}) {
            out.assign(full + 16, 0xA5);
            const size_t k = pack(in.data(), n, out.data(), room);
            if (k > room || (k && k != m) ||
                std::any_of(out.begin() + i64(room), out.end(), [](unsigned char c) { return c != 0xA5; })) {
                std::printf("compressing %s, %zu bytes into %zu\n", what, n, room);
                ++failed;
            }
        }
    };
    for (int turn = 0; turn < 60; ++turn)
        for (const size_t n : {size_t(0), size_t(1), size_t(2), size_t(7), size_t(8), size_t(9), size_t(17),
                               size_t(rng() % 300), size_t(rng() % 5000), size_t(rng() % 64001), size_t(64000)}) {
            in.resize(n);
            for (auto& c : in) c = u8(rng());
            test("noise");
            const unsigned kinds = 1 + unsigned(rng() % 5);
            for (auto& c : in) c = u8('A' + rng() % kinds);
            test("few letters");
            for (size_t i = 0; i < n;)  // runs of any length, also around 258, the longest match
                for (size_t k = rng() % 3 ? rng() % 20 : 250 + rng() % 600, c = rng() % 7; k-- && i < n;)
                    in[i++] = u8(c);
            test("runs");
            for (size_t i = 0; i < n;
                 ++i)  // copies from any distance, also around 32768, the longest that the format knows
                in[i] = u8(rng());
            for (size_t i = 40; i + 400 < n; i += rng() % 900) {
                const size_t d = rng() % 2 ? 32760 + rng() % 16 : 1 + rng() % i, k = rng() % 400;
                if (d <= i)
                    for (size_t j = i; j < i + k; ++j) in[j] = in[j - d];
            }
            test("copies");
            for (size_t i = 0, a = 1, b = 1, left = 1, c = 0; i < n;
                 ++i) {  // counts like Fibonacci numbers ask for the longest codes
                in[i] = u8(c);
                if (!--left) left = std::exchange(a, std::exchange(b, a + b)), ++c;
            }
            std::shuffle(in.begin(), in.end(), rng);
            test("skewed");
        }
    if (small > large) ++failed, std::puts("compressing makes it larger");
}

int main() {
    compressing();
    damaged_runs();  // first: they fork, and there are no threads yet
    waiting_output(false);
    waiting_output(true);
    long_operations();
    kernels();
    repeats();
    borders();
    long_records();
    sieves();
    large_windows();
    mosaics();
    contigs();
#if defined(__x86_64__) && defined(__GNUC__)
    if (wide_vectors) {
        wide_vectors = false;
        kernels();
        repeats();
        wide_vectors = true;
    }
#endif
    sorting();
    second_look();
    wide_coordinates();
    std::printf(failed ? "%d checks failed\n" : "all checks passed\n", failed);
    return failed != 0;
}
