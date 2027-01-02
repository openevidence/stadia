// Sparse suffix array over canonical strict-minimum open syncmers.
// A k-mer is sampled iff its central s-mer has a strictly smaller canonical hash than the other 2t s-mers of the
// k-mer. The rule sees only the k-mer and is the same on both strands; repeats of period <= t are never sampled. A
// k-mer is read in the direction in which its central base is A or C, so one entry per place serves both strands, and
// half of the seeds grow to the left and half to the right of a read. Entries are kept in the order of the text that
// follows, so a seed can be lengthened until it is rare: no occurrence cut-off exists.
#pragma once
#include "genome.hpp"
namespace stadia {

template <class C, class F>
inline void scan_syncmers(const C c, i64 n, int k, int s, F&& emit) {
    const int w = k - s + 1, t = w / 2;
    const u64 mask = s >= 32 ? ~0ULL : (1ULL << (2 * s)) - 1;
    const int top = 2 * (s - 1);
    u64 f = 0, r = 0;
    i64 run = 0;
    u32 h[64];
    for (i64 i = 0; i < n; ++i) {
        const u8 b = c[i];
        if (b > 3) {
            run = 0;
            continue;
        }
        f = ((f << 2) | b) & mask;
        r = (r >> 2) | (u64(3 - b) << top);
        if (++run < s) continue;
        u64 x = std::min(f, r) + 1;
        x *= 0x9E3779B97F4A7C15ULL;
        x ^= x >> 32;
        x *= 0xD6E8FEB86659FD93ULL;
        h[(i - s + 1) & 63] = u32(x >> 32);
        if (run < k) continue;
        const i64 a = i - k + 1;
        const u32 m = h[(a + t) & 63];
        bool ok = true;
        for (int d = 1; d <= t && ok; ++d) ok = m < h[(a + t - d) & 63] && m < h[(a + t + d) & 63];
        if (ok && emit(a, c[a + (k - 1) / 2] > 1))
            return;  // (start, canonical direction is the other strand); true: stop
    }
}

// First sampled k-mer that starts in [from,to); returns to if there is none.
template <class C>
inline i64 first_syncmer(const C c, i64 n, i64 from, i64 to, int k, int s, bool& rc) {
    i64 at = to;
    const i64 end = std::min(n, to + k - 1);
    scan_syncmers(c + from, end - from, k, s, [&](i64 q, bool r) {
        at = from + q;
        rc = r;
        return true;
    });
    return at;
}

struct Index {
    // An entry is one 64-bit word. How it is divided follows from the size of the genome: `tb` bits for a coordinate of
    // the doubled text, whatever that takes, and the rest for the `kb` bases that come after the p bases of the table.
    int k = 0, s = 0, p = 0, tb = 0, kb = 0;
    Table<u32> off;  // 4^p + 1 bucket starts, relative to sup
    std::vector<u64> sup;
    Table<u64> ent;  // context | coordinate of the first base in canonical direction
    static constexpr i64 DEPTH = 4096;  // the text is compared up to this depth, then by contig name and offset
    static constexpr int SB = 16;
    static int seed_length(
        double places) {  // shortest odd k that meets one of `places` places by chance once in 32 seeds
        const int k2 = int(std::ceil((std::log2(std::max(2.0, places)) + 5.0) / 2.0));
        return std::max(9, k2 | 1);
    }
    u64 coord(u64 e) const { return e & ((1ULL << tb) - 1); }
    u64 start(u64 b) const { return sup[b >> SB] + off[b]; }

    // true if the text at a precedes the text at b; texts equal up to DEPTH go by contig name, then by offset in the
    // text
    static bool before(const Genome& g, u64 a, u64 b, i64 from) {
        const Place A = g.locate(a), B = g.locate(b);
        const i64 la = i64(A.end - a), lb = i64(B.end - b), m = std::min({la, lb, DEPTH});
        for (i64 d = from; d < m; d += 32) {
            u64 x = g.text32(i64(a) + d), y = g.text32(i64(b) + d);
            if (d + 32 > m) {
                x &= low_bases(int(m - d));
                y &= low_bases(int(m - d));
            }
            if (x != y) {
                const int sh = std::countr_zero(x ^ y) & ~1;
                return ((x >> sh) & 3) < ((y >> sh) & 3);
            }
        }
        if (m < DEPTH && la != lb) return la < lb;
        const u32 ra = g.ctg[A.ctg].rank, rb = g.ctg[B.ctg].rank;
        if (ra != rb) return ra < rb;
        const u64 oa = a - A.cbeg, ob = b - B.cbeg;
        return oa != ob ? oa < ob : a < b;
    }

    void build(const Genome& g, Team& team) {
        k = seed_length(2.0 * double(g.known));
        s = k - 8;
        tb = std::bit_width(2 * g.G);
        p = std::clamp(int(std::floor(std::log2(double(g.known) / (k - s + 1) + 1) / 2)) - 1, 4, std::min(k, 15));
        kb = std::min(32 - p, (64 - tb) / 2);
        struct Chunk {
            u64 a, b, beg, end;
        };  // k-mers that start in [a,b) of the segment [beg,end)
        std::vector<Chunk> ch;
        for (const auto& S : g.seg)
            for (u64 a = S.beg; a + k <= S.end; a += 1 << 20)
                ch.push_back({a, std::min<u64>(a + (1 << 20), S.end - k + 1), S.beg, S.end});
        auto scan = [&](const Chunk& c, std::vector<u8>& buf,
                        auto&& f) {  // f(coordinate, bases up to the end of the segment)
            const i64 n = i64(c.b - c.a) + k - 1;
            buf.resize(size_t(n) + 32);
            for (i64 i = 0; i < n; i += 32) {
                u64 w = g.fwd32(i64(c.a) + i);
                for (int j = 0; j < 32; ++j, w >>= 2) buf[size_t(i + j)] = u8(w & 3);
            }
            scan_syncmers(buf.data(), n, k, s, [&](i64 q, bool rc) {
                const u64 x = c.a + u64(q);
                if (rc) f(2 * g.G - x - k, x + k - c.beg);
                else f(x, c.end - x);
                return false;
            });
        };
        std::vector<std::vector<u8>> bufs(size_t(team.size()));
        const size_t nb = size_t(1) << (2 * p);
        std::vector<std::atomic<u32>> cnt(nb);
        team.each(ch.size(), [&](size_t i, int t) {
            scan(ch[i], bufs[size_t(t)], [&](u64 x, u64) {
                cnt[rev2(g.text32(i64(x))) >> (64 - 2 * p)].fetch_add(1, std::memory_order_relaxed);
            });
        });
        off.create(nb + 1);
        sup.resize((nb >> SB) + 1);
        u64 acc = 0;
        for (size_t i = 0; i <= nb; ++i) {
            if ((i & ((1u << SB) - 1)) == 0) sup[i >> SB] = acc;
            off[i] = u32(acc - sup[i >> SB]);
            if (i < nb) {
                const u32 c = cnt[i].load(std::memory_order_relaxed);
                cnt[i].store(0, std::memory_order_relaxed);
                acc += c;
            }
        }
        ent.create(acc);
        team.each(ch.size(), [&](size_t i, int t) {
            scan(ch[i], bufs[size_t(t)], [&](u64 x, u64 room) {
                u64 w = g.text32(i64(x));
                if (room < 32) w &= low_bases(int(room));
                w = rev2(w);
                const u64 b = w >> (64 - 2 * p), ctx = ((w << (2 * p)) >> (64 - 2 * kb)) << tb;
                ent[start(b) + cnt[b].fetch_add(1, std::memory_order_relaxed)] = ctx | x;
            });
        });
        std::vector<std::atomic<u32>>().swap(cnt);
        const size_t step = std::max<size_t>(1, nb / 8192);
        team.each((nb + step - 1) / step, [&](size_t j, int) {
            for (size_t b = j * step; b < std::min(nb, (j + 1) * step); ++b) {
                const u64 lo = start(b), hi = start(b + 1);
                if (hi - lo < 2) continue;
                std::sort(ent.data() + i64(lo), ent.data() + i64(hi));
                for (u64 x = lo; x < hi;) {
                    u64 y = x + 1;
                    while (y < hi && (ent[y] >> tb) == (ent[x] >> tb)) ++y;
                    if (y - x > 1)
                        std::sort(ent.data() + i64(x), ent.data() + i64(y),
                                  [&](u64 a, u64 c) { return before(g, coord(a), coord(c), p + kb); });
                    x = y;
                }
            }
        });
    }
};
}  // namespace stadia
