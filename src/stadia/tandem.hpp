// Stretches of the reference that repeat themselves in tandem. Inside them many alignments are almost equally good,
// and exact matches between read and reference are guesses; every read is therefore aligned across such a stretch as
// a whole, between the same two borders.
#pragma once
#include "genome.hpp"
namespace stadia {
struct Tandem {
    struct Iv {
        u64 beg, end;
    };
    std::vector<Iv> iv;  // forward coordinates, sorted, disjoint
    static constexpr int K = 10, LAG = 2000;

    void build(const Genome& g, Team& team) {
        struct Chunk {
            u64 a, b, beg, end;
        };
        std::vector<Chunk> ch;
        for (const auto& S : g.seg)
            for (u64 a = S.beg; a < S.end; a += 1 << 20)
                ch.push_back({a, std::min<u64>(a + (1 << 20), S.end), S.beg, S.end});
        std::vector<std::vector<Iv>> out(ch.size());
        std::vector<std::vector<i64>> last(size_t(team.size()));
        team.each(ch.size(), [&](size_t c, int t) {
            auto& seen = last[size_t(t)];
            seen.assign(size_t(1) << (2 * K), -1);
            std::vector<u64> done(LAG + 1, 0);
            auto& o = out[c];
            const Chunk& C = ch[c];
            const i64 from = std::max<i64>(i64(C.beg), i64(C.a) - LAG);
            u64 w = 0;
            i64 run = 0;
            for (i64 i = from; i < i64(C.b); ++i) {
                w = ((w << 2) | u64(g.base(u64(i)))) & ((1ULL << (2 * K)) - 1);
                if (++run < K) continue;
                const i64 prev = seen[w];
                seen[w] = i;
                const i64 p = i - prev;
                if (prev < 0 || p > LAG || i < i64(C.a) || u64(i) < done[size_t(p)]) continue;
                // maximal stretch around i that matches itself p bases before: a match counts 1, a mismatch -2, until
                // 20 below the best
                i64 r = i + 1, l = i - K + 1;
                int s = 0, top = 0;
                for (i64 x = i + 1; x < i64(C.end) && s > top - 20; ++x) {
                    s += g.base(u64(x)) == g.base(u64(x - p)) ? 1 : -2;
                    if (s > top) {
                        top = s;
                        r = x + 1;
                    }
                }
                const int right = top;
                s = top = 0;
                for (i64 x = i - K; x - p >= i64(C.beg) && s > top - 20; --x) {
                    s += g.base(u64(x)) == g.base(u64(x - p)) ? 1 : -2;
                    if (s > top) {
                        top = s;
                        l = x;
                    }
                }
                done[size_t(p)] = u64(r);
                if (right + top + K >= 16 && 2 * (r - l) >= p && r - l + p >= 24) o.push_back({u64(l - p), u64(r)});
            }
        });
        for (auto& o : out) iv.insert(iv.end(), o.begin(), o.end());
        std::sort(iv.begin(), iv.end(),
                  [](const Iv& a, const Iv& b) { return a.beg != b.beg ? a.beg < b.beg : a.end < b.end; });
        size_t n = 0;
        for (const Iv& x : iv) {
            if (n && x.beg <= iv[n - 1].end) iv[n - 1].end = std::max(iv[n - 1].end, x.end);
            else iv[n++] = x;
        }
        iv.resize(n);
        iv.shrink_to_fit();
    }
    size_t first(u64 x) const {
        return size_t(std::partition_point(iv.begin(), iv.end(), [&](const Iv& a) { return a.end <= x; }) -
                      iv.begin());
    }  // first stretch that ends after x
};
}  // namespace stadia
