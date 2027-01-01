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
        // Where a stretch ends depends a little on where the search meets it. So every segment is searched from both ends,
        // and the result is the same for a reference and its reverse complement.
        struct Chunk {
            u64 a, b, beg, end;
            bool back;  // positions count from the end of the segment
        };
        std::vector<Chunk> ch;
        for (const auto& S : g.seg)
            for (u64 a = S.beg; a < S.end; a += 1 << 20)
                for (const bool back : {false, true}) ch.push_back({a, std::min<u64>(a + (1 << 20), S.end), S.beg, S.end, back});
        std::vector<std::vector<Iv>> out(ch.size());
        struct Seen {  // where a word was met last; what earlier chunks have left lies below `past`
            std::vector<u32> at;
            u32 past = 0;
        };
        std::vector<Seen> last(size_t(team.size()));
        std::vector<std::vector<u8>> text(size_t(team.size()));
        team.each(ch.size(), [&](size_t c, int t) {
            auto& [seen, past] = last[size_t(t)];
            if (seen.empty() || past > 1U << 31) {
                seen.assign(size_t(1) << (2 * K), 0);
                past = 0;
            }
            std::vector<u64> done(LAG + 1, 0);
            auto& o = out[c];
            const Chunk& C = ch[c];
            const i64 from = std::max<i64>(i64(C.beg), i64(C.a) - LAG), to = std::min<i64>(i64(C.b) + LAG, i64(C.end));
            auto& near = text[size_t(t)];  // the bases around here, one by one
            near.resize(size_t(to - from) + 32);
            const i64 zero = C.back ? i64(2 * g.G - C.beg - C.end) : 0;  // the other strand
            for (i64 i = from; i < to; i += 32) {
                u64 w = g.text32(zero + i);
                for (int j = 0; j < 32; ++j, w >>= 2) near[size_t(i - from + j)] = u8(w & 3);
            }
            const auto base = [&](i64 i) { return i >= from && i < to ? int(near[size_t(i - from)]) : g.base(u64(zero + i)); };
            u64 w = 0;
            i64 run = 0;
            for (i64 i = from; i < i64(C.b); ++i) {
                w = ((w << 2) | u64(near[size_t(i - from)])) & ((1ULL << (2 * K)) - 1);
                if (++run < K) continue;
                const u32 now = past + 1 + u32(i - from), prev = seen[w];
                seen[w] = now;
                const i64 p = i64(now) - prev;
                if (prev <= past || p > LAG || i < i64(C.a) || u64(i) < done[size_t(p)]) continue;
                // maximal stretch around i that matches itself p bases before: a match counts 1, a mismatch -2, until
                // 20 below the best
                i64 r = i + 1, l = i - K + 1;
                int s = 0, top = 0;
                for (i64 x = i + 1; x < i64(C.end) && s > top - 20; ++x) {
                    s += base(x) == base(x - p) ? 1 : -2;
                    if (s > top) {
                        top = s;
                        r = x + 1;
                    }
                }
                const int right = top;
                s = top = 0;
                for (i64 x = i - K; x - p >= i64(C.beg) && s > top - 20; --x) {
                    s += base(x) == base(x - p) ? 1 : -2;
                    if (s > top) {
                        top = s;
                        l = x;
                    }
                }
                done[size_t(p)] = u64(r);
                if (right + top + K < 16 || 2 * (r - l) < p || r - l + p < 24) continue;
                const u64 a = u64(l - p), b = u64(r);
                o.push_back(C.back ? Iv{C.beg + C.end - b, C.beg + C.end - a} : Iv{a, b});
            }
            past += u32(i64(C.b) - from) + 1;
        });
        for (auto& o : out) iv.insert(iv.end(), o.begin(), o.end());
        std::sort(iv.begin(), iv.end(),
                  [](const Iv& a, const Iv& b) { return a.beg != b.beg ? a.beg < b.beg : a.end < b.end; });
        size_t n = 0;
        for (const Iv& x : iv) {
            // stretches of two contigs may touch, but do not join
            if (n && x.beg <= iv[n - 1].end && x.beg < g.locate(iv[n - 1].beg).end) iv[n - 1].end = std::max(iv[n - 1].end, x.end);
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
