// How well the genome predicts itself: the chance of each base after the k bases before it, counted over both strands
// of the reference. The order follows from the size of the genome, so that every context is seen about a thousand
// times and no single place can speak for itself. Sequence that is predicted well (satellites, transposons, plain
// repeats) says little about where a read comes from, or that it comes from here at all.
#pragma once
#include "genome.hpp"
namespace stadia {
struct Context {
    int k = 1;
    Table<u8> info;  // -log2 P(base | context) in 1/32 bits; index: context in the order of the text, then the base
    static constexpr int UNIT = 32;
    void build(const Genome& g, Team& team) {
        k = std::clamp(int(std::floor(std::log2(std::max(4.0, 2.0 * double(g.known) / 1024)) / 2)), 1, 12);
        const int w = k + 1;
        const u64 mask = low_bases(w), size = 1ULL << (2 * w);
        struct Chunk {
            u64 a, b;
        };
        std::vector<Chunk> ch;  // words that start in [a,b)
        for (const auto& S : g.seg)
            for (u64 a = S.beg; a + u64(w) <= S.end; a += 1 << 20)
                ch.push_back({a, std::min<u64>(a + (1 << 20), S.end - u64(w) + 1)});
        std::vector<std::atomic<u32>> n(size);
        team.each(ch.size(), [&](size_t c, int) {
            for (u64 a = ch[c].a; a < ch[c].b; a += 16) {
                u64 x = g.fwd32(i64(a));
                const u64 m = std::min<u64>(16, ch[c].b - a);
                for (u64 i = 0; i < m; ++i, x >>= 2) n[x & mask].fetch_add(1, std::memory_order_relaxed);
            }
        });
        info.create(size);
        const u64 step = 1 << 14, low = low_bases(k);
        team.each(
            (size / 4 + step - 1) / step,
            [&](size_t j, int) {  // the first base of a word is in its lowest bits
                for (u64 x = j * step; x < std::min(size / 4, (j + 1) * step); ++x) {
                    double v[4], t = 0;
                    for (u64 b = 0; b < 4; ++b) {
                        const u64 y = (x & low) | b << (2 * k);
                        v[b] = double(n[y].load(std::memory_order_relaxed)) +
                               double(n[(rc32(y) >> (64 - 2 * w)) & mask].load(std::memory_order_relaxed)) + 0.5;
                        t += v[b];
                    }
                    for (u64 b = 0; b < 4; ++b)
                        info[x | b << (2 * k)] = u8(std::clamp(std::lround(-UNIT * std::log2(v[b] / t)), 0L, 255L));
                }
            });
    }
};
}  // namespace stadia
