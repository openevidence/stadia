// Compresses one block of at most 64 KB into the deflate format (RFC 1951), fast for what BAM files consist of:
// qualities in long runs, bases that repeat only where reads overlap, and little else. Repeats are looked for at one
// earlier position, that of the last stretch of the same eight bytes; what has none is written as it comes, with
// codes made for each part of the block whose contents differ.
#pragma once
#include "common.hpp"
#if defined(__AVX2__)
#include <immintrin.h>
#endif
namespace stadia {

class Deflate {
    static constexpr int LITERALS = 286, OFFSETS = 30, LONGEST = 14, HASH = 12;
    static constexpr u32 PART = 4096, SAME = 8;
    struct Step {  // literals, then a match; length 0: no match
        u16 plain, length, offset;
    };
    struct Count {
        std::array<u32, LITERALS> lit{};
        std::array<u32, OFFSETS> off{};
        void add(const Count& o) {
            for (size_t i = 0; i < lit.size(); ++i) lit[i] += o.lit[i];
            for (size_t i = 0; i < off.size(); ++i) off[i] += o.off[i];
        }
    };
    struct Part {
        size_t from, to;  // steps
        Count n;
        double bits = 0;
    };
    struct Code {
        std::array<u32, LITERALS> word{};
        std::array<u8, LITERALS> len{};
        int used = 0;
    };
    std::array<u16, 1 << HASH> last_;
    std::vector<Step> step_;
    std::vector<Part> part_;

    static u64 get(const u8* p) {
        u64 v;
        std::memcpy(&v, p, 8);
        return v;
    }
    struct Bits {
        u8 *p, *end;
        u64 w = 0;
        int n = 0;
        bool full = false;
        void put(u64 v, int k) {
            w |= v << n;
            n += k;
        }
        void flush() {  // leaves fewer than 8 bits
            if (p + 8 > end) {
                full = true;
                n = 0;
                w = 0;
                return;
            }
            std::memcpy(p, &w, 8);
            p += n >> 3;
            w >>= n & ~7;
            n &= 7;
        }
    };
    struct Slot {
        u8 sym, extra;
        u16 base;
    };
    static const std::array<Slot, 259>& lengths() {
        static const auto T = [] {
            std::array<Slot, 259> t{};
            int at = 3;
            for (int s = 0; s < 28; ++s) {
                const int e = s < 8 ? 0 : (s - 4) >> 2;
                for (int i = 0; i < 1 << e && at < 258; ++i, ++at) t[size_t(at)] = {u8(s), u8(e), u16(at - i)};
            }
            t[258] = {28, 0, 258};
            return t;
        }();
        return T;
    }
    static const std::array<u8, 256>& turned() {  // bytes with their bits in reverse order
        static const auto T = [] {
            std::array<u8, 256> t{};
            for (int i = 0; i < 256; ++i)
                for (int k = 0; k < 8; ++k) t[size_t(i)] = u8(t[size_t(i)] | (i >> k & 1) << (7 - k));
            return t;
        }();
        return T;
    }
    static const std::array<Slot, 32769>& offsets() {
        static const auto T = [] {
            std::array<Slot, 32769> t{};
            for (u32 d = 1; d <= 32768; ++d) {
                const u32 x = d - 1;
                if (x < 4) t[d] = {u8(x), 0, u16(x + 1)};
                else {
                    const int e = std::bit_width(x) - 2;
                    t[d] = {u8(2 * e + (x >> e)), u8(e), u16((x >> e << e) + 1)};
                }
            }
            return t;
        }();
        return T;
    }
    static Slot offset(u32 d) { return offsets()[d]; }
    // Cheapest prefix code of at most `most` bits: the lengths of Huffman's code, shortened where they are too long.
    static void make(const u32* freq, int n, int most, Code& c) {
        std::array<u32, LITERALS> s;  // count and symbol
        size_t m = 0;
        c.len.fill(0);
        for (int i = 0; i < n; ++i) {
            s[m] = freq[i] << 9 | u32(i);
            m += freq[i] > 0;
        }
        for (int i = 0; m < 2; ++i)
            if (!freq[i]) s[m++] = 1 << 9 | u32(i);
        std::sort(s.begin(), s.begin() + i64(m));
        std::array<u32, LITERALS + 1> w, sum;  // of the leaves and of the pairs, both in rising order
        std::array<u16, LITERALS> over_leaf, over_pair;
        for (size_t i = 0; i < m; ++i) w[i] = s[i] >> 9;
        w[m] = ~0U;
        sum.fill(~0U);
        for (size_t z = 0, a = 0, b = 0; z + 1 < m; ++z) {
            u32 t = 0;
            for (int k = 0; k < 2; ++k) {
                const bool leaf = w[a] <= sum[b];
                t += leaf ? w[a] : sum[b];
                (leaf ? over_leaf[a] : over_pair[b]) = u16(z);
                a += leaf;
                b += !leaf;
            }
            sum[z] = t;
        }
        std::array<int, 33> count{};
        std::array<u8, LITERALS> deep;
        deep[m - 2] = 0;
        for (size_t z = m - 2; z-- > 0;) deep[z] = u8(std::min(32, deep[over_pair[z]] + 1));
        for (size_t i = 0; i < m; ++i) ++count[size_t(std::min<int>(most, deep[over_leaf[i]] + 1))];
        i64 over = -(i64(1) << most);
        for (int l = 1; l <= most; ++l) over += i64(count[size_t(l)]) << (most - l);
        while (over > 0) {  // makes a shorter code longer until all fit
            int l = most - 1;
            while (!count[size_t(l)]) --l;
            --count[size_t(l)];
            ++count[size_t(l + 1)];
            over -= i64(1) << (most - l - 1);
        }
        for (int l = most - 1; over < 0 && l >= 1;)  // and uses what that has left over
            if (count[size_t(l + 1)] && (i64(1) << (most - l - 1)) <= -over) {
                --count[size_t(l + 1)];
                ++count[size_t(l)];
                over += i64(1) << (most - l - 1);
            } else --l;
        for (int i = 0, l = most; l >= 1; --l)
            for (int k = 0; k < count[size_t(l)]; ++k) c.len[s[size_t(i++)] & 511] = u8(l);
        std::array<u32, 17> next{};
        for (int l = 1, x = 0; l <= most; ++l) {
            next[size_t(l)] = u32(x);
            x = (x + count[size_t(l)]) << 1;
        }
        c.used = 0;
        for (int i = 0; i < n; ++i)
            if (const int l = c.len[size_t(i)]) {
                const u32 x = next[size_t(l)]++;
                c.word[size_t(i)] = u32(turned()[x & 255] << 8 | turned()[x >> 8]) >>
                                    (16 - l);  // the format wants the first bit lowest
                c.used = i + 1;
            }
    }
    static double bits(const u32* f, size_t n) {
        double t = 0, sum = 0;
        for (size_t i = 0; i < n; ++i)
            if (f[i]) {
                sum += f[i];
                t += 3 + f[i] * (32 - lg(f[i]));  // 3: its length in the head of the part
            }
        return sum > 0 ? t - sum * (32 - lg(u32(sum))) : 0;
    }
    static double lg(u32 x) {
        static const auto T = [] {
            std::array<float, 1024> t{};
            for (size_t i = 1; i < t.size(); ++i) t[i] = float(std::log2(double(i)));
            return t;
        }();
        const int s = std::max(0, std::bit_width(x) - 10);
        return double(T[x >> s]) + s;
    }

    void find(const u8* const in, const u32 n) {
        last_.fill(0);
        step_.clear();
        part_.clear();
        const auto& L = lengths();
        u32 at = 0, p = 1, due = PART;  // at: first byte that no step holds yet
        size_t begun = 0;
        Count c;
        std::array<std::array<u32, 256>, 4> seen{};  // by turns, since the same byte often comes twice in a row
        auto plain = [&](u32 to) {
            u32 i = at;
            for (; i + 4 <= to; i += 4)
                for (u32 k = 0; k < 4; ++k) ++seen[k][in[i + k]];
            for (; i < to; ++i) ++seen[0][in[i]];
        };
        auto close = [&] {
            for (size_t i = 0; i < 256; ++i) c.lit[i] = seen[0][i] + seen[1][i] + seen[2][i] + seen[3][i];
            seen = {};
            part_.push_back({begun, step_.size(), c, 0});
            begun = step_.size();
            c = Count{};
        };
        while (p + 8 <= n) {
            const u64 v = get(in + p);
            const size_t h = (v * 0x9E3779B97F4A7C15ULL) >> (64 - HASH);
            u32 o = last_[h];
            last_[h] = u16(p);
            if (get(in + p - 1) == v) o = p - 1;  // a run
            if (get(in + o) != v || p - o > 32768) {
                p += 1 + ((p - at) >> 5);
                if (p >= due + PART && p < n) {
                    plain(p);
                    step_.push_back({u16(p - at), 0, 0});
                    at = p;
                    close();
                    due = p + PART;
                }
                continue;
            }
            const u32 d = p - o;
            u32 e = p + SAME;
#if defined(__AVX2__)
            while (e + 32 <= n) {
                const __m256i va = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(in + e));
                const __m256i vb = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(in + e - d));
                const u32 mask = ~u32(_mm256_movemask_epi8(_mm256_cmpeq_epi8(va, vb)));
                if (mask) {
                    e += u32(std::countr_zero(mask));
                    goto match_done;
                }
                e += 32;
            }
#endif
            while (e + 8 <= n) {
                const u64 x = get(in + e) ^ get(in + e - d);
                if (x) {
                    e += u32(std::countr_zero(x)) >> 3;
                    break;
                }
                e += 8;
            }
#if defined(__AVX2__)
        match_done:;
#endif
            if (e + 8 > n)
                while (e < n && in[e] == in[e - d]) ++e;
            while (p > at && o > 0 && in[p - 1] == in[o - 1]) --p, --o;
            plain(p);
            const u8 so = offset(d).sym;
            u32 left = e - p, before = p - at;
            while (left) {
                const u32 l = left <= 258 ? left : left < 258 + 3 ? left - 3 : 258;
                step_.push_back({u16(before), u16(l), u16(d - 1)});
                ++c.lit[size_t(257 + L[l].sym)];
                ++c.off[so];
                left -= l;
                before = 0;
            }
            if (e + 8 <= n) {
                const u32 k = e - 3;
                last_[(get(in + k) * 0x9E3779B97F4A7C15ULL) >> (64 - HASH)] = u16(k);
            }
            at = p = e;
            if (p >= due) {
                close();
                due = p + PART;
            }
        }
        if (at < n) {
            plain(n);
            step_.push_back({u16(n - at), 0, 0});
        }
        close();
    }

    static void head(Bits& b, const Code& lit, const Code& off, bool last) {
        static constexpr u8 ORDER[19] = {16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15};
        const int nl = std::max(257, lit.used), no = std::max(1, off.used);
        std::array<u8, LITERALS + OFFSETS> all;
        std::copy_n(lit.len.begin(), nl, all.begin());
        std::copy_n(off.len.begin(), no, all.begin() + nl);
        std::array<std::pair<u8, u8>, LITERALS + OFFSETS> run;  // symbol, value of its extra bits
        std::array<u32, 19> f{};
        size_t m = 0;
        for (int i = 0; i < nl + no;) {
            int j = i;
            while (j < nl + no && all[size_t(j)] == all[size_t(i)]) ++j;
            const u8 x = all[size_t(i)];
            int k = j - i;
            if (x) run[m++] = {x, 0}, --k;
            while (k >= 3) {
                const int t = std::min(k, x ? 6 : 138);
                run[m++] = x        ? std::pair<u8, u8>{16, u8(t - 3)}
                           : t < 11 ? std::pair<u8, u8>{17, u8(t - 3)}
                                    : std::pair<u8, u8>{18, u8(t - 11)};
                k -= t;
            }
            while (k-- > 0) run[m++] = {x, 0};
            i = j;
        }
        for (size_t i = 0; i < m; ++i) ++f[run[i].first];
        Code c;
        make(f.data(), 19, 7, c);
        int nc = 19;
        while (nc > 4 && !c.len[ORDER[nc - 1]]) --nc;
        b.put(u64(last) | 2 << 1, 3);
        b.put(u64(nl - 257) | u64(no - 1) << 5 | u64(nc - 4) << 10, 14);
        b.flush();
        for (int i = 0; i < nc; ++i) {
            b.put(c.len[ORDER[i]], 3);
            if (i % 16 == 15) b.flush();
        }
        b.flush();
        for (size_t i = 0; i < m; ++i) {
            const auto [s, x] = run[i];
            b.put(c.word[s], c.len[s]);
            b.put(x, s < 16 ? 0 : s == 16 ? 2 : s == 17 ? 3 : 7);
            b.flush();
        }
    }

public:
    // Returns the size, or 0 if it does not fit into `room`.
    size_t operator()(const void* from, size_t n, void* to, size_t room) {
        const u8* in = static_cast<const u8*>(from);
        find(in, u32(n));
        // Neighbouring parts share their codes unless codes of their own save more than the head that describes them.
        for (Part& x : part_) {
            ++x.n.lit[256];
            x.bits = bits(x.n.lit.data(), LITERALS) + bits(x.n.off.data(), OFFSETS);
        }
        size_t m = 0;
        for (size_t i = 1; i < part_.size(); ++i) {
            Count both = part_[m].n;
            both.add(part_[i].n);
            --both.lit[256];
            const double t = bits(both.lit.data(), LITERALS) + bits(both.off.data(), OFFSETS);
            if (t <= part_[m].bits + part_[i].bits + 60) part_[m] = {part_[m].from, part_[i].to, both, t};
            else if (++m != i) part_[m] = part_[i];
        }
        part_.resize(m + 1);
        u8* const out = static_cast<u8*>(to);
        Bits b{out, out + room};
        const auto& L = lengths();
        Code lit, off;
        for (size_t k = 0; k < part_.size() && !b.full; ++k) {
            const Part& x = part_[k];
            make(x.n.lit.data(), LITERALS, LONGEST, lit);
            make(x.n.off.data(), OFFSETS, LONGEST, off);
            head(b, lit, off, k + 1 == part_.size());
            std::array<u32, 256> one;  // code and length of each byte
            for (size_t i = 0; i < 256; ++i) one[i] = lit.word[i] | u32(lit.len[i]) << 16;
            std::array<u32, 256>
                both;  // length code with the extra bits it asks for, by the length of the match less 3
            for (size_t i = 0; i < 256; ++i) {
                const Slot l = L[i + 3];
                both[i] = lit.word[size_t(257 + l.sym)] | u32(i + 3 - l.base) << lit.len[size_t(257 + l.sym)] |
                          u32(lit.len[size_t(257 + l.sym)] + l.extra) << 24;
            }
            u64 w = b.w;
            int k2 = b.n;
            u8* q = b.p;
            u8* const safe = b.end - 8;
            if (room < 8 || q > safe) return 0;
            auto put = [&](u64 v, int n2) {
                w |= v << k2;
                k2 += n2;
            };
            auto flush = [&] {
                std::memcpy(q, &w, 8);
                q += k2 >> 3;
                w >>= k2 & 56;
                k2 &= 7;
                if (q > safe) {
                    q = safe;
                    b.full = true;
                }
            };
            for (size_t s = x.from; s < x.to; ++s) {
                const Step& z = step_[s];
                const u8* const e = in + z.plain;
                for (; in + 4 <= e; in += 4) {
                    const u32 c0 = one[in[0]], c1 = one[in[1]], c2 = one[in[2]], c3 = one[in[3]], n0 = c0 >> 16,
                              n2 = c2 >> 16, n01 = n0 + (c1 >> 16);
                    const u64 v0 = (c0 & 0xFFFF) | u64(c1 & 0xFFFF) << n0, v1 = (c2 & 0xFFFF) | u64(c3 & 0xFFFF)
                                                                                                    << n2;
                    put(v0 | v1 << n01, int(n01 + n2 + (c3 >> 16)));
                    flush();
                }
                for (; in < e; ++in) put(one[*in] & 0xFFFF, int(one[*in] >> 16));
                flush();
                if (!z.length) continue;
                const u32 l = both[z.length - 3u];
                const Slot o = offset(u32(z.offset) + 1);
                const int nl_bits = int(l >> 24), no_bits = off.len[o.sym] + o.extra;
                const u64 ov = off.word[o.sym] | u64(u32(z.offset) + 1 - o.base) << off.len[o.sym];
                put((l & 0xFFFFFF) | (ov << nl_bits), nl_bits + no_bits);
                flush();
                in += z.length;
            }
            b.w = w;
            b.n = k2;
            b.p = q;
            b.put(lit.word[256], lit.len[256]);
            b.flush();
        }
        if (b.n) {
            b.n = 8;
            b.flush();
        }
        return b.full ? 0 : size_t(b.p - out);
    }
};
}  // namespace stadia
