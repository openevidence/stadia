// Alignment kernels. Penalties are whole bits of a transformed score: matches cost 0; every aligned, inserted or
// deleted base has already given up the 1 bit that it could have earned. Score of an alignment of v query and h text
// bases with penalty p: v + h - p bits.
#pragma once
#include "common.hpp"
namespace stadia {
struct Pen {
    int x, o1, e1, o2, e2;
};

struct View {
    const u64* q;
    int n;
    const u64* t;
    int m;
    const u64* qn = nullptr;
    const u64* tn = nullptr;
};

// End-to-end alignment on anti-diagonals. A cell keeps only how much better it is than its neighbours; these
// differences are small numbers whatever the size of the problem (Suzuki and Kasahara 2018), so 32 cells fit into one
// vector. Scores: 2 per match, 2 - x per mismatch, -(o + (e - 1) g) per gap of g bases, which is the penalty scale of
// Pen seen from the other side. Of equal paths the one with matches as far as possible towards the end is taken.
class Grid {
    static constexpr int W = 32;
    typedef i8 V __attribute__((vector_size(W)));
    static V load(const i8* p) {
        V v;
        std::memcpy(&v, p, W);
        return v;
    }
    static void store(i8* p, V v) { std::memcpy(p, &v, W); }
    static V all(int x) { return V{} + i8(x); }
    typedef u8 U __attribute__((vector_size(W)));  // lanes beyond the band hold anything and may wrap around
    static V add(V a, V b) { return V(U(a) + U(b)); }
    static V sub(V a, V b) { return V(U(a) - U(b)); }
    std::vector<i8> row_, q_, t_, from_;
    struct Line {
        u32 at;
        i32 st;
    };
    std::vector<Line> line_;
    std::vector<i32> high_;
    static int gap(const Pen& P, i64 g) {
        return g ? int(std::min<i64>({P.o1 + P.e1 * g, P.o2 + P.e2 * g, 1 << 29})) : 0;
    }

public:
    static constexpr i64 MOST = 64000000;  // cells
    // How far a path that costs less than `bound` can stray from the diagonals between its two ends.
    static i32 stray(const Pen& P, i64 net, int bound) {
        i32 w = 0;
        for (i32 s = 1 << 14; s; s >>= 1)
            if (gap(P, w + s) + gap(P, net + w + s) < bound) w += s;
        return w + 1;
    }
    static i64 cells(const View& s, const Pen& P, int bound) {
        const i64 net = std::abs(i64(s.m) - s.n);
        return std::min<i64>(i64(s.n) * s.m, (i64(s.n) + s.m) * ((net + 2 * i64(stray(P, net, bound))) / 2 + 1));
    }
    // Cheapest path if one costs less than `bound`; otherwise perhaps some path. Returns its penalty, or `bound` if
    // there is none. Large problems are tried with a small bound first: most paths cost little, and a small bound
    // needs a narrow band.
    int global(const View& s, const Pen& P, int bound, Ops& out) {
        const i64 all = cells(s, P, bound);
        int cost = bound;  // more than MOST cells are never looked at: a path that needs them is not found
        if (all > LARGE) {
            const int net = gap(P, std::abs(i64(s.m) - s.n));
            double more = 128 + (s.n + s.m) / 32;  // how far a bound has lasted tells which one will do
            while (net + more < bound && std::min(all, MOST) * 2 > 3 * cells(s, P, net + int(more))) {
                const int b = net + int(more);
                if ((cost = path(s, P, b)) < b) {
                    give(out);
                    return cost;
                }
                more *= std::max(2.0, 1.25 * (s.n + s.m) / (died_ + 1));
            }
        }
        if (all > MOST) return bound;
        cost = path(s, P, bound);
        give(out);
        return cost;
    }

private:
    static constexpr i64 LARGE = 1 << 15;
    static constexpr i32 PERIOD = 64;
    Ops tmp_;
    i32 died_ = 0;  // row in which the last search ended
    void give(Ops& out) const {
        for (size_t k = tmp_.size(); k--;) push(out, tmp_[k].c, tmp_[k].n);
    }
    int path(const View& s, const Pen& P, int bound) {
        const i32 n = s.n, m = s.m, K = m - n, w = stray(P, std::abs(K), bound);
        i32 kl = std::min(0, K) - w, kh = std::max(0, K) + w;
        tmp_.clear();
        const size_t R = (size_t(m) + 2 * W + 95) & ~size_t(63);
        row_.resize(12 * R);
        q_.resize(size_t(n) + 2 * W);
        t_.resize(size_t(m) + 2 * W);
        line_.resize(size_t(n) + size_t(m));
        for (i32 i = 0; i < n; ++i)
            q_[size_t(n - 1 - i)] = s.qn && (s.qn[i >> 5] >> (2 * (i & 31)) & 1)
                                        ? 4
                                        : i8(s.q[i >> 5] >> (2 * (i & 31)) & 3);  // the query is stored backwards
        for (i32 j = 0; j < m; ++j)
            t_[size_t(j)] = s.tn && (s.tn[j >> 5] >> (2 * (j & 31)) & 1) ? 5 : i8(s.t[j >> 5] >> (2 * (j & 31)) & 3);
        const int o1 = P.o1, e1 = P.e1 - 1, o2 = std::min(P.o2, 1 << 20) > 100 ? P.o1 : P.o2,
                  e2 = P.o2 > 100 ? P.e1 - 1 : P.e2 - 1;
        i8* A[2][6];
        for (int a = 0; a < 2; ++a)
            for (int c = 0; c < 6; ++c)
                A[a][c] = row_.data() + size_t(6 * a + c) * R + W;  // u v x y x2 y2; index [-1] is the border
        auto G = [&](i64 g) { return g ? std::min(o1 + e1 * g, o2 + e2 * g) : 0; };
        auto edge = [&](i32 k) { return i8(G(k) - G(k + 1)); };  // border: one more base of one gap
        const V HIT = all(2), MISS = all(2 - P.x), Q1 = all(o1), QE1 = all(o1 + e1), Q2 = all(o2), QE2 = all(o2 + e2),
                Z = V{};
        size_t used = 0;
        const i32 last = n + m - 2, least = std::min(P.e1, P.o2 > 100 ? P.e1 : P.e2);
        constexpr i32 OFF = 1 << 30;
        i32 ps = 0, pe = -1, lo = OFF, hi = -OFF, first = 0;
        bool listed = false;
        // Now and then the scores themselves are put together from the differences, over two rows, since a match
        // leaps over one. `first`: score of the first cell of a row. A cell is of use if what has been paid up to
        // there and what the way to the end costs at least (a gap may be open already) stay below the bound; what is
        // left pays for a detour. The band shrinks to that.
        auto survey = [&](i32 r, i32 st, i32 en, const i8* u, const i8* v) {
            const i32 c = en - st + 1;
            if (high_.size() < size_t(c)) high_.resize(size_t(c));
            i32* const h = high_.data();
            i32 at = first;
            for (i32 i = 0; i < c - 1; ++i) {
                h[i] = at;
                at += u[st + i + 1] - v[st + i];
            }
            h[c - 1] = at;
            const i32 have = bound - r - 2, k0 = 2 * st - r, twice = 2 * least;
            i32 a = lo, b = hi;  // both in units of what a detour of one diagonal costs, there and back
            for (i32 i = 0; i < c; ++i) {
                const i32 k = k0 + 2 * i, rest = have + h[i] - least * std::abs(K - k),
                          x = twice * std::min(k, K) - rest, y = twice * std::max(k, K) + rest;
                a = rest > 0 && x < a ? x : a;
                b = rest > 0 && y > b ? y : b;
            }
            lo = a;
            hi = b;
        };
        i32 due = 0;  // row of the next survey
        for (i32 r = 0; r <= last; ++r) {
            i32 st = std::max({0, r - n + 1, (r + kl + 1) >> 1}), en = std::min({m - 1, r, (r + kh) >> 1});
            i8 *const *const O = A[(r + 1) & 1], *const *const N = A[r & 1];
            if (!st) {
                O[1][-1] = edge(r);
                O[2][-1] = i8(-o1 - e1);
                O[4][-1] = i8(-o2 - e2);
            } else if (st - 1 < ps || st - 1 > pe) {
                O[1][st - 1] = O[2][st - 1] = i8(-o1 - e1);
                O[4][st - 1] = i8(-o2 - e2);
            }  // left the band: a cell reached by a gap that nobody will continue
            if (en == r) {
                O[0][r] = edge(r);
                O[3][r] = i8(-o1 - e1);
                O[5][r] = i8(-o2 - e2);
            } else if (en > pe) {
                O[0][en] = O[3][en] = i8(-o1 - e1);
                O[5][en] = i8(-o2 - e2);
            }
            if (from_.size() < used + size_t(en - st) + 1 + W)
                from_.resize(2 * from_.size() + size_t(en - st) + 1 + W);
            line_[size_t(r)] = {u32(used), st};
            i8* const D = from_.data() + used - st;
            const i8 *const q = q_.data() + (n - 1 - r), *const t = t_.data();  // cell (text i, query r - i)
            for (i32 i = st; i <= en; i += W) {
                const V v1 = load(O[1] + i - 1), x1 = load(O[2] + i - 1), X1 = load(O[4] + i - 1),
                        u1 = load(O[0] + i), y1 = load(O[3] + i), Y1 = load(O[5] + i);
                V a = add(x1, v1), b = add(y1, u1), a2 = add(X1, v1), b2 = add(Y1, u1),
                  z = load(q + i) == load(t + i) ? HIT : MISS, d = Z;
                V c = a > z;
                d = c ? all(1) : d;
                z = c ? a : z;
                c = b > z;
                d = c ? all(2) : d;
                z = c ? b : z;
                c = a2 > z;
                d = c ? all(3) : d;
                z = c ? a2 : z;
                c = b2 > z;
                d = c ? all(4) : d;
                z = c ? b2 : z;
                store(N[0] + i, sub(z, v1));
                store(N[1] + i, sub(z, u1));
                const V z1 = sub(z, Q1), z2 = sub(z, Q2);
                a = sub(a, z1);
                b = sub(b, z1);
                a2 = sub(a2, z2);
                b2 = sub(b2, z2);
                c = a > Z;
                store(N[2] + i, sub(a & c, QE1));
                d |= c & all(8);
                c = b > Z;
                store(N[3] + i, sub(b & c, QE1));
                d |= c & all(16);
                c = a2 > Z;
                store(N[4] + i, sub(a2 & c, QE2));
                d |= c & all(32);
                c = b2 > Z;
                store(N[5] + i, sub(b2 & c, QE2));
                d |= c & all(64);
                store(D + i, d);
            }
            if (last > 3 * PERIOD) {
                first = !st        ? N[0][0] - i32(G(i64(r) + 1))
                        : st == ps ? first + N[1][st]
                                   : (listed ? high_[size_t(st - 1 - ps)] : first) + N[0][st];
                listed = false;
                if (!r) due = PERIOD;
                if (r >= due) {
                    survey(r, st, en, N[0], N[1]);
                    listed = true;
                    if (r > due) {
                        if (lo > hi) {
                            died_ = r;
                            return bound;
                        }
                        const i32 twice = 2 * least;
                        kl = std::max(kl, lo >= 0 ? lo / twice : -((-lo + twice - 1) / twice));
                        kh = std::min(kh, hi >= 0 ? (hi + twice - 1) / twice : -(-hi / twice));
                        if (kh - kl < 2) {
                            --kl;
                            ++kh;
                        }  // every row keeps a cell
                        lo = OFF;
                        hi = -OFF;
                        due = r + std::max(PERIOD, (kh - kl) / 8);
                    }
                }
            }
            used += size_t(en - st) + 1;
            ps = st;
            pe = en;
        }
        i32 i = m - 1, j = n - 1;
        int st = 0, cost = 0, run = 0;
        char what = 'M';
        auto one = [&](char c) {
            if (c != what) {
                flush(what, run, P, cost);
                what = c;
                run = 0;
            }
            ++run;
        };
        while (i >= 0 && j >= 0) {
            const i32 r = i + j;
            const u8 f = u8(from_[line_[size_t(r)].at + size_t(i - line_[size_t(r)].st)]);
            if (st && !(f >> (st + 2) & 1)) st = 0;
            if (!st) st = f & 7;
            if (!st) {
                one('M');
                cost += q_[size_t(n - 1 - j)] == t_[size_t(i)] ? 0 : P.x;
                --i;
                --j;
            } else if (st & 1) {
                one('D');
                --i;
            } else {
                one('I');
                --j;
            }
        }
        while (i >= 0) {
            one('D');
            --i;
        }
        while (j >= 0) {
            one('I');
            --j;
        }
        flush(what, run, P, cost);
        died_ = last;
        return cost;
    }
    void flush(char c, int run, const Pen& P, int& cost) {
        if (!run) return;
        push(tmp_, c, run);
        if (c != 'M') cost += gap(P, run);
    }
};

// Open-ended extension on anti-diagonals: the best path from a corner to the end of the query, or to any point at the
// price of `clip` bits. Scores as in Grid, as 16-bit numbers, gaps of the first kind only: nothing on the far side
// vouches for a long one. The band is what is still alive: a cell at its edge is given up when it is `drop` bits
// behind the best one or can no longer lead to anything better than what is known.
class Reach {
    static constexpr int W = 16;
    static constexpr i32 NIL = -16000;
    typedef i16 V __attribute__((vector_size(2 * W)));
    typedef i8 B __attribute__((vector_size(W)));
    typedef i16 H8 __attribute__((vector_size(W)));
    static V load(const i16* p) {
        V v;
        std::memcpy(&v, p, sizeof v);
        return v;
    }
    static void store(i16* p, V v) { std::memcpy(p, &v, sizeof v); }
    static V all(int x) { return V{} + i16(x); }
    template <int K>
    static H8 swap(H8 a) {  // lane i takes lane i ^ K
#ifdef __clang__
        return __builtin_shufflevector(a, a, 0 ^ K, 1 ^ K, 2 ^ K, 3 ^ K, 4 ^ K, 5 ^ K, 6 ^ K, 7 ^ K);
#else
        return __builtin_shuffle(a, H8{0 ^ K, 1 ^ K, 2 ^ K, 3 ^ K, 4 ^ K, 5 ^ K, 6 ^ K, 7 ^ K});
#endif
    }
    static i32 top_of(V v) {
        H8 a, b;
        std::memcpy(&a, &v, W);
        std::memcpy(&b, reinterpret_cast<const char*>(&v) + W, W);
        a = a > b ? a : b;
        b = swap<4>(a);
        a = a > b ? a : b;
        b = swap<2>(a);
        a = a > b ? a : b;
        return std::max(a[0], a[1]);
    }
    std::vector<i16> row_, q_, t_;
    std::vector<i8> from_;
    struct Line {
        u32 at;
        i32 lo;
    };
    std::vector<Line> line_;
    Ops tmp_;

public:
    struct Ext {
        i64 score = 0;
        i32 v = 0, h = 0;
        bool end = false;
    };                                 // v, h: bases of the query and of the text; end: all of the query
    static constexpr i32 MOST = 7900;  // bases of the query, so that no score leaves its 16 bits
    // Only results better than `floor` are of interest.
    Ext extend(const View& s, const Pen& P, int clip, int drop, i64 floor, Ops& out) {
        const int o = P.o1, e = P.e1 - 1;
        i32 skip = 0;  // what matches from the start on belongs to every best path
        for (const i32 L = std::min(s.n, s.m); skip < L;) {
            u64 x = get32(s.q, skip) ^ get32(s.t, skip);
            if (s.qn) x |= get32(s.qn, skip);
            if (s.tn) x |= get32(s.tn, skip);
            const i32 r = x ? std::countr_zero(x) >> 1 : 32;
            skip = std::min(L, skip + r);
            if (r < 32) break;
        }
        const i32 n = s.n - skip, m = s.m - skip;
        const size_t R = (size_t(m) + 3 * W + 63) & ~size_t(63);
        if (row_.size() < 4 * R) row_.resize(4 * R);
        i16 *H[2] = {row_.data() + W, row_.data() + R + W}, *const E = row_.data() + 2 * R + W,
            *const F = row_.data() + 3 * R + W;
        if (q_.size() < size_t(n) + 3 * W) q_.resize(size_t(n) + 3 * W);
        if (t_.size() < size_t(m) + 3 * W) t_.resize(size_t(m) + 3 * W);
        i16 *const q = q_.data() + W, *const t = t_.data() + W;
        i32 qe = 0, te = 0;  // the query is stored backwards; both are unpacked as far as needed
        auto more = [&](i32 qi, i32 ti) {
            for (; qe < std::min(n, qi); qe += 32) {
                const u64 x = get32(s.q, skip + qe), y = s.qn ? get32(s.qn, skip + qe) : 0;
                for (i32 k = 0, z = std::min(32, n - qe); k < z; ++k)
                    q[n - 1 - qe - k] = y >> (2 * k) & 1 ? 4 : i16(x >> (2 * k) & 3);
            }
            for (; te < std::min(m, ti); te += 32) {
                const u64 x = get32(s.t, skip + te), y = s.tn ? get32(s.tn, skip + te) : 0;
                for (i32 k = 0, z = std::min(32, m - te); k < z; ++k)
                    t[te + k] = y >> (2 * k) & 1 ? 5 : i16(x >> (2 * k) & 3);
            }
        };
        struct Pt {
            i32 s, r, j;
        } top{0, 0, 0}, end{n ? -(1 << 29) : 0, 0, 0};
        const i32 base = 2 * skip, least = i32(std::max<i64>(floor - base, -(1 << 29)));
        H[0][-1] = H[0][1] = H[1][-1] = H[1][0] = H[1][1] = E[-1] = E[0] = E[1] = F[-1] = F[0] = NIL;
        H[0][0] = 0;
        size_t used = 1;
        if (line_.empty()) {
            line_.resize(256);
            from_.resize(4096);
        }
        line_[0] = {0, 0};
        const V HIT = all(2), MISS = all(2 - P.x), OPEN = all(o + e), MORE = all(e), Z = V{};
        static const V LANE = [] {
            V v{};
            for (int i = 0; i < W; ++i) v[i] = i16(i);
            return v;
        }();
        constexpr i32 OFF = 1 << 28;
        i32 lo = 0, hi = 0, lo2 = OFF,
            hi2 = -OFF;  // alive in the last row and in the one before, from which matches come
        for (i32 r = 1; r <= n + m; ++r) {
            const i32 a = std::max(std::min(lo, lo2 + 1), r - n), b = std::min({std::max(hi, hi2) + 1, m, r});
            if (a > b) break;
            more(r - a, b);
            if (from_.size() < used + size_t(b - a) + 2 * W) from_.resize(2 * from_.size() + size_t(b - a) + 2 * W);
            i16 *const h = H[r & 1], *const g = H[(r + 1) & 1];
            i8* const D = from_.data() + used - a;
            const i16 *const qq = q + (n - r), *const tt = t - 1;
            V best = all(NIL);  // cell (query r - j, text j)
            for (i32 j = a + (b - a) / W * W; j >= a; j -= W) {
                const V up = load(g + j), left = load(g + j - 1), e0 = load(E + j) - MORE,
                        f0 = load(F + j - 1) - MORE, e1 = up - OPEN, f1 = left - OPEN;
                const V ce = e0 > e1, cf = f0 > f1, ie = ce ? e0 : e1, iff = cf ? f0 : f1;
                V z = load(h + j - 1) + (load(qq + j) == load(tt + j) ? HIT : MISS), d = Z, c = iff > z;
                d = c ? all(2) : d;
                z = c ? iff : z;
                c = ie > z;
                d = c ? all(1) : d;
                z = c ? ie : z;
                d |= (ce & all(4)) | (cf & all(8));
                store(E + j, ie);
                store(F + j, iff);
                store(h + j, z);
                const B x = __builtin_convertvector(d, B);
                std::memcpy(D + j, &x, sizeof x);
                const V in = b - j < W ? (LANE <= i16(b - j) ? z : all(NIL)) : z;
                best = in > best ? in : best;
            }
            const i32 most = top_of(best);
            if (size_t(r) >= line_.size()) line_.resize(2 * line_.size());
            line_[size_t(r)] = {u32(used), a};
            used += size_t(b - a) + 1;
            if (most > top.s) {
                i32 j = a;
                while (h[j] != most) ++j;
                top = {most, r, j};
            }
            if (r - n == a && h[a] > end.s) end = {h[a], r, a};
            const i32 fin = std::max({end.s, top.s - clip, least}), low = top.s - drop;
            auto dead = [&](i32 j) { return h[j] < low || h[j] + 2 * std::min(n - (r - j), m - j) < fin; };
            h[a - 1] = F[a - 1] = h[b + 1] = E[b + 1] = i16(NIL);
            if (end.s >= 2 * n) break;
            lo2 = lo;
            hi2 = hi;
            lo = a;
            hi = b;
            while (lo <= hi && dead(lo)) ++lo;
            while (hi >= lo && dead(hi)) --hi;
            if (lo > hi) {
                lo = OFF;
                hi = -OFF;
            }
        }
        const bool all_ = end.s >= top.s - clip;
        const Pt z = all_ ? end : top;
        const Ext x{i64(base) + z.s, skip + z.r - z.j, skip + z.j, all_};
        if ((all_ ? z.s : z.s - clip) <= least) return x;
        tmp_.clear();
        i32 i = z.r - z.j, j = z.j;
        int st = 0;
        while (i > 0 || j > 0) {
            const Line& l = line_[size_t(i + j)];
            const i8 f = from_[l.at + size_t(j - l.lo)];
            if (!st) st = f & 3;
            if (!st) {
                push(tmp_, 'M', 1);
                --i;
                --j;
            } else if (st == 1) {
                push(tmp_, 'I', 1);
                --i;
                if (!(f & 4)) st = 0;
            } else {
                push(tmp_, 'D', 1);
                --j;
                if (!(f & 8)) st = 0;
            }
        }
        push(out, 'M', skip);
        for (size_t k = tmp_.size(); k--;) push(out, tmp_[k].c, tmp_[k].n);
        return x;
    }
};
}  // namespace stadia
