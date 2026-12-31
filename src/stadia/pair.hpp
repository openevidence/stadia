// Read pairs. The two mates are two views of one fragment: the posterior is taken over pairs of places, with the
// fragment length law of the library, which is learned from the pairs themselves. Mates are handled in an order given
// by their sequences, so exchanging the two files changes nothing.
#pragma once
#include "align.hpp"
namespace stadia {

struct Library {  // signed fragment length: 5' end of the reverse mate - 5' end of the forward mate + 1
    std::vector<i64> d;
    double apart = 0.5;
    i64 lo = 1, hi = 0;
    double log2_2G = 0;
    void learn(
        std::vector<i64> len, size_t pairs,
        double places) {  // len: mates on opposite strands of one contig, out of `pairs` pairs placed beyond doubt
        std::sort(len.begin(), len.end());
        d = std::move(len);
        log2_2G = places;
        apart = std::min(0.5, (double(pairs - d.size()) + 0.5) / (double(pairs) + 1));
        if (d.empty()) return;
        const size_t N = d.size();
        const i64 iqr = std::max<i64>(1, d[std::min(N - 1, 3 * N / 4)] - d[N / 4]);
        lo = d[size_t(0.001 * double(N))] - iqr;
        hi = d[N - 1 - size_t(0.001 * double(N))] + iqr;
        const i64 mid = d[N / 2];
        lo = std::max(lo, mid - 40 * iqr);
        hi = std::min(hi, mid + 40 * iqr);  // a few distant pairs do not widen the window in which mates are searched
        near_.resize(size_t(2 * NEAR + 1));
        for (i64 x = -NEAR; x <= NEAR; ++x) near_[size_t(x + NEAR)] = gain(x);
    }
    // log2 of the density of a fragment length: nearest-neighbour estimate, sharp where the library is dense and
    // falling as 1/distance outside
    double density(i64 x) const {
        const double prior = -std::log2(2.0 * (std::abs(double(x)) + 300.0) * 16.0);
        if (d.empty()) return prior;
        const size_t N = d.size(), k = std::max<size_t>(1, std::min(N, size_t(std::lround(std::sqrt(double(N))))));
        size_t b = size_t(std::lower_bound(d.begin(), d.end(), x) - d.begin()),
               a = b;  // the k lengths nearest to x: d[a,b)
        if (b == N) a = N - k;  // beyond all of them
        else if (!b) b = k;
        while (b - a < k) {
            if (a == 0) ++b;
            else if (b == N) --a;
            else if (double(x) - double(d[a - 1]) <= double(d[b]) - double(x)) --a;
            else ++b;
        }
        const double r = std::max({double(x) - double(d[a]), double(d[b - 1]) - double(x), 0.0}) + 0.5;
        const double f = double(k) / (double(N) * 2.0 * r);
        return std::log2((double(N) * f + std::exp2(prior)) / double(N + 1));
    }
    // bits gained by two places that lie as mates do, against two unrelated ones
    double together(i64 x) const { return !near_.empty() && std::abs(x) <= NEAR ? near_[size_t(x + NEAR)] : gain(x); }
    double unrelated() const { return std::log2(apart); }
    bool proper(i64 x) const { return x >= lo && x <= hi; }

private:
    static constexpr i64 NEAR = 1 << 15;
    std::vector<double> near_;  // of the lengths that come up all the time
    double gain(i64 x) const { return std::log2(std::exp2(log2_2G + density(x)) * (1 - apart) + apart); }
};

struct MateResult {
    std::vector<Segment> seg;
};
struct PairResult {
    MateResult m[2];
    bool proper = false;
};

// 5' end of the sequenced read in forward coordinates, soft-clipped bases included; rev: strand of the read as
// sequenced
struct End5 {
    u32 ctg;
    bool rev;
    i64 five;
};
inline End5 end5(const Aligner& al, const Aln& a) {
    const Query& Q = al.query();
    const bool rt = a.txt & 1, rev = rt != Q.flip;
    const i64 L = al.text_len(a.txt);
    const i64 s = rt ? L - a.o1 : a.o0, e = rt ? L - a.o0 : a.o1;
    const i32 l = rt ? Q.n - a.q1 : a.q0, r = rt ? a.q0 : Q.n - a.q1;
    return {a.txt >> 1, rev, rev ? e - 1 + r : s - l};
}
inline bool facing(const End5& a, const End5& b, i64& x) {
    if (a.ctg != b.ctg || a.rev == b.rev) return false;
    x = (a.rev ? a.five - b.five : b.five - a.five) + 1;
    return true;
}

class Pairer {
    Aligner a_, b_;
    const double place_;
    static u64 fix(double bits) {
        return bits < -62 ? 0 : u64(std::ldexp(std::exp2(bits), 62) / 16384.0);
    }  // sums of integers do not depend on their order
public:
    Pairer(const Genome& g, const Index& ix, const Tandem& td, const Context& cx)
        : a_(g, ix, td, cx), b_(g, ix, td, cx), place_(a_.place_bits()) {}
    Aligner& mate(int i) { return i ? b_ : a_; }
    bool swapped = false;  // mate(0) holds read 2

    // signed fragment length of a pair whose mates are both placed beyond doubt; 0: not such a pair, 1: opposite
    // strands of one contig, 2: elsewhere
    int measure(const Rec& r1, const Rec& r2, i64& x) {
        auto s1 = a_.single(r1.seq, r1.qual);
        if (s1.size() != 1 || s1[0].trust.elsewhere > 1e-4) return 0;
        auto s2 = b_.single(r2.seq, r2.qual);
        if (s2.size() != 1 || s2[0].trust.elsewhere > 1e-4) return 0;
        return facing(end5(a_, s1[0].a), end5(b_, s2[0].a), x) && std::abs(x) < 1000000 ? 1 : 2;
    }

    PairResult align(const Rec& r1, const Rec& r2, const Library& L) {
        a_.read(r1.seq, r1.qual);
        b_.read(r2.seq, r2.qual);
        const Query &a = a_.query(), &b = b_.query();
        swapped = a.hash != b.hash ? b.hash < a.hash : b.qual < a.qual;
        if (swapped) {
            a_.read(r2.seq, r2.qual);
            b_.read(r1.seq, r1.qual);
        }
        PairResult R;
        bool open = false;
        if (!pass(R, L, Aligner::CAP, open) && open && (a_.deeper(Aligner::DEEP) || b_.deeper(Aligner::DEEP))) {
            R = {};
            pass(R, L, Aligner::DEEP, open);
        }
        return R;
    }

private:
    // An end that one place does not align hides at least one difference, and more the longer it is.
    static double hidden(i32 x) { return x > 0 ? 1 + 0.1 * x : 0; }
    // How many differences more x has than y. Both are compared on the bases that both align: noise in the read
    // counts for both. Bases that only one of them aligns speak for it.
    static double more(const Aln& x, const Aln& y) {
        const i32 a = std::max(x.q0, y.q0), b = std::min(x.q1, y.q1);
        if (a >= b) return hidden(y.q1 - y.q0) - hidden(x.q1 - x.q0);
        double c = hidden(a - y.q0) + hidden(y.q1 - b) - hidden(a - x.q0) - hidden(x.q1 - b);
        for (const Ev& e : x.ev) c += e.q >= a && e.q < b;
        for (const Ev& e : y.ev) c -= e.q >= a && e.q < b;
        return c;
    }
    // The strongest rival of the chosen pair of places in which mate m lies elsewhere: how many differences more it
    // has, on how many thousand bases, and how much less likely it is as a pair. A place that aligns another part of
    // the read is no rival: a read may lie at both.
    Rival rival(const std::vector<Aln> (&C)[2], const std::vector<End5> (&E)[2], const i32 (&sel)[2], int m,
                const Library& L, double off) {
        const int o = 1 - m;
        Aligner* al[2] = {&a_, &b_};
        const i32 n[2] = {a_.query().n, b_.query().n};
        const Aln& a = C[m][size_t(sel[m])];
        Rival best;
        const bool both = sel[o] >= 0;
        i64 d = 0;
        const Aln* const y = both ? &C[o][size_t(sel[o])] : nullptr;
        const double l0 = both && facing(E[m][size_t(sel[m])], E[o][size_t(sel[o])], d) ? L.together(d) : off,
                     bits = 1.4427 / (1000 * a_.scale().unit * Trust::PASS);
        best.own = al[m]->real(a) + hidden(a.q0) + hidden(n[m] - a.q1) +
                   (both ? al[o]->real(*y) + hidden(y->q0) + hidden(n[o] - y->q1) : 0);
        best.kb0 = 1e-3 * (n[m] + (both ? n[o] : 0));
        auto same = [&](const Aln& u, const Aln& v, i32 len) {
            return u.txt == v.txt && std::abs((u.o0 - u.q0) - (v.o0 - v.q0)) < len;
        };
        auto put = [&](double c, double kb, double less) {
            const double t = c / kb * bits + less;
            if (t < best.t) {
                best.t = t;
                best.more = c;
                best.kb = kb;
                best.less = less;
            }
        };
        std::vector<double> mate;
        if (both)
            for (const Aln& z : C[o]) mate.push_back(more(z, *y));
        for (size_t i = 0; i < C[m].size(); ++i) {
            const Aln& x = C[m][i];
            if (i32(i) == sel[m] || same(x, a, n[m]) ||
                2 * (std::min(x.q1, a.q1) - std::max(x.q0, a.q0)) < a.q1 - a.q0)
                continue;
            const double c = more(x, a);
            if (!both) {
                put(c, 1e-3 * n[m], 0);
                continue;
            }
            for (size_t j = 0; j < C[o].size(); ++j) {
                const double l = facing(E[m][i], E[o][j], d) ? L.together(d) : off;
                const bool stay = i32(j) == sel[o];
                if (!stay && 2 * (std::min(C[o][j].q1, y->q1) - std::max(C[o][j].q0, y->q0)) < y->q1 - y->q0)
                    continue;
                put(c + (stay ? 0 : mate[j]), 1e-3 * (n[m] + (stay ? 0 : n[o])), l0 - l);
            }
        }
        return best;
    }
    // One search with `cap` places per seed. Returns true if no place outside the lists can matter.
    bool pass(PairResult& R, const Library& L, int cap, bool& open) {
        Aligner* al[2] = {&a_, &b_};
        std::vector<Aln> C[2] = {a_.places(cap), b_.places(cap)};
        std::vector<End5> E[2];
        auto ends = [&](int m) {
            E[m].clear();
            for (auto& a : C[m]) E[m].push_back(end5(*al[m], a));
        };
        ends(0);
        ends(1);
        if (C[0].empty() && C[1].empty()) return true;
        // look for the mate beside every good place that has none
        const double beside = L.together((L.lo + L.hi) / 2), off = L.unrelated(), reach = beside - off;
        std::vector<double> dark;
        for (int m = 0; m < 2; ++m) {
            const int o = 1 - m;
            const double top = C[m].empty() ? 0 : C[m][0].S, best = std::max(place_, C[o].empty() ? 0 : C[o][0].S);
            constexpr int WINDOWS = 8;  // those that are not looked into count as doubt below
            std::vector<Aln> found;
            std::vector<double> beyond;
            int tries = 0;
            const i32 n = al[o]->query().n;
            for (size_t i = 0; i < C[m].size(); ++i) {
                if (C[m][i].S < top - 20 || C[m][i].S < place_ || L.hi < L.lo) break;
                const End5 c = E[m][i];
                bool has = false;
                i64 d;
                for (auto& e : E[o]) has |= facing(c, e, d) && L.proper(d);
                if (has || 2.0 * n + reach < best) continue;
                if (tries == WINDOWS) {
                    beyond.push_back(C[m][i].S);
                    continue;
                }
                ++tries;
                const i64 len = al[o]->text_len(c.ctg * 2);
                i64 s, e;
                bool rev;
                if (!c.rev) {
                    rev = true;
                    s = c.five + L.lo - n;
                    e = c.five + L.hi;
                } else {
                    rev = false;
                    s = c.five - L.hi + 1;
                    e = c.five - L.lo + 1 + n;
                }
                const u32 txt = c.ctg * 2 + u32(rev != al[o]->query().flip);
                s -= 16;
                e += 16;
                // what is far less likely than the best places of both mates by themselves cannot matter
                const double floor = best + (top - C[m][i].S) - reach - 40;
                for (auto& A : txt & 1 ? al[o]->nearby(txt, len - e, len - s, floor) : al[o]->nearby(txt, s, e, floor))
                    found.push_back(std::move(A));
            }
            if (found.empty()) continue;
            double good = 0;  // the windows that were not looked into may hold the mate as well as those that were
            for (const Aln& A : found) good = std::max(good, A.S);
            for (const double S : beyond) dark.push_back(S + good - 2 * place_ + beside);
            for (auto& A : found) C[o].push_back(std::move(A));
            al[o]->order(C[o]);
            ends(o);
        }
        // all pairs of places, and each mate alone; bits against "neither belongs to this reference"
        struct State {
            double t;
            i32 i, j;
        };
        std::vector<State> st;
        st.push_back({0, -1, -1});
        const double alone[2] = {C[0].empty() ? 0 : std::max(0.0, C[0][0].S - place_),
                                 C[1].empty() ? 0 : std::max(0.0, C[1][0].S - place_)};
        const i32 lone[2] = {alone[0] > 0 ? 0 : -1, alone[1] > 0 ? 0 : -1};
        for (int m = 0; m < 2; ++m)
            for (size_t i = 0; i < C[m].size(); ++i)
                st.push_back({C[m][i].S - place_ + off, m ? -1 : i32(i), m ? i32(i) : -1});
        for (size_t i = 0; i < C[0].size(); ++i)
            for (size_t j = 0; j < C[1].size(); ++j) {
                i64 d;
                const double l = facing(E[0][i], E[1][j], d) ? L.together(d) : off;
                st.push_back({C[0][i].S + C[1][j].S - 2 * place_ + l, i32(i), i32(j)});
            }
        double top = -1e300;
        for (auto& s : st) top = std::max(top, s.t);
        std::vector<State> tie;
        for (auto& s : st)
            if (s.t > top - 1e-6) tie.push_back(s);
        auto key = [&](const State& s, const State& t) {
            if (s.i != t.i && s.i >= 0 && t.i >= 0) return a_.earlier(C[0][size_t(s.i)], C[0][size_t(t.i)]);
            if (s.j != t.j && s.j >= 0 && t.j >= 0) return b_.earlier(C[1][size_t(s.j)], C[1][size_t(t.j)]);
            return s.i != t.i ? s.i > t.i : s.j > t.j;
        };
        std::sort(tie.begin(), tie.end(), key);
        const State pick = tie[(a_.query().hash ^ b_.query().hash) % tie.size()];
        const i32 sel[2] = {pick.i, pick.j};
        // what the lists leave out: both mates unlisted side by side, or one of them unlisted far from every listed
        // place of the other
        const Aligner::Unlisted U[2] = {a_.unlisted(C[0]), b_.unlisted(C[1])};
        double like = cap;
        bool first = true;  // pairs left out are no better than the listed ones other than the best
        for (auto& s : st)
            if (s.i >= 0 && s.j >= 0) {
                if (first && s.t == top) first = false;
                else like += std::exp2(s.t - top + 60);
            }
        const double both = U[0].count > 0 && U[1].count > 0 ? std::min(U[0].most + U[1].most - 2 * place_ + beside,
                                                                        top - 60 + std::log2(like / cap)) +
                                                                   std::log2(std::min(U[0].count, U[1].count))
                                                             : -1e9;
        const double one[2] = {U[0].log2() - place_ + off + alone[1], U[1].log2() - place_ + off + alone[0]};
        // A mate that is chosen but fits only in part is weighed against having no place at all.
        const double part[2] = {sel[0] < 0 ? 0 : a_.broken(C[0][size_t(sel[0])].q0, C[0][size_t(sel[0])].q1),
                                sel[1] < 0 ? 0 : b_.broken(C[1][size_t(sel[1])].q0, C[1][size_t(sel[1])].q1)};
        for (auto& s : st) s.t += (s.i < 0 ? part[0] : 0) + (s.j < 0 ? part[1] : 0);
        double most = std::max({both, one[0], one[1]});
        for (auto& s : st) most = std::max(most, s.t);
        u64 all = fix(both - most), same[2] = {0, 0}, out = all;
        for (int m = 0; m < 2; ++m) {
            const u64 w = fix(one[m] - most);
            all += w;
            out += w;
            if (lone[1 - m] == sel[1 - m]) same[1 - m] += w;
        }
        for (auto& s : st) {
            const u64 w = fix(s.t - most);
            all += w;
            if (s.i == sel[0]) same[0] += w;
            if (s.j == sel[1]) same[1] += w;
        }
        for (const double t : dark) all += fix(std::min(t, top) - most);
        open = double(out) > 1e-6 * double(all);
        if (open && cap != Aligner::DEEP && (a_.deeper(Aligner::DEEP) || b_.deeper(Aligner::DEEP))) return false;
        i64 d;
        R.proper = sel[0] >= 0 && sel[1] >= 0 && facing(E[0][size_t(sel[0])], E[1][size_t(sel[1])], d) && L.proper(d);
        for (int m = 0; m < 2; ++m) {
            if (sel[m] < 0) continue;
            const Rival v = rival(C, E, sel, m, L, off);
            auto seg = al[m]->resolve(C[m], sel[m]);
            for (auto& s : seg)
                if (s.main) {
                    // Within this reference the pair of places is certain up to `here`; how much a person's genome
                    // leaves of that is the same law as for long reads (see Doubt and Trust).
                    const double here = double(all - same[m]) / double(all),
                                 odds = double(all - same[m]) / std::max(1.0, double(same[m]));
                    s.trust.pair = v;
                    s.trust.elsewhere = here;
                    const Scale& sc = al[m]->scale();
                    s.trust.gap = v.t < 1e9 ? std::max(0.0, v.more) / (1000 * v.kb * sc.unit) +
                                                  std::max(0.0, v.less) * 0.6931 * Trust::PASS
                                            : 1e3;
                    s.trust.kin = std::max(
                        odds,
                        v.t < 1e9 ? Doubt::ratio(sc, v.own, v.more, v.kb0) * std::exp2(-std::max(0.0, v.less)) : 0.0);
                    s.trust.gone = Doubt::missing(sc, v.own, v.kb0, 0);
                    s.err = s.trust.odds() / (1 + s.trust.odds());
                    s.odds = s.trust.mapq_odds();
                }
            R.m[swapped ? 1 - m : m].seg = std::move(seg);
        }
        return !open;
    }

public:
    Aligner& read(int i) { return mate(swapped ? 1 - i : i); }
};
}  // namespace stadia
