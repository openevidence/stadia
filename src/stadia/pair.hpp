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
    double log2_2G = 0, peak = 0;  // peak: the most that lying as mates do is worth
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
        for (int s = 0; s < 2; ++s) {
            far_[s].resize(size_t(OCTAVES * STEPS + 1));
            for (int i = 0; i <= OCTAVES * STEPS; ++i) {
                const i64 x = (i64(STEPS) + i % STEPS) * ((NEAR / STEPS) << (i / STEPS));
                far_[s][size_t(i)] = gain(s ? -x : x);
            }
        }
        peak = *std::max_element(near_.begin(), near_.end());
    }
    // log2 of the density of a fragment length. Where the library is dense, it follows from how far the next lengths are. Away
    // from there it is counted half as far around as the library is away: the few distant pairs of a library, chimeras and
    // the like, must not be joined with its body, or mates a deletion or a duplication apart would look ordinary.
    double density(i64 x) const {
        const double prior = -std::log2(2.0 * (std::abs(double(x)) + 300.0) * 16.0);
        if (d.empty()) return prior;
        const size_t N = d.size(), k = std::max<size_t>(1, std::min(N, size_t(std::lround(std::sqrt(double(N))))));
        const i64 most = std::abs(x - d[N / 2]) / 2 + (d[std::min(N - 1, 3 * N / 4)] - d[N / 4]) + 1;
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
        double r = std::max({double(x) - double(d[a]), double(d[b - 1]) - double(x), 0.0}) + 0.5, n = double(k);
        if (r > double(most)) {
            r = double(most);
            n = double(std::upper_bound(d.begin(), d.end(), x + most) - std::lower_bound(d.begin(), d.end(), x - most));
        }
        return std::log2((n / (2.0 * r) + std::exp2(prior)) / double(N + 1));
    }
    // bits gained by two places that lie as mates do, against two unrelated ones
    double together(i64 x) const {
        const i64 a = std::abs(x);
        if (near_.empty() || a >= NEAR << OCTAVES) return gain(x);
        if (a <= NEAR) return near_[size_t(x + NEAR)];
        const int o = std::bit_width(u64(a)) - std::bit_width(u64(NEAR));  // further away steps are a 64th of the distance
        const int sh = 6 + o;  // steps of 64 << o bases
        const i64 i = a >> sh, rest = a & ((i64(1) << sh) - 1);
        const double* const t = far_[x < 0].data() + o * STEPS + (i - STEPS);
        return t[0] + (t[1] - t[0]) * double(rest) * std::bit_cast<double>(u64(1023 - sh) << 52);
    }
    double unrelated() const { return std::log2(apart); }
    bool proper(i64 x) const { return x >= lo && x <= hi; }

private:
    static constexpr i64 NEAR = 1 << 12, STEPS = 64;
    static constexpr int OCTAVES = 17;
    std::vector<double> near_, far_[2];  // of the lengths that come up all the time, and of longer ones in growing steps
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
    static constexpr double UNIT = double(1ULL << 48);
    static u64 fix(double bits) { return bits < -48 ? 0 : u64(std::exp2(bits) * UNIT); }  // sums of integers do not depend on their order
    struct Fixed { u64 k = 0x7ff8000000000001ULL, v = 0; };
    std::vector<Fixed> fixed_ = std::vector<Fixed>(1024);
    u64 fixm(double bits) {
        if (bits < -48) return 0;
        const u64 k = std::bit_cast<u64>(bits);
        Fixed& f = fixed_[size_t((k * 0x9E3779B97F4A7C15ULL) >> 54)];
        if (f.k != k) { f.k = k; f.v = u64(std::exp2(bits) * UNIT); }
        return f.v;
    }
    u64 beyond(double t, double l, double off) {
        const double a = t + l, b = t + off;
        if (a == b || a < -48) return 0;
        const u64 x = fixm(a);
        return x - std::min(x, fixm(b));
    }
    std::vector<double> bits_[2];
    std::vector<std::pair<u64, i32>> keyed_;
    std::vector<u32> fstart_;
public:
    Pairer(const Genome& g, const Index& ix, const Tandem& td, const Context& cx)
        : a_(g, ix, td, cx), b_(g, ix, td, cx), place_(a_.place_bits()) {}
    void slim() {
        a_.slim();
        b_.slim();
        give_back(facing_, keyed_, fstart_, bits_[0], bits_[1], more_[0], more_[1], ties_, weight_[0], weight_[1]);
    }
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
        if (swapped) a_.swap(b_);
        return search(L);
    }
    // A read of its own. A short one is a mate whose partner is missing.
    std::vector<Segment> single(const Rec& r) {
        swapped = false;
        if (r.seq.size() > size_t(Glance::MOST)) return a_.single(r.seq, r.qual);
        static const Library ALONE = [] {
            Library l;
            l.apart = 1;
            return l;
        }();
        a_.read(r.seq, r.qual);
        b_.read({}, {});
        return std::move(search(ALONE).m[0].seg);
    }

private:
    PairResult search(const Library& L) {
        PairResult R;
        bool open = false;
        if (!pass(R, L, Aligner::CAP, open) && open && (a_.deeper(Aligner::DEEP) || b_.deeper(Aligner::DEEP))) {
            R = {};
            pass(R, L, Aligner::DEEP, open);
        }
        return R;
    }
    // Differences of a read from place a. An end that the place does not align hides at least one, and more the longer it is.
    // If the read is split, or joined across a large gap, what its segments align hides nothing: one difference is the junction.
    static double unlike(const Aligner& al, const Aln& a, const std::vector<Segment>& seg) {
        const auto open = [&](i32 from, i32 to) {  // the bases of an end that no segment holds
            i32 n = 0;
            for (const Segment& s : seg) {  // in the order of the read
                n += std::max(0, std::min(s.a.q0, to) - from);
                from = std::max(from, std::min(s.a.q1, to));
            }
            return n + std::max(0, to - from);
        };
        const i32 n = al.query().n;
        return al.real(a) + (a.q0 > 0 ? 1 + 0.1 * open(0, a.q0) : 0) + (a.q1 < n ? 1 + 0.1 * open(a.q1, n) : 0);
    }
    // Pairs of places on opposite strands of one contig, and what lying like that is worth. All other pairs are worth
    // the same (`off`), so their sums and their best ones follow from those of the single places.
    struct Facing {
        i32 i, j;
        double l;
    };
    std::vector<Facing> facing_;
    void face(const std::vector<End5> (&E)[2], const Library& L) {
        facing_.clear();
        auto& v = keyed_;
        v.resize(E[1].size());
        const auto key = [&](const End5& e) { return u64(e.ctg) << 1 | u64(e.rev); };
        for (size_t j = 0; j < E[1].size(); ++j) v[j] = {key(E[1][j]), i32(j)};
        std::sort(v.begin(), v.end());
        fstart_.resize(E[0].size() + 1);
        for (size_t i = 0; i < E[0].size(); ++i) {
            fstart_[i] = u32(facing_.size());
            const End5& a = E[0][i];
            const u64 k = key(a) ^ 1;
            for (auto z = std::lower_bound(v.begin(), v.end(), std::pair<u64, i32>{k, -1}); z != v.end() && z->first == k; ++z) {
                const End5& b = E[1][size_t(z->second)];
                const i64 d = (a.rev ? a.five - b.five : b.five - a.five) + 1;
                facing_.push_back({i32(i), z->second, L.together(d)});
            }
        }
        fstart_[E[0].size()] = u32(facing_.size());
    }
    // The strongest rival of the chosen pair of places in which mate m lies elsewhere: how many differences more it
    // has, on how many thousand bases, and how much less likely it is as a pair. A place that aligns another part of
    // the read is no rival: a read may lie at both.
    Rival rival(const std::vector<Aln> (&C)[2], const i32 (&sel)[2], int m, double off, const double (&worth)[2], double own0) {
        const int o = 1 - m;
        Aligner* al[2] = {&a_, &b_};
        const i32 n[2] = {a_.query().n, b_.query().n};
        const Aln& a = C[m][size_t(sel[m])];
        Rival best;
        const bool both = sel[o] >= 0;
        const Aln* const y = both ? &C[o][size_t(sel[o])] : nullptr;
        const double bits = 1.4427 / (1000 * a_.scale().unit * Trust::PASS);
        double l0 = off;
        best.own = own0;
        best.kb0 = 1e-3 * (n[m] + (both ? n[o] : 0));
        const auto over = [](const Aln& x, const Aln& z) {  // does x cover the same part of the read as z?
            return 2 * i64(std::min(x.q1, z.q1) - std::max(x.q0, z.q0)) >= z.q1 - z.q0;
        };
        const auto put = [&](double c, double kb, double less) {
            const double t = c / kb * bits + less;
            if (t < best.t) {
                best.t = t;
                best.more = c;
                best.kb = kb;
                best.less = less;
            }
        };
        constexpr double NONE = 1e300;
        auto& c = more_[0];  // of the places of this mate that differ from the chosen one, and of all places of the other
        auto& mate = more_[1];
        c.assign(C[m].size(), NONE);
        for (size_t i = 0; i < C[m].size(); ++i) {
            const Aln& x = C[m][i];
            const bool same = x.txt == a.txt && std::abs((x.o0 - x.q0) - (a.o0 - a.q0)) < n[m];
            if (i32(i) != sel[m] && !same && over(x, a)) c[i] = (worth[m] - x.S) / al[m]->difference();
        }
        const double here = 1e-3 * n[m], pair = 1e-3 * (n[m] + n[o]);
        if (!both) {
            for (const double x : c)
                if (x < NONE) put(x, here, 0);
            return best;
        }
        double least = NONE;
        mate.assign(C[o].size(), NONE);
        for (size_t j = 0; j < C[o].size(); ++j)
            if (i32(j) != sel[o] && over(C[o][j], *y)) least = std::min(least, mate[j] = (worth[o] - C[o][j].S) / al[o]->difference());
        const auto own = [&](const Facing& f) { return m ? f.j : f.i; };
        const auto its = [&](const Facing& f) { return m ? f.i : f.j; };
        for (const Facing& f : facing_)
            if (own(f) == sel[m] && its(f) == sel[o]) l0 = f.l;
        for (const double x : c)
            if (x < NONE) {
                put(x, here, l0 - off);
                if (least < NONE) put(x + least, pair, l0 - off);
            }
        for (const Facing& f : facing_) {
            const double x = c[size_t(own(f))];
            if (x == NONE) continue;
            if (its(f) == sel[o]) put(x, here, l0 - f.l);
            else if (const double z = mate[size_t(its(f))]; z < NONE) put(x + z, pair, l0 - f.l);
        }
        return best;
    }
    std::vector<double> more_[2];

    // One search with `cap` places per seed. Returns true if no place outside the lists can matter.
    bool pass(PairResult& R, const Library& L, int cap, bool& open) {
        Aligner* al[2] = {&a_, &b_};
        const bool last = cap == Aligner::DEEP;
        std::vector<Aln> C[2] = {a_.places(cap), b_.places(cap)};
        std::vector<End5> E[2];
        const auto ends = [&](int m) {
            E[m].clear();
            for (auto& a : C[m]) E[m].push_back(end5(*al[m], a));
        };
        ends(0);
        ends(1);
        if (C[0].empty() && C[1].empty()) return true;
        const double beside = L.together((L.lo + L.hi) / 2), off = L.unrelated();
        std::vector<double> dark;
        face(E, L);
        Sums z;
        // more places per seed, if those that the lists leave out can matter: this mostly shows before any window is searched
        weigh(z, C, dark, beside, off, cap);
        if (!last && (a_.deeper(Aligner::DEEP) || b_.deeper(Aligner::DEEP)))
            if (open = z.out > OPEN * z.all; open) return false;
        // look for the mate beside every good place that has none
        bool more = false;
        for (int m = 0; m < 2; ++m) {
            const int o = 1 - m;
            const double top = C[m].empty() ? 0 : C[m][0].S;
            constexpr int WINDOWS = 8;  // that show something; those that are not looked into count as doubt below
            std::vector<Aln> found;
            std::vector<double> beyond;
            int tries = 0;
            const i32 n = al[o]->query().n;
            for (size_t i = 0; i < C[m].size(); ++i) {
                if (C[m][i].S < top - 20 || C[m][i].S < place_ || L.hi < L.lo) break;
                const End5 c = E[m][i];
                bool has = false;
                i64 d = 0;
                for (auto& e : E[o]) has |= facing(c, e, d) && L.proper(d);
                // Which place of the mate would matter: one that makes a pair about as good as the best one so far. The next
                // place counts for MAPQ up to some 5 differences more, or 60 bits.
                const double floor = z.top - 60 - (C[m][i].S - place_) - L.peak + place_;
                if (has || 2.0 * n < floor) continue;
                if (tries == WINDOWS) {
                    beyond.push_back(C[m][i].S);
                    continue;
                }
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
                auto here = txt & 1 ? al[o]->nearby(txt, len - e, len - s, floor) : al[o]->nearby(txt, s, e, floor);
                tries += !here.empty();
                for (auto& A : here) found.push_back(std::move(A));
            }
            if (found.empty()) continue;
            double good = 0;  // the windows that were not looked into may hold the mate as well as those that were
            for (const Aln& A : found) good = std::max(good, A.S);
            for (const double S : beyond) dark.push_back(S + good - 2 * place_ + beside);
            for (auto& A : found) C[o].push_back(std::move(A));
            al[o]->order(C[o]);
            ends(o);
            more = true;
        }
        if (more) {
            face(E, L);
            weigh(z, C, dark, beside, off, cap);
        }
        open = z.out > OPEN * z.all;
        if (open && !last && (a_.deeper(Aligner::DEEP) || b_.deeper(Aligner::DEEP))) return false;
        const auto& sel = z.sel;
        double worth[2] = {0, 0};  // of the chosen places, measured like the others
        std::vector<double> worths[2];  // of all places, as they were weighed: to align one in full changes its worth a little
        for (int m = 0; m < 2; ++m)
            for (const Aln& x : C[m]) worths[m].push_back(x.S);
        for (int m = 0; m < 2; ++m)
            if (sel[m] >= 0) {
                worth[m] = C[m][size_t(sel[m])].S;
                al[m]->flesh_out(C[m], sel[m]);
            }
        i64 d = 0;
        R.proper = sel[0] >= 0 && sel[1] >= 0 && facing(E[0][size_t(sel[0])], E[1][size_t(sel[1])], d) && L.proper(d);
        std::vector<Segment> segs[2];
        double unlikes = 0;  // differences of the whole pair from where it lies
        for (int m = 0; m < 2; ++m)
            if (sel[m] >= 0) {
                segs[m] = al[m]->resolve(C[m], sel[m]);
                unlikes += unlike(*al[m], C[m][size_t(sel[m])], segs[m]);
            }
        for (int m = 0; m < 2; ++m) {
            if (sel[m] < 0) continue;
            const Rival v = rival(C, sel, m, off, worth, unlikes);
            auto seg = std::move(segs[m]);
            const double gone = Doubt::missing(al[m]->scale(), v.own, v.kb0, 0), same = z.same[m], total = std::max(same, z.all - besides(z, C, worths, m, off, seg));
            for (auto& s : seg)
                if (s.main) {
                    // Within this reference the pair of places is certain up to `here`; how much a person's genome
                    // leaves of that is the same law as for long reads (see Doubt and Trust).
                    const double rest = total - same, here = rest / total, odds = rest / std::max(1.0, same);
                    s.trust.pair = v;
                    s.trust.elsewhere = here;
                    const Scale& sc = al[m]->scale();
                    s.trust.gap = v.t < 1e9 ? std::max(0.0, v.more) / (1000 * v.kb * sc.unit) +
                                                  std::max(0.0, v.less) * 0.6931 * Trust::PASS
                                            : 1e3;
                    s.trust.span = 1000 * v.kb0 * sc.unit;
                    s.trust.far = std::max(0.0, v.own / s.trust.span - sc.base / sc.unit);
                    s.trust.kin = std::max(
                        odds,
                        v.t < 1e9 ? Doubt::ratio(sc, v.own, v.more, v.kb0) * std::exp2(-std::max(0.0, v.less)) : 0.0);
                    s.trust.gone = gone;
                    if (!al[1 - m]->query().n) {  // the mate would have told
                        const double h = al[m]->hidden(s.a, C[m]);
                        s.trust.hidden = h / (1 + h);
                    }
                    s.err = s.trust.odds() / (1 + s.trust.odds());
                    s.odds = s.trust.mapq_odds();
                }
            for (auto& s : seg)
                if (!s.main) {
                    // Another part of the read. It is this sure if the main one lies where it is shown. Otherwise any of the n
                    // places with the same sequence may be the true one. And the whole read tells whether it belongs here at all.
                    const double n = double(al[m]->copies(s.a)), part = 1 - (1 - s.err) * (1 - (total - same) / total * (1 - 1 / n));
                    s.trust.elsewhere = part;
                    s.trust.kin = part < 1 ? part / (1 - part) : 1e9;
                    s.trust.gone = gone;
                    s.err = s.trust.odds() / (1 + s.trust.odds());
                    s.odds = s.trust.mapq_odds();
                }
            al[m]->finish(seg);
            R.m[swapped ? 1 - m : m].seg = std::move(seg);
        }
        return !open;
    }

    // The posterior over all pairs of places, each mate alone, and "neither belongs to this reference".
    static constexpr double OPEN = 1e-6;
    struct Sums {
        i32 sel[2] = {-1, -1};          // the chosen pair of places
        double top = 0, all = 0, same[2] = {0, 0}, out = 0;  // top: bits of the best state; weights: of everything, of what agrees with the choice for each mate, of places outside the lists
        double most = 0, scale = 1, cross = 0, sum[2] = {0, 0}, part[2] = {0, 0}, left[2] = {0, 0};  // see share
    };
    // The weight of all states in which mate m lies at its place i.
    double share(const Sums& z, const std::vector<double> (&worths)[2], int m, i32 i, double off) const {
        const auto bits = [&](int k, i32 j) { return worths[k][size_t(j)] - place_; };
        u64 with = 0;
        for (const Facing& f : facing_)
            if ((m ? f.j : f.i) == i) {
                const double t = bits(0, f.i) + bits(1, f.j) - z.top;
                const u64 x = fix(t + f.l);
                with += x - std::min(x, fix(t + off));
            }
        return (double(with) + double(weight_[m][size_t(i)]) * z.sum[1 - m] * z.cross) * z.scale + (!i && bits(m, 0) > 0 ? z.left[1 - m] : 0) +
               double(fix(bits(m, i) + off + z.part[1 - m] - z.most));
    }
    // A read that is split lies at several places at once. The states in which mate m lies at one of the others say nothing
    // about the chosen place, if what they align is what the other segments of the read hold: they are left out of the sum.
    double besides(const Sums& z, const std::vector<Aln> (&C)[2], const std::vector<double> (&worths)[2], int m, double off, const std::vector<Segment>& seg) const {
        const Aln& a = C[m][size_t(z.sel[m])];
        if (seg.size() == 1 && !seg[0].joined) return 0;
        double w = 0;
        for (size_t i = 0; i < C[m].size(); ++i) {
            const Aln& x = C[m][i];
            if (i32(i) == z.sel[m] || 2 * i64(std::min(x.q1, a.q1) - std::max(x.q0, a.q0)) >= std::min(x.q1 - x.q0, a.q1 - a.q0)) continue;
            i64 held = 0;
            for (const Segment& s : seg) held += std::max(0, std::min({s.a.q1, x.q1, a.q0}) - std::max(s.a.q0, x.q0)) + std::max(0, std::min(s.a.q1, x.q1) - std::max({s.a.q0, x.q0, a.q1}));
            if (2 * held >= x.q1 - x.q0) w += share(z, worths, m, i32(i), off);
        }
        return w;
    }
    void weigh(Sums& z, const std::vector<Aln> (&C)[2], const std::vector<double>& dark, double beside, double off, int cap) {
        const size_t N[2] = {C[0].size(), C[1].size()};
        const double best[2] = {N[0] ? C[0][0].S - place_ : -1e9, N[1] ? C[1][0].S - place_ : -1e9};  // the lists are in the order of S
        for (int m = 0; m < 2; ++m) {
            bits_[m].resize(N[m]);
            for (size_t i = 0; i < N[m]; ++i) bits_[m][i] = C[m][i].S - place_;
        }
        const double* const B0 = bits_[0].data();
        const double* const B1 = bits_[1].data();
        const auto bits = [&](int m, i32 i) { return (m ? B1 : B0)[i]; };
        // the best state; of equally good ones one is drawn by lot
        double top = std::max({0.0, best[0] + off, best[1] + off, best[0] + best[1] + off});
        for (const Facing& f : facing_) top = std::max(top, B0[f.i] + B1[f.j] + f.l);
        const double tie = top - 1e-6;
        z.top = top;
        auto& ties = ties_;
        ties.clear();
        if (0 > tie) ties.push_back({0, -1, -1});
        for (int m = 0; m < 2; ++m)
            for (size_t i = 0; i < N[m] && bits(m, i32(i)) + off > tie; ++i)
                ties.push_back({bits(m, i32(i)) + off, m ? -1 : i32(i), m ? i32(i) : -1});
        for (const Facing& f : facing_)
            if (const double t = bits(0, f.i) + bits(1, f.j) + f.l; t > tie) ties.push_back({t, f.i, f.j});
        if (best[0] + best[1] + off > tie)
            for (size_t i = 0; i < N[0] && bits(0, i32(i)) + best[1] + off > tie; ++i) {
                u32 z = fstart_[i];
                const u32 zend = fstart_[i + 1];
                for (size_t j = 0; j < N[1] && bits(0, i32(i)) + bits(1, i32(j)) + off > tie; ++j) {
                    while (z < zend && facing_[z].j < i32(j)) ++z;
                    if (z == zend || facing_[z].j != i32(j))
                        ties.push_back({bits(0, i32(i)) + bits(1, i32(j)) + off, i32(i), i32(j)});
                }
            }
        std::sort(ties.begin(), ties.end(), [&](const Tie& s, const Tie& t) {
            if (s.i != t.i && s.i >= 0 && t.i >= 0) return a_.earlier(C[0][size_t(s.i)], C[0][size_t(t.i)]);
            if (s.j != t.j && s.j >= 0 && t.j >= 0) return b_.earlier(C[1][size_t(s.j)], C[1][size_t(t.j)]);
            return s.i != t.i ? s.i > t.i : s.j > t.j;
        });
        const Tie pick = ties[(a_.query().hash ^ b_.query().hash) % ties.size()];
        const auto& sel = z.sel;
        z.sel[0] = pick.i;
        z.sel[1] = pick.j;
        // sums over the pairs, in units of 2^-48 of the best state; integers, so that their order does not matter
        u64 sum[2] = {0, 0}, one[2] = {0, 0}, near = 0, with[2] = {0, 0};
        for (int m = 0; m < 2; ++m) {
            auto& w = weight_[m];
            w.resize(N[m]);
            for (size_t i = 0; i < N[m]; ++i) sum[m] += w[i] = fixm(C[m][i].S - C[m][0].S);
            if (sel[m] >= 0) one[m] = w[size_t(sel[m])];
        }
        const double cross = N[0] && N[1] ? std::exp2(best[0] + best[1] + off - top) / UNIT : 0;  // of a pair far apart
        for (const Facing& f : facing_) {
            const double t = B0[f.i] + B1[f.j] - top;
            const u64 w = beyond(t, f.l, off);  // what it is worth beyond one far apart
            near += w;
            if (f.i == sel[0]) with[0] += w;
            if (f.j == sel[1]) with[1] += w;
        }
        const double pairs = double(near) + double(sum[0]) * double(sum[1]) * cross;
        double same[2] = {sel[0] < 0 ? 0 : double(with[0]) + double(one[0]) * double(sum[1]) * cross,
                          sel[1] < 0 ? 0 : double(with[1]) + double(sum[0]) * double(one[1]) * cross};
        // What the lists leave out: both mates unlisted side by side, or one of them unlisted far from every listed place
        // of the other. Pairs left out are no better than the listed ones in which both mates lie elsewhere.
        const Aligner::Unlisted U[2] = {a_.unlisted(C[0]), b_.unlisted(C[1])};
        double chosen = 0;  // the weight of the chosen pair
        if (sel[0] >= 0 && sel[1] >= 0) {
            chosen = double(one[0]) * double(one[1]) * cross;
            for (const Facing& f : facing_)
                if (f.i == sel[0] && f.j == sel[1]) {
                    const double t = bits(0, f.i) + bits(1, f.j) - top;
                    chosen += double(beyond(t, f.l, off));
                    break;
                }
        }
        const double others = std::max(0.0, pairs - same[0] - same[1] + chosen) / UNIT;  // both mates elsewhere
        const double alone[2] = {std::max(0.0, best[0]), std::max(0.0, best[1])};
        const double full = U[0].most + U[1].most - 2 * place_ + beside,
                     both = U[0].count > 0 && U[1].count > 0
                                ? Mosaic::add(std::min(full, top + std::log2(std::exp2(-60) + others / cap)) + std::log2(std::min(U[0].count, U[1].count)),
                                              std::min(full, top + Aligner::Unlisted::LACKING) + std::min(U[0].fit, U[1].fit))
                                : -1e9;
        const double left[2] = {U[0].log2() - place_ + off + alone[1], U[1].log2() - place_ + off + alone[0]};
        // A mate that is chosen but fits only in part is weighed against having no place at all.
        const double part[2] = {sel[0] < 0 ? 0 : a_.broken(C[0][size_t(sel[0])].q0, C[0][size_t(sel[0])].q1),
                                sel[1] < 0 ? 0 : b_.broken(C[1][size_t(sel[1])].q0, C[1][size_t(sel[1])].q1)};
        const double none = part[0] + part[1] + a_.scale().strange;
        double most = std::max({top, both, left[0], left[1], none, best[0] + off + part[1], best[1] + off + part[0]});
        const double scale = std::exp2(top - most);
        z.out = double(fix(both - most)) + double(fix(left[0] - most)) + double(fix(left[1] - most));
        z.all = pairs * scale + z.out + double(fix(none - most));
        same[0] = same[0] * scale + (sel[0] < 0 ? double(fix(none - most)) : 0);
        same[1] = same[1] * scale + (sel[1] < 0 ? double(fix(none - most)) : 0);
        for (int m = 0; m < 2; ++m)  // one mate alone, the other one unlisted
            if (sel[1 - m] == (alone[1 - m] > 0 ? 0 : -1)) same[1 - m] += double(fix(left[m] - most));
        for (int m = 0; m < 2; ++m) {
            u64 lone = 0;
            for (size_t i = 0; i < N[m]; ++i) lone += fixm(bits(m, i32(i)) + off + part[1 - m] - most);
            z.all += double(lone);
            if (sel[m] >= 0) same[m] += double(fix(bits(m, sel[m]) + off + part[1 - m] - most));
            if (sel[1 - m] < 0) same[1 - m] += double(lone);
        }
        u64 shade = 0;
        for (const double t : dark) shade += fix(std::min(t, top) - most);
        z.all += double(shade);
        z.same[0] = same[0];
        z.same[1] = same[1];
        z.most = most;
        z.scale = scale;
        z.cross = cross;
        for (int m = 0; m < 2; ++m) {
            z.sum[m] = double(sum[m]);
            z.part[m] = part[m];
            z.left[m] = double(fix(left[m] - most));
        }
    }
    struct Tie {
        double t;
        i32 i, j;
    };
    std::vector<Tie> ties_;
    std::vector<u64> weight_[2];

public:
    Aligner& read(int i) { return mate(swapped ? 1 - i : i); }
};
}  // namespace stadia
