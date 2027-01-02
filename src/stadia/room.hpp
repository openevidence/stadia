// What the reads of a place say together about which of them belong there.
//
// From its distance to this place and to the next one follow the odds that a read comes from sequence that the reference lacks
// (see Trust). The other reads of the place tell more, in two ways. Two haplotypes belong to a place. If the others that
// belong there leave room for it, this one does, too; if they fill both places already, it comes from a third copy. And a
// haplotype that belongs to a place fills one, or both; one that does not is spread over several places of the reference, and
// fills a part of each. How likely the depth is under either assumption makes up the evidence. Where depth says nothing,
// because it is low or uneven, both are equally likely, and the odds stay as the distances have left them. The usual depth is
// that of the sequence nearby on the same contig: sex chromosomes, lost and amplified arms of tumors, and single regions are
// measured by their own.
// Reads that agree where haplotypes differ are taken for one haplotype, and share their fate.
#pragma once
#include "align.hpp"
#include <numbers>
namespace stadia {

struct Claim {         // of a read to its place
    float odds = -99;  // ln: that it comes from sequence that the reference lacks, by the distances alone (see Trust)
    u8 mapq = 0;       // MAPQ if it does not
    // A contig has been put together from many reads: how often sequence is there is not seen in it. It neither asks nor bears witness.
    static constexpr float CONTIG = -std::numeric_limits<float>::infinity();
    // MAPQ if x is what all reads of the place say about these odds: 1 if the read is more likely foreign than not. A read alone
    // that is only doubtful gets 5 (see Trust); all of them together can decide. seen: how much they can tell, from 0 to 1
    u8 judged(double x, double seen) const {
        const double most = x > std::log(Trust::ASTRAY) ? 1 : x > std::log(Trust::DOUBT) ? 5 + 55 * seen : 60;
        return u8(std::min<int>(mapq, int(std::lround(most))));
    }
};

// How deep the reads lie along the reference.
class Depth {
    static constexpr int BIN = 10;                // windows of 1,024 bases
    static constexpr size_t NEAR = 256;           // windows on either side that tell the usual depth
    std::vector<std::atomic<u32>> all_, doubt_;   // aligned bases in each window, and those of reads whose place is in doubt
    std::vector<u32> good_;                       // windows in which most bases are not in doubt, with their depth
    std::vector<u32> deep_;
    std::vector<std::array<size_t, 2>> of_;       // for each contig: its part of them
    double spread2_ = 0, chance_ = 0, run_ = 1;   // variance of their relative depth; of that what chance alone would give, times the depth; how many of them one read spans

    static void add(std::vector<std::atomic<u32>>& v, u64 a, u64 b) {
        for (u64 i = a >> BIN; i <= (b - 1) >> BIN; ++i) v[i].fetch_add(u32(std::min(b, (i + 1) << BIN) - std::max(a, i << BIN)), std::memory_order_relaxed);
    }
    double median(size_t c, u64 at, size_t& n) const {
        const auto [a, b] = of_[c];
        const size_t i = size_t(std::lower_bound(good_.begin() + i64(a), good_.begin() + i64(b), u32(at >> BIN)) - good_.begin());
        const size_t from = i - std::min(NEAR, i - a), to = std::min(b, i + NEAR);
        n = to - from;
        if (!n) return 0;
        u32 v[2 * NEAR];
        std::copy(deep_.begin() + i64(from), deep_.begin() + i64(to), v);
        std::nth_element(v, v + n / 2, v + n);
        return double(v[n / 2]) / double(1 << BIN);
    }

public:
    struct Usual {
        double depth = 0, uneven = 1;  // and its relative variance beyond that of chance
    };
    explicit Depth(u64 G) : all_((G >> BIN) + 1), doubt_((G >> BIN) + 1) {}
    void read(u64 a, u64 b, bool doubt) {
        if (a >= b) return;
        add(all_, a, b);
        if (doubt) add(doubt_, a, b);
    }
    void finish(const Genome& g, Team& team, double length) {  // when all reads are known; length: of the read that holds a base, on average
        of_.resize(g.ctg.size());
        for (size_t c = 0; c < g.ctg.size(); ++c) {
            of_[c][0] = good_.size();
            for (u64 i = (g.ctg[c].off + (1 << BIN) - 1) >> BIN; (i + 1) << BIN <= g.ctg[c].off + g.ctg[c].len; ++i)
                if (const u32 d = all_[i]; d && 2 * doubt_[i] <= d) {
                    good_.push_back(u32(i));
                    deep_.push_back(d);
                }
            of_[c][1] = good_.size();
        }
        std::vector<std::pair<float, float>> v(good_.size() / 16);
        std::vector<u32> ctg(v.size());
        for (size_t c = 0, k = 0; k < v.size(); ++k) {
            while (16 * k >= of_[c][1]) ++c;
            ctg[k] = u32(c);
        }
        team.each((v.size() + 255) / 256, [&](size_t j, int) {
            for (size_t k = 256 * j; k < std::min(v.size(), 256 * (j + 1)); ++k) {
                size_t n;
                const double m = median(ctg[k], u64(good_[16 * k]) << BIN, n);
                v[k] = {float(std::abs(double(deep_[16 * k]) / double(1 << BIN) / m - 1)), float(1 / m)};
            }
        });
        const auto middle = [&](auto f) {
            std::nth_element(v.begin(), v.begin() + i64(v.size() / 2), v.end(), [&](const auto& a, const auto& b) { return f(a) < f(b); });
            return double(f(v[v.size() / 2]));
        };
        constexpr double B = 1 << BIN;
        run_ = 1 + length / B;
        chance_ = length / (length + B);
        if (v.empty()) return;
        const double mad = 1.4826 * middle([](const auto& x) { return x.first; });
        spread2_ = std::max(.0025, mad * mad - chance_ * middle([](const auto& x) { return x.second; }));
    }
    Usual usual(size_t c, u64 at) const {
        size_t n;
        const double m = median(c, at, n);
        if (!(m > 0)) return {};
        return {m, spread2_ + (spread2_ + chance_ / m) * run_ / double(n)};
    }
};

// The reads of one stretch of the reference.
class Room {
public:
    struct Read {
        u64 at, to;              // on the reference, all contigs in a row
        float odds;              // see Claim
        bool part;               // of a split read, and not the main one
        u32 hash;
        u32 first = 0, last = 0;  // its differences from the reference
    };
    std::vector<Read> read;
    std::vector<u64> differ;  // position << 3 | what is there: 0-3 a base, 4 a deletion, 5 an insertion

    static constexpr int GAP = 20;            // bases of a gap that counts as a difference
    static constexpr int SURE = 10;           // least quality of a base
    static constexpr double MOST = 5.6;       // the evidence is never stronger than that, in ln
    static bool open(const Claim& c) { return c.mapq > 1 && c.odds > std::log(Trust::DOUBT) - MOST; }  // can the other reads change anything?

    void clear() {
        read.clear();
        differ.clear();
    }
    void settle() {  // what the answers do not need
        give_back(differ, key_, count_, site_, row_, alike_, h_, vh_, o_, vo_, n_, sum_, mean_);
    }
    void slim() {
        give_back(read, differ, deep_, key_, site_, count_, says_of_, has_, own_, part_, over_, many_, place_, who_, at_, to_, reach_, each_, part1_, trust_, row_, alike_, h_, vh_, o_, vo_, n_, sum_, mean_, here_, says_, next_);
    }
    double seen() const {  // chance that three reads of one haplotype lie over a base: fewer do not make a site
        const double x = usual_.depth / 2;
        return 1 - std::exp(-x) * (1 + x + x * x / 2);
    }
    // All reads that reach into [lo, hi) are there, in an order that does not depend on the threads.
    void solve(u64 lo, u64 hi, const Depth::Usual& u) {
        if (read.empty()) return;
        usual_ = u;
        common(lo, hi);
        meet();
        weigh();
    }

    // ln of the odds that a read comes from elsewhere, by all that is known
    float answer(size_t i) const {
        if (many_[i] > 0) return next_[place_[i]];
        const float told = float(seen());
        Others all;
        float sum = 1, v = 0;
        const i32 a0 = part_[i][0], a1 = part_[i][1];
        const size_t last = size_t(std::lower_bound(at_.begin(), at_.begin() + i64(who_.size()), a1) - at_.begin());
        for (size_t b = size_t(std::upper_bound(reach_.begin(), reach_.end(), a0) - reach_.begin()); b < last; ++b) {
            const i32 over = std::min(a1, to_[b]) - std::max(a0, at_[b]);
            if (over <= 0) continue;
            const float w = float(over) / float(a1 - a0) * each_[b], same = alike(i, who_[b]), q = (1 - same) * here_[b], x = told * w * std::max(0.0f, 2 * same - 1) * trust_[b];
            all.h += w * q;
            all.vh += w * q * (1 - q);
            all.o += w * same;
            all.vo += w * same * (1 - same);
            all.n += w;
            sum += x;
            v += x * says_[b];
        }
        return (v + read[i].odds + told * evidence(all, float(std::max(1.0, deep(i) / DEEP)), beyond(i))) / sum;
    }

private:
    static constexpr double EVEN = 2.37;   // ln of the odds at which half of the reads are foreign
    static constexpr double ODD = 0.2;     // chance that one of the two places is empty, and that a haplotype fills as much as it should not
    static constexpr double GAIN = 0.01;   // chance that a third haplotype belongs here
    static constexpr double NOISE = 0.03;  // chance that a read shows the other base at a site
    static constexpr double STRAY = 0.01;  // share of the sites at which two reads of one haplotype disagree, on average
    static constexpr double DEEP = 128;    // reads over a base that are enough to tell
    static constexpr double SIGHT = 200;   // bases that a caller sees at once
    static constexpr int ROUNDS = 4;
    struct Others {  // over a read
        float h = 0, o = 0, vh = 0, vo = 0, n = 0;  // of other haplotypes that belong here, of its own, the variances of both for each by itself, all
    };
    typedef float F8 __attribute__((vector_size(32)));
    typedef i32 N8 __attribute__((vector_size(32)));
    static constexpr size_t L = 8;
    static F8 get(const float* p) {
        F8 v;
        std::memcpy(&v, p, sizeof v);
        return v;
    }
    static N8 get(const i32* p) {
        N8 v;
        std::memcpy(&v, p, sizeof v);
        return v;
    }
    static void add(float* p, F8 v) {
        v += get(p);
        std::memcpy(p, &v, sizeof v);
    }
    static float total(F8 v) { return ((v[0] + v[4]) + (v[1] + v[5])) + ((v[2] + v[6]) + (v[3] + v[7])); }
    static F8 power(F8 x) {  // e^x
        x = x > -87 ? x : x * 0 - 87;
        x = x < 87 ? x : x * 0 + 87;
        const N8 k = __builtin_convertvector(x * 1.44269504f + 127.5f, N8);  // rounds down, since all is above 0
        const F8 n = __builtin_convertvector(k - 127, F8), r = x - n * 0.693359375f + n * 2.12194440e-4f;
        const F8 p = 1 + r * (1 + r * (0.5f + r * (1 / 6.0f + r * (1 / 24.0f + r * (1 / 120.0f + r * (1 / 720.0f))))));
        return p * std::bit_cast<F8>(k << 23);
    }
    static F8 root(F8 x) {  // 1 / sqrt(x)
        F8 y = std::bit_cast<F8>(0x5F375A86 - (std::bit_cast<N8>(x) >> 1));
        for (int k = 0; k < 3; ++k) y *= 1.5f - 0.5f * x * y * y;
        return y;
    }
    std::vector<i32> deep_;
    std::vector<u64> key_, site_;           // all differences; those that several reads share
    std::vector<u32> count_;
    struct Says {                           // ln of how much better a site fits one haplotype than any two
        double before;                      // all sites before it, if neither read shows the difference
        float one, both;                    // this one, if one of them or both do, less the same
    };
    std::vector<Says> says_of_;
    std::vector<u32> has_, own_;            // the sites at which each read differs: has_[own_[i]] up to has_[own_[i + 1]]
    std::vector<std::array<i32, 2>> part_;  // the part of each read inside of the stretch
    std::vector<std::array<u32, 2>> over_;  // the sites that it covers
    std::vector<float> many_;               // how many reads each one stands for; 0: others are enough
    std::vector<u32> place_;                // of each read among the witnesses, the reads that stand for some
    // The witnesses in their order. Each overlaps those that follow it up to a point, so that all sums run along the tables, L at a
    // time. Behind the last one are L that begin nowhere.
    std::vector<u32> who_;
    std::vector<i32> at_, to_, reach_;                 // the part of each, and how far those up to it reach
    std::vector<float> each_, part1_, trust_;          // for how many it stands; 1 / its length; 0 for a part of a split read, whose odds are not its own
    std::vector<size_t> row_;
    std::vector<float> alike_;                         // from row_[a] on: chance that a and those that follow it are of one haplotype
    std::vector<float> h_, vh_, o_, vo_, n_, sum_, mean_, here_, says_, next_;

    void common(u64 lo, u64 hi) {
        const size_t N = read.size();
        part_.resize(N);
        deep_.assign(size_t(hi - lo) + 1, 0);
        for (size_t i = 0; i < N; ++i) {
            part_[i] = {i32(std::max(read[i].at, lo) - lo), i32(std::min(read[i].to, hi) - lo)};
            ++deep_[size_t(part_[i][0])];
            --deep_[size_t(part_[i][1])];
        }
        for (size_t i = 1; i < deep_.size(); ++i) deep_[i] += deep_[i - 1];
        // Sites: differences that three reads share, and a tenth of those that lie there. If there are many differences, they are
        // counted in a table of all that could be, else in a sorted list.
        const u64 zero = lo << 3;
        const bool table = differ.size() > size_t(hi - lo) / 4;
        site_.clear();
        says_of_.clear();
        double none = 0;
        const auto site = [&](u64 key, size_t n) {
            const size_t d = size_t(deep_[size_t((key >> 3) - lo)]);
            if (n < 3 || 10 * n < d) return false;
            // f: share of the reads with this difference; p, q: chance that a read shows it, or does not
            constexpr double e = NOISE, r = 1 - e;
            const double f = std::min(1.0, double(n) / double(d)), p = f * r + (1 - f) * e, q = 1 - p, same = std::log(((1 - f) * r * r + f * e * e) / (q * q));
            site_.push_back(key);
            says_of_.push_back({none, float(std::log(e * r / (p * q)) - same), float(std::log((f * r * r + (1 - f) * e * e) / (p * p)) - same)});
            none += same;
            return true;
        };
        if (table) {
            count_.assign(size_t(hi - lo) << 3, 0);
            for (const u64 k : differ) ++count_[size_t(k - zero)];
            for (size_t k = 0; k < count_.size(); ++k)
                if (count_[k]) count_[k] = site(zero + k, count_[k]) ? u32(site_.size()) : 0;  // from here on: its number, from 1 on
        } else {
            key_ = differ;
            std::sort(key_.begin(), key_.end());
            for (size_t i = 0, j; i < key_.size(); i = j) {
                for (j = i + 1; j < key_.size() && key_[j] == key_[i];) ++j;
                site(key_[i], j - i);
            }
        }
        says_of_.push_back({none, 0, 0});
        over_.resize(N);
        for (size_t i = 0; i < N; ++i)
            for (int k = 0; k < 2; ++k) over_[i][size_t(k)] = u32(std::lower_bound(site_.begin(), site_.end(), (lo + u64(part_[i][size_t(k)])) << 3) - site_.begin());
        has_.clear();
        own_.assign(1, 0);
        for (const Read& r : read) {
            auto at = site_.begin();
            for (u32 k = r.first; k < r.last && at != site_.end(); ++k) {
                if (table) {
                    if (const u32 x = count_[size_t(differ[k] - zero)]) has_.push_back(x - 1);
                    continue;
                }
                at = std::lower_bound(at, site_.end(), differ[k]);
                if (at != site_.end() && *at == differ[k]) has_.push_back(u32(at - site_.begin()));
            }
            own_.push_back(u32(has_.size()));
        }
    }

    // How much better "at any share of the sites" explains that two reads disagree at u of n sites than "they are of one
    // haplotype" does. Such reads disagree at a share of the sites that differs from pair to pair, by a beta law with a mean
    // of STRAY: most of them nowhere, some at many sites in a row, where a strange haplotype is aligned in two ways.
    static float any_share(u32 u, u32 n) {
        constexpr u32 Z = 99, M = 1 << 14;
        static_assert(Z + 1 == u32(1 / STRAY + 0.5));
        static const auto F = [] {  // logarithms of factorials
            std::vector<double> f(M + Z + 1);
            for (u32 k = 1; k < f.size(); ++k) f[k] = f[k - 1] + std::log(double(k));
            return f;
        }();
        if (n >= M) {  // with so many sites their share is all that counts
            u = u32(u64(u) * (M - 1) / n);
            n = M - 1;
        }
        return float(std::exp(F[n - u] + F[n + Z] - F[n + 1] - F[n - u + Z - 1]) / Z);
    }

    double deep(size_t i) const { return deep_[size_t((part_[i][0] + part_[i][1]) / 2)]; }  // reads over the middle of read i
    float beyond(size_t i) const { return float(std::max(0.0, 1 - SIGHT / double(read[i].to - read[i].at))); }  // share of read i that a caller does not see at once
    // All pairs of reads that bear witness.
    void meet() {
        const size_t N = read.size();
        many_.resize(N);
        place_.resize(N);
        who_.clear();
        for (size_t i = 0; i < N; ++i) {
            const double d = deep(i);
            many_[i] = d <= DEEP ? 1 : read[i].hash * 0x1p-32 < DEEP / d ? float(d / DEEP) : 0;
            place_[i] = u32(who_.size());
            if (many_[i] > 0) who_.push_back(u32(i));
        }
        const size_t M = who_.size();
        at_.assign(M + L, std::numeric_limits<i32>::max());
        to_.assign(M + L, 0);
        reach_.resize(M);
        for (auto* const v : {&each_, &part1_, &trust_}) v->assign(M + L, 0);
        for (size_t a = 0; a < M; ++a) {
            const auto [from, to] = part_[who_[a]];
            at_[a] = from;
            to_[a] = to;
            reach_[a] = a ? std::max(reach_[a - 1], to) : to;
            each_[a] = many_[who_[a]];
            part1_[a] = 1 / float(to - from);
            trust_[a] = !read[who_[a]].part;
        }
        row_.assign(1, 0);
        alike_.clear();
        for (size_t a = 0; a < M; ++a) {
            const size_t n = size_t(std::lower_bound(at_.begin() + i64(a) + 1, at_.begin() + i64(M), to_[a]) - at_.begin()) - a - 1;
            alike_.resize(row_.back() + (n + L - 1) / L * L);
            for (size_t k = 0; k < n; ++k) alike_[row_[a] + k] = alike(who_[a], who_[a + 1 + k]);
            row_.push_back(alike_.size());
        }
    }
    // For all pairs, L at a time: f(one, those that follow it from here on, chances that they are of one haplotype, shares of the
    // one over which they lie, times the reads that each stands for, and the other way round)
    template <class F>
    void pairs(F&& f) const {
        for (size_t a = 0; a < who_.size(); ++a)
            for (size_t k = row_[a], b = a + 1; k < row_[a + 1]; k += L, b += L) {
                const N8 to = get(&to_[b]), least = to < to_[a] ? to : to * 0 + to_[a], n = least - get(&at_[b]);
                const F8 both = __builtin_convertvector(n > 0 ? n : n * 0, F8);
                f(a, b, get(&alike_[k]), both * part1_[a] * get(&each_[b]), both * get(&part1_[b]) * each_[a]);
            }
    }
    // Chance that two reads are of one haplotype. If so, they hardly disagree. Else they are any two, and each shows a
    // difference as often as all reads do; or they are related, or their haplotype is so different that it is aligned in several
    // ways: then they disagree at any share of the sites at which one of them shows a difference. Before any site is looked at,
    // the odds that they are of two are n - 1 at a place that n haplotypes fill.
    float alike(size_t i, size_t j) const {
        const double n = 2 / usual_.depth * deep_[size_t((std::max(part_[i][0], part_[j][0]) + std::min(part_[i][1], part_[j][1])) / 2)];
        const float two = float(std::max(n - 1, 0.25) / 2);
        const u32 lo = std::max(over_[i][0], over_[j][0]), hi = std::max(lo, std::min(over_[i][1], over_[j][1]));
        const auto within = [&](size_t r) {
            const u32 *const a = has_.data() + own_[r], *const b = has_.data() + own_[r + 1];
            return std::pair{over_[r][0] < lo ? std::lower_bound(a, b, lo) : a, over_[r][1] > hi ? std::lower_bound(a, b, hi) : b};
        };
        auto [x, xe] = within(i);
        auto [y, ye] = within(j);
        if (lo == hi) return 1 / (1 + 2 * two);  // nothing to tell them apart
        double s = says_of_[hi].before - says_of_[lo].before;
        u32 one = 0, both = 0;
        for (const u32 most = u32((xe - x) + (ye - y)); x < xe || y < ye;) {
            const u32 p = x < xe ? *x : ~0u, q = y < ye ? *y : ~0u;
            const Says& z = says_of_[std::min(p, q)];
            if (p == q) s += double(z.both), ++both;
            else {
                s += double(z.one);
                if (8 * ++one > most + 64) return 1 / (1 + two * any_share(one, most));  // far too often for one haplotype, whatever follows
            }
            x += p <= q;
            y += q <= p;
        }
        return 1 / (1 + two * (any_share(one, one + both) + std::exp(float(-s))));
    }

    // ln of how much more likely the depth is if a haplotype is foreign than if it belongs here. Others that belong fill h places,
    // itself it fills o, and with it that makes h + o, at least h + 1. each: how many reads each witness stands for.
    // What share of the reads show a variant is what callers judge by themselves. Where they see whole reads, as short ones, the
    // places that a haplotype fills itself tell them nothing new, and do not count. Of long reads a caller sees little.
    float evidence(const Others& a, float each, float beyond) const {
        // Whether two reads are of one haplotype is known, or not known, for all reads of a haplotype alike. So what is not known
        // about single reads adds up over those of one haplotype.
        const float x = float(usual_.depth / 2), alike = a.n > 0 ? a.o / a.n : 0, h = std::min(a.h / x, 11.0f), o = (1 + a.o) / x;
        const float chance = each / (1.5f * x), uneven = float(usual_.uneven);
        // By haplotypes that belong here: two, one or none of them, or more
        constexpr auto G = [](int n) { return n > 12 ? 0.0f : float(n < 2 ? (n ? ODD : ODD * ODD) : n == 2 ? 1 : 2 * GAIN / ((n - 2) * (n - 1))); };
        constexpr F8 N[2] = {{0, 1, 2, 3, 4, 5, 6, 7}, {8, 9, 10, 11, 12, 13, 14, 15}}, N1[2] = {{0.1f, 1, 2, 3, 4, 5, 6, 7}, N[1]},
                     P[2] = {{G(0), G(1), G(2), G(3), G(4), G(5), G(6), G(7)}, {G(8), G(9), G(10), G(11), G(12), 0, 0, 0}};
        const float more = std::min(h + std::max(o, 1.0f), 12.0f);
        F8 p = {}, q = {};
        for (int k = 0; k < 2; ++k) {
            const F8 r = root(N1[k] * chance + N[k] * N[k] * uneven + (0.0025f + alike * a.vh / x)), y = (h - N[k]) * r, z = (more - N[k]) * r;
            p += P[k] * r * power(-0.5f * y * y);
            q += P[k] * r * power(-0.5f * z * z);
        }
        const float one = 0.5f * std::erfc((1 - o) / std::sqrt(2 * (std::max(o, 0.1f) * chance + uneven * o * o + 0.0025f + alike * a.vo / x)));  // chance that it fills one place, or more
        constexpr float odd = float(ODD);
        return std::min(float(MOST), std::log((1e-4f + total(p)) / (1e-4f + total(q))) + beyond * std::log((1 - odd - (1 - 2 * odd) * one) / (odd + (1 - 2 * odd) * one)));
    }
    void weigh() {
        const size_t M = who_.size(), all = (M + L - 1) / L * L;
        const float told = float(seen());
        for (auto* const v : {&o_, &vo_, &n_, &here_, &says_, &next_}) v->assign(M + L, 0);
        sum_.assign(M + L, 1);
        for (size_t a = 0; a < M; ++a) next_[a] = read[who_[a]].odds;
        // Share of the reads like this one that belong here
        const auto belong = [&](float old, float now) {
            for (size_t a = 0; a < all; a += L) {
                const F8 v = old * get(&here_[a]) + now / (1 + power(get(&next_[a]) - float(EVEN)));
                std::memcpy(&here_[a], &v, sizeof v);
            }
        };
        const auto sure = [](F8 alike) { const F8 x = 2 * alike - 1; return x > 0 ? x : x * 0; };  // nothing is learnt from a read that is as likely of another haplotype
        belong(0, 1);
        pairs([&](size_t a, size_t b, F8 x, F8 ab, F8 ba) {
            o_[a] += total(ab * x);
            vo_[a] += total(ab * x * (1 - x));
            n_[a] += total(ab);
            sum_[a] += told * total(ab * sure(x) * get(&trust_[b]));
            add(&o_[b], ba * x);
            add(&vo_[b], ba * x * (1 - x));
            add(&n_[b], ba);
            add(&sum_[b], ba * sure(x) * (told * trust_[a]));
        });
        for (int t = 0; t < ROUNDS; ++t) {
            h_.assign(M + L, 0);
            vh_.assign(M + L, 0);
            pairs([&](size_t a, size_t b, F8 x, F8 ab, F8 ba) {
                const F8 p = (1 - x) * get(&here_[b]), q = (1 - x) * here_[a];
                h_[a] += total(ab * p);
                vh_[a] += total(ab * p * (1 - p));
                add(&h_[b], ba * q);
                add(&vh_[b], ba * q * (1 - q));
            });
            mean_.assign(M + L, 0);
            for (size_t a = 0; a < M; ++a) mean_[a] = says_[a] = read[who_[a]].odds + told * evidence({h_[a], o_[a], vh_[a], vo_[a], n_[a]}, each_[a], beyond(who_[a]));
            pairs([&](size_t a, size_t b, F8 x, F8 ab, F8 ba) {
                mean_[a] += told * total(ab * sure(x) * get(&trust_[b]) * get(&says_[b]));
                add(&mean_[b], ba * sure(x) * (told * trust_[a] * says_[a]));
            });
            for (size_t a = 0; a < M; ++a) next_[a] = mean_[a] / sum_[a];
            belong(0.5f, 0.5f);
        }
    }
    Depth::Usual usual_;
};
}  // namespace stadia
