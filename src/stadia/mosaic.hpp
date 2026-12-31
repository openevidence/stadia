// A read as a mosaic of places: at every base it lies on one place, every difference from that place costs bits, and
// every change of place costs a junction. This is a hidden Markov model over the read. Between two differences
// nothing changes, so it is evaluated at the differences only. A change of place is best made right behind a
// difference of the new place, or at its start; that is where the model allows it, so every path of places is counted
// once.
#pragma once
#include "common.hpp"
namespace stadia {
struct Ev {
    i32 q, e;
    double bits;
    bool sub = false;
};  // a difference: bits lost on read [q,e); q == e if the read lacks bases; sub: one base for another

class Mosaic {
public:
    struct Piece {
        i32 q0, q1;
        double head, tail;
        const std::vector<Ev>* ev;
    };  // head, tail: bits lost if the read starts here, if it ends here
    struct Step {
        i32 piece, from, to;
    };  // the path lies on `piece` for read [from,to)
    std::vector<Piece> p;
    std::vector<double> into;  // into[j * N + k]: bits lost by going from k to j, read bases between them included
    static constexpr double NO = -1e18, EPS = 1e-6;

    // The best path; bits lost on it (negative). With an anchor, the best path that lies on this piece at its middle.
    double best(std::vector<Step>& path, i32 anchor = -1) {
        const size_t N = p.size();
        lay(anchor);
        act_.assign(N, NO);
        last_.assign(N, NO);
        at_.assign(N, -1);
        node_.clear();
        double top = NO;
        i32 end = -1;
        constexpr double BONUS = 1e7;
        for (const Tick& t : tick_) {
            const size_t j = size_t(t.j);
            const double* const J = into.data() + j * N;
            if (t.kind == LOSS || t.kind == LACK) {
                act_[j] -= t.x;
                last_[j] = act_[j];
                continue;
            }
            if (t.kind == PRIZE) {
                act_[j] += BONUS;
                last_[j] = act_[j];
                continue;
            }
            if (t.kind == END) {
                const double x = last_[j] - p[j].tail;
                if (x > top + EPS) {
                    top = x;
                    end = at_[j];
                }
                act_[j] = NO;
                continue;
            }
            const double* const A = t.kind == START ? last_.data() : act_.data();
            double x = t.kind == START ? -p[j].head : act_[j], m = NO;
            i32 from = -1;
            for (size_t k = 0; k < N; ++k) m = std::max(m, A[k] - J[k]);
            if (m > x + EPS)
                for (size_t k = 0; k < N; ++k)
                    if (A[k] - J[k] > x + EPS) {
                        x = A[k] - J[k];
                        from = i32(k);
                    }
            if (t.kind == START || from >= 0) {
                const i32 up = from < 0 ? -1 : at_[size_t(from)];
                at_[j] = i32(node_.size());
                node_.push_back({i32(j), t.t, up});
                act_[j] = last_[j] = x;
            }
        }
        i32 lone = -1;
        for (size_t j = 0; j < N; ++j)
            if (alone_[j]) {
                const double x = whole_[j] + (i32(j) == anchor ? BONUS : 0);
                if (x > top + EPS) {
                    top = x;
                    lone = i32(j);
                }
            }
        path.clear();
        if (lone >= 0) {
            path.push_back({lone, p[size_t(lone)].q0, p[size_t(lone)].q1});
            return top > BONUS / 2 ? top - BONUS : top;
        }
        i32 to = 1 << 30;
        for (i32 i = end; i >= 0; i = node_[size_t(i)].up) {
            const Node& n = node_[size_t(i)];
            const i32 e = std::min(to, p[size_t(n.piece)].q1);
            if (e > n.from) path.push_back({n.piece, n.from, e});
            to = std::min(to, n.from);
        }  // a visit of no length is only a way to start the next piece late
        std::reverse(path.begin(), path.end());
        return top > BONUS / 2 ? top - BONUS : top;
    }

    // Sum over all paths. share[s][k]: chance that the read lies on piece k around the middle of step s; Z: log2 of
    // the sum, relative to a read without differences.
    double Z = 0, Zback = 0;
    std::vector<std::vector<double>> share;
    std::vector<i32> when;
    void sum(const std::vector<Step>& path) {  // everything in log2: single differences can cost thousands of bits
        const size_t N = p.size(), S = path.size();
        lay(-1);
        std::vector<i32> pick(tick_.size(), -1);
        when.assign(S, 0);
        share.assign(S, {});
        for (size_t s = 0; s < S; ++s) {
            const i32 mid = path[s].from + (path[s].to - path[s].from) / 2;
            size_t b = tick_.size();
            i32 off = 1 << 30;
            for (size_t i = 0; i < tick_.size(); ++i) {
                const Tick& t = tick_[i];
                if (t.j != path[s].piece || (t.kind != START && t.kind != ENTER) || t.t < path[s].from ||
                    t.t >= path[s].to)
                    continue;
                const i32 d = std::abs(t.t - mid);
                if (d < off) {
                    off = d;
                    b = i;
                }
            }
            if (b < tick_.size()) {
                pick[b] = i32(s);
                when[s] = tick_[b].t;
            } else when[s] = mid;
        }
        std::vector<double> f(N, NO), g(N, NO), snap(S * N, NO);
        Z = NO;  // f: pieces the read can be on; g: also those it has left behind
        for (size_t i = 0; i < tick_.size(); ++i) {
            const Tick& t = tick_[i];
            const size_t j = size_t(t.j);
            const double* const J = into.data() + j * N;
            if (t.kind == LOSS || t.kind == LACK) f[j] = g[j] = f[j] - t.x;
            else if (t.kind == END) {
                Z = add(Z, g[j] - p[j].tail);
                f[j] = NO;
            } else {
                const double* const A = t.kind == START ? g.data() : f.data();
                double x = t.kind == START ? -p[j].head : f[j], m = NO;
                for (size_t k = 0; k < N; ++k) m = std::max(m, A[k] - J[k]);
                if (m > x - 60)
                    for (size_t k = 0; k < N; ++k)
                        if (A[k] - J[k] > x - 60) x = add(x, A[k] - J[k]);
                f[j] = g[j] = x;
            }
            if (pick[i] >= 0) std::copy(f.begin(), f.end(), snap.begin() + i64(size_t(pick[i]) * N));
        }
        double rest = NO;
        for (size_t j = 0; j < N; ++j)
            if (alone_[j]) rest = add(rest, whole_[j]);
        Z = add(Z, rest);
        std::vector<double> b(N, NO), h(N, NO);
        std::vector<u8> live(N, 0), done(N, 0);
        Zback = rest;
        for (size_t i = tick_.size(); i--;) {
            const Tick& t = tick_[i];
            const size_t j = size_t(t.j);
            const double* const J = into.data() + j * N;
            if (pick[i] >= 0) {
                const size_t s = size_t(pick[i]);
                auto& o = share[s];
                o.assign(N, 0.0);
                for (size_t k = 0; k < N; ++k)
                    if (live[k] && snap[s * N + k] > NO / 2) o[k] = std::exp2(snap[s * N + k] + b[k] - Z);
            }
            if (t.kind == LOSS || t.kind == LACK) b[j] -= t.x;
            else if (t.kind == END) {
                b[j] = add(h[j], -p[j].tail);
                live[j] = 1;
            } else {
                if (t.kind == START) {
                    live[j] = 0;
                    done[j] = 1;
                    Zback = add(Zback, b[j] - p[j].head);
                }
                for (size_t k = 0; k < N; ++k)
                    if (k != j && !done[k]) {
                        double& to = live[k] ? b[k] : h[k];
                        if ((live[k] || t.kind == START) && b[j] - J[k] > to - 60) to = add(to, b[j] - J[k]);
                    }
            }
        }
        for (auto& o : share) {
            if (o.empty()) o.assign(N, 0.0);
            for (size_t j = 0; j < N; ++j)
                if (alone_[j]) o[j] = std::exp2(whole_[j] - Z);
        }
    }
    // log2(2^a + 2^b), from a table with linear interpolation (error below 4e-7 bits)
    static double add(double a, double b) {
        static const auto T = [] {
            std::array<double, 60 * 256 + 2> t{};
            for (size_t i = 0; i < t.size(); ++i) t[i] = std::log2(1 + std::exp2(-double(i) / 256));
            return t;
        }();
        const double d = std::abs(a - b), m = std::max(a, b);
        if (d >= 60) return m;
        const double x = d * 256;
        const size_t i = size_t(x);
        return m + T[i] + (T[i + 1] - T[i]) * (x - double(i));
    }

private:
    enum Kind : u8 {
        LACK,
        START,
        ENTER,
        PRIZE,
        END,
        LOSS
    };  // order at one position: missing bases, then changes of place, then what the next base costs
    struct Tick {
        i32 t;
        Kind kind;
        i32 j;
        double x;
    };
    struct Node {
        i32 piece, from, up;
    };
    std::vector<Tick> tick_, raw_;
    std::vector<u64> key_;
    std::vector<Node> node_;
    std::vector<double> act_, last_, whole_;
    std::vector<i32> at_;
    std::vector<u8> alone_;  // alone: no other piece can come before or after; whole: its total
    void lay(i32 anchor) {
        const size_t N = p.size();
        tick_.clear();
        alone_.assign(N, 1);
        whole_.assign(N, 0.0);
        for (size_t j = 0; j < N; ++j)
            for (size_t k = 0; k < N; ++k)
                if (into[j * N + k] < 1e8) alone_[j] = alone_[k] = 0;
        key_.clear();
        raw_.clear();
        auto put = [&](i32 t, Kind k, size_t j, double x) {
            key_.push_back(u64(u32(t)) << 32 | u64(k) << 29 | u64(raw_.size()));
            raw_.push_back({t, k, i32(j), x});
        };
        for (size_t j = 0; j < N; ++j) {
            const Piece& a = p[j];
            if (alone_[j]) {
                whole_[j] = -a.head - a.tail;
                for (const Ev& e : *a.ev) whole_[j] -= e.bits;
                continue;
            }
            put(a.q0, START, j, 0);
            put(a.q1, END, j, 0);
            if (i32(j) == anchor) put(a.q0 + (a.q1 - a.q0) / 2, PRIZE, j, 0);
            for (const Ev& e : *a.ev) {
                put(e.q, e.q == e.e ? LACK : LOSS, j, e.bits);
                if (e.e < a.q1) put(e.e, ENTER, j, 0);
            }
        }
        std::sort(key_.begin(), key_.end());  // by position, then by kind, then by piece
        // Behind several differences of one piece in a row, with nothing in between that concerns another piece, only
        // the last one is a place to enter.
        const size_t M = key_.size();
        auto at = [&](size_t i) -> const Tick& { return raw_[size_t(key_[i] & ((1u << 29) - 1))]; };
        for (size_t i = 0; i < M;) {
            const Tick& t = at(i);
            if (t.kind != LOSS && t.kind != LACK) {
                tick_.push_back(t);
                ++i;
                continue;
            }
            size_t z = i, enter = M;
            double x = 0, paid = 0;
            for (; z < M; ++z) {
                const Tick& y = at(z);
                if (y.j != t.j || y.kind == END || y.kind == PRIZE || y.kind == START) break;
                if (y.kind == ENTER) {
                    enter = z;
                    paid = x;
                } else x += y.x;
            }
            if (enter < M) {
                tick_.push_back({t.t, LOSS, t.j, paid});
                tick_.push_back(at(enter));
            }
            if (x > paid) tick_.push_back({at(z - 1).t, LOSS, t.j, x - paid});
            i = z;
        }
    }
};
}  // namespace stadia
