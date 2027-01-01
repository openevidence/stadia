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
    // A contig of a chromosome can lose some 1e9 bits, so what stands for no way at all is far beyond that.
    static constexpr double NO = -1e18, NEVER = 1e18, EPS = 1e-6;
    std::vector<double> into;  // into[j * N + k]: bits lost by going from k to j, read bases between them included, or NEVER

    // The best path; bits lost on it (negative). With an anchor, the best path that lies on this piece at its middle.
    double best(std::vector<Step>& path, i32 anchor = -1) {
        const size_t N = p.size();
        lay(anchor_ = anchor);
        act_.assign(N, NO);
        last_.assign(N, NO);
        at_.assign(N, -1);
        node_.clear();
        on_.clear();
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
                leave(i32(j));
                continue;
            }
            double x = t.kind == START ? -p[j].head : act_[j];
            i32 from = -1;
            const u32 p0 = pred_off_[j], p1 = pred_off_[j + 1], deg = p1 - p0;
            if (t.kind == START) {
                const double* const A = last_.data();
                if (deg > 0 && (deg <= 16 || most(A, J, N) > x + EPS))
                    for (u32 pi = p0; pi < p1; ++pi) {
                        const i32 k = pred_idx_[pi];
                        if (A[size_t(k)] - pred_cost_[pi] > x + EPS) {
                            x = A[size_t(k)] - pred_cost_[pi];
                            from = k;
                        }
                    }
                enter(i32(j));
            } else if (deg == 0) {
            } else if (deg <= 12 && deg <= on_.size()) {
                for (u32 pi = p0; pi < p1; ++pi) {
                    const i32 k = pred_idx_[pi];
                    if (act_[size_t(k)] - pred_cost_[pi] > x + EPS) {
                        x = act_[size_t(k)] - pred_cost_[pi];
                        from = k;
                    }
                }
            } else if (few(N)) {
                for (const i32 k : on_)
                    if (act_[size_t(k)] - J[k] > x + EPS) {
                        x = act_[size_t(k)] - J[k];
                        from = k;
                    }
            } else if (most(act_.data(), J, N) > x + EPS) {
                for (u32 pi = p0; pi < p1; ++pi) {
                    const i32 k = pred_idx_[pi];
                    if (act_[size_t(k)] - pred_cost_[pi] > x + EPS) {
                        x = act_[size_t(k)] - pred_cost_[pi];
                        from = k;
                    }
                }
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

    void slim() {
        give_back(p, into, when, on_, tick_, raw_, key_, turn_, node_, act_, last_, whole_, f_, g_, b_, h_, at_, pick_, alone_, live_, done_, pred_idx_, pred_cost_, pred_off_);
        share.clear();
        snap_.clear();
    }

    // Sum over all paths. share[s]: chances that the read lies on a piece around the middle of step s; Z: log2 of
    // the sum, relative to a read without differences. Always asked right after the best path of the same pieces.
    double Z = 0, Zback = 0;
    std::vector<std::vector<std::pair<i32, double>>> share;  // of the pieces that have one, in their order
    std::vector<i32> when;
    void sum(const std::vector<Step>& path) {  // everything in log2: single differences can cost thousands of bits
        const size_t N = p.size(), S = path.size();
        if (anchor_ >= 0 && !tick_.empty()) lay(anchor_ = -1);
        pick_.assign(tick_.size(), -1);
        auto& pick = pick_;
        when.assign(S, 0);
        share.assign(S, {});
        // The step of a piece is asked about where the piece is entered nearest to the middle of the step.
        std::vector<std::vector<i32>> steps(N);
        for (size_t s = 0; s < S; ++s) steps[size_t(path[s].piece)].push_back(i32(s));
        const auto middle = [&](size_t s) { return path[s].from + (path[s].to - path[s].from) / 2; };
        std::vector<std::pair<i32, size_t>> nearest(S, {1 << 30, tick_.size()});
        for (size_t i = 0; i < tick_.size(); ++i) {
            const Tick& t = tick_[i];
            if (t.kind != START && t.kind != ENTER) continue;
            for (const i32 s : steps[size_t(t.j)])
                if (t.t >= path[size_t(s)].from && t.t < path[size_t(s)].to)
                    if (const i32 d = std::abs(t.t - middle(size_t(s))); d < nearest[size_t(s)].first) nearest[size_t(s)] = {d, i};
        }
        for (size_t s = 0; s < S; ++s) {
            const size_t b = nearest[s].second;
            when[s] = b < tick_.size() ? tick_[b].t : middle(s);
            if (b < tick_.size()) pick[b] = i32(s);
        }
        on_.clear();
        f_.assign(N, NO);
        g_.assign(N, NO);
        snap_.assign(S, {});
        auto &f = f_, &g = g_;
        Z = NO;  // f: pieces the read can be on; g: also those it has left behind
        for (size_t i = 0; i < tick_.size(); ++i) {
            const Tick& t = tick_[i];
            const size_t j = size_t(t.j);
            const double* const J = into.data() + j * N;
            if (t.kind == LOSS || t.kind == LACK) f[j] = g[j] = f[j] - t.x;
            else if (t.kind == END) {
                Z = add(Z, g[j] - p[j].tail);
                f[j] = NO;
                leave(i32(j));
            } else if (t.kind == START) {
                const u32 p0 = pred_off_[j], p1 = pred_off_[j + 1], deg = p1 - p0;
                const double* const A = g.data();
                double x = -p[j].head;
                if (deg > 0 && (deg <= 16 || most(A, J, N) > x - 60))
                    for (u32 pi = p0; pi < p1; ++pi) {
                        const i32 k = pred_idx_[pi];
                        if (A[size_t(k)] - pred_cost_[pi] > x - 60) x = add(x, A[size_t(k)] - pred_cost_[pi]);
                    }
                f[j] = g[j] = x;
                enter(i32(j));
            } else {
                const u32 p0 = pred_off_[j], p1 = pred_off_[j + 1], deg = p1 - p0;
                double x = f[j];
                if (deg == 0) {
                } else if (deg <= 12 && deg <= on_.size()) {
                    for (u32 pi = p0; pi < p1; ++pi) {
                        const i32 k = pred_idx_[pi];
                        if (f[size_t(k)] - pred_cost_[pi] > x - 60) x = add(x, f[size_t(k)] - pred_cost_[pi]);
                    }
                } else if (few(N)) {
                    for (const i32 k : on_)
                        if (f[size_t(k)] - J[k] > x - 60) x = add(x, f[size_t(k)] - J[k]);
                } else if (most(f.data(), J, N) > x - 60) {
                    for (u32 pi = p0; pi < p1; ++pi) {
                        const i32 k = pred_idx_[pi];
                        if (f[size_t(k)] - pred_cost_[pi] > x - 60) x = add(x, f[size_t(k)] - pred_cost_[pi]);
                    }
                }
                f[j] = g[j] = x;
            }
            if (pick[i] >= 0)
                for (const i32 k : on_)
                    if (f[size_t(k)] > NO / 2) snap_[size_t(pick[i])].push_back({k, f[size_t(k)]});
        }
        double rest = NO;
        for (size_t j = 0; j < N; ++j)
            if (alone_[j]) rest = add(rest, whole_[j]);
        Z = add(Z, rest);
        b_.assign(N, NO);
        h_.assign(N, NO);
        on_.clear();
        live_.assign(N, 0);
        done_.assign(N, 0);
        auto &b = b_, &h = h_;
        auto &live = live_, &done = done_;
        Zback = rest;
        for (size_t i = tick_.size(); i--;) {
            const Tick& t = tick_[i];
            const size_t j = size_t(t.j);
            const double* const J = into.data() + j * N;
            if (pick[i] >= 0) {
                const size_t s = size_t(pick[i]);
                for (const auto& [k, x] : snap_[s])
                    if (live[size_t(k)]) share[s].push_back({k, std::exp2(x + b[size_t(k)] - Z)});
            }
            if (t.kind == LOSS || t.kind == LACK) b[j] -= t.x;
            else if (t.kind == END) {
                b[j] = add(h[j], -p[j].tail);
                live[j] = 1;
                enter(i32(j));
            } else if (t.kind == START) {
                live[j] = 0;
                done[j] = 1;
                leave(i32(j));
                Zback = add(Zback, b[j] - p[j].head);
                for (size_t k = 0; k < N; ++k)
                    if (!done[k]) {
                        double& to = live[k] ? b[k] : h[k];
                        if (b[j] - J[k] > to - 60) to = add(to, b[j] - J[k]);
                    }
            } else {
                const u32 p0 = pred_off_[j], p1 = pred_off_[j + 1];
                if (p1 - p0 < on_.size()) {
                    for (u32 pi = p0; pi < p1; ++pi) {
                        const size_t ku = size_t(pred_idx_[pi]);
                        if (live[ku] && ku != j && b[j] - pred_cost_[pi] > b[ku] - 60)
                            b[ku] = add(b[ku], b[j] - pred_cost_[pi]);
                    }
                } else if (p0 < p1) {
                    for (const i32 k : on_)
                        if (size_t(k) != j && b[j] - J[k] > b[size_t(k)] - 60) b[size_t(k)] = add(b[size_t(k)], b[j] - J[k]);
                }
            }
        }
        for (size_t j = 0; j < N; ++j)
            if (alone_[j])
                for (auto& o : share) o.push_back({i32(j), std::exp2(whole_[j] - Z)});
        for (auto& o : share) std::sort(o.begin(), o.end());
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
    std::vector<i32> on_;  // the pieces that hold the base at hand, in their order
    void enter(i32 j) { on_.insert(std::lower_bound(on_.begin(), on_.end(), j), j); }
    void leave(i32 j) { on_.erase(std::lower_bound(on_.begin(), on_.end(), j)); }
    bool few(size_t n) const { return on_.size() * 8 < n + 8; }  // looking them up one by one is quicker than going through all
    // The largest a[k] - b[k]; most changes of place are ruled out by it.
    static double most(const double* a, const double* b, size_t n) {
        typedef double V __attribute__((vector_size(32)));
        V top = V{} + NO;
        size_t k = 0;
        for (; k + 4 <= n; k += 4) {
            V x, y;
            std::memcpy(&x, a + k, sizeof x);
            std::memcpy(&y, b + k, sizeof y);
            x -= y;
            top = x > top ? x : top;
        }
        double m = std::max(std::max(top[0], top[1]), std::max(top[2], top[3]));
        for (; k < n; ++k) m = std::max(m, a[k] - b[k]);
        return m;
    }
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
    std::vector<u64> key_, turn_;
    i32 anchor_ = -1;  // that tick_ was laid out for
    std::vector<Node> node_;
    std::vector<double> act_, last_, whole_, f_, g_, b_, h_;
    std::vector<std::vector<std::pair<i32, double>>> snap_;
    std::vector<i32> at_, pick_, pred_idx_;
    std::vector<double> pred_cost_;
    std::vector<u32> pred_off_;
    std::vector<u8> alone_, live_, done_;  // alone: no other piece can come before or after; whole: its total
    // Sorts key_. The numbers of the ticks rise already, so only position and kind have to be looked at.
    void by_position() {
        const size_t M = key_.size();
        if (M < 200) return std::sort(key_.begin(), key_.end());
        u64 most = 0;
        for (const u64 k : key_) most = std::max(most, k >> 29);
        turn_.resize(M);
        for (int b = 0; most >> b; b += 9) {
            std::array<u32, 513> at{};
            for (const u64 k : key_) ++at[(k >> (29 + b) & 511) + 1];
            for (size_t i = 1; i < 512; ++i) at[i] += at[i - 1];
            for (const u64 k : key_) turn_[at[k >> (29 + b) & 511]++] = k;
            key_.swap(turn_);
        }
    }
    void lay(i32 anchor) {
        const size_t N = p.size();
        tick_.clear();
        alone_.assign(N, 1);
        whole_.assign(N, 0.0);
        pred_off_.assign(N + 1, 0);
        pred_idx_.clear();
        pred_cost_.clear();
        for (size_t j = 0; j < N; ++j) {
            const double* const J = into.data() + j * N;
            for (size_t k = 0; k < N; ++k)
                if (J[k] < NEVER) {
                    alone_[j] = alone_[k] = 0;
                    pred_idx_.push_back(i32(k));
                    pred_cost_.push_back(J[k]);
                }
            pred_off_[j + 1] = u32(pred_idx_.size());
        }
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
        by_position();  // then by kind, then by piece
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
