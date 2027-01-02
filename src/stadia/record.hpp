// Output records: placement in forward reference coordinates, tags; as BAM, SAM or PAF.
#pragma once
#include "input.hpp"
#include "room.hpp"
#include <charconv>
namespace stadia {
struct Placed {  // one alignment as it is written
    u32 ctg = 0;
    i64 pos = 0, end = 0;
    bool rev = false, main = false;
    int mapq = 0, nm = 0;
    double wrong = 1;
    Claim claim;
    Trust trust;
    i64 as = 0, xs = 0, same = 0;
    Ops cigar;
    std::string md;
};
inline void num(std::string& o, i64 v) {
    char b[24];
    const auto r = std::to_chars(b, b + 24, v);
    o.append(b, size_t(r.ptr - b));
}
inline int to_mapq(double odds) {
    return std::clamp(int(std::lround(-10 * std::log10(std::clamp(odds / (1 + odds), 1e-9, 1.0)))), 0, 60);
}  // as SAM defines it: 3 where two places fit equally well, 0 where many do. The chance of being misplaced for any reason is in the tag zp
inline void put_cigar(std::string& o, const Ops& c) {
    for (const auto& e : c) {
        num(o, e.n);
        o += e.c;
    }
}

// From the frame of the read to the forward strand of the reference and the orientation of the read as sequenced.
inline Placed place(const Aligner& al, const Genome& g, const Query& Q, const Segment& s) {
    Aln written;
    const bool move = al.against(s.a.txt) != bool(s.a.txt & 1);
    if (move) {
        al.settle(written = s.a, true);
        written.nm = al.edits(written);  // a gap may have found a place with fewer mismatches
    }
    const Aln& A = move ? written : s.a;
    Placed p;
    p.ctg = A.txt >> 1;
    p.main = s.main;
    const bool rt = A.txt & 1;
    const i64 L = al.text_len(A.txt);
    p.pos = rt ? L - A.o1 : A.o0;
    p.end = rt ? L - A.o0 : A.o1;
    p.rev = rt != Q.flip;
    p.mapq = to_mapq(s.odds);
    p.wrong = s.err;
    p.trust = s.trust;
    p.claim = {Query::contig(size_t(Q.n)) ? Claim::CONTIG : float(std::log(std::max(s.trust.away(), 1e-5))), u8(to_mapq(s.trust.here()))};
    p.nm = A.nm;
    p.as = al.path_score(A);
    p.xs = i64(std::lround(s.second));
    const i32 l = rt ? Q.n - A.q1 : A.q0, r = rt ? A.q0 : Q.n - A.q1;
    const u64 T = g.ctg[p.ctg].off;
    const char clip = s.main ? 'S' : 'H';  // the bases of a read are written once
    push(p.cigar, clip, l);
    i64 o = p.pos, run = 0;
    i32 q = l;
    const auto base = [&](i64 x) { return g.in_segment(T + u64(x)) ? "ACGT"[g.base(T + u64(x))] : 'N'; };
    for (size_t k = 0; k < A.ops.size(); ++k) {
        const auto [c, n] = A.ops[rt ? A.ops.size() - 1 - k : k];
        if (c == 'M') {
            u32 from = 0;
            for (u32 b = 0; b < n; b += 32) {  // words of the read in reference direction against the forward strand
                const i32 w = i32(std::min<u32>(32, n - b));
                const u64 x = get32(rt ? Q.r() : Q.f(), q + i64(b)), y = g.fwd32(i64(T) + o + b);
                u64 d = mism_bits(x ^ y) & low_bases(w);
                if (Q.has_n || !al.inside(T + u64(o) + b, T + u64(o) + b + u64(w)))
                    for (i32 i = 0; i < w; ++i)
                        if (Q.code[size_t(rt ? Q.n - 1 - (q + i32(b) + i) : q + i32(b) + i)] > 3 ||
                            !g.in_segment(T + u64(o) + b + u64(i)))
                            d |= 1ULL << (2 * i);
                for (; d; d &= d - 1) {
                    const u32 at = b + u32(std::countr_zero(d) >> 1);
                    push(p.cigar, '=', at - from);
                    push(p.cigar, 'X', 1);
                    num(p.md, run + (at - from));
                    p.md += base(o + at);
                    p.same += at - from;
                    run = 0;
                    from = at + 1;
                }
            }
            push(p.cigar, '=', n - from);
            p.same += n - from;
            run += n - from;
            q += i32(n);
            o += n;
            continue;
        }
        push(p.cigar, c, n);
        if (c == 'I') {
            q += i32(n);
            continue;
        }
        num(p.md, run);
        run = 0;
        p.md += '^';
        for (u32 i = 0; i < n; ++i) p.md += base(o + i);
        o += n;
    }
    num(p.md, run);
    push(p.cigar, clip, r);
    return p;
}

struct Row {  // everything of a record
    const Rec* r;
    int flag;
    const Placed* p;     // nullptr: not placed
    const Placed* mate;  // nullptr: none, or not placed
    const std::vector<Placed>* all;
};
inline i64 span(const Row& w) {  // signed length of the fragment
    if (!w.p || !w.mate || w.p->ctg != w.mate->ctg) return 0;
    const Placed &x = *w.p, &m = *w.mate;
    const i64 left = std::min(x.pos, m.pos), n = std::max(x.end, m.end) - left;
    return x.pos != m.pos ? (x.pos < m.pos ? n : -n) : x.rev != m.rev ? (x.rev ? -n : n) : w.flag & 64 ? n : -n;
}

class Writer {
    const Genome& g_;
    std::string group_;  // read group given on the command line
    std::string sa_, tmp_;

    void others(const std::vector<Placed>& all, const Placed* self) {
        sa_.clear();
        for (int turn = 0; turn < 2; ++turn)
            for (const Placed& y : all)
                if (&y != self && y.main == !turn) {
                    sa_ += g_.ctg[y.ctg].name;
                    sa_ += ',';
                    num(sa_, y.pos + 1);
                    sa_ += y.rev ? ",-," : ",+,";
                    put_cigar(sa_, y.cigar);
                    sa_ += ',';
                    num(sa_, y.mapq);
                    sa_ += ',';
                    num(sa_, y.nm);
                    sa_ += ';';
                }
    }
    // Tags of the input that stay true. What an earlier aligner said is dropped, and what counts bases of the whole read
    // goes with the record that holds the whole read.
    template <class F>
    void kept(const Rec& r, bool whole, F&& f) const {
        bam::tags(r.keep, [&](std::string_view t) {
            const std::string_view k = t.substr(0, 2);
            if (k == "RG") {
                if (group_.empty()) f(t);
                return;
            }
            static constexpr std::string_view OLD[] = {"NM", "MD", "AS", "XS", "SA", "MC", "MQ", "CG", "zp"};
            if (whole && std::find(std::begin(OLD), std::end(OLD), k) == std::end(OLD)) f(t);
        });
    }
    struct Part {
        size_t from = 0, n = 0;
        bool rev = false;
    };  // bases of a record: read [from, from + n) as sequenced, or their reverse complement
    static Part part(const Row& w) {
        Part x{0, w.r->seq.size(), w.p && w.p->rev};
        if (w.p && !w.p->main) {
            const auto& c = w.p->cigar;
            const size_t a = c.front().c == 'H' ? c.front().n : 0, b = c.size() > 1 && c.back().c == 'H' ? c.back().n : 0;
            x.from = x.rev ? b : a;
            x.n -= a + b;
        }
        return x;
    }

public:
    Writer(const Genome& g, std::string group) : g_(g), group_(std::move(group)) {}
    void slim() { give_back(sa_, tmp_); }

    static u32 code(char c) {
        switch (c) {
            case 'M': return 0;
            case 'I': return 1;
            case 'D': return 2;
            case 'N': return 3;
            case 'S': return 4;
            case 'H': return 5;
            case '=': return 7;
            default: return 8;
        }
    }
    static u32 op(size_t n, const Rec& r) {  // a length in a CIGAR of BAM has 28 bits
        if (n >> 28) die("the alignment of " + std::string(r.name) + " has a part of " + std::to_string(n) + " bases, which BAM cannot hold: write SAM or PAF");
        return u32(n);
    }
    // Bin of an interval in a hierarchy of windows of 2^14, 2^17, ... bases.
    static u32 bin(i64 beg, i64 end, int depth = 5) {
        --end;
        int s = 14;
        u32 t = u32(((1ULL << (3 * depth)) - 1) / 7);
        for (int l = depth; l > 0; --l, s += 3, t -= 1u << (3 * l))
            if (beg >> s == end >> s) return t + u32(beg >> s);
        return 0;
    }

    void bam(Bytes& o, const Row& w) {
        const Rec& r = *w.r;
        const Placed* const at = w.p ? w.p : w.mate;  // a read without a place is filed with its mate
        const Placed* const nx = w.mate ? w.mate : (w.flag & 1) ? w.p : nullptr;
        const size_t start = o.n, name = std::min<size_t>(r.name.size(), 254);
        const Part x = part(w);
        const size_t ops = w.p ? w.p->cigar.size() : 0;
        const bool many = ops > 65535;  // the CIGAR goes into a tag
        o.room(256 + name + 4 * ops + 2 * x.n);
        o.pod(u32(0));
        o.pod(i32(at ? i32(at->ctg) : -1));
        o.pod(i32(at ? at->pos : -1));
        o.pod(u8((name ? name : 1) + 1));
        o.pod(u8(w.p ? w.p->mapq : 0));
        o.pod(u16(at ? bin(at->pos, std::max(at->pos + 1, w.p ? w.p->end : 0)) : 4680));
        o.pod(u16(many ? 2 : ops));
        o.pod(u16(w.flag));
        o.pod(u32(x.n));
        o.pod(i32(nx ? i32(nx->ctg) : -1));
        o.pod(i32(nx ? nx->pos : -1));
        o.pod(i32(std::clamp<i64>(span(w), INT32_MIN, INT32_MAX)));
        o.put(name ? r.name.data() : "*", name ? name : 1);
        o.pod('\0');
        if (many) {
            o.pod(op(x.n, r) << 4 | 4);
            o.pod(op(size_t(w.p->end - w.p->pos), r) << 4 | 3);
        } else if (w.p)
            for (const auto& e : w.p->cigar) o.pod(op(e.n, r) << 4 | code(e.c));
        pack(r.seq.data() + x.from, x.n, x.rev, reinterpret_cast<u8*>(o.room((x.n + 1) / 2)));
        o.n += (x.n + 1) / 2;
        u8* const q = reinterpret_cast<u8*>(o.room(x.n));
        if (r.qual.empty()) std::memset(q, 255, x.n);
        else {
            const char* const s = r.qual.data() + x.from;
            if (x.rev)
                for (size_t i = 0; i < x.n; ++i) q[i] = u8(s[x.n - 1 - i] - 33);
            else
                for (size_t i = 0; i < x.n; ++i) q[i] = u8(s[i] - 33);
        }
        o.n += x.n;
        const auto whole = [&](const char* k, i64 v) {
            o.put(k, 2);
            o.pod('i');
            o.pod(i32(std::clamp<i64>(v, INT32_MIN, INT32_MAX)));
        };
        const auto text = [&](const char* k, std::string_view v) {
            o.put(k, 2);
            o.pod('Z');
            o.put(v.data(), v.size());
            o.pod('\0');
        };
        if (w.p) {
            whole("NM", w.p->nm);
            text("MD", w.p->md);
            whole("AS", w.p->as);
            whole("XS", w.p->xs);
            o.put("zpf", 3);
            o.pod(float(w.p->wrong));
#ifdef STADIA_TUNE
            o.put("zof", 3);
            o.pod(w.p->claim.odds);
            o.put("zbi", 3);
            o.pod(i32(w.p->claim.mapq));
            o.put("zGf", 3);
            o.pod(float(w.p->trust.gone));
#endif
        }
        if (w.mate) {
            tmp_.clear();
            put_cigar(tmp_, w.mate->cigar);
            text("MC", tmp_);
            whole("MQ", w.mate->mapq);
        }
        if (w.p && w.all->size() > 1) {
            others(*w.all, w.p);
            text("SA", sa_);
        }
        if (!group_.empty()) text("RG", group_);
        kept(r, !w.p || w.p->main, [&](std::string_view t) { o.put(t.data(), t.size()); });
        if (many) {
            o.put("CGBI", 4);
            o.pod(u32(ops));
            for (const auto& e : w.p->cigar) o.pod(op(e.n, r) << 4 | code(e.c));
        }
        const size_t size = o.n - start - 4;
        if (size >> 31) die("record too long for BAM: " + std::string(r.name));
        const u32 z = u32(size);
        std::memcpy(o.data() + start, &z, 4);
    }

    void sam(Bytes& out, const Row& w) {
        std::string& o = tmp_;
        o.clear();
        const Rec& r = *w.r;
        const Placed* const at = w.p ? w.p : w.mate;
        const Placed* const nx = w.mate ? w.mate : (w.flag & 1) ? w.p : nullptr;
        if (r.name.empty()) o += '*';
        else o += r.name;
        o += '\t';
        num(o, w.flag);
        o += '\t';
        if (at) {
            o += g_.ctg[at->ctg].name;
            o += '\t';
            num(o, at->pos + 1);
        } else o += "*\t0";
        o += '\t';
        num(o, w.p ? w.p->mapq : 0);
        o += '\t';
        if (w.p) put_cigar(o, w.p->cigar);
        else o += '*';
        o += '\t';
        if (nx) {
            if (nx->ctg == at->ctg) o += '=';
            else o += g_.ctg[nx->ctg].name;
            o += '\t';
            num(o, nx->pos + 1);
        } else o += "*\t0";
        o += '\t';
        num(o, span(w));
        o += '\t';
        const Part x = part(w);
        const size_t a = o.size();
        if (!x.n) o += '*';
        else if (x.rev) {
            o.resize(a + x.n);
            for (size_t i = 0; i < x.n; ++i) o[a + i] = bam::comp(r.seq[x.from + x.n - 1 - i]);
        } else o += r.seq.substr(x.from, x.n);
        o += '\t';
        if (r.qual.empty() || !x.n) o += '*';
        else {
            const size_t b = o.size();
            o += r.qual.substr(x.from, x.n);
            if (x.rev) std::reverse(o.begin() + i64(b), o.end());
        }
        if (w.p) {
            o += "\tNM:i:";
            num(o, w.p->nm);
            o += "\tMD:Z:";
            o += w.p->md;
            o += "\tAS:i:";
            num(o, w.p->as);
            o += "\tXS:i:";
            num(o, w.p->xs);
            char b[128];
            std::snprintf(b, sizeof b, "\tzp:f:%.2g", w.p->wrong);
            o += b;
#ifdef STADIA_TUNE
            const Trust& u = w.p->trust;
            std::snprintf(b, sizeof b, "\tzk:f:%.2g\tzm:f:%.2g\tzr:f:%.2g\tzg:f:%.3g", u.kin, u.gone, u.elsewhere, 0.8 * u.gap);
            o += b;
            if (u.pair.t < 1e9 || u.pair.own > 0) {
                std::snprintf(b, sizeof b, "\tzn:Z:%.1f,%.3f,%.1f,%.3f,%.1f", u.pair.own, u.pair.kb0, u.pair.more, u.pair.kb, u.pair.less);
                o += b;
            }
#endif
        }
        if (w.mate) {
            o += "\tMC:Z:";
            put_cigar(o, w.mate->cigar);
            o += "\tMQ:i:";
            num(o, w.mate->mapq);
        }
        if (w.p && w.all->size() > 1) {
            others(*w.all, w.p);
            o += "\tSA:Z:";
            o += sa_;
        }
        if (!group_.empty()) {
            o += "\tRG:Z:";
            o += group_;
        }
        kept(r, !w.p || w.p->main, [&](std::string_view t) { tag(o, t); });
        o += '\n';
        out.put(o.data(), o.size());
    }

    void paf(Bytes& out, const Row& w) {
        if (!w.p) return;
        const Placed& p = *w.p;
        std::string& o = tmp_;
        o.clear();
        const auto clipped = [](const Op& e) { return e.c == 'S' || e.c == 'H'; };
        const auto& c = p.cigar;
        const i64 n = i64(w.r->seq.size()), a = clipped(c.front()) ? c.front().n : 0,
                  b = c.size() > 1 && clipped(c.back()) ? c.back().n : 0;
        i64 columns = 0;
        for (const auto& e : c)
            if (!clipped(e)) columns += e.n;
        o += w.r->name;
        for (i64 v : {n, p.rev ? b : a, n - (p.rev ? a : b)}) {
            o += '\t';
            num(o, v);
        }
        o += p.rev ? "\t-\t" : "\t+\t";
        o += g_.ctg[p.ctg].name;
        for (i64 v : {i64(g_.ctg[p.ctg].len), p.pos, p.end, p.same, columns, i64(p.mapq)}) {
            o += '\t';
            num(o, v);
        }
        o += "\ttp:A:P\tNM:i:";  // the parts of a read share no base: none is an alternative to another
        num(o, p.nm);
        o += "\tAS:i:";
        num(o, p.as);
        o += "\tcg:Z:";
        for (const auto& e : c)
            if (!clipped(e)) {
                num(o, e.n);
                o += e.c;
            }
        o += '\n';
        out.put(o.data(), o.size());
    }

    std::string header(const std::string& groups, const std::string& command, const char* version, bool sorted) const {
        std::string o = sorted ? "@HD\tVN:1.6\tSO:coordinate\n" : "@HD\tVN:1.6\tSO:unsorted\tGO:query\n";
        for (const auto& c : g_.ctg) {
            o += "@SQ\tSN:" + c.name + "\tLN:";
            num(o, i64(c.len));
            o += '\n';
        }
        return o + groups + "@PG\tID:stadia\tPN:stadia\tVN:" + version + "\tCL:" + command + "\n";
    }

private:
    // Letters to 4-bit codes, two to a byte.
    static void pack(const char* s, size_t n, bool rev, u8* out) {
        static constexpr auto T = [] {
            std::array<u8, 256> t{};
            t.fill(15);
            const char l[] = "=ACMGRSVTWYHKDBN";
            for (int i = 0; i < 16; ++i) {
                t[u8(l[i])] = u8(i);
                if (i) t[u8(l[i] + 32)] = u8(i);
            }
            t['U'] = t['u'] = 8;
            return t;
        }();
        static constexpr auto C = [] {  // the complement turns the four bits around
            std::array<u8, 256> t{};
            for (size_t i = 0; i < 256; ++i) {
                const u8 x = T[i];
                t[i] = u8((x & 1) << 3 | (x & 2) << 1 | (x & 4) >> 1 | (x & 8) >> 3);
            }
            return t;
        }();
        size_t i = 0;
        if (rev) {
            for (; i + 2 <= n; i += 2) out[i / 2] = u8(C[u8(s[n - 1 - i])] << 4 | C[u8(s[n - 2 - i])]);
            if (i < n) out[i / 2] = u8(C[u8(s[0])] << 4);
        } else {
            for (; i + 2 <= n; i += 2) out[i / 2] = u8(T[u8(s[i])] << 4 | T[u8(s[i + 1])]);
            if (i < n) out[i / 2] = u8(T[u8(s[i])] << 4);
        }
    }
    static void value(std::string& o, char type, const char* p) {
        using bgzf::get;
        switch (type) {
            case 'A': o += *p; return;
            case 'c': return num(o, get<i8>(p));
            case 'C': return num(o, get<u8>(p));
            case 's': return num(o, get<i16>(p));
            case 'S': return num(o, get<u16>(p));
            case 'i': return num(o, get<i32>(p));
            case 'I': return num(o, get<u32>(p));
            default: {
                char b[32];
                std::snprintf(b, sizeof b, "%g", double(get<float>(p)));
                o += b;
            }
        }
    }
    static void tag(std::string& o, std::string_view t) {  // a stored tag as text
        const char type = t[2];
        o += '\t';
        o += t.substr(0, 2);
        o += ':';
        if (type == 'Z' || type == 'H') {
            o += type;
            o += ':';
            o += t.substr(3, t.size() - 4);
        } else if (type == 'B') {
            const size_t k = bam::width(t[3]);
            o += "B:";
            o += t[3];
            for (size_t i = 8; i < t.size(); i += k) {
                o += ',';
                value(o, t[3], t.data() + i);
            }
        } else {
            o += type == 'A' ? 'A' : type == 'f' ? 'f' : 'i';
            o += ':';
            value(o, type, t.data() + 3);
        }
    }
};
}  // namespace stadia
