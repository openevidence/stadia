// Reference: 2-bit bases addressed in a doubled text. Coordinate t in [0,G) is the forward strand; t in [G,2G) reads
// the reverse complement, so that "the reference in the direction of the read" is always an ascending text. Exact
// matching never crosses an N or a contig end (segments).
#pragma once
#include "common.hpp"
#include "input.hpp"
namespace stadia {
struct Contig {
    std::string name;
    u64 off = 0, len = 0;
    u32 rank = 0;
    bool flip = false;
};  // flip: the reverse complement is the smaller of the two strands
struct Stretch {
    u64 beg, end;
    u32 ctg, pad = 0;
};  // N-free stretch, global forward coordinates
struct Place {
    u32 seg;
    u32 ctg;
    bool rev;
    u64 beg, end, cbeg, cend;
};  // text interval [beg,end) of the segment and [cbeg,cend) of the contig

struct Genome {
    static constexpr i64 PAD = 64;
    static constexpr int BLK = 14;
    std::vector<Contig> ctg;
    std::vector<Stretch> seg;
    Table<u64> pac;
    std::vector<u32> blk;  // first segment that ends after the start of each 2^BLK block
    // For each block: 1 + its contig if the block and MARGIN bases on both sides lie in one segment, otherwise 0. Most short reads
    // lie in such a block; nothing has to be looked up then about where the segment ends.
    static constexpr u64 MARGIN = 512;
    std::vector<u32> inner;
    u64 G = 0;
    u64 known = 0;  // bases that are not N

    u64 fwd32(i64 g) const { return get32(pac.data(), g + PAD); }
    u64 text32(i64 t) const { return t < i64(G) ? fwd32(t) : rc32(fwd32(2 * i64(G) - t - 32)); }
    int base(u64 t) const { return int((t < G ? fwd32(i64(t)) : ~fwd32(i64(2 * G - 1 - t))) & 3); }

    size_t words() const { return size_t((G + 2 * PAD) / 32 + 4); }  // of the packed bases
    void set(u64 g, u64 b) {
        const u64 p = g + PAD;
        pac[p >> 5] |= b << (2 * (p & 31));
    }

    // The stretch that holds position t of the text; if that is an N, the next one of the genome, or an empty one behind all.
    Place locate(u64 t) const {
        const bool rev = t >= G;
        const u64 g = rev ? 2 * G - 1 - t : t;
        u32 s = blk[g >> BLK];
        while (s < seg.size() && seg[s].end <= g) ++s;
        if (s == seg.size()) return {s, u32(ctg.size()), rev, G, G, G, G};  // nothing but N from here to the end of the genome
        const auto& S = seg[s];
        const auto& C = ctg[S.ctg];
        if (!rev) return {s, S.ctg, false, S.beg, S.end, C.off, C.off + C.len};
        return {s, S.ctg, true, 2 * G - S.end, 2 * G - S.beg, 2 * G - C.off - C.len, 2 * G - C.off};
    }
    u32 inside(u64 t) const { return inner[(t < G ? t : 2 * G - 1 - t) >> BLK]; }
    // The same for a read of up to MARGIN bases around t; beg and end may be given as MARGIN bases away only.
    Place around(u64 t) const {
        const u32 c = inside(t);
        if (!c) return locate(t);
        const auto& C = ctg[c - 1];
        const bool rev = t >= G;
        const u64 beg = rev ? 2 * G - C.off - C.len : C.off;
        return {0, c - 1, rev, t - MARGIN, t + MARGIN, beg, beg + C.len};
    }
    bool in_segment(u64 t) const {
        const u64 g = t >= G ? 2 * G - 1 - t : t;
        u32 s = blk[g >> BLK];
        while (s < seg.size() && seg[s].end <= g) ++s;
        return s < seg.size() && seg[s].beg <= g;
    }
    // N mask (01 per N base) of 32 bases of a text window; the window may leave the contig, those bases count as N as
    // well
    u64 nmask32(i64 t, u64 cbeg, u64 cend) const {
        u64 m = 0;
        for (int i = 0; i < 32; ++i) {
            const i64 x = t + i;
            if (x < i64(cbeg) || x >= i64(cend) || !in_segment(u64(x))) m |= 1ULL << (2 * i);
        }
        return m;
    }

    // Reads FASTA. A plain file is read and packed by all threads.
    void load(const std::string& path, Team& team) {
        Stream in(path);
        const auto& code = code_table();
        std::vector<bgzf::Codec> codec(size_t(team.size()));
        struct Part {  // lines of one piece, cut at line ends
            Stream::Piece piece;
            std::string_view text;
            struct Head {
                std::string name;
                u64 at;
            };  // contigs that start here, after `at` bases of the piece
            std::vector<Head> head;
            u64 bases = 0, off = 0;
            std::vector<Stretch> seg;
        };
        std::string rest;  // the start of a name that goes on in the next piece
        std::vector<std::unique_ptr<std::string>> lines;
        u64 room = 0;
        for (bool more = true; more;) {
            const size_t many = size_t(team.size()) * 4;
            std::vector<Part> part;
            std::vector<u64> no;
            while (no.size() < many && in.open(many)) {
                no.push_back(in.claim());
                if (in.sequential()) break;
            }
            part.resize(no.size());
            team.each(no.size(), [&](size_t i, int t) { part[i].piece = in.fetch(no[i], codec[size_t(t)]); });
            for (auto& p : part) {
                more = !p.piece.last;
                Stream::Piece q = p.piece;
                in.deliver(std::move(q));
                in.take();
            }
            if (part.empty()) break;
            lines.clear();
            std::vector<Part> all;
            for (auto& p : part) {  // a line of bases may go on in the next piece; the name of a contig is put together
                std::string_view s(p.piece.buf->data() + p.piece.beg, p.piece.buf->n - p.piece.beg);
                if (!rest.empty()) {
                    const size_t k = std::min(s.find('\n'), s.size() - 1) + 1;
                    rest += s.substr(0, k);
                    s.remove_prefix(k);
                    if (rest.back() != '\n' && !p.piece.last) continue;
                    lines.push_back(std::make_unique<std::string>(std::move(rest)));
                    rest.clear();
                    Part a;
                    a.text = *lines.back();
                    all.push_back(std::move(a));
                }
                const size_t z = s.rfind('\n') + 1;  // npos + 1 == 0
                if (!p.piece.last && z < s.size() && s[z] == '>') {
                    rest = s.substr(z);
                    s = s.substr(0, z);
                }
                p.text = s;
                all.push_back(std::move(p));
            }
            const auto scan = [&](const Part& p, auto&& head, auto&& row) {
                std::string_view s = p.text;
                while (!s.empty()) {
                    const size_t n = std::min(s.find('\n'), s.size() - 1) + 1;
                    std::string_view l = s.substr(0, n);
                    s.remove_prefix(n);
                    while (!l.empty() && u8(l.back()) <= ' ') l.remove_suffix(1);
                    if (l.empty()) continue;
                    if (l[0] == '>') {
                        head(l.substr(1, std::min(l.find_first_of(" \t"), l.size()) - 1));
                        continue;
                    }
                    if (l.find_first_of(" \t") != l.npos) {  // spaces between bases mean nothing
                        thread_local std::string dense;
                        dense = l;
                        std::erase_if(dense, [](char c) { return c == ' ' || c == '\t'; });
                        l = dense;
                    }
                    row(l);
                }
            };
            team.each(all.size(), [&](size_t i, int) {
                Part& p = all[i];
                scan(p, [&](std::string_view n) { p.head.push_back({std::string(n), p.bases}); },
                     [&](std::string_view l) { p.bases += l.size(); });
            });
            for (Part& p : all) {
                if (p.bases && ctg.empty() && (p.head.empty() || p.head[0].at)) die("not FASTA: " + path);
                p.off = G;
                u64 at = 0;
                for (const auto& h : p.head) {
                    if (!ctg.empty()) ctg.back().len += h.at - at;
                    ctg.push_back({h.name, G + h.at, 0});
                    at = h.at;
                }
                if (!ctg.empty()) ctg.back().len += p.bases - at;
                G += p.bases;
            }
            if (G > room) {  // the size of a compressed file is not known before its end
                room = std::max(in.sequential() ? 2 * G : G, in.bytes());
                Table<u64> t;
                t.create((room + 2 * PAD) / 32 + 4);
                if (pac.size()) std::memcpy(t.data(), pac.data(), 8 * pac.size());
                pac.swap(t);
            }
            team.each(all.size(), [&](size_t i, int) {
                Part& p = all[i];
                u64 g = p.off;
                bool open = false;
                scan(p, [&](std::string_view) { open = false; },
                     [&](std::string_view l) {
                         u64 w = 0, at = (g + PAD) >> 5;
                         const auto flush = [&] {
                             if (w) std::atomic_ref<u64>(pac[at]).fetch_or(w, std::memory_order_relaxed);
                             w = 0;
                         };
                         for (const char c : l) {
                             const u8 b = code[u8(c)];
                             if (const u64 k = (g + PAD) >> 5; k != at) {
                                 flush();
                                 at = k;
                             }
                             if (b < 4) {
                                 w |= u64(b) << (2 * ((g + PAD) & 31));
                                 if (!open) p.seg.push_back({g, g, 0});
                                 open = true;
                                 p.seg.back().end = g + 1;
                             } else open = false;
                             ++g;
                         }
                         flush();
                     });
            });
            for (Part& p : all) seg.insert(seg.end(), p.seg.begin(), p.seg.end());
        }
        std::erase_if(ctg, [](const Contig& c) { return !c.len; });
        if (ctg.empty()) die("no sequence in reference " + path);
        size_t n = 0, c = 0;  // stretches that were cut at the borders of the pieces
        for (Stretch s : seg) {
            while (s.beg >= ctg[c].off + ctg[c].len) ++c;
            s.ctg = u32(c);
            if (n && seg[n - 1].end == s.beg && seg[n - 1].ctg == s.ctg) seg[n - 1].end = s.end;
            else seg[n++] = s;
        }
        seg.resize(n);
        finish();
    }
    void finish() {
        known = 0;
        for (const Stretch& s : seg) known += s.end - s.beg;
        std::vector<u32> ord(ctg.size());
        std::iota(ord.begin(), ord.end(), 0u);
        std::sort(ord.begin(), ord.end(),
                  [&](u32 a, u32 b) { return ctg[a].name != ctg[b].name ? ctg[a].name < ctg[b].name : a < b; });
        for (u32 i = 0; i < ord.size(); ++i) ctg[ord[i]].rank = i;
        blk.assign((G >> BLK) + 2, 0);
        u32 s = 0;
        for (u64 b = 0; b < blk.size(); ++b) {
            while (s < seg.size() && seg[s].end <= (b << BLK)) ++s;
            blk[b] = s;
        }
        inner.assign(blk.size(), 0);
        for (u64 b = 0; b < blk.size(); ++b)
            if (const Stretch* x = blk[b] < seg.size() ? &seg[blk[b]] : nullptr; x && x->beg + MARGIN <= b << BLK && ((b + 1) << BLK) + MARGIN <= x->end) inner[b] = x->ctg + 1;
        for (auto& c : ctg)
            for (u64 i = 0; i < c.len;) {  // N counts as larger than T on both strands
                const u64 a = c.off + i, z = c.off + c.len - 1 - i;
                const bool in = in_segment(a), out = in_segment(z);
                if (!in && !out) {  // both are N: on to where the first of them ends
                    i += std::min(gap(a, c.off + c.len, true), gap(z, c.off, false));
                    continue;
                }
                const int x = in ? base(a) : 4, y = out ? 3 - base(z) : 4;
                if (x != y) {
                    c.flip = y < x;
                    break;
                }
                ++i;
            }
        for (u64 i = 0; i < std::min(u64(PAD), G); ++i) {  // words that begin on the one strand go on with the other
            const u64 p = G + i + PAD;
            pac[p >> 5] = (pac[p >> 5] & ~(3ULL << (2 * (p & 31)))) | u64(3 - base(G - 1 - i)) << (2 * (p & 31));
        }
    }

private:
    u64 gap(u64 g, u64 edge, bool right) const {  // from an N to the next base on one side, or to the edge of the contig
        u32 s = blk[g >> BLK];
        while (s < seg.size() && seg[s].end <= g) ++s;
        if (right) return (s < seg.size() ? std::min(edge, seg[s].beg) : edge) - g;
        return g + 1 - (s ? std::max(edge, seg[s - 1].end) : edge);
    }
};
}  // namespace stadia
