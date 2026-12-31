// A reference with everything that is known about it beforehand, and its file.
#pragma once
#include "context.hpp"
#include "index.hpp"
#include "tandem.hpp"
namespace stadia {

struct Reference {
    Genome g;
    Index ix;
    Tandem td;
    Context cx;

    void build(const std::string& fasta, Team& team) {
        g.load(fasta, team);
        ix.build(g, team);
        td.build(g, team);
        cx.build(g, team);
    }

    static constexpr char MAGIC[8] = {'S', 'T', 'A', 'D', 'I', 'A', '\2', '\n'};
    // The first bytes of a file say whether it is an index and one of this version.
    static bool is_index(const std::string& path) {
        char b[8] = {};
        const int fd = ::open(path.c_str(), O_RDONLY | O_CLOEXEC);
        if (fd < 0) return false;
        struct stat st {};
        const bool ok = !::fstat(fd, &st) && S_ISREG(st.st_mode) && ::pread(fd, b, 8, 0) == 8 && !std::memcmp(b, MAGIC, 8);
        ::close(fd);
        return ok;
    }

    void save(const std::string& path, Team& team) {
        const std::string tmp = path + ".tmp." + std::to_string(::getpid());
        Temporary::add(tmp);
        const int fd = ::open(tmp.c_str(), O_RDWR | O_CREAT | O_TRUNC | O_CLOEXEC, 0666);
        if (fd < 0) die("cannot write " + path);
        Bytes h;
        h.pod(Sizes{g.G, g.ctg.size(), g.seg.size(), g.words(), ix.off.size(), ix.sup.size(), ix.ent.size(), td.iv.size(), cx.info.size(), ix.k, ix.s, ix.p, ix.tb, ix.kb, cx.k});
        for (const auto& c : g.ctg) {
            h.pod(u32(c.name.size()));
            h.put(c.name.data(), c.name.size());
            h.pod(c.len);
        }
        const u64 n = h.n;
        Bytes front;
        front.put(MAGIC, 8);
        front.pod(n);
        front.pod(bgzf::Codec::crc(h.data(), h.n));
        front.put(h.data(), h.n);
        std::vector<Span> v;
        const u64 size = spans(v, front.n);
        v.push_back({front.data(), front.n, 0});
        if (::ftruncate(fd, off_t(size))) die("cannot write " + path);
        move(fd, v, team, true, path);
        if (::close(fd) || ::rename(tmp.c_str(), path.c_str())) die("cannot write " + path);
        Temporary::keep(tmp);
    }
    void load(const std::string& path, Team& team) {
        const int fd = ::open(path.c_str(), O_RDONLY | O_CLOEXEC);
        struct stat st {};
        if (fd < 0 || ::fstat(fd, &st)) die("cannot open " + path);
        const auto damaged = [&] { die("the index " + path + " is damaged: build it again with 'stadia index'"); };
        std::vector<char> f(20);
        const auto pull = [&](char* to, size_t n, u64 at) {
            if (at + n > u64(st.st_size) || ::pread(fd, to, n, off_t(at)) != ssize_t(n)) damaged();
        };
        pull(f.data(), 20, 0);
        if (std::memcmp(f.data(), MAGIC, 8)) damaged();
        const u64 n = bgzf::get<u64>(f.data() + 8);
        const u32 sum = bgzf::get<u32>(f.data() + 16);
        if (n > u64(st.st_size) || n < sizeof(Sizes)) damaged();
        f.resize(n);
        pull(f.data(), n, 20);
        if (bgzf::Codec::crc(f.data(), n) != sum) damaged();
        const Sizes z = bgzf::get<Sizes>(f.data());
        g.G = z.G;
        g.ctg.resize(z.ctg);
        size_t i = sizeof z;
        u64 off = 0;
        for (auto& c : g.ctg) {
            const u64 k = i + 12 <= n ? bgzf::get<u32>(f.data() + i) : n;
            if (i + 12 + k > n) damaged();
            c.name.assign(f.data() + i + 4, k);
            c.len = bgzf::get<u64>(f.data() + i + 4 + k);
            c.off = off;
            off += c.len;
            i += 12 + k;
        }
        g.seg.resize(z.seg);
        if (z.pac != g.words()) damaged();
        g.pac.create(z.pac);
        ix.off.create(z.off);
        ix.sup.resize(z.sup);
        ix.ent.create(z.ent);
        td.iv.resize(z.iv);
        cx.info.create(z.info);
        ix.k = z.k;
        ix.s = z.s;
        ix.p = z.p;
        ix.tb = z.tb;
        ix.kb = z.kb;
        cx.k = z.ck;
        std::vector<Span> v;
        if (spans(v, 20 + n) != u64(st.st_size)) damaged();
        move(fd, v, team, false, path);
        ::close(fd);
        g.finish();
    }

private:
    struct Sizes {
        u64 G, ctg, seg, pac, off, sup, ent, iv, info;
        i32 k, s, p, tb, kb, ck;
    };
    struct Span {
        void* p;
        size_t n;
        u64 at;
    };
    u64 spans(std::vector<Span>& v, u64 at) {  // where the tables lie in the file; returns its size
        const auto put = [&](void* p, size_t n) {
            at = (at + 4095) & ~u64(4095);
            v.push_back({p, n, at});
            at += n;
        };
        put(g.seg.data(), g.seg.size() * sizeof(Stretch));
        put(g.pac.data(), g.words() * 8);
        put(ix.off.data(), ix.off.size() * 4);
        put(ix.sup.data(), ix.sup.size() * 8);
        put(ix.ent.data(), ix.ent.size() * 8);
        put(td.iv.data(), td.iv.size() * sizeof(Tandem::Iv));
        put(cx.info.data(), cx.info.size());
        return at;
    }
    static void move(int fd, const std::vector<Span>& v, Team& team, bool out, const std::string& path) {
        constexpr size_t STEP = 16 << 20;
        std::vector<Span> part;
        for (const Span& s : v)
            for (size_t i = 0; i < s.n; i += STEP) part.push_back({static_cast<char*>(s.p) + i, std::min(STEP, s.n - i), s.at + i});
        team.each(part.size(), [&](size_t k, int) {
            Span s = part[k];
            while (s.n) {
                const ssize_t r = out ? ::pwrite(fd, s.p, s.n, off_t(s.at)) : ::pread(fd, s.p, s.n, off_t(s.at));
                if (r < 0 && errno == EINTR) continue;
                if (r <= 0) die((out ? "cannot write " : "cannot read ") + path);
                s.p = static_cast<char*>(s.p) + r;
                s.n -= size_t(r);
                s.at += u64(r);
            }
        });
    }
};
}  // namespace stadia
