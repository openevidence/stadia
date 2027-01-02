// From files of reads to a file of alignments. Every thread takes whatever is to be done next: fetch and unpack a piece
// of the input, cut it into records, or align a block of reads. Nobody waits for the slowest read.
#pragma once
#ifdef __linux__
#include <malloc.h>
#endif
#include "pair.hpp"
#include "reference.hpp"
#include "sort.hpp"
#include "version.hpp"
#include <chrono>
namespace stadia {

inline double seconds() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

struct Job {
    std::string reads, mates, out = "-", group, command;  // group: @RG line
    double memory = 0;                                    // GB for sorting; 0: by the number of threads
};

class Pipeline {
    static constexpr u64 LOAD = 200000;           // bases of a block
    static constexpr u64 SAMPLE = 64 << 20;       // the sample is taken from the first blocks that weigh as much; which these are depends on the reads alone
    enum Form { SAM, PAF, BAM };

    const Reference& ref_;
    Team& team_;
    const Job& job_;
    Form form_ = SAM;
    Stream a_;
    std::unique_ptr<Stream> b_;
    std::unique_ptr<Sorter> sorter_;
    FILE* text_ = nullptr;
    std::string groups_, group_;
    Library lib_;

    struct Worker {
        Pairer p;
        bgzf::Codec codec;
        std::string text[2];
        Bytes rec, out;
        std::unique_ptr<Writer> w;
        std::vector<Placed> placed[2];
        u64 reads = 0, bases = 0, blocks = 0;
        bool heavy = false;  // the block at hand holds a contig
        explicit Worker(const Reference& r) : p(r.g, r.ix, r.td, r.cx) {}
    };
    std::vector<std::unique_ptr<Worker>> worker_;

    // shared by all threads, under the lock
    std::mutex m_;
    std::condition_variable news_;
    std::deque<std::unique_ptr<Block>> ready_;
    bool parsing_ = false, over_ = false, sampling_ = false;
    int fetching_ = 0;
    bool enough_ = false;  // the blocks of the sample are there
    u64 weight_ = 0, sampled_ = 0;  // of the blocks so far, up to SAMPLE; how many blocks that takes
    Stream* missing_ = nullptr;  // the stream whose next piece the parser waits for, if it does
    std::map<u64, Bytes> late_;  // text of blocks that were finished before their turn
    u64 waiting_ = 0;            // bytes of it: whoever reads the output may be slower than all threads together
    u64 written_ = 0;
    bool writing_ = false;
    // used by the thread that parses
    std::unique_ptr<Block> cur_;
    u64 made_ = 0;
    int side_ = 0;

    static std::string_view mate_name(std::string_view s) {
        return s.size() > 2 && s[s.size() - 2] == '/' && (s.back() == '1' || s.back() == '2') ? s.substr(0, s.size() - 2) : s;
    }
    Rec open(const Item& i, std::string& text) const { return i.bam ? bam::unpack(i.bam, i.size, text) : i.r; }

    // ---------------------------------------------------------------- input
    bool join(Stream& s) {  // the next piece, if it is here
        Stream::Piece p;
        {
            const std::lock_guard<std::mutex> l(m_);
            if (!s.ready()) return false;
            p = s.take();
        }
        s.join(std::move(p));
        return true;
    }
    // Cuts what is there into blocks, `most` of them at a time: files can be unpacked faster than their reads are cut
    // apart, and this would otherwise not end before the file does. Returns the stream that has to deliver a piece before
    // it can go on, if any.
    Stream* parse(std::vector<std::unique_ptr<Block>>& out, size_t most, bool& over) {
        constexpr size_t ALL = ~size_t(0);
        const char* const differ = "the two files of read pairs differ in the number of reads";
        const auto push = [&] {
            cur_->no = made_++;
            if (weight_ < SAMPLE) {
                weight_ += cur_->load;
                sampled_ = made_;
            }
            out.push_back(std::move(cur_));
            side_ = 0;
        };
        while (out.size() < most) {
            if (!cur_) cur_ = std::make_unique<Block>();
            Block& c = *cur_;
            if (!side_) {
                if (a_.parse(c, 0, LOAD, ALL)) {
                    if (!join(a_)) return &a_;
                    continue;
                }
                if (b_) side_ = 1;
                else if (c.r[0].empty()) return over = true, nullptr;
                else push();
                continue;
            }
            const size_t n = c.r[0].size();
            if (b_->parse(c, 1, ~0ULL, std::max<size_t>(n, 1))) {
                if (!join(*b_)) return b_.get();
                continue;
            }
            if (c.r[1].size() != n) die(differ);
            if (!n) return over = true, nullptr;
            push();
        }
        return nullptr;
    }
    // Memory for records on their way out: BAM that is being sorted, or text whose turn has not come. In bytes.
    size_t room() const { return size_t((job_.memory > 0 ? job_.memory : 1.2 * std::max(1.0, team_.size() / 16.0)) * double(1 << 30)); }
    // One thread's share of the work. Ends when all is done, when the sample is complete, or when the sorter is full.
    void work(int t) {
        Worker& w = *worker_[size_t(t)];
        const size_t T = size_t(team_.size()), ahead = T / 2 + 2;
        std::unique_lock<std::mutex> l(m_);
        for (;;) {
            if (!sampling_ && sorter_ && sorter_->full()) break;
            Stream* s = nullptr;
            if (!over_ && !(sampling_ && enough_)) {
                if (a_.open(ahead)) s = &a_;
                if (b_ && b_->open(ahead) && (!s || b_->claimed() < a_.claimed())) s = b_.get();
            }
            const bool more = sampling_ ? !enough_ : ready_.size() <= T;  // blocks are wanted
            if (!parsing_ && !over_ && more && (!missing_ || missing_->ready())) {
                parsing_ = true;
                l.unlock();
                std::vector<std::unique_ptr<Block>> v;
                bool over = false;
                Stream* const next = parse(v, T, over);
                l.lock();
                for (auto& x : v) ready_.push_back(std::move(x));
                missing_ = next;
                over_ = over;
                enough_ = weight_ >= SAMPLE;
                parsing_ = false;
                news_.notify_all();
            } else if (s && more) {
                const u64 no = s->claim();
                ++fetching_;
                l.unlock();
                Stream::Piece p = s->fetch(no, w.codec);
                l.lock();
                --fetching_;
                s->deliver(std::move(p));
                news_.notify_all();
            } else if (!sampling_ && !ready_.empty() && waiting_ <= room()) {  // the block whose turn it is has been begun before all that wait
                std::unique_ptr<Block> b = std::move(ready_.front());
                ready_.pop_front();
                l.unlock();
                align(*b, w, t);
                b.reset();  // before the lock is taken: it may be the last to hold a buffer
                l.lock();
            } else if ((over_ && (sampling_ || ready_.empty())) || (sampling_ && !s && !fetching_ && !parsing_)) {
                break;
            } else {
                news_.wait(l);
            }
        }
        news_.notify_all();
    }

    // ---------------------------------------------------------------- output
    void write(Worker& w, int t, const Row& r) {
        if (form_ == SAM) return w.w->sam(w.out, r);
        if (form_ == PAF) return w.w->paf(w.out, r);
        w.rec.n = 0;
        w.w->bam(w.rec, r);
        sorter_->add(t, w.rec.data(), w.rec.n, r.p ? r.p->claim : Claim());
        if (w.heavy) sorter_->shed(t);
    }
    void align(const Block& b, Worker& w, int t) {
        w.out.n = 0;
        w.heavy = b.load > 8 * LOAD;
        for (size_t i = 0; i < b.r[0].size(); ++i) {
            STADIA_CLOCK(all);
            Rec r = open(b.r[0][i], w.text[0]);
            w.bases += r.seq.size();
            if (b_) {
                Rec q = open(b.r[1][i], w.text[1]);
                w.bases += q.seq.size();
                w.reads += 2;
                r.name = mate_name(r.name);
                q.name = mate_name(q.name);
                if (r.name != q.name) die("mates have different names: " + std::string(r.name) + ", " + std::string(q.name));
                pair(w, t, r, q);
            } else {
                ++w.reads;
                single(w, t, r);
            }
        }
        if (w.heavy) {
            if (w.rec.capacity() > KEPT) w.rec = Bytes();
            w.w->slim();
            if (sorter_) sorter_->slim(t);
        }
        if (++w.blocks % 16 == 0 || w.heavy) w.p.slim();  // after each block it would cost some time
        if (form_ == BAM) return;
        std::unique_lock<std::mutex> l(m_);  // text goes out in the order of the reads
        waiting_ += w.out.n;
        late_.emplace(b.no, std::move(w.out));
        w.out = Bytes();
        if (writing_) return;
        writing_ = true;
        while (!late_.empty() && late_.begin()->first == written_) {
            const Bytes x = std::move(late_.begin()->second);
            late_.erase(late_.begin());
            ++written_;
            l.unlock();
            print(x.data(), x.n);
            l.lock();
            const bool full = waiting_ > room();
            waiting_ -= x.n;
            if (full && waiting_ <= room()) news_.notify_all();
        }
        writing_ = false;
    }
    void print(const char* p, size_t n) {
        if (n && std::fwrite(p, 1, n, text_) != n) die("cannot write " + job_.out);
    }
    void single(Worker& w, int t, const Rec& r) {
        const Aligner& al = w.p.mate(0);
        auto& p = w.placed[0];
        p.clear();
        for (const Segment& s : w.p.single(r)) p.push_back(place(al, ref_.g, al.query(), s));
        if (p.empty()) return write(w, t, {&r, 4, nullptr, nullptr, &p});
        for (int turn = 0; turn < 2; ++turn)
            for (const Placed& x : p)
                if (x.main == !turn) write(w, t, {&r, (x.rev ? 16 : 0) | (x.main ? 0 : 2048), &x, nullptr, &p});
    }
    void pair(Worker& w, int t, const Rec& r1, const Rec& r2) {
        const PairResult R = w.p.align(r1, r2, lib_);
        const Rec* const r[2] = {&r1, &r2};
        const Placed* top[2] = {nullptr, nullptr};
        for (int m = 0; m < 2; ++m) {
            const Aligner& al = w.p.read(m);
            auto& p = w.placed[m];
            p.clear();
            for (const Segment& s : R.m[m].seg) p.push_back(place(al, ref_.g, al.query(), s));
            for (const Placed& x : p)
                if (x.main) top[m] = &x;
        }
        for (int m = 0; m < 2; ++m) {
            const Placed* const o = top[1 - m];
            const int f = 1 | (m ? 128 : 64) | (top[m] ? 0 : 4) | (o ? 0 : 8) | (o && o->rev ? 32 : 0);
            if (!top[m]) {
                write(w, t, {r[m], f, nullptr, o, &w.placed[m]});
                continue;
            }
            for (int turn = 0; turn < 2; ++turn)
                for (const Placed& x : w.placed[m])
                    if (x.main == !turn)
                        write(w, t, {r[m], f | (x.rev ? 16 : 0) | (x.main ? (R.proper ? 2 : 0) : 2048), &x, o, &w.placed[m]});
        }
    }

    // ---------------------------------------------------------------- what the reads say about themselves
    static u64 hash_of(std::string_view s) {  // the same for a sequence and its reverse complement
        u64 f = 0, r = 0;
        const auto& T = code_table();
        const size_t n = s.size();
        for (size_t i = 0; i < n; ++i) {
            f = f * 0x100000001B3ULL + T[u8(s[i])] + 1;
            const u8 c = T[u8(s[n - 1 - i])];
            r = r * 0x100000001B3ULL + (c > 3 ? 4 : 3 - c) + 1;
        }
        return mix64(std::min(f, r));
    }
    // A sample is taken from the start of the input: the reads with the smallest hashes of their sequences, so that
    // their order does not matter. It teaches the law of the fragment lengths and how far the sample is from the
    // reference.
    void learn() {
        struct Pick {
            u64 h;
            const Block* b;
            size_t i;
            u32 n;
        };
        std::vector<const Block*> B;
        for (const auto& b : ready_)
            if (b->no < sampled_) B.push_back(b.get());
        std::vector<std::vector<Pick>> part(B.size());
        team_.each(B.size(), [&](size_t k, int t) {
            Worker& w = *worker_[size_t(t)];
            for (size_t i = 0; i < B[k]->r[0].size(); ++i) {
                const Rec r = open(B[k]->r[0][i], w.text[0]);
                u64 h = hash_of(r.seq);
                size_t n = r.seq.size();
                if (b_) {
                    const Rec q = open(B[k]->r[1][i], w.text[1]);
                    h = mix64(h + hash_of(q.seq));
                    n += q.seq.size();
                }
                part[k].push_back({h, B[k], i, u32(n)});
            }
        });
        std::vector<Pick> all;
        for (auto& p : part) all.insert(all.end(), p.begin(), p.end());
        std::stable_sort(all.begin(), all.end(), [](const Pick& a, const Pick& b) { return a.h < b.h; });
        if (b_) {
            constexpr size_t KEEP = 20000;
            if (all.size() > KEEP) all.resize(KEEP);
            std::vector<i64> len(all.size());
            std::vector<u8> kind(all.size());
            team_.each(all.size(), [&](size_t k, int t) {
                Worker& w = *worker_[size_t(t)];
                const Pick& x = all[k];
                kind[k] = u8(w.p.measure(open(x.b->r[0][x.i], w.text[0]), open(x.b->r[1][x.i], w.text[1]), len[k]));
            });
            std::vector<i64> use;
            size_t n = 0;
            for (size_t k = 0; k < all.size(); ++k) {
                n += kind[k] > 0;
                if (kind[k] == 1) use.push_back(len[k]);
            }
            lib_.learn(std::move(use), n, worker_[0]->p.mate(0).place_bits());
        }
        constexpr size_t ENOUGH = 40000000, LONG = 100000, PIECE = 50000;
        struct Bit {
            size_t k;
            int side;
            size_t from, n;
        };  // of a long query, evenly spaced pieces
        std::vector<Bit> bit;
        size_t sum = 0;
        for (size_t k = 0; k < all.size() && sum < ENOUGH; ++k)
            for (int side = 0; side <= int(b_ != nullptr); ++side) {
                const Item& i = all[k].b->r[side][all[k].i];
                const size_t n = i.bam ? bgzf::get<u32>(i.bam + 16) : i.r.seq.size(), m = n > LONG ? std::clamp<size_t>(n / (4 * PIECE), 1, 400) : 1;
                for (size_t j = 0; j < m; ++j) {
                    bit.push_back({k, side, n > LONG ? (2 * j + 1) * n / (2 * m) - PIECE / 2 : 0, n > LONG ? PIECE : n});
                    sum += bit.back().n;
                }
            }
        double spread = 0;
        Scale scale;
        for (const size_t part : {size_t(16), size_t(1)}) {  // a few reads first: with what they tell, the others take less time
            size_t n = 0;
            for (size_t have = 0; n < bit.size() && have < sum / part; ++n) have += bit[n].n;
            std::vector<std::vector<Rates1>> rate(n);
            std::vector<u8> placed(n);
            team_.each(n, [&](size_t k, int t) {
                Worker& w = *worker_[size_t(t)];
                const Bit& x = bit[k];
                const Rec r = open(all[x.k].b->r[x.side][all[x.k].i], w.text[0]);
                Aligner& A = w.p.mate(0);
                const auto at = A.single(r.seq.substr(x.from, x.n), r.qual.empty() ? r.qual : r.qual.substr(x.from, x.n), false);
                placed[k] = !at.empty();
                A.observe(at, rate[k]);
            });
            std::vector<Rates1> every;
            constexpr size_t WINDOWS = 50000;  // more of them change nothing
            for (auto& x : rate)
                if (every.size() < WINDOWS) every.insert(every.end(), x.begin(), x.end());
            scale = learn_scale(every, team_, &spread);
            const double here = double(std::count(placed.begin(), placed.end(), 1));
            scale.strange = std::max(0.0, std::round(std::log2((double(n) - here + 1) / (here + 1))));
            for (auto& w : worker_)
                for (int i = 0; i < 2; ++i) w->p.mate(i).set_scale(scale);
        }
        if (b_ && !lib_.d.empty())
            std::fprintf(stderr, "stadia: fragments of %lld bases (%lld to %lld)\n", (long long)lib_.d[lib_.d.size() / 2], (long long)lib_.lo, (long long)lib_.hi);
        std::fprintf(stderr, "stadia: differences from the reference per 1,000 bases: %.2g common to all loci, %.2g between loci\n", 1e3 * scale.base, 1e3 * spread);
#ifdef STADIA_TUNE
        std::fprintf(stderr, "stadia: of the announced errors %.2g are mismatches, %.2g gaps; per base %.2g more mismatches, %.2g gaps\n", scale.mis, scale.ind, scale.sub, scale.gap);
#endif
    }

    // ---------------------------------------------------------------- header lines
    void read_groups() {
        if (!job_.group.empty()) {
            std::string s;
            for (size_t i = 0; i < job_.group.size(); ++i)
                if (job_.group[i] == '\\' && i + 1 < job_.group.size() && job_.group[i + 1] == 't') {
                    s += '\t';
                    ++i;
                } else s += job_.group[i];
            const size_t k = s.find("\tID:");
            if (s.compare(0, 4, "@RG\t") || k == s.npos || s.find('\n') != s.npos) die("-R needs a line such as '@RG\\tID:a\\tSM:b'");
            group_ = s.substr(k + 4, s.find('\t', k + 4) - k - 4);
            groups_ = s + "\n";
            return;
        }
        for (const Stream* s : {&a_, b_.get()}) {  // those of unaligned BAM
            if (!s) continue;
            const std::string& h = s->header();
            for (size_t i = 0; i < h.size();) {
                const size_t e = std::min(h.find('\n', i), h.size());
                std::string line = h.substr(i, e - i);
                if (!line.empty() && line.back() == '\r') line.pop_back();
                line += '\n';
                if (!line.compare(0, 4, "@RG\t") && groups_.find(line) == groups_.npos) groups_ += line;
                i = e + 1;
            }
        }
    }

public:
    Pipeline(const Reference& r, Team& team, const Job& job) : ref_(r), team_(team), job_(job), a_(job.reads) {
        if (!job.mates.empty()) b_ = std::make_unique<Stream>(job.mates);
        const auto ends = [&](const char* e) { return job.out.size() > 4 && !job.out.compare(job.out.size() - 4, 4, e); };
        form_ = ends(".bam") ? BAM : ends(".paf") ? PAF : SAM;
    }

    void run() {
        const double t0 = seconds();
        const int T = team_.size();
        worker_.resize(size_t(T));
        team_.run([&](int t) { worker_[size_t(t)] = std::make_unique<Worker>(ref_); });
        std::vector<std::unique_ptr<Block>> none;
        missing_ = parse(none, 1, over_);  // says what is needed first
        sampling_ = true;
        team_.run([&](int t) { work(t); });
        sampling_ = false;
        learn();
        read_groups();
        for (auto& w : worker_) w->w = std::make_unique<Writer>(ref_.g, group_);
        const std::string head = worker_[0]->w->header(groups_, job_.command, STADIA_VERSION, form_ == BAM);
        std::string half;
        if (form_ == BAM) {
            sorter_ = std::make_unique<Sorter>(ref_.g, team_, job_.out, room());
        } else if (job_.out == "-") text_ = stdout;
        else {
            half = job_.out + ".tmp." + std::to_string(::getpid());
            Temporary::add(half);
            text_ = std::fopen(half.c_str(), "wb");
            if (!text_) die("cannot write " + job_.out);
        }
        if (form_ == SAM) print(head.data(), head.size());
#ifdef STADIA_PROFILE
        Clock::restart();
#endif
        const double t1 = seconds();
        for (;;) {
            team_.run([&](int t) { work(t); });
            if (over_ && ready_.empty()) break;
            sorter_->spill();
        }
        const double t2 = seconds();
        u64 reads = 0, bases = 0;
        for (auto& w : worker_) {
            reads += w->reads;
            bases += w->bases;
        }
        team_.run([&](int t) { worker_[size_t(t)].reset(); });  // much memory: returning it takes one thread a second
        worker_.clear();
        Sheet::clear(&team_);
        if (sorter_) {
#if defined(__linux__) && defined(M_MMAP_THRESHOLD)
            ::mallopt(M_MMAP_THRESHOLD, 1 << 20);  // buffers grow to tens of megabytes now: the heaps of the threads would keep every step
#endif
            sorter_->finish(head);
        } else {
            if (std::fflush(text_)) die("cannot write " + job_.out);
            if (!half.empty()) {
                if (std::fclose(text_)) die("cannot write " + job_.out);
                ::unlink(job_.out.c_str());
                if (::rename(half.c_str(), job_.out.c_str())) die("cannot write " + job_.out);
                Temporary::keep(half);
            }
        }
        std::fprintf(stderr, "stadia: %llu reads, %llu bases; sample %.2f s, alignment %.2f s, output %.2f s\n", (unsigned long long)reads,
                     (unsigned long long)bases, t1 - t0, t2 - t1, seconds() - t2);
    }
};
}  // namespace stadia
