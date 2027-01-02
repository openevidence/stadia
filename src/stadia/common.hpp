// Shared primitives: numbers, 2-bit sequence words, large tables, threads.
#pragma once
#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <limits>
#include <memory>
#include <mutex>
#include <condition_variable>
#include <numeric>
#include <queue>
#include <string>
#include <string_view>
#include <thread>
#include <type_traits>
#include <utility>
#include <vector>
#include <sys/mman.h>
#ifdef __linux__
#include <sys/syscall.h>
#endif
#include <unistd.h>
#ifdef STADIA_PROFILE
#include <x86intrin.h>
#endif

namespace stadia {
using u8 = uint8_t;
using u16 = uint16_t;
using u32 = uint32_t;
using u64 = uint64_t;
using i8 = int8_t;
using i16 = int16_t;
using i32 = int32_t;
using i64 = int64_t;

// Files that must not stay behind if the program ends early.
struct Temporary {
    static std::mutex& lock() {
        static std::mutex m;
        return m;
    }
    static std::vector<std::string>& list() {
        static std::vector<std::string> v;
        return v;
    }
    static void add(const std::string& p) {
        const std::lock_guard<std::mutex> g(lock());
        list().push_back(p);
    }
    static void keep(const std::string& p) {
        const std::lock_guard<std::mutex> g(lock());
        std::erase(list(), p);
    }
};
[[noreturn]] inline void die(const std::string& m) {
    const std::lock_guard<std::mutex> g(Temporary::lock());
    for (const auto& p : Temporary::list()) ::unlink(p.c_str());
    std::fprintf(stderr, "stadia: %s\n", m.c_str());
    std::fflush(stderr);
    ::_exit(2);  // other threads may still be at work: nothing is torn down under them
}

// Large tables that are read at random: 2 MB pages save most of the cost of finding a page. New elements are zero,
// and memory is not touched before it is written, so long stretches of N cost nothing.
template <class T>
class Table {
    static_assert(std::is_trivially_copyable_v<T>);
    static constexpr size_t PAGE = size_t(1) << 21;
    T* p_ = nullptr;
    size_t n_ = 0, bytes_ = 0;

public:
    Table() = default;
    Table(const Table&) = delete;
    Table& operator=(const Table&) = delete;
    ~Table() { clear(); }
    void clear() {
        if (p_) ::munmap(static_cast<void*>(p_), bytes_);
        p_ = nullptr;
        n_ = bytes_ = 0;
    }
    void create(size_t n) {
        clear();
        if (!n) return;
        const size_t want = (n * sizeof(T) + PAGE - 1) & ~(PAGE - 1), all = want + PAGE;
        char* const m =
            static_cast<char*>(::mmap(nullptr, all, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0));
        if (m == static_cast<char*>(MAP_FAILED)) die("not enough memory: " + std::to_string(want >> 20) + " MB");
        char* const at = m + (PAGE - reinterpret_cast<uintptr_t>(m) % PAGE) % PAGE;
        if (at > m) ::munmap(m, size_t(at - m));
        if (const size_t rest = size_t(m + all - (at + want))) ::munmap(at + want, rest);
#ifdef MADV_HUGEPAGE
        ::madvise(at, want, MADV_HUGEPAGE);
#endif
        p_ = reinterpret_cast<T*>(at);
        n_ = n;
        bytes_ = want;
    }
    void swap(Table& o) {
        std::swap(p_, o.p_);
        std::swap(n_, o.n_);
        std::swap(bytes_, o.bytes_);
    }
    T* data() { return p_; }
    const T* data() const { return p_; }
    size_t size() const { return n_; }
    T& operator[](size_t i) { return p_[i]; }
    const T& operator[](size_t i) const { return p_[i]; }
};

inline u64 mix64(u64 x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

// ---- 2-bit words, first base in the lowest bits (A0 C1 G2 T3, complement = 3 - b) ----
inline u64 rev2(u64 x) {  // reverse the 32 bases of a word
    x = __builtin_bswap64(x);
    x = ((x >> 4) & 0x0F0F0F0F0F0F0F0FULL) | ((x & 0x0F0F0F0F0F0F0F0FULL) << 4);
    return ((x >> 2) & 0x3333333333333333ULL) | ((x & 0x3333333333333333ULL) << 2);
}
inline u64 rc32(u64 x) { return ~rev2(x); }
inline u64 get32(const u64* w, i64 pos) {  // 32 bases starting at pos
    const i64 i = pos >> 5;
    const unsigned s = unsigned(pos & 31) * 2;
    return s ? (w[i] >> s) | (w[i + 1] << (64 - s)) : w[i];
}
inline u64 low_bases(int n) { return n >= 32 ? ~0ULL : (1ULL << (2 * n)) - 1; }
constexpr u64 ODD = 0x5555555555555555ULL;
inline u64 mism_bits(u64 x) { return (x | (x >> 1)) & ODD; }  // one bit per differing base

inline const std::array<u8, 256>& code_table() {
    static const std::array<u8, 256> t = [] {
        std::array<u8, 256> a;
        a.fill(4);
        a['A'] = a['a'] = 0;
        a['C'] = a['c'] = 1;
        a['G'] = a['g'] = 2;
        a['T'] = a['t'] = 3;
        a['U'] = a['u'] = 3;
        return a;
    }();
    return t;
}

struct Op {
    char c;
    u32 n;
    bool operator==(const Op&) const = default;
};
using Ops = std::vector<Op>;
inline void push(Ops& o, char c, i64 n) {
    if (n <= 0) return;
    if (!o.empty() && o.back().c == c) o.back().n += u32(n);
    else o.push_back({c, u32(n)});
}

#ifdef STADIA_PROFILE
#define STADIA_CLOCK(name)                                     \
    static const int name##_id = ::stadia::Clock::slot(#name); \
    ::stadia::Clock name##_clock(name##_id)
struct Clock {
    static constexpr int MAX = 64;
    static inline std::atomic<u64> sum[MAX]{}, calls[MAX]{};
    static inline const char* names[MAX]{};
    static inline std::atomic<int> n{0};
    static int slot(const char* s) {
        const int i = n++;
        names[i] = s;
        return i;
    }
    int id;
    u64 t;
    explicit Clock(int i) : id(i), t(__rdtsc()) {}
    ~Clock() {
        sum[id].fetch_add(__rdtsc() - t, std::memory_order_relaxed);
        calls[id].fetch_add(1, std::memory_order_relaxed);
    }
    static void restart() {
        for (int i = 0; i < MAX; ++i) sum[i] = calls[i] = 0;
    }
    static void report() {
        for (int i = 0; i < n; ++i)
            std::fprintf(stderr, "  %-14s %10.2f Gcycles %12llu calls\n", names[i], double(sum[i]) / 1e9,
                         (unsigned long long)calls[i]);
    }
};
#else
#define STADIA_CLOCK(name) \
    do {                   \
    } while (0)
#endif

// The threads of the program. They are started once and share every phase of the work; one thread means no other is
// ever started.
class Team {
    std::vector<std::thread> th_;
    std::mutex m_;
    std::condition_variable go_, done_;
    const std::function<void(int)>* work_ = nullptr;
    u64 round_ = 0;
    int left_ = 0;
    bool stop_ = false;
    void loop(int t) {
        for (u64 seen = 0;;) {
            const std::function<void(int)>* w;
            {
                std::unique_lock<std::mutex> l(m_);
                go_.wait(l, [&] { return stop_ || round_ != seen; });
                if (stop_) return;
                seen = round_;
                w = work_;
            }
            (*w)(t);
            const std::lock_guard<std::mutex> l(m_);
            if (!--left_) done_.notify_one();
        }
    }

public:
    explicit Team(int n) {
        for (int t = 1; t < n; ++t) th_.emplace_back([this, t] { loop(t); });
    }
    ~Team() {
        {
            const std::lock_guard<std::mutex> l(m_);
            stop_ = true;
        }
        go_.notify_all();
        for (auto& x : th_) x.join();
    }
    Team(const Team&) = delete;
    Team& operator=(const Team&) = delete;
    int size() const { return int(th_.size()) + 1; }
    void run(const std::function<void(int)>& f) {  // f(thread), once in every thread
        if (th_.empty()) return f(0);
        {
            const std::lock_guard<std::mutex> l(m_);
            work_ = &f;
            left_ = int(th_.size());
            ++round_;
        }
        go_.notify_all();
        f(0);
        std::unique_lock<std::mutex> l(m_);
        done_.wait(l, [&] { return !left_; });
    }
    template <class F>
    void each(size_t n, F&& f) {  // f(i, thread) for every i < n
        if (th_.empty() || n <= 1) {
            for (size_t i = 0; i < n; ++i) f(i, 0);
            return;
        }
        std::atomic<size_t> next{0};
        run([&](int t) {
            for (size_t i; (i = next.fetch_add(1, std::memory_order_relaxed)) < n;) f(i, t);
        });
    }
};
// An array that is wiped at no cost: every entry remembers in which round it was written.
template <class T>
class Slate {
    std::vector<std::pair<T, u32>> v_;
    u32 round_ = 0;

public:
    void clear(size_t n) {
        if (!++round_) {
            v_.clear();
            round_ = 1;
        }
        if (v_.size() < n) v_.resize(n);
    }
    T get(size_t i) const { return v_[i].second == round_ ? v_[i].first : T(-1); }
    void set(size_t i, T x) { v_[i] = {x, round_}; }
    std::vector<std::pair<T, u32>>& table() { return v_; }
};

// Tables that have grown for one hard read go back to the system. Every thread meets such reads now and then, and would
// otherwise keep the largest of each table to the end. Those of ordinary size stay for the next read.
constexpr size_t KEPT = size_t(1) << 20;  // bytes of a table of ordinary size
template <class... V>
void give_back(V&... v) {
    const auto one = [](auto& x) {
        if (x.capacity() * sizeof(x[0]) > KEPT) std::remove_reference_t<decltype(x)>().swap(x);
    };
    (one(v), ...);
}

// Bytes for a large problem. Few need more than a megabyte: such a sheet is lent by a store that all threads share, and goes back
// at once. Nothing is returned to the system in between, since every processor would have to be told, and all threads would wait.
class Sheet {
    static constexpr size_t OWN = size_t(1) << 20, ROOM = size_t(72) << 20;  // only what has been touched takes memory
    struct Store {
        std::mutex m;
        std::vector<std::unique_ptr<i8[]>> free;
    };
    static constexpr size_t STORES = 64;  // one for each part of the memory, so that no sheet wanders to where it is far away
    static std::array<Store, STORES>& stores() {
        static std::array<Store, STORES> s;
        return s;
    }
    static Store& store() {
#ifdef __linux__
        unsigned cpu = 0, node = 0;
        if (::syscall(SYS_getcpu, &cpu, &node, nullptr) == 0) return stores()[node % STORES];
#endif
        return stores()[0];
    }
    std::unique_ptr<i8[]> own_, more_;
    i8* p_ = nullptr;
    size_t n_ = 0;

public:
    i8* data() { return p_; }
    const i8* data() const { return p_; }
    i8 operator[](size_t i) const { return p_[i]; }
    size_t size() const { return n_; }
    void resize(size_t n) {  // what it holds is kept; new bytes hold anything
        if (n <= n_) return;
        if (n <= OWN) {
            own_.reset(new i8[OWN]);
            p_ = own_.get();
            n_ = OWN;
            return;
        }
        std::unique_ptr<i8[]> to;
        if (n <= ROOM) {
            n = ROOM;
            Store& s = store();
            const std::lock_guard<std::mutex> l(s.m);
            if (!s.free.empty()) {
                to = std::move(s.free.back());
                s.free.pop_back();
            }
        }
        if (!to) to.reset(new i8[n]);
        if (n_) std::memcpy(to.get(), p_, n_);
        const size_t was = n_;
        std::swap(to, more_);
        if (was == ROOM) lend(std::move(to));
        p_ = more_.get();
        n_ = n;
    }
    void rest() {  // the problem is solved
        if (!more_) return;
        if (n_ == ROOM) lend(std::move(more_));
        more_.reset();
        p_ = own_.get();
        n_ = p_ ? OWN : 0;
    }
    struct Use {  // until the end of a scope
        Sheet& t;
        ~Use() { t.rest(); }
    };
    static void clear(Team* team = nullptr) {
        if (team && team->size() > 1) {
            team->each(STORES, [&](size_t i, int) {
                Store& s = stores()[i];
                const std::lock_guard<std::mutex> l(s.m);
                s.free.clear();
            });
            return;
        }
        for (Store& s : stores()) {
            const std::lock_guard<std::mutex> l(s.m);
            s.free.clear();
        }
    }

private:
    static void lend(std::unique_ptr<i8[]>&& t) {
        Store& s = store();
        const std::lock_guard<std::mutex> l(s.m);
        s.free.push_back(std::move(t));
    }
};
}  // namespace stadia
