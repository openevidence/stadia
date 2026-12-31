// BGZF: gzip files made of independent blocks of at most 64 KB, so that they can be read and written by many threads.
// Uses libdeflate if it was there when the program was built, and zlib otherwise.
#pragma once
#include "common.hpp"
#include <zlib.h>
#ifdef STADIA_LIBDEFLATE
#include <libdeflate.h>
#endif
namespace stadia {

// A growing piece of memory whose new bytes are not cleared.
class Bytes {
    char* p_ = nullptr;
    size_t cap_ = 0;

public:
    size_t n = 0;
    Bytes() = default;
    Bytes(const Bytes&) = delete;
    Bytes& operator=(const Bytes&) = delete;
    Bytes(Bytes&& o) noexcept { swap(o); }
    Bytes& operator=(Bytes&& o) noexcept {
        swap(o);
        return *this;
    }
    ~Bytes() { std::free(p_); }
    void swap(Bytes& o) noexcept {
        std::swap(p_, o.p_);
        std::swap(cap_, o.cap_);
        std::swap(n, o.n);
    }
    void reserve(size_t want) {
        if (want <= cap_) return;
        char* const q = static_cast<char*>(std::realloc(p_, want));
        if (!q) die("not enough memory: " + std::to_string(want >> 20) + " MB");
        p_ = q;
        cap_ = want;
    }
    char* room(size_t more) {  // space for `more` bytes behind what is there
        if (n + more > cap_) reserve(std::max(n + more, cap_ + cap_ / 2 + 256));
        return p_ + n;
    }
    void put(const void* s, size_t k) {
        if (k) std::memcpy(room(k), s, k);
        n += k;
    }
    template <class T>
    void pod(const T& v) {
        put(&v, sizeof v);
    }
    char* data() { return p_; }
    const char* data() const { return p_; }
    size_t capacity() const { return cap_; }
};

namespace bgzf {
constexpr size_t MOST = 65536, HEAD = 18, TAIL = 8, FILL = 64000;  // FILL: bytes that we put into a block
constexpr int LEVEL = 1;
inline constexpr u8 END[28] = {0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, 0x42, 0x43,
                               0x02, 0,    0x1b, 0,    3, 0, 0, 0, 0, 0,    0,    0, 0,    0};
template <class T>
inline T get(const void* p) {
    T v;
    std::memcpy(&v, p, sizeof v);
    return v;
}

struct Frame {
    size_t size = 0, data = 0;  // bytes of the whole block, start of the compressed data; size 0: not a block
};
inline Frame frame(const u8* p, size_t have) {
    if (have < HEAD || p[0] != 0x1f || p[1] != 0x8b || p[2] != 8 || !(p[3] & 4)) return {};
    const size_t extra = get<u16>(p + 10), end = 12 + extra;
    if (have < end) return {};
    for (size_t i = 12; i + 4 <= end;) {
        const size_t len = get<u16>(p + i + 2);
        if (p[i] == 'B' && p[i + 1] == 'C' && len == 2 && i + 6 <= end) {
            const size_t size = size_t(get<u16>(p + i + 4)) + 1;
            return size >= end + TAIL ? Frame{size, end} : Frame{};
        }
        i += 4 + len;
    }
    return {};
}

class Codec {
#ifdef STADIA_LIBDEFLATE
    libdeflate_decompressor* d_ = libdeflate_alloc_decompressor();
    libdeflate_compressor* c_ = libdeflate_alloc_compressor(LEVEL);

public:
    Codec() = default;
    ~Codec() {
        libdeflate_free_decompressor(d_);
        libdeflate_free_compressor(c_);
    }
    static u32 crc(const void* p, size_t n) { return libdeflate_crc32(0, p, n); }
    bool inflate(const void* in, size_t n, void* out, size_t m) {
        size_t got = 0;
        return libdeflate_deflate_decompress(d_, in, n, out, m, &got) == LIBDEFLATE_SUCCESS && got == m;
    }
    size_t deflate(const void* in, size_t n, void* out, size_t room) {
        return libdeflate_deflate_compress(c_, in, n, out, room);
    }
#else
    z_stream d_{}, c_{};

public:
    Codec() {
        if (inflateInit2(&d_, -15) != Z_OK || deflateInit2(&c_, LEVEL, Z_DEFLATED, -15, 9, Z_DEFAULT_STRATEGY) != Z_OK)
            die("zlib does not start");
    }
    ~Codec() {
        inflateEnd(&d_);
        deflateEnd(&c_);
    }
    static u32 crc(const void* p, size_t n) { return u32(crc32(0, static_cast<const Bytef*>(p), uInt(n))); }
    bool inflate(const void* in, size_t n, void* out, size_t m) {
        inflateReset(&d_);
        d_.next_in = static_cast<Bytef*>(const_cast<void*>(in));
        d_.avail_in = uInt(n);
        d_.next_out = static_cast<Bytef*>(out);
        d_.avail_out = uInt(m);
        return ::inflate(&d_, Z_FINISH) == Z_STREAM_END && !d_.avail_out;
    }
    size_t deflate(const void* in, size_t n, void* out, size_t room) {
        deflateReset(&c_);
        c_.next_in = static_cast<Bytef*>(const_cast<void*>(in));
        c_.avail_in = uInt(n);
        c_.next_out = static_cast<Bytef*>(out);
        c_.avail_out = uInt(room);
        return ::deflate(&c_, Z_FINISH) == Z_STREAM_END ? room - c_.avail_out : 0;
    }
#endif
    Codec(const Codec&) = delete;
    Codec& operator=(const Codec&) = delete;

    // One block of at most FILL bytes, appended to `out`. What cannot be compressed is stored.
    void block(const void* in, size_t n, Bytes& out) {
        u8* const p = reinterpret_cast<u8*>(out.room(n + HEAD + TAIL + 64));
        std::memcpy(p, END, HEAD);
        size_t k = deflate(in, n, p + HEAD, MOST - HEAD - TAIL - 1 < n + 64 ? MOST - HEAD - TAIL - 1 : n + 64 - 5);
        if (!k) {
            p[HEAD] = 1;
            const u16 a = u16(n), b = u16(~a);
            std::memcpy(p + HEAD + 1, &a, 2);
            std::memcpy(p + HEAD + 3, &b, 2);
            std::memcpy(p + HEAD + 5, in, n);
            k = n + 5;
        }
        const u16 size = u16(HEAD + k + TAIL - 1);
        const u32 sum = crc(in, n), len = u32(n);
        std::memcpy(p + 16, &size, 2);
        std::memcpy(p + HEAD + k, &sum, 4);
        std::memcpy(p + HEAD + k + 4, &len, 4);
        out.n += HEAD + k + TAIL;
    }
    // The contents of a block, appended to `out`; false if it is damaged.
    bool open(const u8* p, const Frame& f, Bytes& out) {
        const size_t m = get<u32>(p + f.size - 4);
        if (m > MOST) return false;
        char* const to = out.room(m);
        if (!inflate(p + f.data, f.size - f.data - TAIL, to, m) || crc(to, m) != get<u32>(p + f.size - 8)) return false;
        out.n += m;
        return true;
    }
};
}  // namespace bgzf
}  // namespace stadia
