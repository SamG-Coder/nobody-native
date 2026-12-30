#pragma once
#include "head.hpp"

namespace nobody::head {
// src/kafes/dizi.ts stores the low nibble of each byte first. Larger
// integers are escaped with one or three consecutive 0xf nibbles.
inline auto okur(U8 bytes) {
    return [bytes = std::move(bytes), p = size_t{0}]() mutable -> int {
        auto read = [&]() {
            const int v = bytes.at(p / 2);
            return (p++ & 1) ? (v >> 4) : (v & 15);
        };
        int u = read();
        if (u < 15) return u;
        u = read() << 4;
        u |= read();
        if (u < 255) return u + 15;
        u = read() << 12;
        u |= read() << 8;
        u |= read() << 4;
        return u | read();
    };
}
inline int isaretli(int u) { return (u & 1) ? -((u+1) >> 1) : u >> 1; }
} // namespace nobody::head
