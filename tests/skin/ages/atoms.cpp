// Test probe for tests/skin/ages/atoms.mjs.
#include "skin/ages/atoms.hpp"
#include <cstdint>
#include <cstdio>
#include <iostream>
#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif

int main() {
#ifdef _WIN32
    _setmode(_fileno(stdout), _O_BINARY);
#endif
    for (int layer = 0; layer < 3; ++layer) {
        const auto a = nobody::skin::ages::ac(layer);
        for (const auto* data : {&a.kab, &a.renk, &a.izgara}) {
            const auto n = static_cast<uint32_t>(data->size());
            std::cout.write(reinterpret_cast<const char*>(&n), sizeof n);
            std::cout.write(reinterpret_cast<const char*>(data->data()), n * sizeof(float));
        }
    }
    return std::cout ? 0 : 1;
}
