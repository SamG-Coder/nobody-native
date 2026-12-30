#include "skin/spectrum.hpp"
#include "skin/half.hpp"

#include <cstdio>
#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif

template<class Values>
void writeValues(const Values& values) {
    std::fwrite(values.data(), sizeof(values[0]), values.size(), stdout);
}

int main() {
    using namespace nobody::skin;
#ifdef _WIN32
    _setmode(_fileno(stdin), _O_BINARY);
    _setmode(_fileno(stdout), _O_BINARY);
#endif
    uint32_t sampleCount;
    if (std::fread(&sampleCount, sizeof(sampleCount), 1, stdin) != 1) return 1;
    for (uint32_t i = 0; i < sampleCount; ++i) {
        double v;
        if (std::fread(&v, sizeof(v), 1, stdin) != 1) return 1;
        writeValues(std::array{half(v), half(static_cast<float>(v))});
    }
    writeValues(renkTablosu());
    writeValues(renkLut());
    for (const auto& region : TEN) {
        writeValues(region.name);
        std::putchar(0);
        writeValues(region.ten);
        writeValues(region.yag);
        std::putchar(sizar(region.name));
    }

    // The Node oracle sends a function number and six binary64 arguments per probe.
    double row[7];
    while (const auto bytes = std::fread(row, 1, sizeof(row), stdin)) {
        if (bytes != sizeof(row)) return 1;
        const auto [op, a, b, c, d, e, f] = row;
        switch (int(op)) {
        case 0: writeValues(deriRengi(a, b, c)); break;
        case 1: writeValues(isikRengi(a)); break;
        case 2: writeValues(isikRengi(a, b)); break;
        case 3: writeValues(std::array{srgb(a)}); break;
        case 4: writeValues(std::array{dogrusal(a)}); break;
        case 5: writeValues(lab({a, b, c})); break;
        case 6: writeValues(xyzRgb({a, b, c})); break;
        case 7: writeValues(std::array{dE00({a, b, c}, {d, e, f})}); break;
        default: return 2;
        }
    }
    return std::ferror(stdin) || std::fflush(stdout) || std::ferror(stdout);
}
