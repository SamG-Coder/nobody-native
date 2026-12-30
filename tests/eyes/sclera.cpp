// Binary output for tests/eyes/sclera.mjs. Each probe is supplied in eye-local mm.
#include "eyes/sclera.hpp"
#include <cstdio>
#include <iostream>
#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif

namespace {
void emit(const auto& values) {
    std::cout.write(reinterpret_cast<const char*>(values.data()),
                    static_cast<std::streamsize>(values.size() * sizeof(values[0])));
}
void emitMips(const nobody::eyes::Sclera::Mips& levels) {
    const auto count = static_cast<uint32_t>(levels.size());
    emit(std::array{count});
    for (const auto& level : levels) {
        emit(std::array{static_cast<uint32_t>(level.size())});
        emit(level);
    }
}
struct Probe {
    nobody::V3 position, normal;
    double footprint;
};
}

int main() {
    using namespace nobody::eyes;
#ifdef _WIN32
    _setmode(_fileno(stdout), _O_BINARY);
#endif
    std::cin.tie(nullptr);
    std::cin.exceptions(std::ios::failbit | std::ios::badbit);
    std::size_t n;
    std::cin >> n;
    for (std::size_t i = 0; i < n; ++i) {
        double age;
        std::cin >> age;
        emit(weights(age));
        emit(yasSayi(age));
    }
    std::cin >> n;
    std::vector<Probe> probes(n);
    for (auto& [p, normal, footprint] : probes) {
        std::cin >> p[0] >> p[1] >> p[2] >> normal[0] >> normal[1] >> normal[2] >> footprint;
    }
    std::cin >> n;
    for (std::size_t i = 0; i < n; ++i) {
        double age;
        bool left;
        std::cin >> age >> left;
        const Sclera eye(left, age);
        if (age == 58) {
            emitMips(eye.sharp());
            emitMips(eye.soft());
        }
        for (const auto& [p, normal, footprint] : probes) {
            emit(eye.albedo(p, footprint));
            emit(std::array{eye.coverage(p), eye.arcus(p), eye.roughness(p)});
            emit(eye.normal(p, normal));
        }
    }
    return !std::cout.good();
}
