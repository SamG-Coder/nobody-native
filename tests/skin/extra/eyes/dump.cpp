// Test-only probe. Replay the original surface queries to isolate cevre's
// sampling, extrapolation, crease correction and packing from atlas generation.
#include "skin/extra/eyes/eyes.hpp"
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>
#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif

namespace {
size_t samples = 0;

nobody::V3 sample(double u, double v) {
    double p[5];
    if (std::fread(p, sizeof(double), 5, stdin) != 5)
        throw std::runtime_error("Unexpected end of eye surface trace");
    if (!(std::abs(u - p[0]) <= 1e-15 && std::abs(v - p[1]) <= 1e-15)) {
        std::fprintf(stderr, "Query %zu requested (%.17g, %.17g), expected (%.17g, %.17g)\n",
                     samples, u, v, p[0], p[1]);
        throw std::runtime_error("Eye surface query mismatch");
    }
    ++samples;
    return {p[2], p[3], p[4]};
}

template<class T>
void emit(const std::vector<T>& values) {
    const auto count = static_cast<uint32_t>(values.size());
    if (std::fwrite(&count, sizeof(count), 1, stdout) != 1 ||
        std::fwrite(values.data(), sizeof(T), count, stdout) != count)
        throw std::runtime_error("Cannot write probe output");
}
}

int main(int argc, char** argv) try {
#ifdef _WIN32
    _setmode(_fileno(stdin), _O_BINARY);
    _setmode(_fileno(stdout), _O_BINARY);
#endif
    using namespace nobody::skin::extra;
    const auto layers = cevre(sample);
    if (std::fgetc(stdin) != EOF || std::ferror(stdin))
        throw std::runtime_error("Unconsumed eye surface trace");
    emit(layers.kab);
    emit(layers.renk);
    emit(layers.ince);
    for (int i = 1; i < argc; ++i) {
        const auto age = std::stod(argv[i]);
        emit(cevreYas(age));
        emit(cevreKivrim(age));
    }
    return std::fflush(stdout) != 0;
} catch (const std::exception& e) {
    std::fprintf(stderr, "%s after %zu surface samples\n", e.what(), samples);
    return 1;
}
