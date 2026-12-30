// Build with native/body/beden.cpp and -Inative. See parity.mjs for invocation.
#include "body/giysi.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>
#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif

using namespace nobody;
using namespace nobody::body;

template<class T> std::vector<T> readArray() {
    uint32_t n = 0;
    std::cin.read(reinterpret_cast<char*>(&n), sizeof(n));
    if (n > 4000000) throw std::runtime_error("Invalid test array size");
    std::vector<T> values(n);
    std::cin.read(reinterpret_cast<char*>(values.data()), n * sizeof(T));
    return values;
}

int main() {
#ifdef _WIN32
    _setmode(_fileno(stdin), _O_BINARY);
    _setmode(_fileno(stdout), _O_BINARY);
#endif
    std::cin.exceptions(std::ios::failbit | std::ios::badbit);
    std::cout.exceptions(std::ios::failbit | std::ios::badbit);
    Kafa adult;
    adult.konum = readArray<float>();
    adult.ucgen = readArray<uint32_t>();
    adult.bolge = readArray<uint8_t>();
    auto faces = bedenUcgen(adult);
    auto rest = bedenKur(adult.konum, faces);
    auto moved = bedenKur(readArray<float>(), faces, &rest);
    adult.konum = readArray<float>();
    auto child = cocukHarita(adult, readArray<uint32_t>());
    const auto coords = readArray<double>();
    if (coords.size() % 3) throw std::runtime_error("Missing probe coordinate");
    for (const Beden* field : {&rest, &moved, &child}) {
        for (size_t i = 0; i < coords.size(); i += 3) {
            std::array<double,4> sample{};
            yokla(*field, coords[i], coords[i+1], coords[i+2], sample);
            for (const auto x : sample) if (!std::isfinite(x)) throw std::runtime_error("Invalid field sample");
            std::cout.write(reinterpret_cast<const char*>(sample.data()), sample.size() * sizeof(double));
        }
    }
    std::cout.write(reinterpret_cast<const char*>(moved.h.data()), moved.h.size() * sizeof(float));
}
