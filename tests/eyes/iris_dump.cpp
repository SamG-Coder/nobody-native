// Standalone comparison probe, read by iris_parity.mjs over stdout.
#include "eyes/iris.hpp"
#include <cstdio>
#include <iostream>
#ifdef _WIN32
#include <io.h>
#include <fcntl.h>
#endif

static void emit(const nobody::eyes::IrisLevel& level) {
    auto write = [](const auto& v) {
        std::cout.write(reinterpret_cast<const char*>(v.data()), sizeof(v[0]) * v.size());
    };
    write(level.renk);
    write(level.yukseklik);
}

int main() {
#ifdef _WIN32
    _setmode(_fileno(stdout), _O_BINARY);
#endif
    for (bool left : {true, false}) {
        const auto eye = nobody::eyes::irisKur(left);
        emit(eye);
        for (const auto& level : eye.mips) emit(level);
    }
    return !std::cout.good();
}
