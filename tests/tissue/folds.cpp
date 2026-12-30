// Binary probe for folds.mjs. Keep TS Float32 precision and signed zero.
#include "tissue/kivrim.hpp"
#include <cstdio>
#include <iostream>
#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif

int main() {
#ifdef _WIN32
    if (_setmode(_fileno(stdout), _O_BINARY) == -1) return 1;
#endif
    const auto head = nobody::kafaKur(58);
    auto emit = [](const nobody::tissue::F32& values) {
        std::cout.write(reinterpret_cast<const char*>(values.data()),
                        static_cast<std::streamsize>(values.size() * sizeof(float)));
    };
    for (const auto& field : nobody::tissue::olukKur(head)) emit(field);
    emit(nobody::tissue::kivrimKur(head));
    emit(nobody::tissue::gencKaz(head));
    std::cout.flush();
    return !std::cout.good();
}
