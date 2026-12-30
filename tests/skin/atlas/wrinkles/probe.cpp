#include "skin/atlas/kirisik.hpp"
#include <iostream>
#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif

int main() try {
#ifdef _WIN32
    _setmode(_fileno(stdout), _O_BINARY);
#endif
    using namespace nobody::skin;
    // Exercise native generation and UV registration from the same original
    // settings as the JS reference. No generated face crosses the boundary.
    const auto face = yuzKur(nobody::kafaKur(ADAM.yas));
    const auto kr = kirisikKur(face);
    auto write = [](const auto& records) {
        const auto n = static_cast<uint32_t>(records.size());
        std::cout.write(reinterpret_cast<const char*>(&n), sizeof(n));
        std::cout.write(reinterpret_cast<const char*>(records.data()), n*sizeof(records.front()));
    };
    write(kr.parca);
    write(kr.ornek);
    write(izKur(face));
    return !std::cout;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
