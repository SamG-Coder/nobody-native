#include "caustic.hpp"
#include <bit>
#include <cstdio>
#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif

int main() {
    static_assert(std::endian::native == std::endian::little && sizeof(float) == 4);
#ifdef _WIN32
    if (_setmode(_fileno(stdout), _O_BINARY) == -1) return 1;
#endif
    const auto table = nobody::viewer::causticTable();
    if (std::fwrite(table.data(), sizeof(float), table.size(), stdout) != table.size()) return 1;
    return std::fflush(stdout) == 0 ? 0 : 1;
}
