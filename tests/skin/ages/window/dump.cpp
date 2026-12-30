#include "skin/ages/window.hpp"
#include <iostream>
#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif
int main() {
#ifdef _WIN32
    _setmode(_fileno(stdout),_O_BINARY);
#endif
    const auto words=nobody::skin::ages::yasYuzeyleri(nobody::kafaKur(58));
    std::cout.write(reinterpret_cast<const char*>(words.data()),words.size()*sizeof(uint32_t));
    return std::cout.good() ? 0 : 1;
}
