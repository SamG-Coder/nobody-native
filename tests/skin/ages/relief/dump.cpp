#include "skin/ages/relief.hpp"
#include "skin/ages/shared.hpp"
#include <cmath>
#include <cstdio>
#include <vector>
#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif

int main() {
#ifdef _WIN32
    _setmode(_fileno(stdout), _O_BINARY);
#endif
    using namespace nobody::skin::ages;
    constexpr int n = 512;
    std::vector<uint8_t> mask(n*n);
    for (int j=0; j<n; ++j) {
        for (int i=0; i<n; ++i) {
            const double x = ((i+0.5)/n - YAS_BENEK[0]) / YAS_BENEK[2];
            const double y = ((j+0.5)/n - YAS_BENEK[1]) / YAS_BENEK[3];
            if (x>0 && y>0 && x<1 && y<1)
                mask[j*n+i] = uint8_t(std::round(255*kaplama(x,y)));
        }
    }
    if (std::fwrite(mask.data(), 1, mask.size(), stdout)!=mask.size()) return 1;
    for (const int side : {512,1024}) {
        std::vector<uint8_t> tile(4*side*side,128);
        writeRelief(tile, side, side/(400*YAS_BENEK[2]));
        if (std::fwrite(tile.data(), 1, tile.size(), stdout)!=tile.size()) return 1;
    }
}
