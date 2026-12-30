#pragma once

#include <vector>

namespace nobody::skin::ages {
struct Atoms {
    // Eight floats per stroke or spot. Three layers of RGBA coefficients.
    std::vector<float> kab, renk, izgara;
};

// Source order of the three additional measured skin layers is 8, 24, 90.
Atoms ac(int yas);
}
