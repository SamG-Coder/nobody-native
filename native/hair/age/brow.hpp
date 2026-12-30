#pragma once
#include "../hair.hpp"

namespace nobody::hair {
struct BrowRoot {
    int i;
    double b1, b2, s, v;
    bool sol;
    V3 p, N;
    double n;
};

// The young and old grooms use the union of the measured 8, 24 and 90 densities.
std::vector<BrowRoot> gencKasKok(const Kafa&, const std::vector<double>& normals, uint32_t seed);
}
