#pragma once

#include "common.hpp"

namespace nobody::skin {

// src/cizici/renk.ts. Concentrations are fractions, not percentages.
V3 deriRengi(double mel, double kan, double oks);

// X = log melanin, Y = log blood, Z = oxygenation. X varies fastest.
// renkTablosu reproduces the CPU intermediate, renkLut the texture upload.
inline constexpr int pigmentSamples = 64, oxygenSamples = 4;
std::vector<float> renkTablosu();
std::vector<uint16_t> renkLut();

V3 xyzRgb(V3 xyz);
V3 isikRengi(double T, double beyaz = 5300);
double srgb(double x);
double dogrusal(double x);
V3 lab(V3 rgb);
double dE00(V3 p, V3 q);

struct SkinRegion {
    std::string_view name;
    V3 ten; // melanin, blood, oxygenation
    std::array<double, 4> yag; // narrow alpha, wide alpha, narrow share, F0 multiplier
};
extern const std::array<SkinRegion, 23> TEN; // src/sozlesme/kafa.ts order
bool sizar(std::string_view region);

} // namespace nobody::skin
