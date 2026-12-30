#pragma once

#include <array>
#include <bit>
#include <cmath>
#include <cstdint>

namespace nobody::body {

// The two texture layers used by src/giysi/giysi.wgsl. g is the slope,
// scaled relief and visibility. b is the slope's second moment and the
// double-angle direction of the yarn.
struct Knit {
    std::array<float, 4> g, b;
};

// Coordinates and the two axial widths of the footprint are in millimetres.
Knit sampleKnit(bool collar, float x, float y, float fx, float fy);

// Round a bounded texture component to a binary16 value, then keep it as
// float for sampling. The knit and noise maps only contain values in [-5,5].
inline float fabricHalf(float x) {
    if (std::abs(x) < 0x1p-14f)
        return std::nearbyint(x * 0x1p24f) * 0x1p-24f;
    const auto bits = std::bit_cast<uint32_t>(x);
    return std::bit_cast<float>((bits + 0xfffu + ((bits >> 13u) & 1u)) & ~0x1fffu);
}

} // namespace nobody::body
