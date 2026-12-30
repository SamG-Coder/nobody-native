#pragma once

#include <cstdint>
#include <vector>

namespace nobody::eyes {
// Polar texture. u goes from +x toward +y and repeats; v goes from pupil to root.
struct IrisLevel {
    int w = 2048, h = 512;
    std::vector<uint8_t> renk;     // sRGB colour, linear cavity occlusion (RGBA8)
    std::vector<float> yukseklik; // relief in mm, binary16 expanded to float
};
struct Iris : IrisLevel {
    std::vector<IrisLevel> mips;  // levels 1..log2(w), level zero stored above
};

Iris irisKur(bool left);
Iris finishIris(const std::vector<float>& C, std::vector<float> Y);
}
