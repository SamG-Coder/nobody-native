#pragma once
#include "common.hpp"

namespace nobody::body {
// Dry cloth inputs in the flat garment pattern, measured in mm (giysi.wgsl).
struct TextileSample {
    std::array<float,4> d;
    float u, row, angle, scale, child, yd;
    std::array<float,3> X, Y;
    std::array<float,2> ey;
    float fp, fk;
    float fx = -1, fy = -1;
};

// v.uv holds t0 in mm. Only modifies the shading normal and material.
void shadeTextile(Vertex& v, const TextileSample& s);
}
