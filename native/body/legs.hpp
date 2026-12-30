#pragma once
#include "common.hpp"
#include <cmath>

namespace nobody::body {
// Stance and trouser/boot registration. Local coordinates in mm, +Z towards toes.
inline constexpr double groundY = -1610.0;
inline V3 ankle(int side) {
    return side > 0 ? V3{135.0,groundY,-39.0} : V3{-129.0,groundY,4.0};
}
inline double footYaw(int side) { return side > 0 ? 0.124 : -0.204; }
inline V3 bootPosition(int side, double x, double y, double z) {
    const auto o = ankle(side);
    const double a = footYaw(side), c = std::cos(a), s = std::sin(a);
    return {o[0]+c*x+s*z, o[1]+y, o[2]-s*x+c*z};
}
void addBoots(Scene& scene);
void addLegs(Scene& scene);
}
