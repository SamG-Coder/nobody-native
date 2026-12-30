#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

namespace nobody::hair::curve {
// Mirror the f32/vec3f arithmetic in src/kil/kil.wgsl, independent of the
// double precision code used to place the follicles.
using F3 = std::array<float,3>;
inline F3 operator+(F3 a, F3 b) { return {a[0]+b[0], a[1]+b[1], a[2]+b[2]}; }
inline F3 operator-(F3 a, F3 b) { return {a[0]-b[0], a[1]-b[1], a[2]-b[2]}; }
inline F3 operator-(F3 a) { return {-a[0], -a[1], -a[2]}; }
inline F3 operator*(F3 a, float b) { return {a[0]*b, a[1]*b, a[2]*b}; }
inline F3 operator*(float a, F3 b) { return b*a; }
inline F3 operator/(F3 a, float b) { return {a[0]/b, a[1]/b, a[2]/b}; }
inline float dot(F3 a, F3 b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
inline F3 cross(F3 a, F3 b) {
    return {a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]};
}
inline float length(F3 a) { return std::sqrt(dot(a,a)); }
inline F3 unit(F3 a) { return a / std::max(length(a),1e-30f); }
inline float mix(float a, float b, float u) { return (1.f-u)*a+u*b; }
inline float saturate(float a) { return std::clamp(a,0.f,1.f); }
inline float smooth(float a, float b, float x) {
    const float t=saturate((x-a)/(b-a));
    return t*t*(3.f-2.f*t);
}
inline float random01(uint32_t x) {
    uint32_t h=x*747796405u+2891336453u;
    h=((h>>((h>>28)+4))^h)*277803737u;
    return static_cast<float>((h>>22)^h)/4294967296.f;
}
void orientLashes(float sx, float sy, F3 root, bool lower, uint32_t i,
                  float L, float closure, F3& T, F3& KK, float& radius);
}
