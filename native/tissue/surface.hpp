#pragma once
#include "tissue.hpp"
#include "head/head.hpp"

namespace nobody::tissue::surface {
inline V3 cross(V3 a, V3 b) {
    return {a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]};
}
inline double dot(V3 a, V3 b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}
inline double length(V3 p) { return head::hypot3(p[0],p[1],p[2]); }
inline V3 unit(V3 p) {
    if (const double len=length(p); len>0) for (auto& x:p) x/=len;
    return p;
}
using Gradient = std::array<double,9>;
struct Result {
    F32 konum;
    std::vector<Gradient> gradient;
};
F64 kabaU(const Kafa&, const YuzAg&, const F64& u, const std::array<double,12>& jaw);
Result reconstruct(const Kafa&, const Alt&, const F64& U, bool keepGradient);
}
