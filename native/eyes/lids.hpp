#pragma once
#include "eyes/optics.hpp"
#include "eyes/sclera.hpp"

namespace nobody::eyes {
namespace lids {
// Local socket coordinates are in mm. Preserve the source Float32Array
// rounding boundaries when generating the normals and passing to materials.
struct LidVertex {
    V3 p{}, n{};
    std::array<double, 4> ek{};
};
struct LidGrid {
    std::vector<LidVertex> vertices;
    std::vector<uint32_t> indices;
};
struct LidContext {
    double age, side, innerX, outerX;
    const Don& rotation;
    const Sclera& white;
    std::array<std::array<float,4>,48> heights;
    double inner(double x) const { return x * side - innerX; }
    double outer(double x) const { return outerX - x * side; }
    std::array<double,4> egri(double x) const;
    std::array<double,4> linear(double x) const;
    V3 sclera(V3 p) const;
};
using Path = std::array<V3, 96>;
struct Curves {
    Path ustOn, ustArka, altOn, altArka, ustDis, altDis;
};
Curves agEgri(const Kafa& kafa, bool left);
LidGrid pinarAg(const Curves&, const Don&);
LidGrid rafAg(const Curves&, const Don&, double cornerTaper = 0);
LidGrid siviAg(const Curves&, const Don&, double heightMm);
} // namespace lids

void addLids(Scene&, const Kafa&, double age, bool left, const Don&, const Sclera&);
} // namespace nobody::eyes
