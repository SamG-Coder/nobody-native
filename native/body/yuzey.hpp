#pragma once
#include "giysi.hpp"

namespace nobody::body {
inline constexpr int SHIRT_ROWS = 122, LINER_ROWS = 7;
struct BodyFrame { V3 scale, shift; }; // shift in metres
BodyFrame bodyFrame(double age);
// (grid row v, normal and upward offsets in mm, normal rotation radians)
using Row = std::array<double,4>;
struct UVField {
    std::vector<std::array<float,4>> duz;
    std::vector<std::array<float,2>> offset;
};
UVField shirtUV(const std::vector<float>& P58, const std::vector<Row>& rows,
                float stretch, float cw, float kw);
std::vector<Row> shirtRows();
void shirtSurface(Scene&, const Dikilmis& D58, double age, bool portrait = true);
}
