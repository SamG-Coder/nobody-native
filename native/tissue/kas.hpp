#pragma once
#include "tissue.hpp"
#include <span>
#include <string_view>

namespace nobody::tissue {
struct KasTanim {
    std::string ad, eb;
    // Template millimetres: x, y, z, inward distance from skin.
    std::vector<std::array<double,4>> yol;
    bool halka;
    double sigma, k, c;
    std::string iz;
    V3 hedef;
    // x,y,z, radius, dx,dy,dz, N/m, and optional upper (+1) / lower (-1) lip.
    std::vector<std::array<double,9>> cek;
};
extern const std::array<KasTanim,23> KASLAR;
int kasNo(std::string_view ad, int yan);
void kasKur(YuzAg&, const Kafa&);
F32 cekKur(const YuzAg&, const KasTanim&);
void cekKur(const YuzAg&, const KasTanim&, F32& out, int i0, int i1);
F32 agizCek(const YuzAg&, std::span<const double> R, double der);
} // namespace nobody::tissue
