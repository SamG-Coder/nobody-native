#pragma once
#include "common.hpp"

namespace nobody::body {
// Template cloth and body dimensions, in millimetres.
inline constexpr int NP = 384, NT = 192;
inline constexpr V3 MB{0, -230, -25};
inline constexpr int A = 160, NF = 96, YK = 4, R = 37, N = A*R, UC = 270, FS = 4*A+2;
struct Beden { std::vector<float> h, devam; };
std::vector<uint32_t> bedenUcgen(const Kafa&);
Beden bedenKur(const std::vector<float>& konum, const std::vector<uint32_t>& F, const Beden* dinlen = nullptr);
Beden cocukHarita(const Kafa& K8, const std::vector<uint32_t>& visible);
void yokla(const Beden&, double x, double y, double z, std::array<double,4>& s);
struct Dikilmis { std::vector<float> P; Beden beden; std::vector<uint32_t> ucgen; };
Dikilmis dik(const Kafa& K58);
std::vector<float> oturtChild(const Beden& child);
std::vector<uint32_t> gorunenDeri(const Kafa&, const std::vector<float>& P);
void addLegs(Scene&);
void addArms(Scene&);
}
