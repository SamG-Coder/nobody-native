#pragma once
#include "giysi.hpp"
#include <span>

namespace nobody::body {
// src/giysi/kalip.ts, src/giysi/oturt.ts. Lengths in millimetres unless stated.
using V2 = std::array<double, 2>;
struct Orgu { double en, boy, ip; int ribana, kat; double tuylu; };
struct Kumas {
    std::string_view ad;
    uint32_t tohum;
    struct Yaka {
        double yari, on, arka, bant;
        std::array<double, 4> boy;
        double kalin, sert;
        int duz;
    } yaka;
    double kalin, sert;
    V3 kay;
    double don, burus, omuzEgim;
    V3 esne;
    Orgu govde, ribana;
    V3 renk;
    double solma, kiris, benek, kircil, kat;
    struct Hav { double sik, boy, cap, ak; } hav;
    double boncuk;
    std::span<const double> igne;
    V3 iplik;
};
inline constexpr std::array<double, 2> TISORT_IGNE{3,7.8};
inline constexpr Kumas TISORT {
    "tisort", 1967, {95, 100, 24, 18, {.86,.86,.86,.86}, 1.5, 1.2, 4},
    .6, .07, {3, 3, -2}, 1, 2, 14, {.05, .02, .03},
    {.8, .6, .145, 0, 1, .6}, {.72, .6, .137, 1, 1, .6},
    {.0121,.0107,.0133}, 1.25, .7, .08, .6, 1, {.8,.7,13,.004}, .05, TISORT_IGNE, {.0121,.0107,.0133}
};
inline constexpr Kumas KAZAK {
    "kazak", 4411, {88, 88, 20, 15, {.89,.885,.88,.86}, 2.4, .35, 0},
    1.1, .05, {3, 0, -2}, 1, 4, 16, {.045, .02, .03},
    {1.7, 1.25, .3, 0, 2, 1}, {1.6, 1.25, .3, 1, 2, 1},
    {.0085,.030,.0185}, 1.25, 1, .22, 0, 0, {7,1.6,19,.008}, .03, {}, {.0085,.030,.0185}
};
inline constexpr Kumas COCUK = [] {
    auto k = TISORT;
    k.yaka.yari = 72; k.yaka.on = 78; k.yaka.arka = 19; k.yaka.bant = 14.5;
    k.burus = 1.4; k.omuzEgim = 17; k.kay = {2, 2, -1};
    k.esne = {.035, .015, .02};
    return k;
}();

struct Zar {
    uint32_t t;
    double operator()() {
        t += 0x6d2b79f5u;
        uint32_t r = (t ^ (t >> 15)) * (1u | t);
        r = (r + (r ^ (r >> 7)) * (61u | r)) ^ r;
        return double(r ^ (r >> 14)) / 4294967296.0;
    }
};
struct Kisit {
    std::vector<uint16_t> ij;
    std::vector<float> boy, k, kb;
};
double uzak(double j);
double uzakC(double j);
class Kalip {
public:
    explicit Kalip(const Kumas& kumas = TISORT, double (*distance)(double) = uzak);
    V2 yer(int i, int j, bool on) const;
    std::array<float, A + 1> yol{};
    double yakaBoy(int i, int j) const;
    Kisit kisit(int st, double es = 1) const;
private:
    const Kumas K;
    double (*uz)(double);
    std::array<std::vector<V2>, 2> flat;
    std::array<double, A> pay;
    std::array<std::vector<float>, 2> tab;
    double alan(double x, double y, bool on) const;
    double fazla(V2 p, V2 q, bool on, int j, double es) const;
};
struct Aski {
    std::array<V3, 8> OMUZ;
    double s, agir;
};
inline constexpr Aski ADULT_ASKI{{{
    {40, -140, -46}, {95, -148, -47}, {135, -163, -42}, {170, -176, -38},
    {205, -188, -34}, {236, -214, -32}, {252, -262, -30}, {262, -480, -22}
}}, 1, 1};
std::vector<float> ilkYer(const Kumas& K, const Kalip& L, const Aski& aski = ADULT_ASKI);
std::vector<float> oturt(const Kumas& K, const Beden& B, const Kalip& L, const Aski& aski = ADULT_ASKI);
Dikilmis dik(const Kumas& K, const Kafa& K58);
} // namespace nobody::body
