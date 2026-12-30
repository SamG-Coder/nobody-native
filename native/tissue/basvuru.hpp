#pragma once

#include "tissue.hpp"
#include <algorithm>
#include <functional>

namespace nobody::tissue {

// src/fizik/basvuru.ts. Steps in seconds, lengths in metres, forces in newtons.
struct CozAyar {
    double h = 1.0 / 480;
    int tur = 4;
    double sonum = 0;
    double hizSinir = 3;
};
inline constexpr CozAyar AYAR{};
inline constexpr int YER = 2;
inline double kasSertlik(double e) { return 0.08 + 0.92 * std::min(1.0, 2.5 * e); }

struct Durum {
    double J = 9;
    int ters = 0;
    std::vector<int> yer;
    double uzama = 0, u = 0, hiz = 0;
};

// The reference CPU solver stores displacements, with row-major deformation
// gradients updated in place during each vertex block descent sweep.
class Basvuru {
public:
    explicit Basvuru(const YuzAg& ag, CozAyar settings = {});
    const YuzAg& ag;
    CozAyar a;
    F64 u, v, ut, y, F, Ft;
    F64 e, c; // activation and maximum contraction
    F64 bagU, bagN, hedef, tutH, duzlem, kuvvet, kay;
    U32 kb, kl, kn;
    double sonum = 0;
    int kacak = 0, kurtar = 0;

    using Prepare = std::function<void(double)>;
    void etkin(U8 mask);
    const U8& etkin() const { return etk; }
    void FKur();
    void adim(const Prepare& hazirla = {});
    void dur(int tur, const Prepare& hazirla = {}, int ara = 4, double ro = 0.99, int isin = 0);
    void tara(double ih2, double ih);
    Durum durum() const;

private:
    U32 eb, el, sb, sl, ta;
    U8 etk;
    // For each incident tet, store the derivative of J and J itself.
    std::vector<std::array<double,4>> cs;
    void guvenli();
};

} // namespace nobody::tissue
