#pragma once
#include "common.hpp"

#include <algorithm>
#include <cmath>
#include <span>
#include <stdexcept>

namespace nobody::tissue {
using F64 = std::vector<double>;
using F32 = std::vector<float>;
using U32 = std::vector<uint32_t>;
using U8 = std::vector<uint8_t>;
using I16 = std::vector<int16_t>;
using I32 = std::vector<int32_t>;

inline double yum(double a, double b, double x) {
    const double t=std::clamp((x-a)/(b-a),0.,1.);
    return t*t*(3-2*t);
}
inline constexpr double KULAK_ASIRI=1.6;
inline int gevsekPay(double eta) {
    const double t=std::floor(eta+0.5);
    return t==32 || t==10 || t==12 || t==4 ? 0 : 1;
}

// Fields match src/fizik/ag.ts and alt.ts. Physical coordinates in metres,
// template coordinates XR in millimetres. One material per tetrahedron.
struct YuzAg {
    int n=0;
    F64 X, kutle;
    int m=0;
    U32 tet;
    F64 G, V, mal;
    I16 kasNo;
    F64 kasA, kasK;
    U32 kenar;
    F64 L0, K, kn, kt, yon, cene;
    U32 es;
    F64 esB, esK;
    I32 renk, hassas;
    F64 adim, asiri;
    I32 deri, deriNo, kok;
    U8 kat;
    F64 XR;
    U8 bolge;
    F64 alan, normal;
};
struct Seyrek { int n=0,m=0; U32 bas, kol; F64 deg; };
struct Alt { Seyrek M; U32 satir, dortgen; };

F64 sablonda(const Kafa&,const F64&);
YuzAg agKur(const Kafa&);
Alt altKur(const Kafa&);

// Apply the original CPU solver to a neutral 58-year-old head in place.
// Input weights are the symmetric AU values accepted by Denetim.au().
struct Pose {
    std::array<double,12> jaw{1,0,0,0, 0,1,0,0, 0,0,1,0};
    double squint{};
    std::array<double,2> closed{}; // left and right
    double raised{};
};
Pose pose(Kafa&,const std::map<int,double>& actionUnits,double seconds);
}
