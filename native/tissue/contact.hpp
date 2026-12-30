#pragma once
#include "tissue.hpp"

namespace nobody::tissue {
// Rest contacts for the physical mesh (src/fizik/denetim.ts). Only the
// candidate lists are shared. Contact planes follow their nodes each step.
struct YuzVeri {
    F64 kapak;      // angle, stiffness, eye index, signed radial offset
    U32 bayrak;     // eye L/R, teeth, outer skin, mouth, recovery, lip
    F64 pay;        // rest clearance in metres
    U32 dudakB, dudakL;
    F64 dudakPay;
    std::vector<int8_t> dudakYon; // +1 upper, -1 lower, 0 outside lips
    std::array<V3,2> goz, agizKose;
};
double gozR(double cosf);
V3 disUzak(double x,double z);
double dudakW(double d2);
YuzVeri yuzVeriKur(const YuzAg&,const Kafa&);
}
