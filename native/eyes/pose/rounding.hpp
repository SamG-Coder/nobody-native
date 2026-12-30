#pragma once
#include "tissue/trigonometry.hpp"
#include <bit>
#include <cmath>
#include <cstdint>

// The membrane's conjugate-gradient iterations are sensitive to the last
// bits of the unrounded muscle anchors. Match the worker's elementary math
// on the restricted domain used for the eyelid (angles in [-pi,pi]).
//
// Copyright (C) 1993 by Sun Microsystems, Inc. All rights reserved.
// Developed at SunPro, a Sun Microsystems, Inc. business.
// Permission to use, copy, modify, and distribute this
// software is freely granted, provided that this notice
// is preserved.
namespace nobody::eyes::pose::v8 {
using tissue::trig::atan2;
using tissue::trig::sin;

inline double cos(double angle) {
    const double x=std::abs(angle);
    if (x<=std::numbers::pi/4) return tissue::trig::kernelCos(x,0);
    const int n=x<3*std::numbers::pi/4?1:2;
    const double rest=x-n*1.57079632673412561417;
    const double r=rest-n*6.07710050630396597660e-11;
    const double t=n*2.02226624879595063154e-21-((rest-r)-n*6.07710050630396597660e-11);
    const double lead=r-t, tail=(r-lead)-t;
    return n==1?-tissue::trig::kernelSin(lead,tail,true):-tissue::trig::kernelCos(lead,tail);
}

inline double pow16(double x) { return std::pow(x,1.6); }
}
