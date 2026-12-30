#pragma once
#include <bit>
#include <cmath>
#include <cstdint>
#include <numbers>

// Finite angles of the eyelid and jaw controls. Reproduce the polynomial
// evaluation and final rounding of V8's fdlibm functions on these ranges.
// No large-argument reduction or handling of special values is needed here.
//
// Copyright (C) 1993 by Sun Microsystems, Inc. All rights reserved.
// Developed at SunPro, a Sun Microsystems, Inc. business.
// Permission to use, copy, modify, and distribute this
// software is freely granted, provided that this notice
// is preserved.
namespace nobody::tissue::trig {
inline double positiveAtan(double x) {
    constexpr double hi[]{
        4.63647609000806093515e-01, 7.85398163397448278999e-01,
        9.82793723247329054082e-01, 1.57079632679489655800e+00};
    constexpr double lo[]{
        2.26987774529616870924e-17, 3.06161699786838301793e-17,
        1.39033110312309984516e-17, 6.12323399573676603587e-17};
    constexpr double a[]{
        3.33333333333329318027e-01,-1.99999999998764832476e-01,
        1.42857142725034663711e-01,-1.11111104054623557880e-01,
        9.09088713343650656196e-02,-7.69187620504482999495e-02,
        6.66107313738753120669e-02,-5.83357013379057348645e-02,
        4.97687799461593236017e-02,-3.65315727442169155270e-02,
        1.62858201153657823623e-02};
    int i=-1;
    if(x>=2.4375) { i=3; x=-1/x; }
    else if(x>=1.1875) { i=2; x=(x-1.5)/(1+1.5*x); }
    else if(x>=.6875) { i=1; x=(x-1)/(x+1); }
    else if(x>=.4375) { i=0; x=(2*x-1)/(2+x); }
    const double z=x*x, w=z*z;
    const double even=z*(a[0]+w*(a[2]+w*(a[4]+w*(a[6]+w*(a[8]+w*a[10])))));
    const double odd=w*(a[1]+w*(a[3]+w*(a[5]+w*(a[7]+w*a[9]))));
    const double tail=x*(even+odd);
    return i<0 ? x-tail : hi[i]-((tail-lo[i])-x);
}
inline double atan2(double y,double x) {
    if(!x || !y) return std::atan2(y,x);
    const double angle=positiveAtan(std::abs(y/x));
    return std::copysign(x>0?angle:std::numbers::pi-(angle-1.2246467991473531772e-16),y);
}
inline double kernelSin(double x,double y,bool reduced) {
    constexpr double s1=-1.66666666666666324348e-01,s2=8.33333333332248946124e-03,
        s3=-1.98412698298579493134e-04,s4=2.75573137070700676789e-06,
        s5=-2.50507602534068634195e-08,s6=1.58969099521155010221e-10;
    const double z=x*x, v=z*x, r=s2+z*(s3+z*(s4+z*(s5+z*s6)));
    return reduced?x-((z*(.5*y-v*r)-y)-v*s1):x+v*(s1+z*r);
}
inline double kernelCos(double x,double y) {
    constexpr double c1=4.16666666666666019037e-02,c2=-1.38888888888741095749e-03,
        c3=2.48015872894767294178e-05,c4=-2.75573143513906633035e-07,
        c5=2.08757232129817482790e-09,c6=-1.13596475577881948265e-11;
    const double z=x*x, r=z*(c1+z*(c2+z*(c3+z*(c4+z*(c5+z*c6)))));
    const auto top=std::bit_cast<uint64_t>(std::abs(x))>>32;
    const double q=top<0x3fd33333?0.:top>0x3fe90000?.28125:
        std::bit_cast<double>((top-0x200000)<<32);
    return (1-q)-((.5*z-q)-(z*r-x*y));
}
// The rim parameter ranges from 0 to pi, all physical lid and jaw
// rotations lie in the first octant on either side of zero.
inline double sin(double angle) {
    const double x=std::abs(angle);
    if(x<=std::numbers::pi/4) return kernelSin(angle,0,false);
    if(x>std::numbers::pi) return std::sin(angle);
    const int n=x<3*std::numbers::pi/4?1:2;
    const double rest=x-n*1.57079632673412561417;
    const double r=rest-n*6.07710050630396597660e-11;
    const double t=n*2.02226624879595063154e-21-((rest-r)-n*6.07710050630396597660e-11);
    const double lead=r-t,tail=(r-lead)-t;
    return std::copysign(n==1?kernelCos(lead,tail):-kernelSin(lead,tail,true),angle);
}
inline double cos(double x) {
    return std::abs(x)<=std::numbers::pi/4 ? kernelCos(x,0) : std::cos(x);
}
}
