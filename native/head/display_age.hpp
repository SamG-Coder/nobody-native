#pragma once

namespace nobody::head {
// src/yas/yas.ts icYas. The age printed on the slider differs from the
// interpolation coordinate used inside the generator between key ages.
inline double modelAge(double displayed) {
    if (displayed<=8 || displayed>=58) return displayed;
    constexpr double keys[][3]={{8,8,1},{18,16.3,1},{24,24,1.25},{42,40.5,0.95},{58,58,1}};
    int i=0;
    while (displayed>keys[i+1][0]) ++i;
    const auto& [a,p,m]=keys[i];
    const auto& [b,q,n]=keys[i+1];
    double h=b-a,t=(displayed-a)/h,r=1-t;
    return r*r*(p*(1+2*t)+h*t*m)+t*t*(q*(3-2*t)-h*r*n);
}
}
