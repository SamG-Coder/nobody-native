#pragma once
#include <cmath>

namespace nobody::tissue {
// Match the rounding of Math.exp in the original V8 worker. The MSVC library
// differs by a few ulps on the Gaussian weight inputs. Reducing x by k*log(2)
// in two parts keeps the low residual through the rational reconstruction.
// Use the fdlibm degree-five coefficients for x*coth(x/2)-2, in x squared.
//
// Copyright (C) 1993 by Sun Microsystems, Inc. All rights reserved.
// Developed at SunPro, a Sun Microsystems, Inc. business.
// Permission to use, copy, modify, and distribute this
// software is freely granted, provided that this notice
// is preserved.
inline double expNegative(double value) {
    if (!(value >= -745.14 && value <= 0)) return std::exp(value);
    const int k = int(value*1.44269504088896340736 - .5);
    const double high = value - k*6.93147180369123816490e-1;
    const double low = k*1.90821492927058770002e-10;
    const double x = high - low, r=x*x;
    const double g = x - r * (1.66666666666666019037e-1 +
        r * (-2.77777777770155933842e-3 + r * (6.61375632143793436117e-5 +
        r * (-1.65339022054652515390e-6 + r * 4.13813679705723846039e-8))));
    const double tail = x*g/(2-g);
    return std::ldexp(1 - ((low-tail)-high),k);
}
} // namespace nobody::tissue
