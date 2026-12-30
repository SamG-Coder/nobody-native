#pragma once
#include "kirisik.hpp"
#include <algorithm>
#include <cmath>
#include <functional>
#include <utility>

namespace nobody::skin::wrinkles {
// Mulberry32. Keep state advances sequenced left to right as in kirisik.ts.
struct Random {
    uint32_t t;
    explicit Random(uint32_t seed) : t(seed) {}
    double operator()() {
        t += 0x6d2b79f5u;
        uint32_t r = (t ^ (t >> 15)) * (1u | t);
        r = (r + (r ^ (r >> 7)) * (61u | r)) ^ r;
        return (r ^ (r >> 14)) / 4294967296.0;
    }
};
// V8 scales the arguments of Math.hypot before squaring. This matters
// for arc-length accumulation and the very last sample of the taper.
inline double length2(double x,double y) {
    const double m=std::max(std::abs(x),std::abs(y));
    if (!m) return 0;
    x/=m; y/=m;
    return std::sqrt(x*x+y*y)*m;
}
inline double uz(const N2& a, const N2& b) {
    return length2(a[0] - b[0], a[1] - b[1]);
}
struct Extra {
    double uc = 13, gez = 1, dal = 0;
    bool surek = false, ag = false, bos = false, kir = false;
    std::function<double(double)> pay{};
};
struct Curve {
    std::vector<N2> n;
    double w, D0, D1, fl, p;
    Extra extra;
};
struct Curves {
    std::vector<Curve> curves;
    void push(std::vector<N2> n, double w, double D0, double D1, double fl, double p, Extra extra = {}) {
        curves.push_back({std::move(n), w, D0, D1, fl, p, std::move(extra)});
    }
    void add(std::vector<N2> n, double w, double D0, double D1, double fl, double p, Extra extra = {}) {
        if (std::all_of(n.begin(), n.end(), [](auto point) { return point[0] > -100; }))
            push(std::move(n), w, D0, D1, fl, p, std::move(extra));
    }
};
void details(const BasYuz& y, Random& r, Curves& o);
Curves basEgrileri(const BasYuz& y);
} // namespace nobody::skin::wrinkles
