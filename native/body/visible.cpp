#include "giysi.hpp"
#include "head/head.hpp"
#include <cmath>
#include <numbers>

namespace nobody::body {
// src/giysi/yuzey.ts gorunenDeri. The coarse collar on the 58-year base
// decides which neck/shoulder triangles are visible, even at other ages.
std::vector<uint32_t> gorunenDeri(const Kafa& k, const std::vector<float>& P) {
    using std::numbers::pi;
    std::array<float,361> E{};
    std::array<double,A> t{}, f{};
    for (int i=0; i<A; ++i) {
        const int v = 3*(i+(YK+2)*A);
        const double x = P[v]-MB[0], y = P[v+1]-MB[1], z = P[v+2]-MB[2];
        t[i] = std::acos(y/head::hypot3(x,y,z));
        f[i] = std::atan2(x,z);
    }
    for (int q=0; q<=360; ++q) {
        const double a = (q-180)*pi/180;
        double best = 9;
        for (int i=0; i<A; ++i) {
            double u = std::abs(f[i]-a);
            if (u>pi) u = 2*pi-u;
            if (u<best) { best=u; E[q]=float(t[i]); }
        }
    }
    std::vector<uint32_t> visible;
    visible.reserve(k.ucgen.size());
    for (size_t i=0; i<k.ucgen.size(); i+=3) {
        const auto p = k.ucgen[i];
        if (k.bolge[p]==22 || k.bolge[p]==15) {
            const double x=1000.*k.konum[3*p]-MB[0], y=1000.*k.konum[3*p+1]-MB[1],
                         z=1000.*k.konum[3*p+2]-MB[2];
            const int q = int(std::floor(std::atan2(x,z)*180/pi + 180.5));
            if (std::acos(y/head::hypot3(x,y,z)) > E[q]) continue;
        }
        visible.insert(visible.end(), k.ucgen.begin()+i, k.ucgen.begin()+i+3);
    }
    return visible;
}
}
