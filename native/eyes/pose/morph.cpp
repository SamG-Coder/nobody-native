#include "internal.hpp"

namespace nobody::eyes::pose {
namespace {
// Age corrections from kurgu in src/goz/kapak_oynat.ts. The sockets use mm
// and the angular coordinates and radii are stored in Float32Arrays. Keep
// the intermediate arithmetic in double and round at the same writes.
using Columns = std::array<double, SUTUN>;
using Point = std::array<double, 2>;

double surfaceRadius(const Zemin& z, size_t i) {
    return yuzeyR(std::cos(double(z.la[i])) * std::cos(double(z.be[i])));
}

double distance(const Zemin& z, size_t a, size_t b) {
    return boy({z.P[3*a] - z.P[3*b], z.P[3*a+1] - z.P[3*b+1], z.P[3*a+2] - z.P[3*b+2]});
}

void smooth(Columns& d, int passes) {
    for (int pass = 0; pass < passes; ++pass) {
        const Columns prev = d;
        for (int j = 0; j < SUTUN; ++j) {
            d[j] = (prev[std::max(0,j-1)] + 2*prev[j] + prev[std::min(SUTUN-1,j+1)]) / 4;
        }
    }
}

double sample(const Columns& d, double u) {
    const double q = kis(u, 0, SUTUN - 1.001);
    const int j = int(q);
    return ara(d[j], d[j+1], q-j);
}

// The inside of the upper lid follows its front edge at the tear duct.
void alignUpperRim(Zemin& z, double age) {
    Columns d{};
    for (int j = 0; j < SUTUN; ++j) {
        d[j] = std::max(0.0, double(z.be[z.uo[j]]) - z.be[z.ua[j]]) * yum(1,5,j) * (1-yum(20,30,j))
             + (age < 16 ? 0.12*yum(4,8,j)*(1-yum(14,22,j)) : 0);
    }
    smooth(d,3);
    for (size_t i = 0; i < z.s.size(); ++i) {
        if (z.icte[i] && z.ust[i]) z.be[i] = float(z.be[i] + z.k_[i]*sample(d,z.u[i]));
    }
}

// Measure the apparent width against the projected wet edge after seating
// the back rim on the eyeball. Lift the front edge in four passes.
void alignLowerRim(Zemin& z, double age, const std::vector<float>& oturan) {
    const double limit = age > 58 ? 0.95 : 0.75;
    const double sd = std::sin(0.05), cd = std::cos(0.05);
    const auto project = [&](uint32_t v, double offset, double radius) -> Point {
        const double b = z.be[v] + offset, a = z.la[v];
        const double depth = radius * std::cos(b) * std::cos(a);
        return {radius*std::cos(b)*std::sin(a), radius*std::sin(b)*cd - depth*sd};
    };
    std::array<Point,SUTUN> back{};
    for (int j = 0; j < SUTUN; ++j) {
        const auto v = z.aa[j];
        const double r = z.r[v];
        back[j] = project(v,0,ara(r,std::min(r,surfaceRadius(z,v)+0.04),oturan[v]));
    }
    Columns d{};
    for (int pass = 0; pass < 4; ++pass) {
        for (int j = 0; j < SUTUN; ++j) {
            const auto v = z.ao[j];
            const Point f = project(v,d[j],z.r[v]);
            double nearest = 99, side = 1;
            for (int i = 0; i+1 < SUTUN; ++i) {
                const auto& a = back[i];
                const double x = back[i+1][0]-a[0], y = back[i+1][1]-a[1], den = x*x+y*y;
                const double g = kis(((f[0]-a[0])*x + (f[1]-a[1])*y) / (den == 0 ? 1 : den));
                const double px = a[0]+g*x-f[0], py = a[1]+g*y-f[1];
                const double scale = std::max(std::abs(px), std::abs(py));
                const double len = scale == 0 ? 0 :
                    std::sqrt((px/scale)*(px/scale)+(py/scale)*(py/scale))*scale;
                if (len < nearest) {
                    nearest = len;
                    side = py >= 0 ? 1 : -1;
                }
            }
            d[j] += std::max(0.0,nearest*side-limit) / z.r[v];
        }
    }
    smooth(d,6);
    for (int j = 0; j < SUTUN; ++j) {
        d[j] = std::min(d[j],0.16) * yum(3,8,j) * yum(2,8,SUTUN-1-j);
    }
    for (size_t i = 0; i < z.s.size(); ++i) {
        if (!z.ust[i] && z.s[i] < 5 && (!z.icte[i] || z.k_[i] < 1)) {
            const double weight = z.icte[i] ? 1.0-z.k_[i] : 1-yum(0.3,5,z.s[i]);
            z.be[i] = float(z.be[i] + sample(d,z.u[i])*weight);
        }
    }
}

// Prevent inner surfaces from extending beyond the line of the wet rim.
std::vector<float> seatInterior(Zemin& z, bool child) {
    const size_t n = z.s.size();
    std::vector<uint8_t> rim(n);
    std::vector<float> depth(n);
    for (auto i : z.ua) rim[i] = 1;
    for (auto i : z.aa) rim[i] = 1;
    for (size_t i = 0; i < n; ++i) {
        if (!z.icte[i] || z.k_[i] != 1) continue;
        const auto& h = z.ust[i] ? z.ua : z.aa;
        const int c = int(std::round(kis(z.u[i],0,SUTUN-1)));
        const auto v = h[c], f = (z.ust[i] ? z.uo : z.ao)[c];
        const double ic = rim[i] ? 0 : std::max(0.0,-z.s[i] -
            std::max(0.3,std::min(c > 40 ? -double(z.s[v]) : 99.0,distance(z,v,f))));
        depth[i] = float(ic);
        double pay = 0.03*kis((-z.s[i]-1.8)/2);
        if (child && ic > 0) {
            // A folded rim can intersect a longitude more than once.
            const double x = z.la[i], y = z.u[i];
            std::optional<double> best;
            for (int j = 0; j+1 < SUTUN; ++j) {
                const double a = z.la[h[j]], b = z.la[h[j+1]];
                if (a != b && (a-x)*(b-x) <= 0) {
                    const double q = j + (x-a)/(b-a);
                    if (!best || std::abs(q-y) < std::abs(*best-y)) best = q;
                }
            }
            if (best) z.u[i] = ara(y,*best,kis(ic/0.4));
            pay = std::max(pay,0.03*kis(ic/1.5));
        }
        const double q = kis(z.u[i],0,SUTUN-1.001);
        const int j = int(q);
        const double b = ara(z.be[h[j]],z.be[h[j+1]],q-j);
        z.be[i] = float(z.ust[i] ? std::max(double(z.be[i]),b+pay) : std::min(double(z.be[i]),b-pay));
        if (ic > 0) z.la[i] = float(ara(z.la[i],ara(z.la[h[j]],z.la[h[j+1]],q-j),yum(48,60,q)*yum(0,0.5,ic)));
    }
    return depth;
}

// At 24 the upper fold is represented in the skin texture. Relax it across
// the mesh while retaining the actual thickness of the front edge.
void relaxUpperFold(Zemin& z, double gc) {
    const size_t n = z.s.size();
    const auto& bas = z.T.bas;
    const auto& kom = z.T.kom;
    std::vector<float> w(n);
    for (size_t i = 0; i < n; ++i) {
        if (z.ust[i] && !z.icte[i] && !z.kenar[i]) {
            w[i] = float(gc*yum(0.5,1.6,z.s[i])*(1-yum(8,12,z.s[i])));
        }
    }
    auto X = z.P;
    for (int pass = 0; pass < 28; ++pass) {
        auto Y = X;
        for (size_t i = 0; i < n; ++i) {
            if (w[i] <= 0) continue;
            for (int a = 0; a < 3; ++a) {
                double sum = 0;
                for (auto q = bas[i]; q < bas[i+1]; ++q) sum += X[3*kom[q]+a];
                Y[3*i+a] += 0.6*w[i]*(sum/(bas[i+1]-bas[i])-X[3*i+a]);
            }
        }
        X.swap(Y);
    }
    for (size_t i = 0; i < n; ++i) {
        if (w[i] <= 0) continue;
        const double radius = boy({X[3*i],X[3*i+1],X[3*i+2]});
        z.la[i] = float(std::atan2(X[3*i],X[3*i+2]));
        z.be[i] = float(std::asin(X[3*i+1]/radius));
        const double q = kis(z.u[i],0,SUTUN-1.001);
        const int j = int(q);
        const auto a = z.uo[j], b = z.uo[j+1];
        const double thickness = ara(z.r[a]-surfaceRadius(z,a), z.r[b]-surfaceRadius(z,b), q-j);
        z.r[i] = float(std::max(radius,surfaceRadius(z,i) + std::max(1.75,thickness)*std::min(1.0,2.0*w[i])));
    }
}

// At 8 smooth the dimple above the tear duct. These sweeps are in place,
// unlike the two-buffer relaxation used for the upper fold.
void relaxInnerCorner(Zemin& z) {
    const size_t n = z.s.size();
    const auto& bas = z.T.bas;
    const auto& kom = z.T.kom;
    auto X = z.P;
    std::vector<float> w(n), g(kom.size());
    for (size_t i = 0; i < n; ++i) {
        if (z.icte[i] || z.kenar[i]) continue;
        w[i] = float(yum(0.1,1,z.s[i]) * (1-yum(3,7,distance(z,i,z.uo[0]))));
        if (w[i] <= 0.01) continue;
        double total = 0;
        for (auto q = bas[i]; q < bas[i+1]; ++q) {
            const double weight = 1/(0.05+distance(z,i,kom[q]));
            total += weight; // Typed array assignment evaluates to the unrounded value.
            g[q] = float(weight);
        }
        for (auto q = bas[i]; q < bas[i+1]; ++q) g[q] = float(g[q]/total);
    }
    for (int pass = 0; pass < 60; ++pass) {
        for (size_t i = 0; i < n; ++i) {
            if (w[i] <= 0.01) continue;
            V3 average{};
            for (auto q = bas[i]; q < bas[i+1]; ++q) {
                for (int a = 0; a < 3; ++a) average[a] += g[q]*X[3*kom[q]+a];
            }
            for (int a = 0; a < 3; ++a) X[3*i+a] += 0.7*w[i]*(average[a]-X[3*i+a]);
        }
    }
    for (size_t i = 0; i < n; ++i) {
        if (w[i] <= 0.01) continue;
        z.r[i] = float(boy({X[3*i],X[3*i+1],X[3*i+2]}));
        z.la[i] = float(std::atan2(X[3*i],X[3*i+2]));
        z.be[i] = float(std::asin(X[3*i+1]/z.r[i]));
    }
}
} // namespace

std::vector<float> revise(Zemin& z, double age, bool left, const std::vector<float>& oturan, bool alternate) {
    const V3 ref = left ? V3{32.4,16.5,74.47} : V3{-31.39,15.22,74.7};
    const double offset = boy(cik(kat(z.C,1000),ref));
    std::vector<float> depth;
    if (alternate) {
        alignUpperRim(z,age);
        alignLowerRim(z,age,oturan);
        depth = seatInterior(z,offset > 3);
    }
    const double gc = yum(0.3,1,offset)*(1-yum(2,4,offset));
    if (gc > 0) relaxUpperFold(z,gc);
    if (alternate && offset > 4) relaxInnerCorner(z);
    return depth;
}
} // namespace nobody::eyes::pose
