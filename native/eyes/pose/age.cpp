#include "internal.hpp"
#include <span>
#include <stdexcept>

// src/goz/kapak_hedef.ts. The portrait measurements are screen-space
// offsets from the pupil in mm, ordered from the medial to the lateral
// corner. Each sample gives x, upper y and lower y.
namespace nobody::eyes::pose {
namespace {
using Pair = std::array<double,2>;
using Weights = std::array<double,4>;
using Line = std::span<const V3>;
constexpr V3 line8L[] = {
    {-14.4, -2.5, -2.9},
    {-12, -1.2, -3.5},
    {-10, -0.09, -3.65},
    {-8, 1.03, -4.05},
    {-6, 2.17, -4.45},
    {-4, 3, -4.85},
    {-2, 3.35, -5.15},
    {0, 3.45, -5.3},
    {2, 3.35, -5.25},
    {4, 2.9, -4.95},
    {6, 2.17, -4.2},
    {8, 1.08, -3.15},
    {10, -0.49, -2.25},
    {11.8, -1.65, -1.65}
};
constexpr V3 line8R[] = {
    {-12.4, -2, -2.3},
    {-11, -0.82, -2.9},
    {-10, -0.39, -3.15},
    {-8, 0.88, -3.55},
    {-6, 2.12, -3.95},
    {-4, 3.15, -4.45},
    {-2, 3.65, -4.85},
    {0, 3.8, -5.05},
    {2, 3.75, -5.15},
    {4, 3.4, -4.95},
    {6, 2.72, -4.4},
    {8, 1.93, -3.55},
    {10, 0.66, -2.35},
    {12, -1.3, -1.3}
};
constexpr V3 line24L[] = {
    {-16.8, -2.9, -3.2},
    {-14, -2, -3.5},
    {-12, -1.01, -3.5},
    {-10, 0.22, -3.7},
    {-8, 1.49, -4.1},
    {-6, 2.64, -4.6},
    {-4, 3.53, -5},
    {-2, 3.88, -5.3},
    {0, 3.88, -5.4},
    {2, 3.78, -5.3},
    {4, 3.28, -5},
    {6, 2.5, -4.25},
    {8, 1.37, -3.2},
    {10, -0.13, -2.3},
    {12, -1.5, -1.5}
};
constexpr V3 line24R[] = {
    {-15.5, -2.7, -2.9},
    {-14, -1.7, -3.2},
    {-12, -0.81, -3.3},
    {-10, 0.1, -3.5},
    {-8, 1.34, -3.7},
    {-6, 2.44, -4},
    {-4, 3.3, -4.4},
    {-2, 3.8, -4.75},
    {0, 3.95, -5},
    {2, 3.9, -5.2},
    {4, 3.6, -5.15},
    {6, 3, -4.75},
    {8, 2.22, -3.9},
    {10, 1.05, -3},
    {12.6, -1.1, -1.1}
};
constexpr V3 line90L[] = {
    {-16, -2.6, -2.9},
    {-12.4, -1.9, -2.8},
    {-10, -0.4, -3},
    {-8, 1.1, -3.6},
    {-6, 2.3, -4.3},
    {-4, 3, -4.9},
    {-2, 3.3, -5.2},
    {0, 3.3, -5.25},
    {2, 3.1, -5.1},
    {4, 2.5, -4.65},
    {6, 1.6, -4},
    {8, 0.3, -3.2},
    {10.9, -2.1, -2.1}
};
constexpr V3 line90R[] = {
    {-15.3, -2.9, -3},
    {-14, -2.6, -3.2},
    {-12, -1.9, -3.55},
    {-10, -1.2, -3.65},
    {-8, 0, -3.65},
    {-6, 1.3, -3.95},
    {-4, 2.3, -4.5},
    {-2, 2.75, -5.1},
    {0, 2.9, -5.4},
    {2, 2.8, -5.5},
    {4, 2.45, -5.45},
    {6, 1.7, -5},
    {8, 0.6, -4.2},
    {10, -1, -2.8},
    {11.5, -2.05, -2.05}
};
constexpr Line lines[4][2] = {
    {line8L,line8R}, {line24L,line24R}, {}, {line90L,line90R}
};

// Camera rotation used to take the original measurements.
Pair ekran(V3 p) {
    constexpr double x = 5 * std::numbers::pi / 180, y = -7 * std::numbers::pi / 180;
    const double cx = std::cos(x), sx = std::sin(x), cy = std::cos(y), sy = std::sin(y);
    return {cy*p[0] - sy*sx*p[1] + sy*cx*p[2], cx*p[1] + sx*p[2]};
}

double egri(Line line, double x, int a) {
    const int last = int(line.size()) - 1;
    int i = 0;
    while (i < last-1 && line[i+1][0] < x) ++i;
    const auto slope = [&](int k) {
        const auto& p = line[std::max(0,k-1)];
        const auto& q = line[std::min(last,k+1)];
        return (q[a] - p[a]) / (q[0] - p[0]);
    };
    const V3& b = line[i];
    const V3& c = line[i+1];
    const double h = c[0] - b[0], f = kis((x-b[0])/h), f2 = f*f, f3 = f2*f;
    return (2*f3 - 3*f2 + 1)*b[a] + (f3 - 2*f2 + f)*h*slope(i)
         + (3*f2 - 2*f3)*c[a] + (f3 - f2)*h*slope(i+1);
}

// Project both front and wet edges, then select the edge defining
// the visible aperture at each column. At 24 the lateral fold hides
// the wet edge for the outermost fourteen columns.
using Outline = std::array<std::array<Pair,2>,SUTUN>;
Outline cizgi(const Kurgu& k, const KapakHal& h, bool left, int outer) {
    const auto& T = k.tablo;
    const auto D = kolon(k,h);
    const double s = left ? 1 : -1;
    const V3 z = h.don[2];
    const Pair b = ekran(kat(z,10.4));
    const auto project = [&](int q) -> Pair {
        const double l = double(T[q]) + D[q], e = double(T[q+1]) + D[q+1];
        const double c = std::cos(e);
        const V3 d{c*std::sin(l)*s, std::sin(e), c*std::cos(l)};
        const double r = yuzeyR(nok(d,z)) + std::max(0.0,double(T[q+2]));
        const auto p = ekran(kat(d,r));
        return {(p[0]-b[0])*s, p[1]-b[1]};
    };
    Outline result{};
    for (int j=0; j<SUTUN; ++j) {
        for (int a=0; a<2; ++a) {
            const auto front = project(tb(0,a,j));
            const auto wet = project(tb(1,a,j));
            const bool visible = a ? front[1]>wet[1] : front[1]<wet[1];
            result[j][a] = j>SUTUN-1-outer || visible ? front : wet;
        }
    }
    return result;
}

// The source stores deltas and temporary edge tables in Float32Arrays.
float delta(float target, float base) {
    return float(double(target)-base);
}

Pair kapakPayi(const std::array<Kurgu,2>& base, const std::array<Kurgu,2>& target, int y) {
    constexpr Weights opening{9.2,9.2,9.1,8.4}, sag{0,0,0,-0.1};
    Pair o{}, f{};
    for (int a=0; a<2; ++a) {
        const int i = tb(0,a,36)+1;
        for (int g=0; g<2; ++g) {
            o[a] += base[g].tablo[i];
            f[a] += delta(target[g].tablo[i],base[g].tablo[i]);
        }
        o[a] *= 6.3;
        f[a] *= 6.3;
    }
    constexpr double upper = (0.42-0.50)/2, lower = ((-0.3-0.40)+(-0.3-0.30))/2;
    const double aperture = o[0]-o[1], a = sag[y] - f[1];
    const double d = (aperture-lower)*(1-upper/KAPALI)+opening[y]-opening[2];
    return {KAPALI*(1-d/(aperture+f[0]-f[1]-lower-a))-upper, a};
}
} // namespace

KapakHal yasHal(KapakHal h, const Weights& w, const Pair& pay) {
    const double dudak = 1.4*w[0] + 0.5*w[1] + 0.25*w[3];
    const double a = 1-h.kirp, ust = h.ust+(pay[0]-dudak)*a;
    const double g = std::min(1.0,5*(1-w[2]));
    const double kz = std::min(1.0,1-a+0.27*yum(0.5,0.76,1-a));
    const auto sonu58 = [](double f, double end) {
        return std::max(f,std::min(end,f+0.17*yum(0.62,0.9,f)));
    };
    const double f = ust/KAPALI;
    const double kapanis = KAPALI*std::max(0.0,
        std::min(1.09,f+0.27*yum(0.5,0.76,f)+0.06*yum(0.7,0.8,f))-f);
    h.altYay = w[0];
    h.altGul = w[2];
    h.pinar = 0;
    h.dudak = dudak;
    h.disKose = w[0]+w[1]+w[3];
    h.altDudak = 0.25*w[0]+0.30*w[1]+w[3];
    h.ust = ust+g*kapanis+(1-g)*(KAPALI*sonu58(f,1.06)-ust);
    if (h.kirp) h.kirp = g*kz*yum(0.3,0.95,kz)+(1-g)*sonu58(h.kirp,1);
    h.alt += pay[1]*a;
    const double closed = yum(0.62,1,h.kirp);
    if (closed>0) {
        h.alt = ara(h.alt,1.5,closed);
        h.altYan = ara(h.altYan,2.4,closed);
    }
    return h;
}

Pair fitTarget(const std::array<Kurgu,2>& base, std::array<Kurgu,2>& target, int y) {
    if (y!=0 && y!=1 && y!=3) throw std::invalid_argument("Expected eyelid age index 0, 1 or 3");
    const Pair pay = kapakPayi(base,target,y);
    Weights w{};
    w[y] = 1;
    constexpr int last = SUTUN-1;
    for (int g=0; g<2; ++g) {
        Kurgu k{};
        auto& T = k.tablo;
        T.resize(YAYT);
        const auto& ref = base[g].tablo;
        auto& out = target[g].tablo;
        for (int i=0; i<YAYT; ++i) T[i] = float(double(ref[i])+delta(out[i],ref[i]));
        const auto h = yasHal(portreHal(base[g].C,g==0),w,pay);
        const Line H = lines[y][g];
        for (int pass=0; pass<4; ++pass) {
            const auto C = cizgi(k,h,g==0,y==1 ? 14 : 0);
            const double x0 = std::min(C[0][0][0],C[1][0][0]);
            const double x1 = std::max(C[last][0][0],C[last-1][0][0]);
            for (int j=0; j<SUTUN; ++j) {
                for (int a=0; a<2; ++a) {
                    const auto [x,v] = C[j][a];
                    const int q = tb(a,1,j)+3;
                    const double ex = x<0 ? x*H.front()[0]/x0 : x*H.back()[0]/x1;
                    const double u = j>last-5 ? ara(ex,H.back()[0],(j-last+5)/5.0) : ex;
                    const double d = egri(H,u,a+1)-v, weight = yum(2,9,j);
                    T[q] = float(kis(T[q]+0.9*d*weight/12.4,-0.24*weight,0.24*weight));
                }
            }
            // Smooth each margin independently, then join the outer corner.
            for (int a=0; a<2; ++a) {
                std::array<double,SUTUN> B;
                for (int j=0; j<SUTUN; ++j) B[j] = T[tb(a,1,j)+3];
                for (int j=1; j<last; ++j)
                    T[tb(a,1,j)+3] = float(ara(B[j],(B[j-1]+B[j+1])/2,0.5));
            }
            for (int j=last-5; j<=last; ++j) {
                const int u = tb(0,1,j)+3, v = tb(1,1,j)+3;
                const double m = (double(T[u])+T[v])/2, weight = yum(5,0,last-j);
                T[u] = float(ara(T[u],m,weight));
                T[v] = float(ara(T[v],m,weight));
            }
        }
        // Restore the measured scale of irregularity on the fitted line.
        for (int a=0; a<2; ++a) {
            for (int j=0; j<SUTUN; ++j) {
                const double x = 12.0*T[tb(0,a,j)], f = 1.7*y + 2.9*g + 4.1*a;
                const double wave = 0.5*std::sin(1.7*x+f) + 0.35*std::sin(3.1*x+2.3*f)
                                  + 0.2*std::sin(5.1*x+3.7*f);
                const int q = tb(a,1,j)+3;
                out[q] = float(T[q]+((a ? 0.11 : 0.055)/12.4)*yum(4,12,j)*yum(2,10,last-j)*wave);
            }
        }
    }
    return pay;
}
} // namespace nobody::eyes::pose
