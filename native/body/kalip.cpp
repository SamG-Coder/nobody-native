#include "kalip.hpp"
#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace nobody::body {
namespace {
constexpr double PI = std::numbers::pi;
constexpr int NB = A - NF;
constexpr int HA = 8, AW = 121, AH = 56;

double length(V2 a, V2 b) {
    const double x = a[0] - b[0], y = a[1] - b[1];
    return std::sqrt(x*x + y*y);
}

// Match V8 Math.hypot's scaled sum of squares. Tiny changes to cumulative
// arc length move points at the two symmetry axes away from zero.
double hypot2(double x, double y) {
    const double scale = std::max(std::abs(x),std::abs(y));
    if (!scale) return 0;
    x /= scale; y /= scale;
    return std::sqrt(x*x+y*y)*scale;
}

// The collar is a half ellipse at the front and a flatter power curve at
// the back. Sample by arc length so that the stitched seam has even tension.
struct CollarPoint { V2 p; double t, L; };
std::vector<CollarPoint> egri(double yari, double h, double exponent, int n) {
    constexpr int M = 2000;
    auto point = [=](double t) -> V2 {
        return {yari * std::cos(t), h * std::pow(std::sin(t), exponent)};
    };
    std::array<double, M + 1> L{};
    V2 a = point(0);
    for (int k = 1; k <= M; ++k) {
        auto b = point(double(k)/M * PI);
        L[k] = L[k-1] + hypot2(a[0]-b[0], a[1]-b[1]);
        a = b;
    }
    int k = 0;
    std::vector<CollarPoint> result;
    result.reserve(n + 1);
    for (int i = 0; i <= n; ++i) {
        const double arc = double(i)/n * L[M];
        while (k < M-1 && L[k+1] < arc) ++k;
        const double step = L[k+1] - L[k];
        const double t = (k + (arc - L[k])/(step ? step : 1.0))/M * PI;
        result.push_back({point(t), t, arc});
    }
    return result;
}
} // namespace

double uzak(double j) {
    const double x = (j-YK)/(R-1-YK);
    return UC * (.4*x + .6*x*x);
}

double uzakC(double j) {
    const double x = std::max(0.0, (j-YK)/(R-1-YK));
    return uzak(j) * (.64 + .66*std::pow(x, 4));
}

Kalip::Kalip(const Kumas& kumas, double (*distance)(double)) : K(kumas), uz(distance) {
    const auto& yaka = K.yaka;
    const double eg = K.omuzEgim*PI/180;
    const auto O = egri(yaka.yari, yaka.on, 1, NF);
    const auto S = egri(yaka.yari, yaka.arka, .8, NB);

    // Two independent 2D panels. Shoulder seams share simulation particles
    // but have different pattern positions on the front and back.
    for (bool on : {false, true}) {
        flat[on].resize((A+1)*R);
        for (int i = on ? 0 : NF; i <= (on ? NF : A); ++i) {
            const auto& q = on ? O[i] : S[A-i];
            const double d = eg + (PI-2*eg)*(.6*(q.t/PI) + .4*(.5-.5*std::cos(q.t)));
            const double dx = std::cos(d), dy = std::sin(d);
            for (int j = YK; j < R; ++j)
                flat[on][j*(A+1)+i] = {q.p[0]+uz(j)*dx, q.p[1]+uz(j)*dy};
        }
    }
    for (int i = 0; i < A; ++i) {
        const double a = i < NF ? O[i].L : S[A-i].L;
        const double b = i < NF ? O[i+1].L : S[A-i-1].L;
        yol[i+1] = float(yol[i] + std::abs(b-a));
        const double x = i+.5, angle = x < NF ? x/NF*PI : PI+(x-NF)/NB*PI;
        const double c = std::cos(angle), s = std::sin(angle);
        pay[i] = yaka.boy[c>0 ? 1 : 0]*c*c + yaka.boy[s>0 ? 2 : 3]*s*s;
    }

    // Separate seeded stretch fields on the two panels. Rounding each grid
    // sample to float before interpolation mirrors the Float32Array writes.
    Zar random{K.tohum + 7};
    std::array<std::array<double, 4>, 14> waves;
    for (auto& wave : waves) {
        const double angle = (random()-.5)*1.6;
        const double period = 34+50*random();
        wave = {std::cos(angle)/period, std::sin(angle)/period,
                random()*2*PI, .6+.8*random()};
    }
    for (int panel = 0; panel < 2; ++panel) {
        auto& field = tab[panel];
        field.resize(AW*AH);
        for (int j = 0; j < AH; ++j) for (int i = 0; i < AW; ++i) {
            const double x = (i-60)*HA, y = j*HA;
            double t = 0;
            for (int c = 7*panel; c < 7*panel+7; ++c) {
                const auto& w = waves[c];
                t += w[3]*std::sin(2*PI*(w[0]*x+w[1]*y)+w[2]);
            }
            field[j*AW+i] = float(std::max(0.0, .15+.32*t));
        }
    }
}

V2 Kalip::yer(int i, int j, bool on) const {
    return flat[on][j*(A+1)+i];
}

double Kalip::yakaBoy(int i, int j) const {
    i = ((i%A) + A)%A;
    return (double(yol[i+1])-yol[i]) * (pay[i] + (1-pay[i])*std::pow(double(j)/YK, 1.3));
}

double Kalip::alan(double x, double y, bool on) const {
    const auto& T = tab[on ? 0 : 1];
    const double u = std::clamp(x/HA+60, 0.0, AW-1.001);
    const double v = std::clamp(y/HA, 0.0, AH-1.001);
    const int i = int(u), j = int(v), k = j*AW+i;
    const double a = u-i, b = v-j;
    return (T[k]*(1-a)+T[k+1]*a)*(1-b) + (T[k+AW]*(1-a)+T[k+AW+1]*a)*b;
}

double Kalip::fazla(V2 p, V2 q, bool on, int j, double es) const {
    if (es == 0) return 1;
    const double x = (p[0]+q[0])/2, y = (p[1]+q[1])/2;
    const double l = length(p,q), ex = std::abs(p[0]-q[0])/(l ? l : 1.0);
    const double r = uz(j), a = std::min(1.0,r/25)*alan(x,y,on);
    return 1 + es*(K.esne[0]*a*ex + K.esne[1]*a*(1-ex) + K.esne[2]*ex*std::exp(-r/22));
}

Kisit Kalip::kisit(int st, double es) const {
    if (st != 1 && st != 2 && st != 4)
        throw std::invalid_argument("cloth constraint stride must be 1, 2 or 4");
    const int a = A/st, r = (R-1)/st+1, y = YK/st;
    Kisit out;
    const int count = (6*r-5)*a;
    out.ij.reserve(2*count);
    out.boy.reserve(count); out.k.reserve(count); out.kb.reserve(count);
    auto add = [&](int p, int q, double l, double s, double t) {
        out.ij.push_back(uint16_t(p)); out.ij.push_back(uint16_t(q));
        out.boy.push_back(float(l)); out.k.push_back(float(s)); out.kb.push_back(float(t));
    };
    auto no = [a](int i, int j) { return (i+a)%a + j*a; };
    auto yk = [&](int i, int j) {
        double t = 0;
        for (int c = 0; c < st; ++c) t += yakaBoy(i*st+c, j*st);
        return t;
    };
    auto width = [&](int i, int j) {
        i = ((i%a)+a)%a;
        if (j < y) return yk(i,j);
        const bool front = i*st < NF;
        auto p = yer(i*st, j*st, front), q = yer((i+1)*st, j*st, front);
        return length(p,q)*(j == y ? 1.0 : fazla(p,q,front,j*st,es));
    };
    auto height = [&](int i, int j) {
        if (j < y) return K.yaka.bant/y;
        i = (i+a)%a;
        const bool front = i*st < NF;
        return (uz((j+1)*st) - uz(j*st)) *
            fazla(yer(i*st,j*st,front), yer(i*st,(j+1)*st,front), front, j*st, es);
    };

    // Keep the original iteration order. The PBD solve alternates traversing
    // this exact list forward and backward on successive substeps.
    for (int j = 0; j < r; ++j) for (int i = 0; i < a; ++i)
        add(no(i,j), no(i+1,j), width(i,j), 1, .6);
    for (int j = 0; j < r-1; ++j) for (int i = 0; i < a; ++i)
        add(no(i,j), no(i,j+1), height(i,j), 1, j < y ? .8 : .5);
    for (int j = 0; j < r-1; ++j) for (int i = 0; i < a; ++i) for (int c : {0,1}) {
        double l;
        if (j < y) {
            l = hypot2((yk(i,j)+yk(i,j+1))/2, K.yaka.bant/y);
        } else {
            const bool front = i*st < NF;
            auto p = yer((i+c)*st,j*st,front), q = yer((i+1-c)*st,(j+1)*st,front);
            l = length(p,q)*fazla(p,q,front,j*st,es);
        }
        add(no(i+c,j), no(i+1-c,j+1), l, j < y ? .6 : .35, j < y ? .4 : .1);
    }
    // Bending acts only under compression.
    for (int j = 0; j < r; ++j) for (int i = 0; i < a; ++i)
        add(no(i-1,j), no(i+1,j), width(i-1,j)+width(i,j), 0, j <= y ? K.yaka.sert : K.sert);
    for (int j = 1; j < r-1; ++j) for (int i = 0; i < a; ++i)
        add(no(i,j-1), no(i,j+1), height(i,j-1)+height(i,j), 0, j < y ? .6 : j == y ? .15 : K.sert);
    return out;
}

namespace {
// src/giysi/dik.ts. Low-pass the neckline, then spread collision corrections
// over the collar so the edge of the band stays smooth.
void yakaDuz(std::vector<float>& P, const Beden& body, int H, double clearance) {
    constexpr int GEC = 7, YAY = 6;
    std::array<double,A> push{};
    std::array<double,3*A> direction{};
    auto filter = [](const std::array<double,A>& x, bool useMax) {
        std::array<double,A> result;
        for (int i = 0; i < A; ++i) {
            double u = 0;
            for (int k = -YAY; k <= YAY; ++k) {
                const double value = x[(i+k+A)%A];
                u = useMax ? std::max(u, value) : u+value;
            }
            result[i] = useMax ? u : u/(2*YAY+1);
        }
        return result;
    };
    std::vector<V3> coefficients(2*H+1);
    for (int pass = 0; pass < 3; ++pass) for (int j = 0; j <= YK+GEC; ++j) {
        const double u = double(std::max(0,j-YK))/(GEC+1);
        const double weight = 1-u*u*(3-2*u);
        const int offset = 3*j*A;
        std::fill(coefficients.begin(), coefficients.end(), V3{});
        for (int i = 0; i < A; ++i) for (int k = 0; k <= H; ++k) {
            const double f = 2*PI*k*i/A, c = std::cos(f), d = std::sin(f);
            for (int e = 0; e < 3; ++e) {
                const double x = double(P[offset+3*i+e])*(k ? 2 : 1)/A;
                coefficients[2*k][e] += x*c;
                if (k) coefficients[2*k-1][e] += x*d;
            }
        }
        for (int i = 0; i < A; ++i) {
            const int v = offset+3*i;
            for (int e = 0; e < 3; ++e) {
                double x = coefficients[0][e];
                for (int k = 1; k <= H; ++k) {
                    const double f = 2*PI*k*i/A;
                    x += coefficients[2*k][e]*std::cos(f) + coefficients[2*k-1][e]*std::sin(f);
                }
                P[v+e] = float(P[v+e] + weight*(x-P[v+e]));
            }
            std::array<double,4> s;
            yokla(body, P[v], P[v+1], P[v+2], s);
            push[i] = std::max(0.0, clearance-s[0]);
            for (int e = 0; e < 3; ++e) direction[3*i+e] = s[1+e];
        }
        const auto e = filter(filter(filter(filter(push,true),true),false),false);
        for (int i = 0; i < 3*A; ++i)
            P[offset+i] = float(P[offset+i] + e[i/3]*direction[i]);
    }
}
} // namespace

Dikilmis dik(const Kumas& K, const Kafa& K58) {
    Dikilmis out;
    out.ucgen = bedenUcgen(K58);
    out.beden = bedenKur(K58.konum, out.ucgen);
    out.P = oturt(K, out.beden, Kalip(K));
    if (K.yaka.duz) yakaDuz(out.P, out.beden, K.yaka.duz, K.yaka.kalin/2+.25);
    return out;
}

Dikilmis dik(const Kafa& K58) {
    return dik(TISORT, K58);
}

std::vector<float> oturtChild(const Beden& child) {
    // src/giysi/cocuk_dik.ts. The child's anchor points are measured in a
    // translated head frame. Undo that offset after draping and smoothing.
    constexpr V3 shift{0, -59, -.75};
    constexpr double bx = 129.4, by = -169.9, bz = -16.3, br = 39.1;
    constexpr double kx = 130.5, kz = -15.5, cy = -133.8, cz = -51.1, dy = -155, dz = -34.1;
    Aski aski{{{
        {30,cy+47,-40}, {72,cy+34,cz+1}, {92,dy+42,dz-1}, {bx-1,by+36,bz-2},
        {bx+17,by+20,bz}, {bx+br+1,by,bz+2}, {bx+br+6,by-37,bz+4}, {kx+br,-370,kz-2}
    }}, .76, 3};
    for (auto& p : aski.OMUZ) for (int c = 0; c < 3; ++c) p[c] += shift[c];
    auto P = oturt(COCUK, child, Kalip(COCUK, uzakC), aski);
    yakaDuz(P, child, COCUK.yaka.duz, COCUK.yaka.kalin/2+1.5);
    for (int i = 0; i < 3*N; ++i) P[i] = float(P[i]-shift[i%3]);
    return P;
}
} // namespace nobody::body
