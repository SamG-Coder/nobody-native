// Direct port of src/goz/iris.ts. Noise and PRNG follow src/goz/olcu.ts.
// Math is performed in binary64. Round writes to the source's Float32Arrays
// and sequence random draws explicitly (argument order is unspecified in C++).
#include "iris.hpp"
#include "common.hpp"
#include <algorithm>
#include <cmath>
#include <numbers>
#include <utility>

namespace nobody::eyes {
namespace {
constexpr int W = 2048, H = 512;
constexpr double tau = 2 * std::numbers::pi, texel = tau / W;
constexpr double rp0 = 1.65, span = 5.9 - rp0;

// GRI_YESIL in src/goz/kisilik.ts (ADAM).
constexpr V3 grey{0.160, 0.158, 0.108}, amber{0.140, 0.102, 0.052};
constexpr double ringWeight = 0.90, innerDark = 0.28, edge = 0.02, edgeWidth = 1.00;
constexpr double fibres = 0.35, speckle = 0.24, gold = 0.24;
constexpr double stops[]{0.1, 0.28, 0.5, 0.7, 0.86};
constexpr V3 scales[]{{0.87, 0.80, 0.71}, {1.17, 1.20, 1.08}, {1.13, 1.35, 1.38},
                      {0.94, 1.01, 0.95}, {0.89, 0.82, 0.76}};

double radius(double rho) { return rp0 + rho * span; }
double clamp01(double a) { return std::clamp(a, 0., 1.); }
double smooth(double lo, double hi, double x) {
    const double t = clamp01((x-lo)/(hi-lo));
    return t * t * (3-2*t);
}
double blend(double a, double b, double t) { return a + (b-a)*t; }
double angleDiff(double a, double b) {
    const double d = (a-b)/tau;
    return (d - std::floor(d + 0.5)) * tau;
}
int wrap(int i, int size) { return (i % size + size) % size; }
int down(double x) { return static_cast<int>(std::floor(x)); }
int up(double x) { return static_cast<int>(std::ceil(x)); }

struct Random {
    uint32_t a;
    double operator()() {
        a += 0x6d2b79f5u;
        uint32_t t = (a ^ (a >> 15)) * (1u | a);
        t ^= t + (t ^ (t >> 7)) * (61u | t);
        return (t ^ (t >> 14)) / 4294967296.;
    }
    uint32_t seed() { return static_cast<uint32_t>((*this)() * 1e9); }
    double gaussian() {
        double magnitude = std::sqrt(-2 * std::log(1 - (*this)()));
        return magnitude * std::cos(tau * (*this)());
    }
};
struct Noise1 {
    int n;
    std::vector<float> samples;
    explicit Noise1(uint32_t seed, int length = 256) : n(length), samples(n) {
        Random r{seed};
        for (float& s : samples) s = static_cast<float>(r() * 2 - 1);
    }
    double operator()(double x) const {
        const int i = down(x);
        const double f = x - i, a = samples[wrap(i,n)], b = samples[wrap(i+1,n)];
        return a + (b-a)*f*f*(3-2*f);
    }
};
struct Noise2 {
    int w, h;
    std::vector<float> samples;
    Noise2(Random& seed, int cx, int cy) : w(cx), h(cy), samples(cx*cy) {
        Random r{static_cast<uint32_t>(seed() * 2147483648.)};
        for (float& s : samples) s = static_cast<float>(r() * 2 - 1);
    }
    double operator()(double t, double rho) const {
        const double x = t / tau * w, y = rho * h;
        const int i = down(x), j = down(y);
        double f = x-i, g = y-j;
        f = f*f*(3-2*f);
        g = g*g*(3-2*g);
        const int a = wrap(i,w), b = wrap(i+1,w), c = wrap(j,h)*w, d = wrap(j+1,h)*w;
        return (samples[c+a]*(1-f) + samples[c+b]*f)*(1-g)
             + (samples[d+a]*(1-f) + samples[d+b]*f)*g;
    }
};
struct Crypt { double t, p, a, b, d; };
struct Spot { double t, p, b; Noise1 g; };
}

Iris irisKur(bool left) {
    // ADAM.tohum, plus the per-eye offset from haritaIsi.
    Random r{581967u + (left ? 11u : 23u)};
    std::vector<float> C(W*H*3), Y(W*H);
    std::vector<Crypt> crypts;
    const Noise1 yakaG(r.seed(), 11), yakaI(r.seed(), 46);
    auto collarette = [&](double t) {
        return 0.30 + 0.055 * yakaG(t / tau * 11) + 0.018 * yakaI(t / tau * 46);
    };
    // Fuchs crypts, including the small pits along the gold band.
    for (int i=0, n=9+down(r()*5); i<n; ++i) {
        const double t = (i + 0.7*r()) / n * tau;
        crypts.push_back({t, collarette(t) + 0.06 + 0.10*r(), 0.15 + 0.28*r(),
                          0.08 + 0.10*r(), 0.07 + 0.05*r()});
    }
    for (int i=0, n=5+down(r()*4); i<n; ++i) {
        const double t = r()*tau;
        crypts.push_back({t, collarette(t) - 0.10*r() - 0.03, 0.08 + 0.10*r(),
                          0.05 + 0.05*r(), 0.05});
    }
    for (int i=0, n=14+down(r()*9); i<n; ++i) {
        crypts.push_back({r()*tau, 0.80 + 0.13*r(), 0.07 + 0.12*r(), 0.05 + 0.06*r(), 0.05});
    }
    for (int i=0; i<26; ++i) {
        const double t = (i + 0.8*r()) / 26 * tau;
        crypts.push_back({t, collarette(t) + 0.015 + 0.05*r(), 0.10 + 0.16*r(),
                          0.045 + 0.055*r(), 0.03 + 0.03*r()});
    }
    const Noise2 sway1(r,46,3), sway2(r,18,2), sway3(r,110,5);
    auto displace = [&](double t, double rho) {
        double q = t + 0.050*sway1(t,rho) + 0.045*sway2(t,rho) + 0.014*sway3(t,rho);
        const double m = radius(rho);
        for (const auto& c : crypts) {
            const double y = (rho - c.p) * span / c.a;
            if (std::abs(y)>1.6) continue;
            const double x = angleDiff(q,c.t) * m / c.b;
            if (std::abs(x)>=3) continue;
            const double g = std::exp(-1.2*y*y) * (1 - (y/1.6)*(y/1.6));
            q += (x>=0 ? 1 : -1) * c.b / m * g * std::exp(-0.9*std::abs(x))
                 * (1-std::abs(x)/3) * 0.95;
        }
        return q;
    };
    const double fill = 1.1 * (1-fibres);
    const Noise2 cloud(r,30,6), cloud2(r,120,18);
    for (int j=0; j<H; ++j) for (int i=0; i<W; ++i) {
        const double t = i*texel, rho = (j+0.5)/H;
        const double b = (0.62 + 0.25*cloud(t,rho) + 0.16*cloud2(t,rho))
                       * (1 + 0.7*(1-smooth(0.22,0.36,rho)));
        const int o = j*W+i;
        C[o*3  ] = static_cast<float>(grey[0]*(0.40+fill)*b);
        C[o*3+1] = static_cast<float>(grey[1]*(0.44+fill)*b);
        C[o*3+2] = static_cast<float>(grey[2]*(0.56+fill)*b);
        Y[o] = static_cast<float>(-0.07 + 0.012*cloud2(t,rho));
    }
    // Trace a fibre through the displacement field, preserving coverage at
    // oblique angles. Width and height are in mm.
    auto fibre = [&](double t0, double r0, double r1, double thickness, double height,
                     const V3& colour, double opacity, double variation) {
        const Noise1 g(r.seed()), g2(r.seed());
        const double frequency = 2+3*r(), phase = r()*50, row = span/H;
        const int start = std::max(0, down(r0*H));
        double last = 0;
        for (int j=start; j<H && j<r1*H; ++j) {
            const double rho = (j+0.5)/H, m = radius(rho);
            const double tip = smooth(r0,r0+0.07,rho) * (1-smooth(r1-0.12,r1,rho));
            const double c = displace(t0+variation*g(rho*frequency+phase),rho)/texel;
            const double slope = j==start ? 0 : std::min(6., std::abs(c-last));
            const double sec = std::hypot(1., slope*m*texel/row), aa = std::max(1.,slope);
            const double y0 = thickness * (0.75 + 0.35*g2(rho*5+phase)) * (0.35 + 0.65*tip)
                            * 0.5 / (m*texel) * sec;
            const double y = std::max(y0,0.75*aa), a0 = opacity*tip*std::min(1.,y0/y);
            const double shine = 1 + 0.35*g2(rho*9+phase+20);
            last = c;
            for (int i=up(c-y-aa); i<=c+y+aa; ++i) {
                const double u = (i-c)/y, cover = clamp01((1-std::abs(u))*y/aa+0.5);
                if (cover<=0) continue;
                const int o = j*W+wrap(i,W);
                const double pr = std::sqrt(std::max(0.,1-u*u)), a = a0*cover;
                const double k = (0.62 + 0.38*pr) * shine;
                for (int q=0; q<3; ++q)
                    C[o*3+q] = static_cast<float>(blend(C[o*3+q], colour[q]*k, a));
                Y[o] = static_cast<float>(std::max<double>(Y[o], blend(Y[o], Y[o]*0.45+height*pr, a)));
            }
        }
    };
    auto strandColour = [&](double k, double s) -> V3 {
        k = 1 + (k-1)*fibres;
        const double p = 1 + 0.30*fibres*r.gaussian();
        return {grey[0]*k*p*(1+0.10*s), grey[1]*k*p, grey[2]*k*p*(1-0.10*s)};
    };
    auto layer = [&](int n, double thickness, double height, double k, double opacity, double variation) {
        for (int i=0; i<n; ++i) {
            const double t = (i+r())/n*tau, y = collarette(t);
            const bool shortFibre = r()<0.35;
            const double b = shortFibre ? y + 0.5*r() : y - 0.02*r();
            const double s = shortFibre ? b + 0.25 + 0.45*r() : 0.97 + 0.12*r();
            const double value = k*(0.7+0.7*r());
            const auto c = strandColour(value, r.gaussian()*0.6);
            const double w = thickness*(0.6+0.9*r());
            fibre(t,b,std::min(1.12,s),w,height*(0.7+0.6*r()),c,opacity,variation);
            if (r()<0.30) {
                const double dt = 0.02+0.05*r();
                fibre(t+dt*(r()<0.5 ? -1 : 1),b+0.04,std::min(1.12,s),w*0.7,height*0.8,
                      c,opacity,variation*1.4);
            }
        }
    };
    layer(150,0.085,0.010,0.95,0.70,0.020);
    layer(230,0.050,0.035,1.35,0.72,0.022);
    layer(300,0.026,0.055,1.75,0.66,0.026);
    // Thin radial fibres at the pupil emerge beneath the collarette.
    for (int i=0; i<260; ++i) {
        const double t = (i+r())/260*tau;
        const double end = collarette(t)+0.02+0.06*r();
        const double thickness = 0.020+0.05*r(), height = 0.008+0.024*r();
        const auto c = strandColour(0.75+0.7*r(),0.6);
        fibre(t,0.005,end,thickness,height,c,0.30+0.35*r(),0.010);
    }
    // Interlaced broken rings of the collarette.
    for (int k=0; k<7; ++k) {
        const Noise1 g(r.seed(),60), v(r.seed(),24);
        const double dp = (k-3)*0.011;
        for (int i=0; i<W; ++i) {
            const double t = i*texel, visible = smooth(-0.05,0.6,v(t/tau*24));
            const double w = (0.018+0.022*std::abs(g(t/tau*60+9)))/span*H*(0.4+0.6*visible);
            const double c = (collarette(t)+dp+0.026*g(t/tau*60))*H;
            for (int j=up(c-w); j<=c+w; ++j) {
                if (j<0 || j>=H) continue;
                const double u = (j-c)/w, pr = std::sqrt(std::max(0.,1-u*u));
                const double a = 0.30*visible*clamp01((1-std::abs(u))*w);
                const int o = j*W+i;
                for (int q=0; q<3; ++q)
                    C[o*3+q] = static_cast<float>(blend(C[o*3+q],grey[q]*1.45*(0.6+0.4*pr),a));
                Y[o] = static_cast<float>(std::max<double>(Y[o], blend(Y[o],0.075*pr+0.01,a)));
            }
        }
    }
    // Depress and darken each crypt, leaving the displaced fibres around its rim.
    for (const auto& c : crypts) {
        const double ly = c.a/span*H, lx = c.b/(radius(c.p)*texel), cj = c.p*H, ci = c.t/texel;
        const Noise1 sk(r.seed(),9);
        for (int j=std::max(0,down(cj-ly*1.5)); j<H && j<cj+ly*1.5; ++j)
        for (int i=down(ci-lx*1.5); i<ci+lx*1.5; ++i) {
            const double u = (i-ci)/lx, v = (j-cj)/ly, a0 = std::atan2(v,u)/tau*9+9;
            const double d = std::pow(std::abs(u),1.3) + std::pow(std::abs(v),1.5) + 0.22*sk(a0);
            const double a = 1-smooth(0.45,1.0,d);
            if (a<=0) continue;
            const int o = j*W+wrap(i,W);
            for (int q=0; q<3; ++q)
                C[o*3+q] = static_cast<float>(C[o*3+q]*(1-0.30*a));
            Y[o] = static_cast<float>(blend(Y[o],-c.d,a));
        }
    }
    // Radial colour bands, pigment spots and the pupillary fringe.
    const Noise2 am(r,7,1), am2(r,38,3), kn(r,26,1), kn2(r,90,2), broad(r,5,4);
    const Noise1 fringe(r.seed(),52), fringe2(r.seed(),150);
    const Noise2 bn1(r,64,12), bn2(r,140,26);
    std::vector<Spot> spots;
    for (int i=0; i<(left ? 1 : 4); ++i)
        spots.push_back({r()*tau, 0.4+0.45*r(), 0.10+0.15*r(), Noise1(r.seed(),7)});
    for (int j=0; j<H; ++j) for (int i=0; i<W; ++i) {
        const double t = i*texel, rho = (j+0.5)/H, m = radius(rho);
        const int o = (j*W+i)*3;
        const double rk = rho + 0.13*am(t,0.3) + 0.06*am2(t,rho);
        const double L = (C[o]*0.3 + C[o+1]*0.6 + C[o+2]*0.1)
                       / (grey[0]*0.3 + grey[1]*0.6 + grey[2]*0.1);
        const double a = ringWeight*(1-smooth(0.16,0.52,rk));
        double cr = blend(C[o],amber[0]*L*1.12,a), cg = blend(C[o+1],amber[1]*L*1.22,a);
        double cb = blend(C[o+2],amber[2]*L*1.25,a);
        const double g = (1+0.16*broad(t,rho)) *
                         std::max(0.45,1+speckle*(1.1*bn1(t,rho)+0.9*bn2(t,rho)));
        cr *= g;
        cg *= g;
        cb *= g*(1+0.10*broad(t+1,rho))/(1+0.16*broad(t,rho));
        for (const auto& l : spots) {
            const double dx = angleDiff(t,l.t)*m, dy = (rho-l.p)*span;
            const double dist = std::hypot(dx,dy)/l.b;
            if (dist>1.41) continue;
            const double d = dist + 0.25*l.g(std::atan2(dy,dx)/tau*7+7);
            const double b = 0.75*(1-smooth(0.6,1.15,d));
            if (b>0) {
                cr = blend(cr,0.070*(0.5+L*0.5),b);
                cg = blend(cg,0.030*(0.5+L*0.5),b);
                cb = blend(cb,0.012*(0.5+L*0.5),b);
            }
        }
        const double y0 = collarette(t), d0 = rho-y0-0.05-0.05*bn1(t,0.5);
        const double d = d0/(d0>0 ? 0.10+0.05*kn(t,0.5) : 0.045);
        const double b = gold * std::exp(-d*d)
                         * smooth(-0.30,0.60,kn(t+0.4,0.5)+0.7*bn1(t+0.4,rho)+0.5*bn2(t,rho))
                         * (0.35+0.65*smooth(0.25,0.9,L));
        cr = blend(cr,0.240,b);
        cg = blend(cg,0.182,b);
        cb = blend(cb,0.066,b);
        const double s = 1+0.38*kn2(t,0.5)*(1-smooth(y0-0.06,y0+0.04,rho));
        cr *= s; cg *= s; cb *= s;
        const double dark = 1-innerDark*(1-smooth(0.03,0.26,rk));
        cr *= dark; cg *= dark; cb *= dark;
        const double end = (1-rho)*span;
        const double hk = 1-edge*(1-smooth(0.10,edgeWidth,end+0.16*kn(t,0)+0.07*kn2(t,0)));
        cr *= hk; cg *= hk*0.995; cb *= hk*1.01;
        int q = 0;
        while (q<3 && rho>stops[q+1]) ++q;
        const double f = smooth(stops[q],stops[q+1],rho+0.03*am2(t,rho));
        cr *= blend(scales[q][0],scales[q+1][0],f);
        cg *= blend(scales[q][1],scales[q+1][1],f);
        cb *= blend(scales[q][2],scales[q+1][2],f);
        const double start = rho*span;
        const double sk = 1-smooth(0.045,0.085,start-0.028*fringe(t/tau*52)-0.012*fringe2(t/tau*150));
        C[o]   = static_cast<float>(blend(cr,0.016,sk));
        C[o+1] = static_cast<float>(blend(cg,0.008,sk));
        C[o+2] = static_cast<float>(blend(cb,0.005,sk));
        Y[j*W+i] = static_cast<float>(blend(Y[j*W+i],0.035+0.02*fringe(t/tau*52),sk));
    }
    return finishIris(C,std::move(Y));
}
}
