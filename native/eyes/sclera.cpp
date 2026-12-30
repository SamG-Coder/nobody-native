// src/goz/{damar,olcu,harita,kisilik}.ts and the material portions of goz.wgsl.
#include "sclera.hpp"
#include "head/head.hpp"
#include <algorithm>
#include <cmath>
#include <numbers>

namespace nobody::eyes {
namespace {
using std::abs;
using std::clamp;
using std::cos;
using std::exp;
using std::floor;
using std::max;
using std::min;
using std::numbers::pi;
using std::sin;
using std::sqrt;
using head::yum;

constexpr int N = 2048, Y = N / 4;
constexpr double radius = 11.6, extent = 18;
const double limbus = radius * std::asin(6 / radius);

double saturate(double t) { return clamp(t,0.,1.); }
double mix(double a, double b, double f) { return a + (b - a) * f; }
double square(double v) { return v*v; }
double norm(double a, double b) {
    const double m = max(abs(a), abs(b));
    return m == 0 ? 0 : sqrt(square(a/m) + square(b/m)) * m;
}
double weighted(std::array<double,4> w, std::array<double,4> v) {
    return w[0]*v[0] + w[1]*v[1] + w[2]*v[2] + w[3]*v[3];
}
V3 unit(V3 p) {
    const double d = sqrt(square(p[0]) + square(p[1]) + square(p[2]));
    return {p[0]/d,p[1]/d,p[2]/d};
}

// olcu.ts rasgele and gauss. Each random call is sequenced explicitly,
// including both draws of the Box-Muller transform.
struct Mulberry {
    uint32_t state;
    double operator()() {
        state += 0x6d2b79f5u;
        uint32_t t = (state ^ (state >> 15)) * (1u | state);
        t ^= t + (t ^ (t >> 7)) * (61u | t);
        return (t ^ (t >> 14)) / 4294967296.;
    }
    double gaussian() {
        const double a = sqrt(-2 * std::log(1 - (*this)()));
        return a * cos(2*pi*(*this)());
    }
};

struct Mottling {
    std::array<float,64*64> table;
    explicit Mottling(uint32_t seed) {
        Mulberry r{seed};
        for (auto& v : table) v = float(2*r() - 1);
    }
    double operator()(double x, double y) const {
        const int i = int(floor(x)), j = int(floor(y));
        const double f = yum(0,1,x-i), g = yum(0,1,y-j);
        const int a = i & 63, b = (i+1) & 63, c = (j & 63)*64, d = ((j+1) & 63)*64;
        return (table[c+a]*(1-f) + table[c+b]*f)*(1-g)
             + (table[d+a]*(1-f) + table[d+b]*f)*g;
    }
};

// olcu.ts boylar. Match the unsigned byte box filter at every level.
Sclera::Mips mips(std::vector<uint8_t> first, int width, int channels) {
    Sclera::Mips chain;
    chain.push_back(std::move(first));
    for (int w = width; w > 1; w >>= 1) {
        std::vector<uint8_t> next(w*w/4*channels);
        const auto& a = chain.back();
        for (int y = 0; y < w/2; ++y) for (int x = 0; x < w/2; ++x) {
            for (int k = 0; k < channels; ++k) {
                const int i = (y*w+x)*2*channels+k, j = i+w*channels;
                next[(y*(w/2)+x)*channels+k] =
                    uint8_t((a[i]+a[i+channels]+a[j]+a[j+channels]+2) >> 2);
            }
        }
        chain.push_back(std::move(next));
    }
    return chain;
}

// The source draws three independent optical-depth layers, stored in Float32
// at 2048, 512 and 128 pixels. Compositing in this pass uses maximum coverage.
struct Vessels {
    static constexpr int sizes[] = {N,Y,N/16};
    static constexpr double blur[] = {0,0.07,0.30};
    std::array<std::vector<float>,3> depth;
    int steps = 0;
    Mulberry random;

    explicit Vessels(uint32_t seed) : random{seed ^ 0x5a17u} {
        for (int k = 0; k < 3; ++k) depth[k].resize(sizes[k]*sizes[k]);
        roots(2,8,0.22,0.7);
        roots(1,12,0.075,0.7);
        roots(0,11,0.075,0.85);
        roots(0,12,0.032,0.55);
        // Short loops beside the limbus.
        for (int i = 0; i < 64; ++i) {
            const double a = random()*2*pi;
            const double q = limbus + 0.9 + 0.6*random();
            if (abs(sin(a)) < 0.9 || random() < 0.5) {
                const double angle = a + pi + random.gaussian()*0.8;
                const double diameter = 0.017 + 0.008*random();
                path(0,q*cos(a),q*sin(a),angle,diameter,0.36,1.6,3);
            }
        }
    }

    void draw(int k, double x0, double y0, double x1, double y1, double diameter,
              double strength) {
        auto& layer = depth[k];
        const int m = sizes[k];
        const double pk = m/(2*extent), width = norm(diameter/2,blur[k]), r = width*pk;
        const double g = strength*min(1.,diameter/2/width*1.6);
        const double ax = (x0+extent)*pk, ay = (y0+extent)*pk;
        const double dx = (x1-x0)*pk, dy = (y1-y0)*pk;
        const double l = dx*dx + dy*dy, pad = r*1.7+1.2;
        const int j0 = max(0,int(floor(min(ay,ay+dy)-pad)));
        const int i0 = max(0,int(floor(min(ax,ax+dx)-pad)));
        const int j1 = min(m-1,int(floor(max(ay,ay+dy)+pad)));
        const int i1 = min(m-1,int(floor(max(ax,ax+dx)+pad)));
        for (int j = j0; j <= j1; ++j) for (int i = i0; i <= i1; ++i) {
            const double t = saturate(((i-ax)*dx+(j-ay)*dy)/(l ? l : 1.));
            const double d = norm(i-ax-t*dx,j-ay-t*dy);
            const double value = blur[k] > 0 ? exp(-1.6*d*d/(r*r)) :
                r < 0.7 ? max(0.,1-d/1.2)*r/0.7 :
                saturate(r+0.5-d)*(0.65+0.35*sqrt(max(0.,1-square(d/(r+0.5)))));
            if (g*value > layer[j*m+i]) layer[j*m+i] = float(g*value);
        }
    }

    void path(int k, double x, double y, double a, double diameter, double strength,
              double curl, int generation) {
        double phase = random()*50, speed = 0;
        const double f1 = 0.5 + 0.7*random();
        const int direction = random() < 0.5 ? 1 : -1;
        double deviation = a - std::atan2(-y,-x);
        deviation -= floor(deviation/(2*pi)+0.5)*2*pi;
        for (int s = 0; s < 160 && diameter > 0.012 && steps < 60000; ++s) {
            ++steps;
            const double q = norm(x,y);
            if (q < limbus + 0.25) break;
            const double nearRing = 1-yum(limbus+0.4,limbus+2.6,q);
            speed = speed*0.82 + 0.10*random.gaussian();
            deviation = (deviation+speed*curl)*0.975;
            const double limit = 1.5 - 0.95*yum(8,10.8,q);
            phase += 0.15*f1*2*pi/1.3;
            a = std::atan2(-y,-x) + clamp(deviation,-limit,limit)
                + 0.42*curl*sin(phase + 1.3*sin(phase*0.37)) + direction*nearRing*0.75;
            const double x1 = x + 0.15*cos(a), y1 = y + 0.15*sin(a);
            const double fade = yum(limbus+0.2,limbus+3.6,q);
            draw(k,x,y,x1,y1,diameter,strength*(0.35+0.65*fade)*(0.8+0.2*sin(phase)));
            x = x1;
            y = y1;
            diameter *= 0.9965 - 0.012*nearRing;
            // At a fork, d0^3 = d1^3 + d2^3.
            if (generation < 3 && random() < (k ? 0.02 : 0.045) && diameter > 0.018) {
                const double fraction = 0.25+0.45*random();
                const double d2 = diameter*std::cbrt(fraction);
                const int sign = random() < 0.5 ? 1 : -1;
                const double angle = (25+20*random())*pi/180;
                diameter *= std::cbrt(1-fraction);
                path(k,x,y,a+sign*angle,d2,strength*0.88,curl*1.15,generation+1);
                deviation -= sign*angle*0.35;
            }
        }
    }

    void roots(int k, int count, double diameter, double strength) {
        for (int i = 0; i < count; ++i) {
            const bool horizontal = random() < 0.78;
            const bool inner = random() < 0.5;
            const double origin = horizontal ? (inner ? pi : 0.) : (random() < 0.5 ? 1 : -1)*pi/2;
            const double a = origin + random.gaussian()*(horizontal ? 0.42 : 0.6);
            const double q = 16.5 + 2.5*random();
            const double angle = a+pi+random.gaussian()*0.35;
            const double width = diameter*(0.7+0.6*random());
            const double power = strength*(0.6+0.6*random());
            const double curl = 0.8+0.5*random();
            path(k,q*cos(a),q*sin(a),angle,width,power,curl,0);
        }
    }

    double deep(int i, int j) const {
        const int m = sizes[2];
        const double x = clamp((i+0.5)*m/Y-0.5,0.,m-1.001);
        const double y = clamp((j+0.5)*m/Y-0.5,0.,m-1.001);
        const double u = x-floor(x), v = y-floor(y);
        const int o = int(y)*m+int(x);
        const auto& d = depth[2];
        return (d[o]*(1-u)+d[o+1]*u)*(1-v)+(d[o+m]*(1-u)+d[o+m+1]*u)*v;
    }
};

// Trilinear sampling, clamp-to-edge and isotropic fp/36 gradients as in gzAkRenk.
template<int channels>
std::array<double,channels> sample(const Sclera::Mips& chain, int size, double u, double v,
                                   double footprint) {
    const double lod = clamp(std::log2(size*clamp(footprint/36,1e-5,0.1)),0.,double(chain.size()-1));
    const int low = int(lod);
    auto read = [&](int level) {
        std::array<double,channels> out{};
        const int w = size >> level;
        const auto& tex = chain[level];
        const double x = clamp(u*w-0.5,0.,double(w-1)), y = clamp(v*w-0.5,0.,double(w-1));
        const int i0 = int(x), j0 = int(y), i1 = min(w-1,i0+1), j1 = min(w-1,j0+1);
        for (int c = 0; c < channels; ++c) {
            auto at = [&](int i, int j){ return tex[(j*w+i)*channels+c]/255.; };
            out[c] = mix(mix(at(i0,j0),at(i1,j0),x-i0),mix(at(i0,j1),at(i1,j1),x-i0),y-j0);
        }
        return out;
    };
    auto a = read(low);
    if (lod > low) {
        auto b = read(low+1);
        for (int c = 0; c < channels; ++c) a[c] = mix(a[c],b[c],lod-low);
    }
    return a;
}

double gzRas(int i, int j) {
    uint32_t x = uint32_t(i)*1664525u + 1013904223u;
    uint32_t y = uint32_t(j)*1664525u + 1013904223u;
    x += y*1664525u;
    y += x*1664525u;
    x ^= x >> 16;
    y ^= y >> 16;
    x += y*1664525u;
    return ((x ^ (x >> 16)) & 0xffffffu)/16777215.;
}

std::array<double,2> tearCoordinates(V3 p) {
    const double shift = 0.30*gzGur(p[0]*0.7+5,p[1]*0.7+5);
    return {p[0]*1.15 + shift,p[1]*0.90 + shift};
}
}

double gzGur(double x, double y) {
    const int i = int(floor(x)), j = int(floor(y));
    const double u = yum(0,1,x-i), v = yum(0,1,y-j);
    return mix(mix(gzRas(i,j),gzRas(i+1,j),u),mix(gzRas(i,j+1),gzRas(i+1,j+1),u),v)*2-1;
}

std::array<double,4> weights(double age) {
    return head::agirlik(age);
}

// kisilik.ts yasSayi for ADAM, including the five separate sclera colour keys.
std::array<double,20> yasSayi(double age) {
    constexpr double keys[] = {8,25,58,75,90};
    constexpr V3 centre[] = {{0.625,0.578,0.562},{0.612,0.552,0.518},{0.525,0.466,0.412},
                             {0.555,0.462,0.378},{0.620,0.500,0.425}};
    constexpr V3 corner[] = {{0.635,0.555,0.520},{0.575,0.462,0.395},{0.480,0.385,0.300},
                             {0.462,0.325,0.222},{0.452,0.300,0.205}};
    int i = 0;
    while (i < 3 && age > keys[i+1]) ++i;
    const double f = saturate((age-keys[i])/(keys[i+1]-keys[i]));
    const auto w = weights(age);
    const auto D = [&](std::array<double,4> v) { return weighted(w,v); };
    const double tone = D({1.02,1.36,1,1.04});
    std::array<double,20> result{
        0,0,0,mix(1.15,0.45,1-yum(25,72,age))*(1+0.5*w[0]+0.75*w[1]+0.2*w[3]),
        0,0,0,0.50*yum(42,82,age)*(1-0.45*w[3]),
        0.95*tone*D({1,1,1,1}),0.82*tone*D({1,1,1,1.02}),0.74*tone*D({1.04,1.03,1,0.98}),
        0.8*D({0.74,0.8,1,0.7}),0.62*0.52*D({0.50,0.55,1,0.45}),yum(60,76,age),0,0,
        w[0]+0.6*w[1],w[3],0,1-w[2]
    };
    for (int c = 0; c < 3; ++c) {
        result[c] = mix(centre[i][c],centre[i+1][c],f);
        result[c+4] = mix(corner[i][c],corner[i+1][c],f);
    }
    return result;
}

Sclera::Sclera(bool left, double age)
    : side_(left ? 1 : -1), w_(weights(age)), params_(yasSayi(age)) {
    const uint32_t seed = 581967u + (left ? 11u : 23u);
    const Vessels vessel(seed);
    const Mottling noise(seed ^ 0x77u);
    std::vector<uint8_t> sharp(N*N), soft(Y*Y*4);
    const auto pack = [](double v) { return uint8_t(255*saturate(v)+0.5); };
    for (int i = 0; i < N*N; ++i) sharp[i] = pack(vessel.depth[0][i]);
    for (int j = 0; j < Y; ++j) for (int i = 0; i < Y; ++i) {
        const double x = (i+0.5)*4/(N/(2*extent)) - extent;
        const double y = (j+0.5)*4/(N/(2*extent)) - extent;
        const double pinguecula = exp(-square((x+side_*9.6)/1.3)-square((y+0.6)/0.9));
        const float mottling = float((0.5+0.22*noise(x*0.8,y*0.8)+0.12*noise(x*2.3,y*2.3)
                                     +0.06*noise(x*6,y*6))*0.55+0.42*pinguecula);
        const int o = 4*(j*Y+i);
        soft[o] = pack(vessel.depth[1][j*Y+i]);
        soft[o+1] = pack(vessel.deep(i,j));
        soft[o+2] = pack(mottling);
        soft[o+3] = 255;
    }
    sharp_ = mips(std::move(sharp),N,1);
    soft_ = mips(std::move(soft),Y,4);
}

V3 Sclera::albedo(V3 p, double footprintMm) const {
    const double arc = radius*std::acos(clamp(unit(p)[2],-1.,1.));
    const double scale = arc/norm(p[0]+1e-5,p[1]+1e-5);
    const double x = (p[0]+1e-5)*scale, y = (p[1]+1e-5)*scale;
    const double u = x/36 + 0.5, v = y/36 + 0.5;
    const auto red = sample<1>(sharp_,N,u,v,footprintMm)[0];
    const auto s = sample<4>(soft_,Y,u,v,footprintMm);
    const double outer = yum(7.5,14.5,norm(x,y*0.8))*mix(1,0.72,yum(-2,4,x*side_));
    const double dark = side_ > 0 ? weighted(w_,{0.42,0.34,0.10,0}) : weighted(w_,{0.06,0.12,0,0});
    const double limbusTone = dark*(0.35+0.65*yum(0.09,0.24,footprintMm));
    const double end = mix(7.6,8.8,yum(2,-4,x*side_)*(1-params_[19]));
    const double fade = yum(5.5,end,arc);
    const double old = w_[2]+w_[3];
    const double vein = (1+0.45*old)*red*(1.15+0.50*gzGur(x*1.4,y*1.4))*(1-0.40*outer);
    const double tint = outer*outer*mix(0.30,1,yum(4,-4,x*side_));
    V3 rgb{};
    for (int c = 0; c < 3; ++c) {
        double base = mix(params_[c],params_[c+4],saturate(outer+0.95*(s[2]-0.28)));
        base *= 0.885+0.40*(s[2]-0.28);
        base = mix(base*(V3{0.52,0.52,0.53}[c]+limbusTone),base,fade);
        if (side_ > 0) base *= 1+0.12*4*w_[0]*w_[1];
        const double transmittance = exp(-s[1]*V3{0.22,0.34,0.20}[c]
            -old*outer*V3{0.02,0.07,0.16}[c] -(1+0.45*old)*s[0]*V3{0.15,0.85,0.82}[c]
            -vein*V3{0.20,1.35,1.28}[c] -V3{0.08,0.42,0.44}[c]*tint);
        rgb[c] = mix(base,base*transmittance,params_[3]);
    }
    return rgb;
}

// gzGolge: limbus mask, superior and inferior arcus, conjunctiva and tear film.
double Sclera::coverage(V3 p) const {
    if (p[2] <= 0) return 1;
    const double re = norm(p[0],p[1]/0.9576)/(1+params_[18]);
    const double angle = std::atan2(p[1],p[0]), vertical = abs(sin(angle));
    const double halfWidth = 0.50 + 0.14*vertical - 0.17*(w_[0]+w_[1]);
    const double edge = 5.88 + 0.16*w_[1] + 0.06*gzGur(angle*6+40,1)
        + 0.05*gzGur(angle*17+90,re*1.5) + 0.02*gzGur(angle*45+300,re*3) - 0.10*vertical;
    const double a = yum(edge-halfWidth,edge+halfWidth,re);
    return saturate(a+a*(1-a)*(0.40*gzGur(angle*26+500,re*2.8)+0.18*gzGur(angle*60+900,re*9)));
}

double Sclera::arcus(V3 p) const {
    if (p[2] <= 0) return 0;
    const double re = norm(p[0],p[1]/0.9576)/(1+params_[18]);
    if (re <= 4.55 || re >= 5.78 || coverage(p) == 1) return 0;
    const double angle = std::atan2(p[1],p[0]);
    return params_[7]*yum(4.55,5.0,re)*yum(5.78,5.40,re)
        *mix(yum(0.35,0.9,abs(sin(angle))),1,0.65*params_[13])*(0.80+0.28*gzGur(angle*6+40,1));
}

V3 Sclera::normal(V3 p, V3 n) const {
    const double a = coverage(p);
    if (a > 0) {
        n[0] += 0.020*a*(gzGur(p[0]*2.6+7,p[1]*2.6+7)+0.5*gzGur(p[0]*6.1,p[1]*6.1));
        n[1] += 0.020*a*(gzGur(p[0]*2.6+31,p[1]*2.6+31)+0.5*gzGur(p[0]*6.1+50,p[1]*6.1+50));
        n = unit(n);
    }
    if (a < 1) {
        const auto [x,y] = tearCoordinates(p);
        const auto noise = [&](double scale, double offset) {
            return gzGur(x*scale+offset,y*scale+offset);
        };
        const double k = (1-a)*mix(1,0.62,params_[19]);
        n[0] += k*(0.026*noise(0.95,11)+0.011*noise(2.7,3)+0.004*noise(7.5,19));
        n[1] += k*(0.026*noise(0.95,47)+0.011*noise(2.7,71)+0.004*noise(7.5,53));
        n = unit(n);
    }
    return n;
}

double Sclera::roughness(V3 p) const {
    const double a = coverage(p);
    const double alpha = mix(0.018,0.08,a*a);
    if (a == 1) return alpha;
    const auto [x,y] = tearCoordinates(p);
    const double tear = mix(0.036,0.078,yum(-0.35,0.45,gzGur(x*0.6+29,y*0.6+29)));
    return mix(alpha,tear*mix(1,0.55,params_[19]),1-a);
}
}
