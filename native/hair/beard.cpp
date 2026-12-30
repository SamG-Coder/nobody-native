// src/kil/sakal58.ts and src/kil/yakin.ts. The close beard is a second
// description of the same roots. Spare point spans can carry its longer arcs.
#include "hair.hpp"
#include "yon.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <numbers>

namespace nobody::hair {
namespace {
constexpr double rad58 = std::numbers::pi / 180;
struct Tur58 {
    double kal, d, sd;
    V3 boy; // minimum length in mm, range, exponent
    double aci;
    std::array<double,2> bukum;
    double yana, obek, nokta;
};
struct Yer58 {
    Tur58 koyu, ak;
    double sik;
};

constexpr Yer58 biyik58{
    {0.85,90,0.2,{1.1,2.1,1.15},26,{0.1,0.6},0.55,0.3,0.05},
    {0.35,84,0.2,{1,1.7,1.1},26,{0.1,0.6},0.5,0.2,0.05}, 50};
constexpr Yer58 dudak58{
    {1,82,0.18,{0.8,1.5,1.1},40,{0,0.5},0.4,0.2,0.1},
    {0.45,80,0.2,{0.5,1.4,1.25},36,{0.1,0.6},0.4,0.35,0.1}, 40};
constexpr Yer58 ust58{
    {0.36,90,0.2,{0.9,2,1.1},32,{0.1,0.5},0.36,0.15,0.08},
    {0.06,84,0.2,{0.9,1.8,1.2},32,{0.2,0.6},0.36,0.1,0.05}, 26};
constexpr Yer58 uc58{
    {0.95,94,0.2,{1.2,2.8,1.1},36,{0.1,0.6},0.44,0.35,0.05},
    {0.13,82,0.2,{1.5,2.7,1.15},38,{0.3,0.65},0.55,0.55,0.04}, 52};
constexpr Yer58 yan58{
    {0.75,90,0.2,{1,2.4,1.15},32,{0.1,0.6},0.42,0.35,0.06},
    {0.17,78,0.2,{1.2,2.5,1.2},32,{0.3,0.6},0.5,0.5,0.05}, 48};
constexpr Yer58 yanak58{
    {1.05,86,0.2,{0.8,1.7,1.2},30,{0.1,0.6},0.42,0.1,0.1},
    {0.75,74,0.24,{1.1,2.4,1.2},28,{0.4,0.6},0.5,0.1,0.06}, 26};
constexpr Yer58 alt58{
    {0.5,88,0.22,{1.4,2.3,1.2},13,{0.1,0.6},0.5,0.3,0.04},
    {0.8,82,0.22,{1.4,2.2,1.2},13,{0.2,0.6},0.5,0.3,0.04}, 46};

double unit(double a) { return std::clamp(a, 0., 1.); }
double ease(double t) { return t * t * (3 - 2 * t); }
double band(double a, double width) { return ease(unit(0.5 + a / width)); }
double step58(double a, double b, double x) { return ease(unit((x - a) / (b - a))); }

// The jaw line and frontal direction measurements shared with src/kil/yas.ts.
double ceneHat(double X) {
    return -92 + 8 * unit((X - 24) / 12) + 8 * unit((X - 36) / 12)
        + 9 * unit((X - 48) / 6) + 11 * unit((X - 54) / 6) + 14 * unit((X - 60) / 6);
}

V3 sakalYon(double x0, double y, double z, double d) {
    constexpr double side[] = {-45,-42,-30,-36,-19,-16,-11,14,-6,54,0,76,5,72,12,55,20,32,30,35,45,50};
    constexpr double mid[] = {-40,78,-12,84,0,90,60,90};
    const double x = x0 - 12 * step58(-2,-12,d), X = std::abs(x);
    const double ust = step58(-62,-56,y) * step58(44,36,X);
    const double yan = step58(50,60,X) * step58(-10,0,d);
    const double w = step58(2, 17 + 19 * step58(1,-7,d), X);
    const double f = (1 - ust) * ((1 - w) * parca(d,mid) + w * parca(d,side))
        + ust * (90 - 58 * step58(2,9,X) + 14 * step58(22,34,X));
    const double a = ((1 - yan) * f + yan * 100) * rad58
        + 0.5 * (2 * gurultu(0.11 * x, 0.11 * y, 0.11 * z, 253) - 1);
    return {(x < 0 ? -1 : 1) * std::cos(a), -std::sin(a), yan};
}

V3 kenarYon(double x0, double y, double z, double d) {
    constexpr double edge[] = {4,93,9,88,12,70,20,42};
    const V3 o = sakalYon(x0,y,z,d);
    const double ust = std::max(step58(-64,-58,y) * step58(44,36,std::abs(x0)), step58(14,24,d));
    if (ust >= 1) return o;
    const double x = x0 - 12 * step58(4,-8,d), X = std::abs(x), s = x < 0 ? -1 : 1;
    const double g = step58(32,12,X); // gec = 1 for age 58
    const double alt = step58(-3 - 3 * g, -11 - 11 * g, d);
    const double a = ((1 - alt) * (parca(d,edge) -
        std::min(36., (s < 0 ? 1.15 : 0.5) * std::max(0., std::abs(x0) - 4)) * step58(14,7,d))
        - alt * std::min(52., 1.25 * X)) * rad58
        + 0.55 * (2 * gurultu(0.13 * x0, 0.13 * y, 0.13 * z, 256) - 1);
    const double c = s * std::cos(a), v = -std::sin(a);
    return {(1 - ust) * c + ust * o[0], (1 - ust) * v + ust * o[1], ust * o[2]};
}

V3 tegetDoldur(V3 h, V3 N) {
    const double z = -(h[0] * N[0] + h[1] * N[1]) / std::max(N[2], 0.12);
    return {h[0], h[1], (1 - h[2]) * std::clamp(z,-3.,3.) + 0.18 * h[2]};
}

// Tiny weights still consume the remaining fraction but do not participate
// in the sums or draw any random numbers.
struct RegionMix {
    std::array<std::pair<const Yer58*,double>,7> regions{};
    int size = 0;
    RegionMix(double x, double y, double z) {
        const double X = std::abs(x);
        double k = 1;
        auto add = [&](const Yer58& g, double w) {
            const double p = k * unit(w);
            if (p > 0.004) regions[size++] = {&g,p};
            k -= p;
        };
        add(biyik58, band(39-X,8) * band(y+55,3));
        add(alt58, band(ceneHat(X)-9-y,9));
        add(dudak58, band(21-X,9) * band(-57-y,3) * band(y+69,5));
        add(ust58, band(25-X,14) * band(y+84,7) * band(-55-y,3));
        add(uc58, band(30-X,12) * band(z-50,14));
        add(yan58, band(-62-y+0.35*(X-45),16));
        add(yanak58, 1);
    }
    auto begin() const { return regions.begin(); }
    auto end() const { return regions.begin()+size; }
    double weight(const Yer58& g) const {
        for (auto [region,p] : *this) if (region == &g) return p;
        return 0;
    }
};

double lengthOrOne(V3 v) {
    const double l = std::hypot(v[0],v[1],v[2]);
    return l ? l : 1;
}
V3 normalise(V3 v) {
    const double l = lengthOrOne(v);
    for (double& a : v) a /= l;
    return v;
}
V3 combine(V3 a, double x, V3 b, double y) {
    return {x*a[0]+y*b[0], x*a[1]+y*b[1], x*a[2]+y*b[2]};
}
V3 project(V3 h, V3 n) {
    return combine(h,1,n,-ic(h,n));
}
V3 tangent58(V3 h, V3 n) {
    return normalise(project(h,n));
}
V3 rotate58(V3 h, V3 b, double w) {
    return combine(h,std::cos(w),b,std::sin(w));
}

// Keep the double precision operations between Float32Array loads and
// Float16Array stores, especially when projecting onto a small triangle.
struct BeardRoot {
    uint32_t o, f, i;
    V3 pos, normal, e, h, direction;
    explicit BeardRoot(const BeardData& data, int n) :
        o(n * KELIME), f(2 * o), i(data.V[o]) {
        const double b1 = data.kB[2*n], b2 = data.kB[2*n+1], b0 = 1 - b1 - b2;
        const uint32_t a = 3 * data.U[3*i], b = 3 * data.U[3*i+1], c = 3 * data.U[3*i+2];
        const uint32_t packed = data.V[o+2];
        const double p = int16_t(packed) / 32767., r = int16_t(packed >> 16) / 32767.;
        for (int k = 0; k < 3; ++k) {
            const auto sample = [&](const auto& d) { return b0*d[a+k] + b1*d[b+k] + b2*d[c+k]; };
            pos[k] = sample(data.P);
            normal[k] = sample(data.nor);
            e[k] = data.P[b+k] - data.P[a+k];
            h[k] = data.P[c+k] - data.P[a+k];
            direction[k] = p * e[k] + r * h[k];
        }
    }
    Random rng(const BeardData& data, uint32_t offset) const {
        return rast(i * 0x9e3779b1u ^ data.V[o+1] * 0x85ebca6bu ^ (data.tohum + offset));
    }
    void yonYaz(BeardData& data, V3 y0) const {
        const double aa = ic(e,e), m = ic(e,h), dd = ic(h,h);
        const double det = aa * dd - m * m, q = det ? det : 1e-30;
        const double X = ic(y0,e), Y = ic(y0,h);
        const double u = (dd * X - m * Y) / q, v = (aa * Y - m * X) / q;
        const double l = std::max(std::abs(u),std::abs(v));
        data.V[o+2] = l ? sn(u/l,v/l) : 0;
    }
};

double scatter(Random& R) {
    const double u = R();
    const double v = R();
    const double w = R();
    return (u + v + w - 1.5) * 2;
}
} // namespace

void boyun58(BeardData& data, int n) {
    const BeardRoot r(data,n);
    const auto [x,y,z] = r.pos;
    const double X = 1e3 * std::abs(x), Y = 1e3 * y;
    const double alt = band(ceneHat(X)-9-Y,10) * band(1e3*z+14,16);
    if (alt <= 0) return;
    auto R = r.rng(data,77);
    const V3 N = normalise(r.normal);
    const V3 H = tangent58(r.direction,N);
    const V3 G = tangent58({-0.3 * ((x > 0) - (x < 0)) * std::min(1., X/18), -1, -0.45},N);
    const V3 T = tangent58(combine(H,1-0.92*alt,G,0.92*alt),N);
    const double w = alt * (0.5 * (gurultu(55*x,55*y,55*z,131) - 0.5) + 0.1 * scatter(R));
    r.yonYaz(data,rotate58(T,capraz(N,T),w));
    auto& Vh = data.Vh;
    const auto f = r.f;
    const double L = Vh[f+8];
    const double bog = alt * band(-125 - Y + 14 * (gurultu(90*x,90*y,90*z,132)-0.5),16);
    const double L1 = std::min(L, data.kS[4*n+2] ? 1.3 + 0.8 * R() : 2.6) * (1 - 0.15 * alt);
    Vh[f+8] = L + alt * (L1 - L);
    Vh[f+6] += alt * ((26 + 5*scatter(R)) * rad58 - Vh[f+6]);
    Vh[f+11] *= 1 - 0.7 * alt;
    if (R() < 0.93 * bog) {
        Vh[f+8] = 0.8 + 1.1 * R();
        Vh[f+9] = 9 + 4 * R();
        Vh[f+12] = 0.24 + 0.2 * R();
        Vh[f+13] = -0.3 - 0.2 * R();
        data.kS[4*n+1] = std::min<uint8_t>(data.kS[4*n+1],24);
        data.kS[4*n+2] = 0;
    }
}

void arka58(BeardData& data, int n) {
    if (!data.kS[4*n+2]) return;
    const BeardRoot r(data,n);
    const auto [x,y,z] = 1e3 * r.pos;
    const double w = band(x-46,12) * band(y+100,12) * band(12-y,14) * band(z+14,12) * (1 - band(z-50,20));
    if (w <= 0) return;
    const double uz = 1 + 0.45*w;
    const V3 G = project({0,-0.6,-0.8},r.normal);
    const double l = lengthOrOne(r.direction), lg = lengthOrOne(G);
    V3 H;
    for (int k = 0; k < 3; ++k) H[k] = r.direction[k]/l + (0.2*w*G[k])/lg;
    r.yonYaz(data,H);
    auto& Vh = data.Vh;
    Vh[r.f+8] *= uz;
    Vh[r.f+9] *= 1 - 0.14 * w;
    Vh[r.f+10] = Vh[r.f+10] / uz;
    Vh[r.f+11] = Vh[r.f+11] / uz;
}

void sekil58(BeardData& data, int n) {
    const BeardRoot root(data,n);
    const auto [x,y,z] = root.pos;
    auto R = root.rng(data,0);
    auto& kS = data.kS;
    const RegionMix w(1e3*x,1e3*y,1e3*z);
    const double lip = w.weight(dudak58);
    if (lip > 0 && !kS[4*n+2] && R() < 0.6 * lip) kS[4*n+2] = 1;
    const double hd = 1e3*y - ceneHat(1e3*std::abs(x));
    const double below = band(-5-hd,7);
    double cevrik = 1;
    if (below > 0 && kS[4*n+2] && R() < 0.92 * below) {
        kS[4*n+2] = 0;
        cevrik = 0.42;
    }
    const bool ak = kS[4*n+2] != 0;
    const auto q = [&](auto sample) {
        double total = 0;
        for (auto [g,p] : w) total += p * sample(ak ? g->ak : g->koyu);
        return total;
    };
    const double boyunda = band(-22-hd,16);
    const double keep = q([](const Tur58& t){ return t.kal; }) * cevrik * (1 - 0.3*boyunda)
        * kis(0.35 + 1.3 * gurultu(430*x,430*y,430*z,72), 0.3, 1.5);
    if (R() >= keep) {
        kS[4*n+3] = 0;
        return;
    }

    const bool kesik = R() < q([](const Tur58& t){ return t.nokta; });
    const double u = R();
    const double L = kesik ? 0.18 + 0.2 * u :
        q([&](const Tur58& t){ return t.boy[0] + t.boy[1] * std::pow(u,t.boy[2]); }) *
        (R() < 0.05 ? 1.35 : 1);
    const double ince = !ak && !kesik && R() < 0.14 ? 0.6 : 1;
    const double d = std::min(175., q([&](const Tur58& t){ return t.d * std::exp(t.sd*0.8*scatter(R)); }) * ince);
    const double tilt = q([](const Tur58& t){ return t.aci; });
    const double te = kis(tilt + std::min(8.,0.4*tilt) * scatter(R),5,72) * std::numbers::pi / 180;
    const V3 N = normalise(root.normal);
    V3 H = tangent58(root.direction,N);

    const double moustache = w.weight(biyik58);
    if (moustache > 0.05) {
        const double s = x < 0 ? -1 : 1;
        const double f = (0.86 * biyikAc(std::abs(1e3*x))
            + 60 * (gurultu(250*x,250*y,250*z,114) - 0.5) + 17 * scatter(R)) * rad58;
        const double hz0 = std::hypot(N[2],N[0]), hz = hz0 ? hz0 : 1;
        const V3 h{s * N[2]/hz,0,-s * N[0]/hz};
        const V3 D{-N[1] * N[0],1 - N[1] * N[1],-N[1] * N[2]};
        const double dl = lengthOrOne(D);
        for (int k = 0; k < 3; ++k)
            H[k] = (1 - moustache) * H[k] + moustache * (std::sin(f)*h[k] - std::cos(f)*D[k]/dl);
        H = normalise(H);
    }
    const double jaw = band(15-hd,12) * band(1e3*z+10,12);
    if (jaw > 0) {
        const V3 G = tegetDoldur(kenarYon(1e3*x,1e3*y,1e3*z,hd),N);
        const double l = lengthOrOne(G);
        const double turn = (0.26 + 0.16*band(-10-hd,8)) * scatter(R);
        for (int k = 0; k < 3; ++k) H[k] = (1 - jaw) * H[k] + jaw * G[k]/l;
        H = tangent58(H,N);
        H = rotate58(H,capraz(N,H),jaw*turn);
    }
    const V3 B = capraz(N,H), t = tutamOrta(1.75*x,1.75*y,1.75*z);
    const double ta = ic(t,H) * (1e3/1.75), tb = ic(t,B) * (1e3/1.75);
    const double don = (R() < 0.09 ? 0.5 * scatter(R) : 0) + q([](const Tur58& v){ return v.obek; })
        * std::atan2(tb,std::max(ta + 0.9 * L,0.35)) * std::min(1.,L);
    const double yana = q([](const Tur58& v){ return v.yana; })
        * (0.65 * scatter(R) + 2.2 * (gurultu(260*x,260*y,260*z,71) - 0.5));
    const double ks = (yana/L) * 1e3;
    const double kn = -(q([](const Tur58& v){ return v.bukum[0]; })
        + q([](const Tur58& v){ return v.bukum[1]; }) * R()) * te * 1e3 / L;
    root.yonYaz(data,rotate58(H,B,don - 0.5 * yana));
    const auto f = root.f;
    auto& Vh = data.Vh;
    Vh[f+6] = te;
    Vh[f+7] = 0;
    Vh[f+8] = L;
    Vh[f+9] = d / 2;
    Vh[f+10] = kn;
    Vh[f+11] = ks;
    double sik = 0, pigment = 0;
    for (auto [g,p] : w) {
        sik += p * g->sik;
        pigment += p * (g == &alt58 ? 0.4 : g == &biyik58 || g == &yanak58 ? 0.35 : 0.12);
    }
    Vh[f+19] = sik * 1e-5 * d;
    if (!ak && R() < pigment) {
        Vh[f+12] = 0.18 + 0.36 * std::pow(R(),1.4);
        Vh[f+13] = 0.08 + 0.1 * R();
    } else if (ak) {
        Vh[f+12] = 0.004 + 0.018 * R();
        Vh[f+13] = 0.015 + 0.04 * R();
    } else if (R() < 0.14) {
        Vh[f+12] = 0.3 + 0.3 * R();
        Vh[f+13] = -0.08 - 0.12 * R();
    } else {
        Vh[f+12] = 1.5 + 1.2 * R();
        Vh[f+13] = -0.15 - 0.3 * R();
    }
    kS[4*n+1] = uint8_t(std::min(255.,std::floor(d + 0.5)));
    kS[4*n+3] = L < 0.45 ? 2 : L < 1 ? 4 : L < 1.8 ? 5 : L < 2.8 ? 6 : 7;
}

// src/kil/yakin.ts. In word 8 retain the first 21 bits (point address),
// followed by the shape type (3 bits), offset (4) and segment count (4).
std::vector<uint32_t> yuvala(std::vector<uint32_t>& tel, const std::vector<int>& katilan,
                             const std::vector<Bicim>& bicim, int tur, int once) {
    auto count = [&](int i) { return int((tel[i*KELIME+7] >> 8) & 255) - 1; };
    auto mark = [&](int i, int a, int M, uint32_t no) {
        const int o = i * KELIME;
        tel[o+8] |= uint32_t(tur | (a << 3) | (M << 7)) << 21;
        tel[o+10] = (tel[o+10] & 0xffffu) | (no << 16);
    };
    std::vector<uint8_t> used(tel.size()/KELIME);
    for (const auto& shape : bicim) used[shape.yuva] = 1;
    std::vector<int> free;
    for (int i : katilan) if (!used[i]) free.push_back(i);
    std::vector<uint32_t> out;
    out.reserve(bicim.size()*KELIME);
    size_t next = 0;
    uint32_t no = once;
    for (const auto& shape : bicim) {
        const int first = count(shape.yuva);
        int M = first;
        const size_t start = next;
        while (M < shape.m - 1 && next < free.size()) {
            const int extra = count(free[next]);
            if (M + extra > 15) break;
            M += extra;
            ++next;
        }
        mark(shape.yuva,0,M,++no);
        int a = first;
        for (size_t b = start; b < next; ++b) {
            mark(free[b],a,M,no);
            a += count(free[b]);
        }
        out.insert(out.end(),shape.k.begin(),shape.k.end());
    }
    for (; next < free.size(); ++next) mark(free[next],0,0,0);
    return out;
}

std::array<double,6> yakinPay(double yas) {
    const double tail = 1 - step58(59,66,yas);
    return {step58(50,57,yas) * tail, 1 - step58(26,46,yas), 1 - step58(10,16,yas),
            step58(68,80,yas), step58(36,54,yas) * tail, yas};
}

std::vector<uint32_t> kuyruk(const std::vector<uint32_t>& tel,
                             const std::vector<std::vector<uint32_t>>& satir, double yas) {
    auto size = tel.size() + KELIME;
    for (const auto& rows : satir) size += rows.size();
    std::vector<uint32_t> out(size);
    std::copy(tel.begin(),tel.end(),out.begin());
    auto row = out.end() - KELIME;
    for (double weight : yakinPay(yas)) *row++ = std::bit_cast<uint32_t>(float(weight));
    row = out.end() - KELIME;
    for (const auto& rows : satir)
        for (size_t i = 0; i < rows.size(); i += KELIME) {
            row -= KELIME;
            std::copy_n(rows.begin()+i,KELIME,row);
        }
    return out;
}

} // namespace nobody::hair
