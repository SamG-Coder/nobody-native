// CPU part of src/doku/deri.ts, full resolution, measured head.
// Keep the source's Float32Array rounding at every store. Interpolation, logs,
// and intermediate weights use double precision like JavaScript Numbers.
#include "skin/data.hpp"
#include "skin/extra/extra.hpp"
#include "skin/half.hpp"
#include "basta.hpp"
#include "kirisik.hpp"
#include "ogrencikur.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace nobody::skin {
namespace {

using F = std::vector<float>;
using Four = std::array<double, 4>;
constexpr int resolution = 2048;
constexpr int m = resolution / 4;
constexpr int plane = m * m * 4;
constexpr double mm = BasYuz::mm;
constexpr int ns = 25;
constexpr int stride = ns + 2;
using Channels = std::array<double, stride>;

double sq(double x) { return x * x; }
double sat(double x) { return std::clamp(x, 0., 1.); }
double ramp(double a, double b, double x) {
    const double t = sat((x - a) / (b - a));
    return t * t * (3 - 2 * t);
}
int down(double t) { return static_cast<int>(std::floor(t)); }
void store(F& a, int i, double x, double y, double z, double w) {
    a[i] = float(x);
    a[i + 1] = float(y);
    a[i + 2] = float(z);
    a[i + 3] = float(w);
}

double omuz(const V3& p) {
    return std::max(ramp(-152, -168, p[1]),
                    ramp(62, 76, std::abs(p[0])) * ramp(-116, -132, p[1]));
}

V3 sonukYer(double x, double y, double z) {
    if (z < 10 || x < 0) return {1, 1, 1};
    const double a = std::exp(-sq((x - 21) / 15) - sq(y / 15));
    const double b = std::exp(-sq((x - 48) / 20) - sq((y + 3) / 16));
    return {(1 - .66 * a) * (1 - .55 * b), (1 - .66 * a) * (1 - .25 * b),
            (1 - .8 * a) * (1 - .8 * b)};
}

// All regional controls except the lip edge vary slowly. Apply the two
// separable smoothing passes on the sparse grid before bilinear upsampling.
struct RegionGrid {
    static constexpr int side = m / 4 + 1;
    F grid = F(side * side * stride);
    std::array<double, ns> lip = sayi(idx("dudak"));

    RegionGrid(const BasYuz& yuz, F& bel) {
        std::array<std::array<double, ns>, ADLAR.size()> values;
        for (int i = 0; i < int(values.size()); ++i) values[i] = sayi(i);
        bel.resize(2 * side * side);
        for (int j = 0; j < side; ++j) for (int i = 0; i < side; ++i) {
            const double u = double(i) / (side - 1), t = double(j) / (side - 1);
            const auto w = yuz.agirlik(u, t);
            const auto [q0, q1] = belirisYasi(w);
            const int p = j * side + i;
            bel[2 * p] = float(q0);
            bel[2 * p + 1] = float(q1 * (1 - omuz(yuz.yer(u, t))));
            float* row = grid.data() + p * stride;
            for (int k = 0; k < int(w.size()); ++k) {
                if (w[k] <= 1e-4) continue;
                for (int z = 0; z < ns; ++z) row[z] = float(row[z] + w[k] * values[k][z]);
            }
            const auto [x, y] = yuz.yonu(u, t);
            row[ns] = float(x);
            row[ns + 1] = float(y);
        }
        F tmp(side * side * 4);
        constexpr int channel[] = {5, 9, 10, 11};
        for (int pass = 0; pass < 4; ++pass) {
            const int dy = pass % 2, dx = 1 - dy;
            for (int j = 0; j < side; ++j) for (int i = 0; i < side; ++i) {
                for (int z = 0; z < 4; ++z) {
                    double sum = 0;
                    for (int r = -2; r <= 2; ++r) {
                        const int x = std::clamp(i + r * dx, 0, side - 1);
                        const int y = std::clamp(j + r * dy, 0, side - 1);
                        sum += grid[(y * side + x) * stride + channel[z]];
                    }
                    tmp[(j * side + i) * 4 + z] = float(sum / 5);
                }
            }
            for (int i = 0; i < side * side; ++i)
                for (int z = 0; z < 4; ++z) grid[i * stride + channel[z]] = tmp[4 * i + z];
        }
    }

    Channels sample(double u, double t) const {
        const double x = u * (side - 1), y = t * (side - 1);
        const int i = down(x), j = down(y);
        const double fx = x - i, fy = y - j;
        const float* a = grid.data() + (j * side + i) * stride;
        const float* b = a + side * stride;
        Channels e;
        for (int z = 0; z < stride; ++z) {
            e[z] = (a[z] * (1 - fx) + a[z + stride] * fx) * (1 - fy) +
                   (b[z] * (1 - fx) + b[z + stride] * fx) * fy;
        }
        return e;
    }
};

struct Lid {
    std::vector<N2> curve;
    double x0 = 1e9, x1 = -1e9, y0 = 1e9, y1 = -1e9;
    explicit Lid(std::vector<N2> points) : curve(std::move(points)) {
        for (const auto& [x, y] : curve) {
            x0 = std::min(x0, x);
            x1 = std::max(x1, x);
            y0 = std::min(y0, y);
            y1 = std::max(y1, y);
        }
    }
    bool contains(double x, double y, double r) const {
        return curve.size() > 2 && x > x0 - r && x < x1 + r && y > y0 - r && y < y1 + r;
    }
    std::pair<double, size_t> nearest(double x, double y) const {
        double best = 1e9;
        size_t k = 0;
        for (size_t i = 0; i < curve.size(); ++i) {
            const double d = sq(curve[i][0] - x) + sq(curve[i][1] - y);
            if (d < best) { best = d; k = i; }
        }
        return {best, k};
    }
};

struct Lids {
    Lid upper[2], lower[2];
    explicit Lids(const BasYuz& y)
        : upper{Lid(y.egri("kapak_ust_on_L")), Lid(y.egri("kapak_ust_on_R"))},
          lower{Lid(y.egri("kapak_alt_on_L")), Lid(y.egri("kapak_alt_on_R"))} {}

    double kenarda(double u, double t) const {
        const double x = u * mm, y = t * mm;
        const double d = std::min(upper[0].nearest(x, y).first, upper[1].nearest(x, y).first);
        return std::exp(-d / 22);
    }
    N2 kapakta(double u, double t) const {
        const double x = u * mm, y = t * mm;
        for (const auto& lid : upper) {
            if (!lid.contains(x, y, 24)) continue;
            const auto [d2, k] = lid.nearest(x, y);
            const double d = std::sqrt(d2);
            if (d > 24) continue;
            return {sat((y - lid.curve[k][1] + 1) / 3) * (1 - ramp(13, 22, d)), d};
        }
        return {0, 99};
    }
    Four altta(double u, double t) const {
        const double x = u * mm, y = t * mm;
        for (const auto& lid : lower) {
            if (!lid.contains(x, y, 30)) continue;
            const auto [d2, k] = lid.nearest(x, y);
            const double d = std::sqrt(d2);
            if (d > 30 || y > lid.curve[k][1] + 1) continue;
            const double ic = std::abs(lid.curve[k][0] - .5 * mm) / mm;
            return {ramp(18, 9, d), std::clamp(1.35 - 9 * std::max(0., ic - .06), .2, 1.),
                    1 - ramp(.1, .12, ic), ramp(13, 18, d) * (1 - ramp(23, 30, d))};
        }
        return {};
    }
};

struct Zones {
    int ear = idx("kulak"), scalp = idx("kafa"), neck = idx("boyun"), jaw = idx("cenealti");
    int cheek = idx("elmacik"), cheekSide = idx("yanak");
    int bridge = idx("burunsirti"), nose = idx("burunucu"), wing = idx("burunkanadi");

    double kulakta(const Weights& w) const {
        const double x = sat((w[ear] - .15) / .7);
        return x * x * (3 - 2 * x);
    }
    double boyunP(const Weights& w, double y, double kw) const {
        const double kf = w[scalp] > .02 ? w[scalp] * sat((-8 - y) / 22) : 0;
        const double q = sat((w[neck] + w[jaw] + kf - .2) / .65);
        return q * q * (3 - 2 * q) * (1 - kw);
    }
};

// Blend the measured 96² spline grid with anatomical masks. The spline
// coefficients read by oku() stay immutable, as in ogrencikur.ts.
void fitGrid(const BasYuz& yuz, const Lids& lids, const Zones& zones, Ogrenci& ogr,
             const RenkHarita& r2, const decltype(yanAc())& yan) {
    constexpr int size = IZGARA * IZGARA * 4;
    auto& z = ogr.izgara;
    for (int j = 0; j < IZGARA; ++j) for (int i = 0; i < IZGARA; ++i) {
        const double u = (i + .5) / IZGARA, t = (j + .5) / IZGARA;
        const auto w = yuz.agirlik(u, t);
        const double kz = lids.kapakta(u, t)[0], kw = zones.kulakta(w);
        const double bp = 1 - zones.boyunP(w, yuz.yer(u, t)[1], kw);
        const auto [a, b] = r2(u, t);
        const int o = (j * IZGARA + i) * 4, o3 = o + 3 * size;
        z[o] = float(std::max(std::log(.014), z[o] + std::log(a)));
        z[o + 1] = float(std::max(std::log(.026), z[o + 1] + std::log(b)));
        z[o + 2] = float(z[o + 2] * ((1 - .92 * kz) * (1 - kw)));
        z[o + 2] = float(z[o + 2] * bp);
        z[o + size] = float(z[o + size] * bp);
        z[o + size] = float(z[o + size] * (1 - kw));

        const auto [al, pn, icK, dis] = lids.altta(u, t);
        double base = 0, red = 0;
        for (const auto& [ad, v] : AG_TABAN) base += v * w[idx(ad)];
        for (const auto& [ad, v] : KIZARIK) red += v * w[idx(ad)];
        z[o3] = float(std::max({double(z[o3]), .009 * kz, .024 * al * pn, base * sat(z[o + size])}));
        z[o3 + 1] = float(z[o3 + 1] + (.3 - z[o3 + 1]) * al);
        z[o] = float(z[o] + (std::log(.036) - z[o]) * .65 * al);
        const double blood = std::log(.0255) + (std::log(.075) - std::log(.0255)) * icK;
        z[o + 1] = float(z[o + 1] + ((blood - z[o + 1]) * (.8 - .15 * icK) * al + .28 * dis));
        z[o3 + 2] = float(red);
        z[o3 + 3] = float(1 - .65 * sat(w[zones.bridge] + w[zones.nose] + w[zones.wing] + al));

        const auto s = yan(u, t);
        const double weight = s[3];
        z[o] = float(z[o] + (s[0] - z[o]) * weight);
        z[o + 1] = float(z[o + 1] + (s[1] - z[o + 1]) * weight);
        z[o + 3] = float(z[o + 3] * (1 - .8 * weight));
        z[o3 + 3] = float(z[o3 + 3] * std::max(0., 1 - 1.1 * weight));
    }
}

// The coarse flow and the measured flow are averaged as cos(2θ), sin(2θ)
// so that reversing either line leaves its orientation unchanged.
V3 direction(const Channels& e, const N2& observed) {
    const auto [yc, ys] = observed;
    const double yu = std::hypot(yc, ys), yg = sat((yu - .12) / .16);
    const double l = std::hypot(e[ns], e[ns + 1]), ye = l != 0 ? l : 1;
    const double c = (e[ns] / ye) * (1 - yg) + (yc / (yu + 1e-6)) * yg;
    const double s = (e[ns + 1] / ye) * (1 - yg) + (ys / (yu + 1e-6)) * yg;
    const double len = std::hypot(c, s), yl = len != 0 ? len : 1;
    return {c / yl, s / yl, e[0] + .9 * yu};
}

struct Atlas {
    const BasYuz& yuz;
    const Ten& tn = ten(ADAM);
    const YasCarpan yc = yasCarpan(ADAM), y75 = yasCarpan(75);
    RegionGrid grid;
    Lids lids;
    Zones zones;
    Ogrenci ogr = ogrenciAc();
    RenkHarita rh = renkHarita(tn.renk), r2 = renkHarita(tn.renk2),
               r3 = renkHarita(tn.oksijen), yh = renkHarita(tn.yonler, true);
    decltype(kulakAc()) ear = kulakAc();
    decltype(ortaAc()) mid = ortaAc();
    decltype(boyunAc()) neck = boyunAc();
    decltype(yanAc()) side = yanAc();
    F P = F(8 * plane), B = F(5 * plane), payH = F(m * m);

    Atlas(const BasYuz& face, F& bel) : yuz(face), grid(face, bel), lids(face) {
        fitGrid(yuz, lids, zones, ogr, r2, side);
    }

    void texel(int i, int j) {
        const int q = (j * m + i) * 4;
        const double u = (i + .5) / m, t = (j + .5) / m;
        const auto yr = yuz.yer(u, t);
        const auto w = yuz.agirlik(u, t);
        const double kw = zones.kulakta(w), bp = zones.boyunP(w, yr[1], kw);
        const auto [z, d] = lids.kapakta(u, t);
        const double du = yuz.dudak(u, t), zar = yuz.ic(u, t);
        const double dk = std::max(zar, std::min(1., du / 1.6 + .5));
        Channels e = grid.sample(u, t);
        double mel = e[9], kan = e[10], yag = e[11];
        const double beard = yuz.sakal(u, t);
        double sakal = beard * (1 - omuz(yr));
        for (int a = 0; a < ns; ++a) e[a] = e[a] * (1 - dk) + grid.lip[a] * dk;
        if (zar > 0) {
            mel += (grid.lip[9] - mel) * zar;
            kan += (grid.lip[10] - kan) * zar;
            yag += (1.2 - yag) * zar;
            sakal *= 1 - zar;
        }
        for (const auto* h : {&rh, &r2}) {
            const auto [ma, ka] = (*h)(u, t);
            mel *= ma;
            kan *= ka;
        }
        const double kp = e[20] < .02 ? 0 : e[20] * lids.kenarda(u, t);
        mel *= 1 + (tn.kapak[0] - 1) * kp;
        kan *= 1 + (tn.kapak[1] - 1) * kp;
        yag += (tn.kapak[2] - yag) * kp;

        const auto [co, si, aa] = direction(e, yh(u, t));
        store(P, q, co, si, aa, e[1]);
        store(P, q + plane, std::min(.6, e[2] * yc.L), e[3] / 1000, e[4], e[5] * (ADAM.oksijen / .75));
        store(P, q + 2 * plane, e[16], e[14] * y75.D0, .6,
              std::max({e[15] * y75.D1, e[14] * y75.D0 * 1.02, .004}));
        store(P, q + 3 * plane, e[6], e[7], e[8] / 1000, sakal);
        const auto metric = yuz.olcek(u, t);
        store(P, q + 4 * plane, metric[0], metric[1], metric[2], yuz.oncelik(u, t));

        const auto [x, y] = yuz.konum(u, t);
        const double ku = kuruYeri(x, y, yr[2], e[21]);
        const auto [wa, wf, moz] = filmYeri(x, y, yr[2], ku, e[22], e[24]);
        const auto [sn, sw, sm] = sonukYer(x, y, yr[2]);
        const double duz = 1 - std::min(1., 1.5 * (w[zones.cheek] + w[zones.cheekSide]));
        const auto [a, g] = kubPay(w);
        const double k = (1 - .9 * z) * (du > -.5 ? 0 : 1) * (1 - tn.hucreSakal * sat((beard - .01) / .06));
        store(P, q + 6 * plane, ku * sn, e[22], e[23], moz * sm * duz);
        store(P, q + 7 * plane, wa * sw, wf, a * k, 1 + (g - 1) * k);

        const auto sample = [&](std::string_view name) { return ogr.oku(name, u, t); };
        const double r = sat(sample("pr")) * (1 - .92 * z) * (1 - kw) * (1 - bp);
        const double s = sat(sample("ph")) * (1 - bp);
        payH[q / 4] = float(s);
        float& ok = P[q + plane + 3];
        ok = float(ok + (sample("ok") - ok) * r);
        const double shine = sample("parla"), rough = sample("puruz");
        store(P, q + 5 * plane, shine + (1 - shine) * bp, rough + (1 - rough) * bp,
              sample("goz") * s, 0);

        const auto ya = side(u, t);
        const auto pigment = [](double old, double measure, double global, double weight) {
            return std::exp(std::log(old) * (1 - weight) + (measure - std::log(global)) * weight);
        };
        if (ya[3] > .004) {
            mel = pigment(mel, ya[0], ADAM.melanin, ya[3]);
            kan = pigment(kan, ya[1], ADAM.kan, ya[3]);
        }
        if (z > .01) {
            const double weight = sat((d - 4) / 4);
            mel *= std::exp(-z * (.28 + .17 * weight));
            kan *= std::exp(z * (.8 - .15 * weight));
        }
        ok = float(std::min(1., (ok + .1 * lids.altta(u, t)[0]) * r3(u, t)[0]));
        ok = float(ok + (ya[2] - ok) * ya[3]);
        if (kw > 0) {
            const auto p = ear(yr);
            mel = pigment(mel, p[0], ADAM.melanin, kw);
            kan = pigment(kan, p[1], ADAM.kan, kw);
            ok = float(ok + (p[2] - ok) * kw);
        }
        store(B, q, e[13], e[15] > 1e-3 ? P[q + 2 * plane + 3] : 0, .25, du);
        store(B, q + 2 * plane, yuz.islak(u, t), e[17], e[18], e[19]);
        B[q + 4 * plane + 2] = float(kw);
        if (const auto p = mid(u, t)) {
            const double weight = (1 - kw) * (1 - ya[3]);
            store(B, q + 4 * plane, (*p)[0] * weight, (*p)[1] * weight, kw, 0);
            mel *= std::exp((*p)[0] * weight * (1 - dk));
            kan *= std::exp((*p)[1] * weight * (1 - dk));
            ok = float(std::clamp(ok + (*p)[2] * weight, .2, 1.));
        }
        const auto b2 = bp > 0 ? neck(yr) : N2{};
        store(B, q + 3 * plane, yr[0], yr[1], yr[2], b2[0]);
        B[q + 4 * plane + 3] = float(b2[1]);
        store(B, q + plane, mel * ADAM.melanin, kan * ADAM.kan, yag, bp);
    }
};

// Gaussian accumulation around individual wrinkle samples (sigma 1.5 mm).
void spread(F& P, const Kr& kr) {
    constexpr double s = mm / m;
    const int radius = int(std::ceil(4 / s));
    F top(m * m * 5);
    for (const auto& [x, y, w, d0, fl, d1] : kr.ornek) {
        const int ix = down(x / s), iy = down(y / s);
        for (int j = std::max(0, iy - radius); j <= std::min(m - 1, iy + radius); ++j)
            for (int i = std::max(0, ix - radius); i <= std::min(m - 1, ix + radius); ++i) {
                const double e = std::exp(-(sq((i + .5) * s - x) + sq((j + .5) * s - y)) / 4.5) * d1;
                const int q = (j * m + i) * 5;
                top[q] = float(top[q] + e);
                top[q + 1] = float(top[q + 1] + e * w);
                top[q + 2] = float(top[q + 2] + e * d0);
                top[q + 3] = float(top[q + 3] + e * fl);
                top[q + 4] = float(top[q + 4] + e * d1);
            }
    }
    for (int i = 0; i < m * m; ++i) {
        const int q = i * 4 + 2 * plane;
        const double b = .12 * P[q + 3], e = top[i * 5];
        for (int z = 0; z < 4; ++z)
            P[q + z] = float((P[q + z] * b + top[i * 5 + z + 1]) / (b + e));
    }
}

// Preserve the measured resting depth near unbroken grooves in P5.w.
void grooves(F& P, const DeriData& out) {
    constexpr double s = mm / m;
    for (const auto& seg : out.oluk) {
        const double ax = seg[0], ay = seg[1], bx = seg[2], by = seg[3];
        const int x0 = std::max(0, down((std::min(ax, bx) - 2.6) / s));
        const int y0 = std::max(0, down((std::min(ay, by) - 2.6) / s));
        const int x1 = std::min(m - 1, down((std::max(ax, bx) + 2.6) / s));
        const int y1 = std::min(m - 1, down((std::max(ay, by) + 2.6) / s));
        for (int j = y0; j <= y1; ++j) for (int i = x0; i <= x1; ++i) {
            const double d = std::hypot((i + .5) * s - (ax + bx) / 2, (j + .5) * s - (ay + by) / 2);
            const int q = 5 * plane + (j * m + i) * 4 + 3;
            P[q] = float(std::max(double(P[q]), sat((2.6 - d) / 1.2)));
        }
    }
}

void pack(const Atlas& atlas, DeriData& out) {
    // The compact copy of P goes in B layer 1. P4.w substitutes the measured
    // height contribution here. The full P texture still holds priority.
    constexpr Four lo[] = {
        {-1,-1,.5,.5}, {}, {}, {}, {0,-1.5,0,0}, {}, {}, {}
    };
    constexpr Four range[] = {
        {2,2,2,2}, {.7,.03,300,1}, {2.5,2,10,2}, {100,.5,.15,1},
        {3,3,3,1}, {2.4,2,1,1}, {4,2,4,1}, {8,2,1,1}
    };
    out.P.resize(atlas.P.size());
    out.Y.resize(atlas.P.size());
    out.B.resize(atlas.B.size());
    for (int k = 0; k < 8; ++k) for (int i = 0; i < plane; ++i) {
        const int q = k * plane + i, z = i % 4;
        const double t = k == 4 && z == 3 ? atlas.payH[i / 4] : atlas.P[q];
        const double v = sat((t - lo[k][z]) / range[k][z]);
        const double scaled = 255 * (k == 2 && (z == 1 || z == 3) ? std::sqrt(v) : v);
        out.Y[q] = uint8_t(std::floor(scaled + .5));
        out.P[q] = half(atlas.P[q]);
    }
    for (size_t q = 0; q < atlas.B.size(); ++q) out.B[q] = half(atlas.B[q]);
}

void tileTable(const BasYuz& yuz, DeriData& out) {
    constexpr int kn = resolution / 32;
    out.ks = 0;
    out.tablo.assign(kn * kn, 0);
    for (int j = 0; j < kn; ++j) for (int i = 0; i < kn; ++i) {
        bool active = false;
        for (double a : {0., .5, 1.}) for (double b : {0., .5, 1.}) {
            const double u = std::min(.9999, (i + a) / kn), t = std::min(.9999, (j + b) / kn);
            if (yuz.oncelik(u, t) > .05) active = true;
        }
        if (active) out.tablo[j * kn + i] = ++out.ks;
    }
}
} // namespace

void fillAtlas(DeriData& out, const Kafa& head) {
    const auto yuz = yuzKur(head);
    auto kr = kirisikKur(yuz);
    out.iz = izKur(yuz);
    out.leke = lekeAdam();
    out.parca = std::move(kr.parca);
    out.oluk.clear();
    for (const auto& seg : out.parca) if (seg[9] > 0) out.oluk.push_back(seg);
    {
        Atlas atlas(yuz, out.bel);
        for (int j = 0; j < m; ++j)
            for (int i = 0; i < m; ++i) atlas.texel(i, j);
        spread(atlas.P, kr);
        grooves(atlas.P, out);
        pack(atlas, out);
        out.ogr.izgara = std::move(atlas.ogr.izgara);
        out.ogr.kab = std::move(atlas.ogr.kab);
        out.ogr.renk = std::move(atlas.ogr.renk);
    }
    tileTable(yuz, out);
    fillExtra(out, yuz);
}
} // namespace nobody::skin
