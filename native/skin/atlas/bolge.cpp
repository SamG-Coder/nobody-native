#include "bolge.hpp"
#include "tables.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace nobody::skin {

// src/doku/bolge.ts. Lengths in mm except D and Dg in micrometres.
const std::array<Bolge, 19> BOLGE{{
    {290, 45, 0.3, 85, 1.2, 0.45, 14, 1.4, 0.7, 1.84, 1.35, 0.84, 0}, // alin
    {250, 60, 0.3, 90, 1.2, 0.45, 15, 1.3, 0.75, 1.67, 1.53, 0.82, 0}, // kasarasi
    {200, 42, 0.29, 85, 1.3, 0.5, 20, 1.5, 0.32, 1.75, 1.5, 0.86, 0}, // sakak
    {100, 0, 0.1, 15, 1, 0.48, 16, 1.8, 0.35, 1.7, 1.7, 0.8, 0}, // gozalti
    {120, 28, 0.27, 62, 1.4, 0.5, 19, 1.9, 0.32, 1.65, 1.6, 0.84, 0}, // kazayagi
    {220, 50, 0.29, 80, 1.1, 0.42, 7, 1.1, 0.88, 1.77, 1.95, 0.82, 0}, // burunsirti
    {200, 75, 0.33, 90, 1.05, 0.4, 5.5, 1, 0.92, 1.57, 3.1, 0.85, 0}, // burunucu
    {200, 80, 0.36, 105, 1.2, 0.4, 6, 1.1, 0.92, 1.4, 3.2, 0.85, 0}, // burunkanadi
    {220, 60, 0.33, 92, 1.4, 0.5, 15, 1.3, 0.5, 1.44, 2.6, 0.87, 0}, // elmacik
    {200, 45, 0.34, 95, 1.6, 0.5, 15, 1.3, 0.45, 1.44, 2.15, 0.87, 0.3}, // yanak
    {200, 70, 0.35, 120, 1.5, 0.48, 14, 1.5, 0.65, 1.44, 1.82, 0.8, 0.25}, // oluk
    {200, 35, 0.26, 60, 1.2, 0.45, 15, 1.4, 0.5, 1.44, 1.95, 0.8, 0.9}, // ustdudak
    {0, 0, 0.1, 10, 1, 0.5, 14, 1.25, 0.6, 1.08, 4.7, 0.62, 0}, // dudak
    {220, 60, 0.32, 90, 1.1, 0.45, 15, 1.1, 0.65, 1.44, 2.0, 0.8, 0.85}, // cene
    {150, 20, 0.27, 50, 1.3, 0.52, 18, 1.4, 0.35, 1.42, 1.23, 0.8, 0.7}, // cenealti
    {120, 15, 0.28, 50, 1.3, 0.55, 22, 1.7, 0.25, 1.61, 1.76, 0.82, 0.4}, // boyun
    {100, 26, 0.27, 75, 1, 0.5, 13, 1, 0.4, 1, 2.31, 0.85, 0}, // kulak
    {100, 0, 0.1, 12, 1, 0.44, 8, 1.6, 0.35, 1.7, 1.7, 0.76, 0}, // kapak
    {250, 30, 0.2, 70, 1, 0.6, 14, 1, 0.6, 1.61, 1.12, 0.82, 0}, // kafa
}};

namespace {
constexpr Weights CIL{0.6, 0.5, 0.55, 0.6, 0.6, 1, 0.6, 0.45, 1, 0.45, 0, 0.25, 0, 0.15, 0, 0.2, 0.35, 0.1, 0.3};
constexpr Weights KUBBE{0.9, 1, 0.9, 1.1, 1, 1.25, 0.9, 0.6, 0.9, 0.8, 0.8, 0.7, 0, 0.8, 0.7, 0.9, 0.4, 0.7, 0.9};
constexpr Weights ALACA{0.2, 0.6, 0.65, 0.4, 0.5, 0.9, 1, 1, 0.95, 0.85, 0.8, 0.6, 0.5, 0.75, 0.7, 0.8, 1.1, 0.4, 0.4};

// Onset age and fine fold strength from src/doku/yasboya.ts.
constexpr Weights BELIRIS{31, 26, 44, 32, 29, 42, 46, 46, 44, 46, 34, 50, 12, 44, 46, 44, 12, 45, 50};
constexpr Weights KAGIT{0.3, 0.5, 0.55, 0.9, 1, 0.12, 0.05, 0.1, 0.45, 0.85, 0.9, 1, 0.3, 1, 0.65, 0.7, 0.25, 0.6, 0.12};

struct Landmark { std::string_view ad; double x, y, r; };
constexpr Landmark YER[]{
    {"alin", 0, 76, 20}, {"alin", 34, 74, 18}, {"kasarasi", 0, 38, 8},
    {"sakak", 64, 46, 14}, {"gozalti", 30, 6, 7}, {"kazayagi", 57, 17, 9},
    {"burunsirti", 0, 10, 9}, {"burunucu", 0, -18, 8}, {"burunkanadi", 17, -24, 5},
    {"elmacik", 48, -8, 12}, {"yanak", 52, -40, 17}, {"oluk", 31, -40, 4},
    {"ustdudak", 0, -44, 6}, {"ustdudak", 15, -46, 6}, {"cene", 0, -84, 12},
    {"cene", 20, -84, 13}, {"cenealti", 25, -108, 12}, {"boyun", 0, -140, 25},
    {"boyun", 40, -140, 25},
};
constexpr V3 YON[]{
    {0, 60, 0}, {0, 75, 0}, {0, 92, 0}, {22, 58, 4}, {25, 75, 2},
    {45, 62, 8}, {48, 80, 0}, {0, 38, 90}, {9, 36, 82}, {0, 24, 5},
    {58, 24, 20}, {60, 17, -4}, {56, 8, -28}, {64, 34, 38}, {66, 48, 50},
    {30, 5, 12}, {20, 4, 155}, {42, 5, 25}, {20, 25, 22}, {30, 24, 2},
    {41, 24, -14}, {22, 32, 14}, {32, 32, 0}, {44, 31, -12}, {0, 8, 0},
    {5, 0, -8}, {0, -16, 0}, {17, -22, 105}, {24, -30, 114}, {32, -42, 112},
    {36, -56, 98}, {45, -10, 128}, {55, -12, 120}, {48, -30, 116}, {58, -40, 112},
    {50, -58, 102}, {62, -60, 100}, {0, -45, 90}, {10, -46, 88}, {20, -48, 80},
    {0, -56, 90}, {12, -56, 90}, {22, -56, 90}, {0, -74, 0}, {0, -92, 0},
    {18, -80, 22}, {30, -88, 40}, {34, -70, 95}, {30, -112, 10}, {0, -118, 0},
    {0, -150, 0}, {45, -140, 6},
};

// Spacing, resting depth, contracted depth, width from deriVeri.
constexpr std::array<double,4> INCE[]{
    {1.9, 0.02, 0.08, 0.4}, // alin
    {1.5, 0, 0, 0.35}, // kasarasi
    {1.8, 0.025, 0.08, 0.35}, // sakak
    {1.15, 0.1, 0.2, 0.38}, // gozalti
    {1.25, 0.085, 0.17, 0.38}, // kazayagi
    {1.5, 0, 0, 0.35}, // burunsirti
    {1.5, 0, 0, 0.35}, // burunucu
    {1.5, 0, 0, 0.35}, // burunkanadi
    {1.5, 0.03, 0.1, 0.35}, // elmacik
    {1.6, 0.03, 0.1, 0.35}, // yanak
    {1.5, 0.03, 0.1, 0.35}, // oluk
    {1.5, 0.03, 0.12, 0.35}, // ustdudak
    {1.5, 0, 0, 0.35}, // dudak
    {1.8, 0.02, 0.08, 0.4}, // cene
    {1.6, 0.05, 0.09, 0.5}, // cenealti
    {1.35, 0.08, 0.12, 0.5}, // boyun
    {1.5, 0, 0, 0.35}, // kulak
    {1.05, 0.05, 0.14, 0.36}, // kapak
    {1.5, 0, 0, 0.35}, // kafa
};

// Specular multiplier, oil film, relief multiplier and mosaic depth (mm).
constexpr std::array<Parlak, 19> PARLAK_ADAM{{
    {0.8, 0.3, 2, 0.026}, // alin
    {1.05, 0.2, 1.15, 0.018}, // kasarasi
    {0.7, 0, 1.9, 0.026}, // sakak
    {2.9, 0, 1, 0.02}, // gozalti
    {1.1, 0, 1.2, 0.022}, // kazayagi
    {1.4, 0, 1.05, 0.026}, // burunsirti
    {2.1, 0, 1, 0.038}, // burunucu
    {0.42, 0, 1.35, 0.026}, // burunkanadi
    {1.35, 0.1, 1.5, 0.024}, // elmacik
    {1.8, 0, 1.7, 0.022}, // yanak
    {1, 0, 1, 0.013}, // oluk
    {1, 0, 1, 0.01}, // ustdudak
    {1, 0, 1, 0}, // dudak
    {1.8, 0, 1.1, 0.024}, // cene
    {1, 0, 1, 0}, // cenealti
    {1, 0, 1, 0}, // boyun
    {1, 0, 1, 0}, // kulak
    {1.3, 0, 1, 0.018}, // kapak
    {1, 0, 1, 0}, // kafa
}};
constexpr std::array<double,6> FILM_YER[]{
    {50, 91, 11, 6.4, 0.55, 0.075}, {57, 78, 7, 3.2, 0.5, 0.07},
    {59, 66, 9, 0.9, 0.45, 0.058}, {52, 46, 4, 2, 0.3, 0.05},
    {59, 44, 7, 3.2, 0.45, 0.055}, {55, 37, 4, 2.4, 0.4, 0.05},
    {61, 27, 5, 3.4, 0.6, 0.05}, {66.5, 19, 7.5, 3.8, 1.1, 0.06},
    {66, 4, 8, 2.6, 0.6, 0.045}, {3, 13, 5.5, 3, 0.6, 0.036},
    {4.5, -3, 7, 3.9, 0.9, 0.042}, {1, -12, 6, 3.8, 0.8, 0.044},
    {-40, -11, 12, 4.6, 0.85, 0.032}, {-16, -8, 7, 2.6, 0.8, 0.036},
};
constexpr std::array<double,4> KURU_YER[]{
    {-11, 2, 8, 2.8}, {1, -12, 6, 3.6}, {-1.5, 5, 7, 0.6},
    {-2, -4.5, 4.5, 0.9}, {-5, -16.5, 4, 7}, {-20, -18, 6, 2},
    {-10, -41, 13, 3.3}, {-32, -36, 9, 3},
};

constexpr double sq(double x) { return x*x; }
constexpr double onde(double z) { return std::clamp((z + 4) / 10, 0., 1.); }

Ten adamTen() {
    Ten t;
    t.mel.fill(1);
    t.kan.fill(1);
    t.yag.fill(1);
    t.yag[idx("burunkanadi")] = .4;
    t.yag[idx("alin")] = 1.05;
    t.yag[idx("gozalti")] = 1.2;
    t.yag[idx("kazayagi")] = 1.25;
    t.yag[idx("elmacik")] = 1.3;
    t.yag[idx("yanak")] = 1.2;
    t.yag[idx("sakak")] = 1.2;
    t.parlak = PARLAK_ADAM;
    t.renk = tables::doku_renkharita_RENK_ADAM;
    t.renk2 = tables::doku_renkharita2_RENK2_ADAM;
    t.oksijen = tables::doku_oksijenharita_OKSIJEN_ADAM;
    t.sozluk = tables::doku_cizgisozluk_SOZLUK_ADAM;
    t.yonler = tables::doku_dokuharita_YON2_ADAM;
    return t;
}

Ten kadinTen() {
    Ten t;
    t.mel.fill(1);
    t.kan.fill(1);
    t.yag.fill(1);
    t.kan[idx("yanak")] = 1.22;
    t.kan[idx("elmacik")] = 1.25;
    t.kan[idx("burunucu")] = 1.05;
    t.kan[idx("gozalti")] = .9;
    t.parlak.fill(Parlak{1,0,1,0});
    t.ogrenci = t.kulak = t.hucre = t.sozlukGuc = 0;
    t.cil = .95;
    t.cilKoyu = 3.6;
    t.alaca = .4;
    t.ortak = 0;
    t.benek = 1;
    t.capraz = 0;
    t.yagInce = .8;
    t.leke2 = 0;
    t.kapak = {1,1,.35};
    t.kuru = .55;
    t.gozenek = 1;
    t.kubbe = .015;
    t.kubRenk = .05;
    t.kubYag = .1;
    t.dudak = {1.42,.73,.8};
    t.nokta = {{9.5,-83,1.3,1.2,1.1,4.5,.2}, {9.7,-83.2,.4,.35,1.3,.5,.08},
               {-24,-128,1.15,.4*1.15,6,1.1,.2}, {17,-139,.85,.4*.85,5,1.1,.08}};
    t.leke = .5;
    t.iz = .4;
    t.yara = false;
    t.sakakDamari = 0;
    return t;
}
} // namespace

const Ten& ten(const Kisi& k) {
    static const Ten adam = adamTen();
    if (k.ad == "adam") return adam;
    static const Ten kadin = kadinTen();
    if (k.ad == "kadin") return kadin;
    static const Ten fallback = [] { auto t = adamTen(); t.yara = false; return t; }();
    return fallback;
}

YasCarpan yasCarpan(double yas) {
    constexpr double ages[]{8, 25, 40, 58, 75, 90};
    constexpr YasCarpan table[]{
        {.15,.1,.75,.5,1.8,.3,0,.35,0,1,0,.93,1.03,1.03,.6,0},
        {.65,.15,.8,.7,1.6,.4,.03,.45,.05,1,.1,.93,1.03,1.03,1.15,0},
        {.85,.55,.88,.85,1.3,.7,.35,.75,.25,.86,.4,.97,1.02,1.01,1.1,.08},
        {1,1,1,1,1,1,1,1,.6,.42,1,1,1,1,1,.6},
        {1,1.5,1.12,1.15,.6,1.3,1.6,1.2,.9,0,1.4,1.1,.9,.95,.8,.97},
        {.85,1.7,1.2,1.2,.5,1.4,1.9,1.35,1,0,1.6,1.12,.88,.93,.65,1}
    };
    const double y = std::clamp(yas, 8., 90.);
    int i = 0;
    while (i < 4 && y > ages[i+1]) ++i;
    const double t = (y - ages[i]) / (ages[i+1] - ages[i]);
    const auto lerp = [&](double YasCarpan::*p) {
        return table[i].*p + (table[i+1].*p - table[i].*p) * t;
    };
    return {
        lerp(&YasCarpan::gozenek), lerp(&YasCarpan::uzama), lerp(&YasCarpan::L), lerp(&YasCarpan::D),
        lerp(&YasCarpan::ikincil), lerp(&YasCarpan::a), lerp(&YasCarpan::D0), lerp(&YasCarpan::D1),
        lerp(&YasCarpan::ince), lerp(&YasCarpan::leke), lerp(&YasCarpan::damar), lerp(&YasCarpan::mel),
        lerp(&YasCarpan::kan), lerp(&YasCarpan::ok), lerp(&YasCarpan::yag), lerp(&YasCarpan::ak)
    };
}

double dudakMi(double x, double y) {
    const double t = std::min(1., std::abs(x)/27.);
    const double s = std::sqrt(std::max(0., 1 - t*t));
    const double ust = -56 + 7.2*s*(1 - .13*std::exp(-sq(x/3.4)))*(1 - .35*t);
    const double alt = -56 - 10*s;
    const auto f = [](double e) { return 1/(1+std::exp(-e/.25)); };
    return s > 0 ? f(ust-y)*f(y-alt) : 0;
}

Weights agirlik(double x, double y, bool dudakla) {
    Weights w{};
    for (auto [ad, cx, cy, r] : YER) {
        for (int s = 1; s >= (cx ? -1 : 1); s -= 2) {
            const double e = -(sq(x-s*cx) + sq(y-cy)) / (2*r*r);
            w[idx(ad)] += std::pow(std::exp(e),1.5) + 1e-12;
        }
    }
    double t = 0;
    for (double v : w) t += v;
    const double d = dudakla ? dudakMi(x,y) : 0;
    for (double& v : w) v = (v/t)*(1-d);
    w[idx("dudak")] += d;
    return w;
}

N2 yon(double x, double y) {
    // Average doubled angles to treat parallel and antiparallel lines identically.
    double c = 1e-9, s = 0;
    for (auto [ax, ay, d] : YON) {
        for (int k = 1; k >= (ax ? -1 : 1); k -= 2) {
            const double dx2 = sq(x-k*ax), dy2 = sq(y-ay);
            const double w = std::exp(-(dx2+dy2)/128) + 1e-7/(1+dx2+dy2);
            const double t = ((k > 0 ? d : 180-d) * std::numbers::pi) / 90;
            c += w*std::cos(t);
            s += w*std::sin(t);
        }
    }
    const double length = std::hypot(c,s);
    return length ? N2{c/length,s/length} : N2{c,s};
}

N2 belirisYasi(const Weights& w) {
    double a = 0, c = 0, b = 1e-6;
    for (size_t k = 0; k < w.size(); ++k) {
        a += w[k]*BELIRIS[k];
        c += w[k]*KAGIT[k];
        b += w[k];
    }
    return b > .01 ? N2{a/b,c/b} : N2{45,0};
}

double kuruYeri(double x, double y, double z, double ayna) {
    const double o = onde(z);
    for (auto [a,b,r,A] : KURU_YER)
        ayna += (A-ayna)*std::exp(-(sq(x-a)+sq(y-b))/(r*r))*o;
    return ayna;
}

V3 filmYeri(double x, double y, double z, double ayna, double film, double moz) {
    const double o = onde(z);
    for (auto [a,b,r,A,F,M] : FILM_YER) {
        const double g = std::exp(-(sq(x-a)+sq(y-b))/(r*r))*o;
        ayna += (A-ayna)*g;
        film += (F-film)*g;
        moz += (M-moz)*g;
    }
    return {ayna,film,moz};
}

// Source data is a raster of 6-bit prediction residuals, one character per sample.
// Keep the two channels interleaved and quantise only where ten.ts writes Float32.
RenkHarita renkHarita(std::string_view text, bool yonler) {
    constexpr int N = 48;
    constexpr std::string_view alphabet = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    if (text.size() != 2*N*N) throw std::invalid_argument("renkHarita: invalid table size");
    std::array<int32_t,2*N*N> P{};
    size_t s = 0;
    for (int k = 0; k < 2; ++k) {
        const auto o = [&](int j, int i) { return j < 0 || i < 0 ? 0 : P[2*(j*N+i)+k]; };
        for (int j = 0; j < N; ++j) {
            for (int i = 0; i < N; ++i) {
                const auto h = alphabet.find(text[s++]);
                if (h == std::string_view::npos) throw std::invalid_argument("renkHarita: invalid residual");
                P[2*(j*N+i)+k] = int(h) - 32 + o(j-1,i) + o(j,i-1) - o(j-1,i-1);
            }
        }
    }
    std::array<float,2*N*N> L{};
    for (size_t i = 0; i < P.size(); ++i)
        L[i] = float(yonler ? P[i]/40. : (P[i]*4*std::log(4.))/127);
    return [L,yonler](double u, double v) {
        const double X = std::clamp(u*N-.5,0.,N-1.001), Y = std::clamp(v*N-.5,0.,N-1.001);
        const int i = int(X), j = int(Y);
        const double f = X-i, g = Y-j;
        const auto q = [&](int k) {
            const int p = 2*(j*N+i)+k, r = p+2*N;
            const double x = (L[p]*(1-f)+L[p+2]*f)*(1-g) + (L[r]*(1-f)+L[r+2]*f)*g;
            return yonler ? x : std::exp(x);
        };
        return N2{q(0),q(1)};
    };
}

std::array<double,25> sayi(int i, const Ten& tn) {
    const auto& b = BOLGE.at(i);
    const auto& w = INCE[i];
    const auto& p = tn.parlak[i];
    return {
        b.a, b.uz, b.L, b.D, b.n, i == idx("dudak") ? tn.dudak[2] : b.ok,
        b.nG, b.d, b.Dg, b.mel*tn.mel[i], b.kan*tn.kan[i], b.yag*tn.yag[i],
        b.sakal, w[0], w[1], w[2], w[3], CIL[i]*tn.cil, ALACA[i], KUBBE[i],
        i == idx("kapak") ? 1. : 0., p[0], p[1], p[2], p[3]
    };
}
} // namespace nobody::skin
