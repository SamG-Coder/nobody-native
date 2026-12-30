#include "skin/spectrum.hpp"
#include "skin/half.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace nobody::skin {
namespace {
// src/cizici/renk.ts. 400–700 nm at 10 nm intervals. Hemoglobin extinction
// from OMLC, melanin and baseline absorption from Jacques. CIE 1931 / D65.
constexpr std::array<double, 31> HBO2 = {
    266232, 466840, 480360, 246072, 102580, 62816, 44480, 33209.2,
    26629.2, 23684.4, 20932.8, 20035.2, 24202.4, 39956.8, 53236, 43016,
    32613.2, 44496, 50104, 14400.8, 3200, 1506, 942, 610,
    442, 368, 319.6, 294, 277.6, 276, 290,
};
constexpr std::array<double, 31> HB = {
    223296, 303956, 407560, 528600, 413280, 103292, 23388.8, 16156.4,
    14550, 16684, 20862, 25773.6, 31589.6, 39036.4, 46592, 53412,
    53788, 45072, 37020, 28324.4, 14677.2, 9443.6, 6509.6, 5148.8,
    4345.2, 3750.12, 3226.56, 2795.12, 2407.92, 2051.96, 1794.28,
};
constexpr std::array<double, 31> X = {
    0.01431, 0.04351, 0.13438, 0.2839, 0.34828, 0.3362, 0.2908, 0.19536,
    0.09564, 0.03201, 0.0049, 0.0093, 0.06327, 0.1655, 0.2904, 0.43345,
    0.5945, 0.7621, 0.9163, 1.0263, 1.0622, 1.0026, 0.85445, 0.6424,
    0.4479, 0.2835, 0.1649, 0.0874, 0.04677, 0.0227, 0.01136,
};
constexpr std::array<double, 31> Y = {
    0.000396, 0.00121, 0.004, 0.0116, 0.023, 0.038, 0.06, 0.09098,
    0.13902, 0.20802, 0.323, 0.503, 0.71, 0.862, 0.954, 0.99495,
    0.995, 0.952, 0.87, 0.757, 0.631, 0.503, 0.381, 0.265,
    0.175, 0.107, 0.061, 0.032, 0.017, 0.00821, 0.0041,
};
constexpr std::array<double, 31> Z = {
    0.06785, 0.2074, 0.6456, 1.3856, 1.74706, 1.77211, 1.6692, 1.28764,
    0.81295, 0.46518, 0.272, 0.1582, 0.07825, 0.04216, 0.0203, 0.00875,
    0.0039, 0.0021, 0.00165, 0.0011, 0.0008, 0.00034, 0.00019, 0.00005,
    0.00002, 0, 0, 0, 0, 0, 0,
};
constexpr std::array<double, 31> D65 = {
    82.7549, 91.486, 93.4318, 86.6823, 104.865, 117.008, 117.812, 114.861,
    115.923, 108.811, 109.354, 107.802, 104.79, 107.689, 104.405, 104.046,
    100, 96.3342, 95.788, 88.6856, 90.0062, 89.5991, 87.6987, 83.2886,
    83.6992, 80.0268, 80.2146, 82.2778, 78.2842, 69.7213, 71.6091,
};

constexpr double wavelength(size_t i) { return 400.0 + 10.0 * i; }

struct Optics { double mel, taban, S; };
auto opticalConstants() {
    std::array<Optics,31> out{};
    for (size_t i = 0; i < out.size(); ++i) {
        const double l = wavelength(i);
        out[i] = {6.6e10 * std::pow(l, -3.33), 7.84e7 * std::pow(l, -3.255),
                  0.5 * 4.6 * std::pow(l / 500, -1.421)};
    }
    return out;
}

template<typename Spectrum>
V3 xyz(const Spectrum& s) {
    double x = 0, y = 0, z = 0, k = 0;
    for (size_t i = 0; i < D65.size(); ++i) {
        const double v = s(i) * D65[i];
        x += v * X[i];
        y += v * Y[i];
        z += v * Z[i];
        k += D65[i] * Y[i];
    }
    return {x / k, y / k, z / k};
}

constexpr SkinRegion region(std::string_view name, double m, double k, double o,
                            double d, double g, double p, double f) {
    return {name, {m / 100, k / 100, o}, {d, g, p, f}};
}
} // namespace

V3 xyzRgb(V3 xyzValue) {
    const auto [x,y,z] = xyzValue;
    return {3.2404542 * x - 1.5371385 * y - 0.4985314 * z,
           -0.969266 * x + 1.8760108 * y + 0.041556 * z,
            0.0556434 * x - 0.2040259 * y + 1.0572252 * z};
}

V3 deriRengi(double mel, double kan, double oks) {
    // The body can request a skin colour during static initialization.
    static const auto OPT = opticalConstants();
    // Correct the white point for the 10 nm quadrature.
    static const V3 BEYAZ = xyzRgb(xyz([](size_t) { return 1.0; }));
    // Two-layer Kubelka–Munk model. Keep the quantities in double precision
    // until renkTablosu writes the original Float32Array intermediate.
    const auto c = xyzRgb(xyz([&](size_t i) {
        const auto& o = OPT[i];
        const double S = o.S;
        const double Ke = 1.6 * (mel * o.mel + (1 - mel) * o.taban);
        const double Kd = 1.6 * (kan * 5.356e-4 * (oks * HBO2[i] + (1 - oks) * HB[i])
                                 + (1 - kan) * o.taban);
        const double f = 1 + Kd / S;
        const double Rs = f - std::sqrt(f * f - 1);
        const double a = 1 + Ke / S;
        const double q = std::sqrt(a * a - 1);
        const double x = q * S * 0.06;
        const double p = a * std::sinh(x) + q * std::cosh(x);
        const double R1 = std::sinh(x) / p, T1 = q / p;
        const double R = R1 + (T1 * T1 * Rs) / (1 - R1 * Rs);
        return (0.47 * R) / (1 - 0.53 * R); // internal reflection at n = 1.4
    }));
    return {c[0] / BEYAZ[0], c[1] / BEYAZ[1], c[2] / BEYAZ[2]};
}

std::vector<float> renkTablosu() {
    constexpr int n = pigmentSamples, o = oxygenSamples;
    auto axis = [](double low, double high, int i) {
        return low * std::pow(high / low, static_cast<double>(i) / (n - 1));
    };
    std::vector<float> out;
    out.reserve(n * n * o * 4);
    for (int k = 0; k < o; ++k) {
        const double oks = 0.3 + ((0.95 - 0.3) * k) / (o - 1);
        for (int j = 0; j < n; ++j) {
            const double kan = axis(0.001, 0.15, j);
            for (int i = 0; i < n; ++i) {
                const auto c = deriRengi(axis(0.005, 0.15, i), kan, oks);
                for (double v : c) out.push_back(static_cast<float>(std::max(0.0,v)));
                out.push_back(1.0f);
            }
        }
    }
    return out;
}

std::vector<uint16_t> renkLut() {
    const auto t = renkTablosu();
    std::vector<uint16_t> out;
    out.reserve(t.size());
    for (float v : t) out.push_back(half(v));
    return out;
}

V3 isikRengi(double T, double beyaz) {
    const auto blackbody = [](double t) {
        double x = 0, y = 0, z = 0;
        for (size_t i = 0; i < X.size(); ++i) {
            const double l = wavelength(i);
            const double v = std::pow(l / 560, -5) * (std::exp(1.4388e7 / (560 * t)) - 1)
                             / (std::exp(1.4388e7 / (l * t)) - 1);
            x += v * X[i];
            y += v * Y[i];
            z += v * Z[i];
        }
        return xyzRgb({x / y, 1, z / y});
    };
    const V3 a = blackbody(T), b = blackbody(beyaz);
    const V3 c = {a[0] / b[0], a[1] / b[1], a[2] / b[2]};
    const double y = 0.2126 * c[0] + 0.7152 * c[1] + 0.0722 * c[2];
    return {c[0] / y, c[1] / y, c[2] / y};
}

double srgb(double x) {
    return x <= 0.0031308 ? 12.92 * x : 1.055 * std::pow(x, 1 / 2.4) - 0.055;
}
double dogrusal(double x) {
    return x <= 0.04045 ? x / 12.92 : std::pow((x + 0.055) / 1.055, 2.4);
}

V3 lab(V3 rgb) {
    const auto [r,g,b] = rgb;
    auto f = [](double t) {
        return t > 216.0 / 24389 ? std::cbrt(t) : (24389.0 / 27 * t + 16) / 116;
    };
    const double x = f((0.4124564 * r + 0.3575761 * g + 0.1804375 * b) / 0.95047);
    const double y = f(0.2126729 * r + 0.7151522 * g + 0.072175 * b);
    const double z = f((0.0193339 * r + 0.119192 * g + 0.9503041 * b) / 1.08883);
    return {116 * y - 16, 500 * (x - y), 200 * (y - z)};
}

// CIEDE2000, Sharma, Wu and Dalal (2005).
double dE00(V3 p, V3 q) {
    constexpr double D = std::numbers::pi / 180;
    auto ch = [](double c) {
        const auto c7 = std::pow(c, 7);
        return std::sqrt(c7 / (c7 + std::pow(25.0, 7)));
    };
    const double C = (std::hypot(p[1], p[2]) + std::hypot(q[1], q[2])) / 2;
    const double G = 0.5 * (1 - ch(C));
    const double a1 = p[1] * (1 + G), a2 = q[1] * (1 + G);
    const double C1 = std::hypot(a1, p[2]), C2 = std::hypot(a2, q[2]);
    auto h = [](double b, double a) {
        return a == 0 && b == 0 ? 0.0 : std::fmod(std::atan2(b, a) / D + 360, 360);
    };
    const double h1 = h(p[2], a1), h2 = h(q[2], a2);
    double dh = C1 * C2 == 0 ? 0.0 : h2 - h1;
    if (dh > 180) dh -= 360;
    if (dh < -180) dh += 360;
    const double dL = q[0] - p[0], dC = C2 - C1;
    const double dH = 2 * std::sqrt(C1 * C2) * std::sin((dh * D) / 2);
    const double Lm = (p[0] + q[0]) / 2, Cm = (C1 + C2) / 2;
    const double hm = C1 * C2 == 0 ? h1 + h2 : std::abs(h1 - h2) <= 180 ?
        (h1 + h2) / 2 : (h1 + h2 + (h1 + h2 < 360 ? 360 : -360)) / 2;
    const double T = 1 - 0.17 * std::cos((hm - 30) * D) + 0.24 * std::cos(2 * hm * D)
        + 0.32 * std::cos((3 * hm + 6) * D) - 0.2 * std::cos((4 * hm - 63) * D);
    const double lm2 = (Lm - 50) * (Lm - 50);
    const double Sl = 1 + (0.015 * lm2) / std::sqrt(20 + lm2);
    const double Sc = 1 + 0.045 * Cm, Sh = 1 + 0.015 * Cm * T;
    const double R = -2 * ch(Cm) * std::sin(60 * std::exp(-std::pow((hm - 275) / 25, 2)) * D);
    return std::sqrt(std::pow(dL / Sl, 2) + std::pow(dC / Sc, 2) + std::pow(dH / Sh, 2)
                     + R * dC * dH / (Sc * Sh));
}

bool sizar(std::string_view name) {
    for (auto key : {"kulak", "burunkanadi", "burunici", "agizici", "dudak"}) {
        if (name.find(key) != std::string_view::npos) return true;
    }
    return false;
}

const std::array<SkinRegion, 23> TEN = {{
    region("alin", 3, 2.3, 0.7, 0.22, 0.42, 0.35, 1.15),
    region("kasarasi", 2.9, 2.6, 0.7, 0.22, 0.42, 0.35, 1.15),
    region("sakak", 2.8, 1.8, 0.7, 0.28, 0.48, 0.25, 1),
    region("gozalti", 2.8, 2.8, 0.45, 0.28, 0.48, 0.25, 0.95),
    region("kazayagi", 2.7, 2.2, 0.65, 0.28, 0.48, 0.25, 0.95),
    region("burunsirti", 2.8, 3, 0.7, 0.21, 0.41, 0.38, 1.2),
    region("burunucu", 2.1, 4.4, 0.7, 0.2, 0.4, 0.4, 1.2),
    region("burunkanadi", 1.8, 4.8, 0.7, 0.2, 0.4, 0.4, 1.2),
    region("elmacik", 2, 3, 0.75, 0.26, 0.46, 0.3, 1),
    region("yanak", 2, 2.3, 0.75, 0.32, 0.52, 0.2, 0.9),
    region("oluk", 2.1, 2.7, 0.72, 0.27, 0.47, 0.28, 1),
    region("ustdudakderisi", 2.1, 2.3, 0.65, 0.28, 0.48, 0.25, 0.95),
    region("dudak", 2.1, 9, 0.65, 0.24, 0.5, 0.3, 1.1),
    region("cene", 2.1, 1.9, 0.65, 0.28, 0.48, 0.25, 0.95),
    region("cenealti", 2.4, 2.1, 0.68, 0.32, 0.52, 0.18, 0.85),
    region("boyun", 3.5, 3, 0.7, 0.34, 0.54, 0.15, 0.8),
    region("kulak", 1.4, 4.4, 0.75, 0.32, 0.52, 0.2, 0.9),
    region("kafaderisi", 2.8, 1.9, 0.7, 0.28, 0.48, 0.25, 1),
    region("kapak", 2.8, 2.8, 0.5, 0.28, 0.48, 0.25, 0.95),
    region("kapakici", 0.8, 9, 0.75, 0.08, 0.3, 0.7, 1),
    region("agizici", 0.6, 12, 0.7, 0.12, 0.3, 0.6, 1),
    region("burunici", 6, 14, 0.6, 0.2, 0.45, 0.3, 1),
    region("govde", 3, 2.5, 0.7, 0.34, 0.54, 0.15, 0.8),
}};

} // namespace nobody::skin
