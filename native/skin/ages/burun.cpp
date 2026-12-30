// src/doku/yasburun.ts. Coordinates are millimetres in the 400 mm UV square.
#include "skin/ages/burun.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <utility>

namespace nobody::skin::ages {
namespace {
constexpr int X = 80, Y = 40;
constexpr double x0 = 140, y0 = 206, pitch = 1.5, sigma = 1.2;

double ramp(double a, double b, double t) {
    const double q = std::clamp((t - a) / (b - a), 0., 1.);
    return q * q * (3 - 2 * q);
}

struct Bands {
    std::vector<float> low, high;
};

// The wide component belongs to the interpolated pigment tile. Only the
// remaining high frequencies should receive the age layer's contrast gain.
Bands ayir(int yas) {
    if (yas < 0 || yas >= int(BURUN.size()) || BURUN[yas].mel.empty()) return {};
    const auto& v = BURUN[yas];
    constexpr int count = X * Y;
    if (v.mel.size() != count || v.kan.size() != count)
        throw std::runtime_error("Invalid nose pigment grid");
    std::vector<float> raw(2 * count);
    for (int i = 0; i < 2 * count; ++i) {
        const auto c = (i % 2 ? v.kan : v.mel)[i / 2];
        raw[i] = float((KOD64[static_cast<unsigned char>(c)] - 31) / 31. * v.scale);
    }
    std::array<double, 11> kernel{};
    for (int q = -5; q <= 5; ++q)
        kernel[q + 5] = std::exp(-0.5 * (q * 0.5) * (q * 0.5));
    auto a = raw;
    std::vector<float> b(a.size());
    for (int axis = 0; axis < 2; ++axis) {
        for (int i = 0; i < 2 * count; ++i) {
            const int x = (i / 2) % X, y = (i / 2) / X;
            double s = 0, t = 0;
            for (int q = -5; q <= 5; ++q) {
                const double g = kernel[q + 5];
                const int p = x + (axis ? 0 : q), r = y + (axis ? q : 0);
                t += g; // outside the measured rectangle samples are zero
                if (p >= 0 && r >= 0 && p < X && r < Y)
                    s += g * a[2 * (r * X + p) + i % 2];
            }
            b[i] = float(s / t);
        }
        a.swap(b);
    }
    for (int i = 0; i < 2 * count; ++i)
        raw[i] = float(double(raw[i]) - a[i]);
    return {std::move(a), std::move(raw)};
}
} // namespace

bool burunAtom(double x, double y, int renk, int iv, int ib, double koyu) {
    const double d = std::abs(x - 200);
    if (y < 208 || y > 262) return true;
    if (y < 250 && d < 48 && koyu > 2.5) return false;
    if (y > 213 && d < 35 - std::max(0., y - 240) * 0.5)
        return iv < 2 && ib < (renk ? 1 : 2);
    return !(y < 250 && d < 48) || iv < 2;
}

bool yanAtom(double x, double y, int ib) {
    const double d = std::abs(x - 200);
    return !(ib > 0 && y > 246 && y < 276 && d > 14 && d < 42 - std::max(0., y - 258) * 0.5);
}

std::vector<float> burunEk(int yas, std::vector<float> o) {
    const auto v = ayir(yas).high;
    if (v.empty()) return o;
    constexpr double L = 2.65 * sigma;
    const double kat = (pitch * pitch) / (std::sqrt(2 * std::numbers::pi) * sigma * L * (16. / 15));
    for (int i = 0; i < X * Y; ++i) {
        const double mel = v[2 * i], kan = v[2 * i + 1];
        if (std::abs(mel) + std::abs(kan) <= 0.004) continue;
        const double x = x0 + (i % X + 0.5) * pitch, y = y0 + (i / X + 0.5) * pitch;
        const double g = yas ? 1. : 1 - 0.7 * ramp(36, 28, std::abs(x - 200)) * ramp(222, 232, y);
        o.insert(o.end(), {float(x), float(y), 1.f, 0.f, float(sigma), float(L),
                           float(mel * kat * g), float(kan * kat * g)});
    }
    return o;
}

std::vector<float> kabaRenk(const YasKanal& z, double pay, int yas, double (*kat)(int, double)) {
    constexpr int G = IZGARA, width = 2;
    auto v = katsayi(z);
    if (z.g != G) v = ornekle(v, z.g, G, G);
    std::array<double, 4 * width + 1> w{};
    double t = 0;
    for (int q = 0; q < int(w.size()); ++q) {
        const double a = double(q - 2 * width) / width;
        w[q] = std::exp(-0.5 * a * a);
        t += w[q];
    }
    // The full skin grid extends its edge samples. Float32 rounding happens
    // after each blur pass and again after high-frequency gain.
    auto a = v;
    std::vector<float> b(G * G);
    for (int axis = 0; axis < 2; ++axis) {
        for (int y = 0; y < G; ++y) for (int x = 0; x < G; ++x) {
            double s = 0;
            for (int q = 0; q < int(w.size()); ++q) {
                const int e = q - 2 * width;
                const int row = std::clamp(y + (axis ? e : 0), 0, G - 1);
                const int col = std::clamp(x + (axis ? 0 : e), 0, G - 1);
                s += w[q] * a[row * G + col];
            }
            b[y * G + x] = float(s / t);
        }
        a.swap(b);
    }
    for (int i = 0; i < G * G; ++i)
        a[i] = float((double(v[i]) - a[i]) * (1 + pay * kat(yas, (i / G + 0.5) / G)));
    return a;
}

double olukPay(double x, double y) {
    const double d = std::abs(x - 200);
    return ramp(20, 27, d) * ramp(62, 52, d) * ramp(200, 207, y) * ramp(246, 236, y);
}

std::function<std::array<double, 2>(double, double)> burunGenis(int yas) {
    return [v = ayir(yas).low](double x, double y) -> std::array<double, 2> {
        const double a = (x - x0) / pitch - 0.5, b = (y - y0) / pitch - 0.5;
        const int i = int(std::floor(a)), j = int(std::floor(b));
        if (v.empty() || i < 0 || j < 0 || i > X - 2 || j > Y - 2) return {};
        const double f = a - i, g = b - j;
        const int k = 2 * (j * X + i);
        auto al = [&](int c) {
            return (v[k + c] * (1 - f) + v[k + 2 + c] * f) * (1 - g)
                 + (v[k + 2 * X + c] * (1 - f) + v[k + 2 * X + 2 + c] * f) * g;
        };
        return {al(0), al(1)};
    };
}

double burunEnBoy(int yas, double x, double y) {
    if (yas < 0 || yas >= int(ENBOY.size()) || ENBOY[yas].empty()) return 0;
    const auto t = ENBOY[yas];
    const double u = (x - 140) / 6 - 0.5, v = (y - 206) / 5 - 0.5;
    const int i = int(std::floor(u)), j = int(std::floor(v));
    const double f = u - i, g = v - j;
    auto al = [&](int a, int b) {
        if (a < 0 || b < 0 || a > 19 || b > 11) return 0.;
        return KOD64[static_cast<unsigned char>(t[b * 20 + a])] / 63. * 1.2 - 0.6;
    };
    return (al(i, j) * (1 - f) + al(i + 1, j) * f) * (1 - g)
         + (al(i, j + 1) * (1 - f) + al(i + 1, j + 1) * f) * g;
}
} // namespace nobody::skin::ages
