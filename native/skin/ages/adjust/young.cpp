// src/doku/yascil.ts and src/doku/yassol.ts. The coordinates in both sets
// of measurements are in millimetres on the 400 mm skin UV square.
#include "adjust.hpp"
#include "skin/ages/shared.hpp"
#include "tables.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace nobody::skin::ages {
namespace {
double square(double x) { return x * x; }
double fourth(double x) { return square(square(x)); }
double ramp(double a, double b, double t) {
    const double q = std::clamp((t - a) / (b - a), 0.0, 1.0);
    return q * q * (3 - 2 * q);
}
} // namespace

bool cilYeri(double x, double y) {
    const double d = std::abs(x - 200);
    return y > 212 && y < 354 && d < 92
        && square((d - 43) / 21) + square((y - 272) / 14) > 1
        && !(d > 12 && d < 78 && y > 288 && y < 316);
}

bool cilAtom(double x, double y, int iv, int ib, double koyu) {
    return !(koyu > 0.35 && ib < 2 && iv < 3 && cilYeri(x, y));
}

double yuvarla(double x, double y, int ib) {
    const double d = std::abs(x - 200);
    const bool round = ib > 0 && y > 150 && cilYeri(x, std::max(y, 212.5))
        && square((d - 43) / 23) + square((y - 272) / 18) > 1.1
        && !(d < 40 && y < 212);
    return round ? (ib > 1 ? 1.8 : 1.35) : 1;
}

double alaca8(double x, double y) {
    const double d = std::abs(x - 200);
    const double k = 42 - 22 * ramp(248, 272, y);
    return 1 - 0.75 * ramp(k + 5, k - 5, d) * ramp(208, 218, y) * ramp(292, 280, y)
             - 0.6 * ramp(104, 114, x) * ramp(166, 156, x)
                   * ramp(184, 196, y) * ramp(262, 250, y);
}

std::vector<float> cilEk(int yas, std::vector<float> o) {
    if (yas != 0 && yas != 1) return o;
    // Each record takes eight 6-bit digits, in the order u,u,v,v,sigma,
    // aspect, angle, pigment. The last 70 freckles only appear at age 8.
    constexpr auto cil = tables::doku_yascil_CIL;
    static_assert(cil.size() % 8 == 0 && cil.size() >= 8 * 157);
    const auto k = [](size_t i) {
        return KOD64[static_cast<unsigned char>(tables::doku_yascil_CIL[i])];
    };
    const double p = yas ? 0.12 : 1;
    const size_t length = yas ? 157 * 8 : cil.size();
    o.reserve(o.size() + length);
    for (size_t q = 0; q < length; q += 8) {
        const double sigma = 1.35 * k(q + 4) / 50;
        const double angle = (k(q + 6) / 64.0) * std::numbers::pi;
        const double gain = 0.78 * p * k(q + 7) / 4;
        const double atom[] = {
            ((64 * k(q) + k(q + 1)) / 4095.0) * 400,
            ((64 * k(q + 2) + k(q + 3)) / 4095.0) * 400,
            std::cos(angle), std::sin(angle),
            sigma * k(q + 5) / 63, 2.65 * sigma, gain * 0.1000, gain * 0.0270
        };
        for (double v : atom) o.push_back(static_cast<float>(v));
    }
    return o;
}

double yakaPay(double x, double y) {
    if (y > 90) return 1;
    constexpr double collar[] = {
        74, 70, 65, 63.5, 62.5, 61, 61, 61, 62, 62, 62, 63, 64.5, 67, 69.5, 77
    };
    const double k = std::clamp((x - 125) / 10, 0.0, 14.999);
    const int i = static_cast<int>(k);
    const double t = std::clamp((y - collar[i] - (collar[i + 1] - collar[i]) * (k - i) - 2.5) / 6, 0.0, 1.0);
    return t * t * (3 - 2 * t);
}

double solPay(double x, double y) {
    if (x >= 199 || x <= 76 || y <= 136 || y >= 366) return 0;
    const double d = 200 - x;
    return (1 - ramp(184 - 34 * ramp(292, 314, y) - 28 * (1 - ramp(186, 206, y)), 199, x))
        * ramp(76, 88, x) * ramp(136, 152, y) * (1 - ramp(352, 366, y))
        * (1 - ramp(166, 178, x) * ramp(204, 212, y) * (1 - ramp(298, 308, y))
             * (1 - 0.65 * std::exp(-fourth((x - 174) / 9) - fourth((y - 228) / 14))))
        * (1 - 0.85 * std::exp(-fourth((x - 160) / 9.5) - fourth((y - 217) / 11)))
        * ramp(0.95, 1.35, std::hypot((d - 39) / 26, (y - 271) / 15))
        * ramp(0.95, 1.3, std::hypot(d / 38, (y - 199) / 15));
}

double solAtom(double x, double y) {
    const double w = solPay(x, y);
    if (w == 0) return 1;
    const double temple = std::exp(-fourth((x - 100) / 18) - fourth((y - 264) / 36));
    const double jaw = std::exp(-fourth((x - 103) / 20) - fourth((y - 184) / 26));
    return 1 - w * (0.5 + 0.35 * std::max(temple, jaw));
}

namespace {
struct Cubic {
    int at[4];
    double weight[4];
};

Cubic kat(double u, int n) {
    const int i = static_cast<int>(std::floor(u));
    const double t = u - i;
    const double t3 = std::pow(t, 3.0);
    Cubic r{{}, {
        std::pow(1 - t, 3.0) / 6,
        (3 * t3 - 6 * t * t + 4) / 6,
        (-3 * t3 + 3 * t * t + 3 * t + 1) / 6,
        t3 / 6
    }};
    for (int k = 0; k < 4; ++k) r.at[k] = std::clamp(i + k - 1, 0, n - 1);
    return r;
}
} // namespace

void solYaz(int yas, std::vector<float>& o, int n, int m, const AdjustBox& kutu, AdjustRanges ar) {
    const auto& tablo = yas ? TABLO24 : TABLO;
    const double x0 = yas ? 60 : 66, y0 = yas ? 126 : 130, spacing = yas ? 9 : 4.5;
    const int nx = yas ? 17 : 31, ny = yas ? 28 : 54;
    std::array<std::vector<float>, 3> values;
    for (int c = 0; c < 3; ++c) {
        const auto& [lo, hi, text] = tablo[c];
        if (text.size() != static_cast<size_t>(nx * ny)) {
            throw std::runtime_error("yassol table length mismatch");
        }
        values[c].reserve(nx * ny);
        int q = 0;
        for (unsigned char digit : text) {
            q = (q + KOD64[digit]) & 63;
            values[c].push_back(static_cast<float>(lo + (q / 63.0) * (hi - lo)));
        }
    }
    for (int j = 0; j < m; ++j) {
        const double y = (kutu[1] + ((j + 0.5) / m) * kutu[3]) * 400;
        const auto sy = kat((y - y0) / spacing - 0.5, ny);
        for (int i = 0; i < n; ++i) {
            const double x = (kutu[0] + ((i + 0.5) / n) * kutu[2]) * 400;
            const double w = solPay(x, y);
            if (w < 0.002) continue;
            const auto sx = kat((x - x0) / spacing - 0.5, nx);
            for (int c = 0; c < 3; ++c) {
                double v = 0;
                for (int b = 0; b < 4; ++b) for (int a = 0; a < 4; ++a) {
                    v += sy.weight[b] * sx.weight[a] * values[c][sy.at[b] * nx + sx.at[a]];
                }
                // The age-8 table is absolute. The age-24 table encodes a tint delta.
                const auto [l, u] = ar[c];
                const int k = 4 * (j * n + i) + c;
                const double change = (yas ? v / (u - l) : (v - l) / (u - l)) * 255
                                    - (yas ? 0 : o[k]);
                o[k] = static_cast<float>(o[k] + w * change);
            }
        }
    }
}

} // namespace nobody::skin::ages
