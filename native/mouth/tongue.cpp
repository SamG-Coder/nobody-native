// Direct port of src/agiz/dil.ts. All distances here are millimetres,
// relative to the head with the jaw closed.
#include "oral.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace nobody::mouth {
namespace {
using Centreline = std::array<V2, 6>;

constexpr Centreline rest{{{-74,24}, {-58,32}, {-50.6,46}, {-50.2,60}, {-51.2,72.5}, {-55.6,81.8}}};
constexpr Centreline mid{{{-74,25.5}, {-59,35}, {-51,51}, {-47,67}, {-46.6,83}, {-50,98}}};
constexpr Centreline extended{{{-74,27}, {-60,38}, {-51,56}, {-46.2,75}, {-46.2,95}, {-55.2,116}}};
constexpr Centreline swallow{{{-70,24}, {-50,30}, {-38.8,46}, {-38.6,60}, {-41.5,72}, {-46.5,81}}};
constexpr Centreline retracted{{{-74,24}, {-58.5,32}, {-51.2,45.5}, {-51,58.5}, {-54,69.5}, {-59,78.5}}};
constexpr V6 restWidth{15, 17.5, 18, 17, 14, 9};
constexpr V6 extendedWidth{15, 16.5, 17, 16, 14.5, 10.5};
constexpr V6 restThickness{12, 15, 14, 11, 8, 4.6};
constexpr int rows = 58;
constexpr int columns = 42;

// Catmull-Rom, extrapolating the end tangents with the endpoint gradients.
double kub(const V6& points, double t) {
    constexpr int n = 5;
    const double a = std::clamp(t * n, 0.0, n - 1e-6);
    const int i = static_cast<int>(std::floor(a));
    const double u = a - i;
    auto p = [&](int j) {
        return points[std::clamp(j, 0, n)] +
            (j < 0 ? points[0] - points[1] : j > n ? points[n] - points[n-1] : 0.0);
    };
    return 0.5 * (2 * p(i) + (p(i+1) - p(i-1)) * u +
                  (2 * p(i-1) - 5 * p(i) + 4 * p(i+1) - p(i+2)) * u * u +
                  (3 * p(i) - p(i-1) - 3 * p(i+1) + p(i+2)) * std::pow(u, 3.0));
}
} // namespace

Yigin dilAg(const DilHal& h0, const AgizKisi& k) {
    // During lip licking, yas.wgsl builds the path from the moving mouth
    // instead. Preserve the original pose parameters in f.zw for that step.
    const double lick = yum(0, 0.1, h0.uzat) * yum(0.95, 0.7, h0.uzat);
    const double g = h0.uzat * (1 - lick);
    const double lift = h0.kaldir * (1 - lick);
    V6 yPath{}, zPath{}, restY{}, widths{}, thicknesses{};
    for (int i = 0; i < 6; ++i) {
        const double u = i / 5.0;
        const double incisors = (k.altKenar + 52.5) * yum(0, 0.6, u);
        auto blend = [&](int axis) {
            double v = rest[i][axis] * (1 - g) * (1 - 2 * g) +
                       4 * mid[i][axis] * g * (1 - g) + extended[i][axis] * g * (2 * g - 1);
            v += h0.yut * (swallow[i][axis] - rest[i][axis]);
            v += h0.cek * (retracted[i][axis] - rest[i][axis]);
            return v;
        };
        // Initially lift the tip over the lower incisors by up to 8 mm.
        yPath[i] = blend(0) + (incisors +
            8 * (yum(0, 0.12, g) - yum(0.3, 0.65, g)) * (u * u) +
            lift * (lift > 0 ? 13 : 9) * std::pow(u, 3.0));
        zPath[i] = blend(1) - std::abs(lift) * 2.5 * std::pow(u, 4.0);
        restY[i] = rest[i][0] + incisors;
        widths[i] = kar(restWidth[i], extendedWidth[i], g) * k.olcek;
        thicknesses[i] = restThickness[i] * (1 - 0.25 * g - 0.06 * h0.cek);
    }
    auto at = [&](double t) -> V2 { return {kub(yPath, t), kub(zPath, t)}; };
    std::array<double, rows + 1> distance{};
    for (int i = 1; i <= rows; ++i) {
        const V2 a = at(double(i-1) / rows), b = at(double(i) / rows);
        distance[i] = distance[i-1] + std::hypot(a[0] - b[0], a[1] - b[1]);
    }

    const double protrusion = std::min(1.0, 3 * g);
    const double tipStart = kar(0.78, 0.76, protrusion);
    Yigin mesh;
    mesh.izgara(rows + 1, columns, true, [&](int i, int j) -> Sample {
        const double t = double(i) / rows;
        const double u = std::max(0.0, (t - tipStart) / (1 - tipStart));
        const double cap = std::pow(std::max(0.0, 1 - std::pow(u, kar(2.4, 2, protrusion))),
                                    kar(0.42, 0.5, protrusion));
        const auto [y, z] = at(t);
        const V2 a = at(std::min(1.0, t + 0.01)), b = at(std::max(0.0, t - 0.01));
        const double len = std::hypot(a[0] - b[0], a[1] - b[1]);
        const double ty = (a[0] - b[0]) / (len ? len : 1);
        const double tz = (a[1] - b[1]) / (len ? len : 1);

        // Tooth impressions, groove and underside on a variable superellipse.
        const double halfWidth = kub(widths, t) * std::max(0.02, cap) *
            (1 + 0.02 * std::sin(9 * t + 1) + 0.02 * std::sin(50 * t) *
             yum(0.35, 0.5, t) * yum(0.97, 0.88, t));
        const double thickness = kub(thicknesses, t);
        const double kl = thickness * std::max(0.03, std::pow(cap, 0.8));
        const double angle = 2 * pi * j / columns;
        const double cs = std::cos(angle), sn = std::sin(angle);
        const double x = std::copysign(std::pow(std::abs(cs), 0.86), cs) * halfWidth;
        const double xn = x / std::max(halfWidth, 1e-3);
        const bool top = sn >= 0;
        double n;
        if (top) {
            n = kl * (0.62 * std::pow(std::abs(sn), 0.85) - 0.26);
            const double fade = yum(0.05, 0.25, t) * yum(1, 0.9, t);
            const double groove = x - 0.9 * std::sin(4.2 * t + 0.5);
            n -= std::min(0.42 * kl, (1.7 * std::exp(-(groove * groove) / 1.6) +
                 1.2 * std::exp(-((x - 0.3) * (x - 0.3)) / 20)) * fade * yum(0.2, 0.6, t));
            n += 0.14 * std::sin(0.7 * x + 7 * t) * std::sin(16 * t + 0.4 * x) * fade;
        } else {
            n = -0.64 * kl * std::pow(std::abs(sn), 0.7);
            n += std::min(0.36 * kl, 1.2 * std::exp(-(x * x) / 1.6) * yum(0.95, 0.7, t));
            n -= yum(0.55, 0.3, g) * std::max(0.0, y - kub(restY, t)) *
                 std::pow(std::abs(sn), 0.6) * yum(81, 73, z) * yum(0.3, 0.5, t);
        }
        n -= 0.36 * thickness * kar(0.9, 1, cap);
        const double lateral = h0.yana * 15 * std::pow(t, 3.0) + 0.5;
        const double weight = kar(kar(0.34, 0.42, std::min(1.0, 2 * g)), 1, yum(0, 0.85, t));
        return {{x + lateral, y + n * tz, z - n * ty}, weight,
                {xn, t, top ? 1.0 : 0.0, top ? 1.0 : 0.6},
                {x, distance[i], std::abs(h0.yana), h0.uzat}};
    }, Type::dil, true);

    // Close the tip *after* calculating the normals, keeping separate UVs.
    const V2 a = at(1), b = at(0.97);
    const double len = std::hypot(a[0] - b[0], a[1] - b[1]);
    V3 tip{};
    for (int c = 0; c < 3; ++c) {
        for (int j = 0; j < columns; ++j)
            tip[c] += mesh.v[16 * (rows * columns + j) + c];
        tip[c] /= columns;
    }
    for (int i = rows - 1; i <= rows; ++i) {
        const double keep = i == rows ? 0.0 : 0.35;
        for (int j = 0; j < columns; ++j) {
            float* v = mesh.v.data() + 16 * (i * columns + j);
            if (i == rows)
                for (int c = 0; c < 3; ++c) v[c] = static_cast<float>(tip[c]);
            v[4] = static_cast<float>(v[4] * keep);
            v[5] = static_cast<float>(v[5] * keep + (1 - keep) * (0.35 + (a[0] - b[0]) / len));
            v[6] = static_cast<float>(v[6] * keep + (1 - keep) * (a[1] - b[1]) / len);
        }
    }
    return mesh;
}
} // namespace nobody::mouth
