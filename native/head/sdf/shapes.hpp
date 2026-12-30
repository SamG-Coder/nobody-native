#pragma once

#include "../head.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <vector>

// Runtime distance primitives of src/yontu/sdf.ts. Units are millimetres.
namespace nobody::head::sdf {
extern thread_local int kip;
using Triple = std::array<double, 3>;
using Sample = std::array<double, 4>;

inline double square(double x) { return x * x; }

inline double smin(double a, double b, double k) {
    const double h = k - std::abs(a - b);
    return (a < b ? a : b) - (h > 0 ? h * h * h / (6 * k * k) : 0);
}
inline double smax(double a, double b, double k) { return -smin(-a, -b, k); }

inline double gecis(double a, double b, double x) {
    const double t = std::clamp((x - a) / (b - a), 0., 1.);
    return t * t * (3 - 2 * t);
}

// Natural cubic spline, sampled at 513 abscissae. Only the interval
// interiors use linear interpolation. Extrapolation uses the end slope.
class Cizgi {
    static constexpr int N = 512;
    std::vector<Sample> points;
    std::vector<double> m;
    std::array<double, N + 1> values{};
    double x0, x1, q;

    double tam(double x) const {
        size_t i = 0;
        while (i < points.size() - 2 && x > points[i + 1][0]) ++i;
        const auto &p = points[i], &r = points[i + 1];
        const double h = r[0] - p[0], u = std::clamp(x, x0, x1);
        const double a = (r[0] - u) / h, b = 1 - a;
        const double y = a * p[1] + b * r[1] +
            ((a * a * a - a) * m[i] + (b * b * b - b) * m[i + 1]) * h * h / 6;
        const double e = (r[1] - p[1]) / h +
            ((3 * b * b - 1) * m[i + 1] - (3 * a * a - 1) * m[i]) * h / 6;
        return y + (x - u) * e;
    }
public:
    explicit Cizgi(const std::vector<Sample>& p) : points(p), m(p.size()) {
        std::stable_sort(points.begin(), points.end(),
            [](const auto& a, const auto& b) { return a[0] < b[0]; });
        const size_t n = points.size();
        std::vector<double> c(n), d(n);
        for (size_t i = 1; i < n - 1; ++i) {
            const double h0 = points[i][0] - points[i - 1][0];
            const double h1 = points[i + 1][0] - points[i][0];
            const double w = 2 * (h0 + h1) - h0 * c[i - 1];
            c[i] = h1 / w;
            d[i] = (6 * ((points[i + 1][1] - points[i][1]) / h1 -
                         (points[i][1] - points[i - 1][1]) / h0) - h0 * d[i - 1]) / w;
        }
        for (size_t i = n - 2; i > 0; --i) m[i] = d[i] - c[i] * m[i + 1];
        x0 = points.front()[0];
        x1 = points.back()[0];
        q = N / (x1 - x0);
        for (int i = 0; i <= N; ++i) values[i] = tam(x0 + (x1 - x0) * i / N);
    }
    double operator()(double x) const {
        if (x <= x0 || x >= x1) return tam(x);
        const double t = (x - x0) * q;
        const int i = std::min(N - 1, static_cast<int>(t));
        return values[i] + (values[i + 1] - values[i]) * (t - i);
    }
};

// Rotated ellipsoid with an analytic gradient for adjacent Newton samples.
class Elips {
    Triple center;
    double i, j, k, uzak, en, dip;
    std::array<double, 9> m{};
    std::array<double, 7> S{};
    bool uzakta = false;
public:
    Elips(Triple c, Triple r, Triple don = {}, double limit = 1e9)
        : center(c), i(1 / r[0]), j(1 / r[1]), k(1 / r[2]), uzak(limit),
          en(square(*std::max_element(r.begin(), r.end()) + limit)),
          dip(-*std::min_element(r.begin(), r.end())) {
        for (double& angle : don) angle = angle * std::numbers::pi / 180;
        const auto [a, b, g] = don;
        const double ca = std::cos(a), sa = std::sin(a), cb = std::cos(b);
        const double sb = std::sin(b), cg = std::cos(g), sg = std::sin(g);
        m = {cb * cg, sa * sb * cg - ca * sg, ca * sb * cg + sa * sg,
             cb * sg, sa * sb * sg + ca * cg, ca * sb * sg - sa * cg,
             -sb, sa * cb, ca * cb};
    }

    double operator()(double x, double y, double z) {
        if (kip == 2) {
            return uzakta ? uzak :
                S[3] + S[4] * (x - S[0]) + S[5] * (y - S[1]) + S[6] * (z - S[2]);
        }
        const double X = x - center[0], Y = y - center[1], Z = z - center[2];
        uzakta = X * X + Y * Y + Z * Z > en;
        if (uzakta) return uzak;
        const double u = (m[0] * X + m[3] * Y + m[6] * Z) * i;
        const double v = (m[1] * X + m[4] * Y + m[7] * Z) * j;
        const double w = (m[2] * X + m[5] * Y + m[8] * Z) * k;
        const double k0 = std::sqrt(u * u + v * v + w * w);
        const double k1 = std::sqrt(u * u * i * i + v * v * j * j + w * w * k * k);
        if (k1 < 1e-9) {
            S[3] = dip;
            S[4] = S[5] = S[6] = 0;
            return dip;
        }
        const double d = k0 * (k0 - 1) / k1;
        if (!kip) return d;
        const double a = (2 * k0 - 1) / (k0 * k1), b = d / (k1 * k1);
        const double p = u * i * (a - b * i * i);
        const double q = v * j * (a - b * j * j);
        const double s = w * k * (a - b * k * k);
        S = {x, y, z, d, m[0] * p + m[1] * q + m[2] * s,
             m[3] * p + m[4] * q + m[5] * s, m[6] * p + m[7] * q + m[8] * s};
        return d;
    }
};

inline Triple cross(const Triple& a, const Triple& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

// Match the normalized, compensated three-component Math.hypot sum.
inline Triple unit(Triple a) {
    const double length = hypot3(a[0], a[1], a[2]);
    for (double& t : a) t /= length;
    return a;
}
} // namespace nobody::head::sdf
