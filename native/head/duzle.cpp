// src/yas/duzle.ts — age-specific corrections after decoding the measured shapes.
// Positions are millimetres in the uncut cage. Weights round to float on storage.
#include "head.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <functional>
#include <span>
#include <utility>
#include <vector>

namespace nobody::head {
namespace {

using Point = std::array<double, 3>;
using Weights = std::vector<float>;
using Surface = std::function<int(int)>;

constexpr Point OLUK[] = {
    {54.6, -29, 10.5},
    {53.5, -34, 13},
    {52.3, -39.3, 17.5},
    {52.2, -47.3, 27.1},
    {49.7, -54.9, 30.1},
    {45.2, -61.1, 46.6},
    {37, -67, 58.5},
};
constexpr Point KENAR90[] = {
    {41.9, 16.8, 88.6},
    {43.4, 16.7, 86.9},
    {44.1, 16.7, 83.7},
    {44.8, 16.5, 81.1},
    {44.2, 15, 82.6},
    {43.5, 14.1, 84.3},
};

struct Axis {
    Point a, b;
    double outer, inner;
    int passes;
};

constexpr Axis OMUZ90 = {{60, -106, 0}, {64, -118, -30}, 27, 11, 300};
constexpr Axis SAKAK90 = {{55.3, 37.5, 75.4}, {57, 71.6, 67.6}, 15, 5, 40};
constexpr Axis PERDEY[] = {
    {{14, -99, 69}, {22, -152, 34}, 15, 8, 16},
    {{-13, -101, 73}, {-18, -152, 37}, 14, 7, 14},
    {{25, -120, 46}, {27, -146, 26}, 13, 5, 40},
};

// Each path sample stores position, skin normal and strength.
using Sample = std::array<double, 7>;
constexpr Sample KIV90[] = {
    {22.3, -23.8, 92.3, -0.27, -0.44, 0.86, 0},
    {24, -24.8, 92.3, -0.24, -0.42, 0.87, 0.6},
    {27.9, -28.8, 91.3, -0.23, -0.42, 0.88, 0.9},
    {30.8, -36, 88.6, -0.26, -0.43, 0.86, 1},
    {34.1, -41.9, 86.6, -0.31, -0.44, 0.84, 1},
    {36.3, -47.5, 83.2, -0.32, -0.4, 0.86, 1},
    {37.7, -53.3, 81.2, -0.24, -0.31, 0.92, 1},
    {38.8, -58.1, 80.9, -0.05, -0.23, 0.97, 1},
    {40.8, -63, 80.2, 0.2, -0.21, 0.96, 0.95},
    {42.1, -67.5, 78.6, 0.42, -0.24, 0.88, 0.85},
    {42.6, -71.3, 77.3, 0.56, -0.3, 0.77, 0.55},
    {42.5, -74.8, 75.7, 0.64, -0.39, 0.67, 0},
};
constexpr Sample PERDE_R[] = {
    {15.9, -98.1, 86.1, 0.13, -0.75, 0.64, 0},
    {13.9, -99.1, 75.7, 0.01, -0.7, 0.71, 0.6},
    {12.5, -101.2, 66.5, -0.05, -0.61, 0.79, 0.95},
    {13, -106.4, 60.1, -0.02, -0.51, 0.86, 1},
    {15.8, -115.4, 56.1, 0.1, -0.43, 0.9, 1},
    {19.1, -125.7, 51.1, 0.22, -0.39, 0.89, 1},
    {20.8, -134.6, 44.1, 0.29, -0.38, 0.88, 0.95},
    {21.5, -141.6, 37.7, 0.3, -0.35, 0.89, 0.85},
    {22, -146.9, 34, 0.28, -0.26, 0.92, 0.65},
    {22.4, -151.6, 33.3, 0.24, -0.14, 0.96, 0.35},
    {22.8, -156.3, 34.5, 0.19, -0.0, 0.98, 0},
};
constexpr Sample PERDE_L[] = {
    {-18.1, -96.1, 80, -0.37, -0.73, 0.58, 0},
    {-14.3, -100, 76.3, -0.37, -0.64, 0.68, 0.6},
    {-11.7, -104.3, 73, -0.35, -0.56, 0.75, 0.95},
    {-11.2, -109.7, 68.2, -0.3, -0.51, 0.81, 1},
    {-12.7, -116.8, 60.6, -0.26, -0.48, 0.84, 1},
    {-14.5, -125.5, 52.4, -0.25, -0.44, 0.86, 1},
    {-16, -134.3, 45.6, -0.24, -0.41, 0.88, 0.95},
    {-17.2, -142.1, 40.8, -0.25, -0.37, 0.89, 0.8},
    {-17.9, -148.4, 37.9, -0.25, -0.34, 0.91, 0.55},
    {-17.9, -153.2, 36, -0.25, -0.31, 0.92, 0.25},
    {-17.3, -157.6, 34.4, -0.25, -0.27, 0.93, 0},
};
struct Fold {
    std::span<const Sample> path;
    std::array<double, 5> shape;
    int inside;
};
constexpr Fold PERDE[] = {
    {PERDE_R, {4.6, 4.2, 7.5, 0.6, 6.5}, -1},
    {PERDE_L, {2.6, 3.8, 6.5, 0.5, 6.5}, 1},
};

struct Projection {
    Point edge;
    Point residual;
    double t;
};

template<class P>
Projection nearest(const P& a, const P& b, double x, double y, double z) {
    const Point e{b[0] - a[0], b[1] - a[1], b[2] - a[2]};
    const Point p{x - a[0], y - a[1], z - a[2]};
    const double t = std::clamp((p[0]*e[0] + p[1]*e[1] + p[2]*e[2]) /
                                (e[0]*e[0] + e[1]*e[1] + e[2]*e[2]), 0.0, 1.0);
    return {e, {p[0] - t*e[0], p[1] - t*e[1], p[2] - t*e[2]}, t};
}

double segmentDistance(const Point& a, const Point& b, double x, double y, double z) {
    const auto r = nearest(a, b, x, y, z).residual;
    return hypot3(r[0], r[1], r[2]);
}

double olukUzak(double x, double y, double z) {
    double d = 1e9;
    for (size_t i = 1; i < std::size(OLUK); ++i)
        d = std::min(d, segmentDistance(OLUK[i-1], OLUK[i], x, y, z));
    return d;
}

// The same quad ordering is used for each regional pass. An interior edge
// contributes twice, once per incident face, even at a selection boundary.
struct QuadNeighbours {
    U32 offsets, adjacent;

    QuadNeighbours(size_t n, const U32& q) : offsets(n + 1), adjacent(2*q.size()) {
        for (auto v : q) offsets[v + 1] += 2;
        for (size_t i = 0; i < n; ++i) offsets[i + 1] += offsets[i];
        auto cursor = offsets;
        for (size_t c = 0; c < q.size(); c += 4) {
            for (int e = 0; e < 4; ++e) {
                auto& dest = cursor[q[c + e]];
                adjacent[dest++] = q[c + ((e + 1) & 3)];
                adjacent[dest++] = q[c + ((e + 3) & 3)];
            }
        }
    }

    // Optional negative second pass is the volume-preserving Taubin pair.
    F64 yumusat(F64 a, const U32& selected, const Weights& w, int passes,
                double lambda = 0.5, double mu = 0.0) const {
        F64 b = a;
        auto step = [&](double k) {
            for (auto v : selected) {
                const auto first = offsets[v], end = offsets[v + 1];
                const double n = end - first, p = k * w[v];
                double x = 0, y = 0, z = 0;
                for (auto j = first; j < end; ++j) {
                    const auto u = 3*adjacent[j];
                    x += a[u];
                    y += a[u + 1];
                    z += a[u + 2];
                }
                const auto i = 3*v;
                b[i]     = a[i]     + p * (x / n - a[i]);
                b[i + 1] = a[i + 1] + p * (y / n - a[i + 1]);
                b[i + 2] = a[i + 2] + p * (z / n - a[i + 2]);
            }
            a.swap(b);
        };
        for (int t = 0; t < passes; ++t) {
            step(lambda);
            if (mu != 0) step(mu);
        }
        return a;
    }

    template<class Predicate, class Weight>
    void bolge(F64& y, const Predicate& keep, Weight weight, int passes) const {
        Weights w(y.size()/3);
        U32 selected;
        for (uint32_t v = 0; v < w.size(); ++v) {
            const double k = weight(y[3*v], y[3*v + 1], y[3*v + 2]);
            if (k > 0 && keep(v)) {
                w[v] = static_cast<float>(k);
                selected.push_back(v);
            }
        }
        y = yumusat(std::move(y), selected, w, passes);
    }
};

double gozKose90(double x, double y, double z) {
    const double d = hypot3(x - 47.4, y - 19.9, z - 82.5);
    if (d >= 6) return 0;
    double k = 1e9;
    for (const auto& p : KENAR90)
        k = std::min(k, hypot3(x - p[0], y - p[1], z - p[2]));
    return yum(6, 2.6, d) * yum(1, 2.6, k);
}

// The two-argument Math.hypot path omits the compensation step used for
// three arguments. Adding a third zero can change the last bit of the norm.
double planarNorm(double x, double y) {
    const double scale = std::max(std::abs(x), std::abs(y));
    if (scale == 0.0) return 0.0;
    x /= scale;
    y /= scale;
    return std::sqrt(x*x + y*y) * scale;
}

// Select the closest point in a metric that de-emphasizes normal distance.
// Interpolated normals keep their original lengths, as in the measured profile.
template<class Height>
void yolda(F64& Y, const Surface& dis, std::span<const Sample> path,
           const std::array<double, 5>& bounds, double width, Height height) {
    for (int v = 0; v < static_cast<int>(Y.size()/3); ++v) {
        const double x = Y[3*v], y = Y[3*v + 1], z = Y[3*v + 2];
        if (x < bounds[0] || x > bounds[1] || y < bounds[2] ||
            y > bounds[3] || z < bounds[4] || !dis(v)) continue;
        double en = 1e9, strength = 0, side = 0;
        Point direction{};
        for (size_t i = 1; i < path.size(); ++i) {
            const auto& a = path[i-1];
            const auto& b = path[i];
            const auto [e, r, t] = nearest(a, b, x, y, z);
            Point n{};
            for (int j = 0; j < 3; ++j) n[j] = a[3+j] + t * (b[3+j] - a[3+j]);
            const double dn = r[0]*n[0] + r[1]*n[1] + r[2]*n[2];
            const double u = hypot3(r[0] - dn*n[0], r[1] - dn*n[1], r[2] - dn*n[2]);
            const double k = planarNorm(u, 0.4*dn);
            if (k < en) {
                en = k;
                direction = n;
                strength = a[6] + t * (b[6] - a[6]);
                side = -e[1]*r[0] + e[0]*r[1];
            }
        }
        if (en > width || strength <= 0) continue;
        const double m = strength * height(en, side);
        for (int k = 0; k < 3; ++k) Y[3*v + k] += m * direction[k];
    }
}

void kivrim(F64& Y, const Surface& dis) {
    yolda(Y, dis, KIV90, {12, 48, -88, -14, 66}, 9, [](double en, double yan) {
        const double o = en / 1.7, s = en / 3.4;
        return -2.0 * std::exp(-o*o) + (yan > 0 ? s*s * std::exp(1 - s*s) : 0);
    });
}

void perde(F64& Y, const Surface& dis) {
    for (const auto& fold : PERDE) {
        yolda(Y, dis, fold.path, {-60, 60, -166, -84, 10}, 18, [&](double en, double yan) {
            const auto& g = fold.shape;
            const bool inside = yan * fold.inside > 0;
            const double t = en / (inside ? g[1] : g[2]), s = (en - g[4]) / 2.4;
            return g[0] * std::exp(-t*t) - (inside ? g[3] * std::exp(-s*s) : 0);
        });
    }
}

} // namespace

int yasDuzle(int yas, F64& Y, const U32& q, const std::function<int(int)>& dis,
             const std::function<bool(int)>& gozDeri) {
    if (yas != 8 && yas != 90) return 0;
    const int n = static_cast<int>(Y.size()/3);
    const QuadNeighbours mesh(n, q);
    if (yas == 90) {
        mesh.bolge(Y, [&](int v) { return gozDeri ? gozDeri(v) : dis(v) == 1; }, gozKose90, 60);
    }

    Weights w(n), w2(n);
    U32 selected;
    for (int v = 0; v < n; ++v) {
        const double x = std::abs(Y[3*v]), y = Y[3*v + 1], z = Y[3*v + 2];
        if (y > -24 || y < -185 || !dis(v) || (yas == 8 && dis(v) > 1)) continue;
        if (yas == 8) {
            const double d = z > -25 && z < 72 && x > 18 ? olukUzak(x, y, z) : 1e9;
            const double u = yum(-24, -34, y);
            w2[v] = static_cast<float>(u * yum(36, 22, d));
            w[v] = static_cast<float>(u * yum(15, 2, d));
        } else {
            const double d = segmentDistance({17, -57, 95}, {17.5, -92, 98}, Y[3*v], y, z);
            w2[v] = static_cast<float>(yum(18, 7, d) * yum(-54, -60, y));
            w[v] = static_cast<float>(yum(-90, -99, y) * yum(72, 50, x) *
                                      yum(-5, 15, z) * yum(-185, -165, y));
        }
        if (w[v] > 0 || w2[v] > 0) selected.push_back(v);
    }

    if (yas == 8) {
        Y = mesh.yumusat(std::move(Y), selected, w2, 15, 0.5, -0.53);
        Y = mesh.yumusat(std::move(Y), selected, w, 60);
        return static_cast<int>(selected.size());
    }

    Y = mesh.yumusat(std::move(Y), selected, w2, 90);
    kivrim(Y, dis);
    auto D = mesh.yumusat(Y, selected, w, 20, 0.5, -0.53);
    D = mesh.yumusat(std::move(D), selected, w, 6);
    const auto G = mesh.yumusat(D, selected, w, 120);
    for (auto v : selected) {
        const auto c = 3*v;
        const double ic = (D[c] - G[c])*G[c] + (D[c + 2] - G[c + 2])*(G[c + 2] - 20);
        const double k = ic < 0 ? 0.65 : 0.75;
        for (int e = 0; e < 3; ++e) Y[c + e] = G[c + e] + k * (D[c + e] - G[c + e]);
    }

    auto smoothAxis = [&](const Axis& a, double x0) {
        mesh.bolge(Y, [&](int v) { return dis(v) == 1; }, [&](double x, double y, double z) {
            return x < x0 ? 0.0 : yum(a.outer, a.inner, segmentDistance(a.a, a.b, x, y, z));
        }, a.passes);
    };
    smoothAxis(OMUZ90, 20);
    smoothAxis(SAKAK90, 20);
    perde(Y, dis);
    for (const auto& a : PERDEY) smoothAxis(a, -99);
    return static_cast<int>(selected.size());
}

} // namespace nobody::head
