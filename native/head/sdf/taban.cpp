// src/kafes/taban.ts: reconstruct the symmetric 4 mm head and neck field.
#include "../dizi.hpp"
#include "common.hpp"
#include "tables.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace nobody::head::sdf {
namespace {
constexpr int nx = 58, ny = 104, nz = 70;
constexpr int mirror = 3, halfWidth = nx - mirror;
constexpr int coarseX = 15, coarseY = 27, coarseZ = 19;
constexpr double coarseStep = 0.25, fineStep = 0.02, invSpacing = 1.0 / 4.0;

// Lorenzo predictor. Missing residuals are zero and do not consume any bytes.
template<class Reader, class Keep>
std::vector<int> sira(int width, int height, int depth, Reader& read, Keep keep) {
    const int y = width, z = width * height;
    std::vector<int> q(z * depth);
    int o = 0;
    for (int k = 0; k < depth; ++k) {
        for (int j = 0; j < height; ++j) {
            for (int i = 0; i < width; ++i, ++o) {
                if (!keep(i, j, k, o)) continue;
                int t = i ? q[o - 1] : 0;
                if (j) {
                    t += q[o - y];
                    if (i) t -= q[o - y - 1];
                }
                if (k) {
                    t += q[o - z];
                    if (i) t -= q[o - z - 1];
                    if (j) {
                        t -= q[o - z - y];
                        if (i) t += q[o - z - y - 1];
                    }
                }
                q[o] = t + isaretli(read());
            }
        }
    }
    return q;
}

// Interpolate from 16 mm knots, keeping the original Float32 round trip.
std::vector<float> yay(const std::vector<int>& coarse) {
    std::vector<float> out(halfWidth * ny * nz);
    int o = 0;
    for (int k = 0; k < nz; ++k) {
        const int kk = std::min(coarseZ - 2, k >> 2);
        const double w = k / 4.0 - kk;
        for (int j = 0; j < ny; ++j) {
            const int jj = std::min(coarseY - 2, j >> 2);
            const double v = j / 4.0 - jj;
            const int e = (kk * coarseY + jj) * coarseX, f = e + coarseX;
            const int g = e + coarseX * coarseY, h = g + coarseX;
            const double p0 = (1 - v) * (1 - w), p1 = v * (1 - w);
            const double p2 = (1 - v) * w, p3 = v * w;
            const auto knot = [&](int offset) {
                return coarseStep * (p0 * coarse[e + offset] + p1 * coarse[f + offset]
                                   + p2 * coarse[g + offset] + p3 * coarse[h + offset]);
            };
            double u0 = 0, u1 = knot(0);
            for (int i = 0; i < halfWidth; ++i) {
                const int s = i & 3;
                if (!s) {
                    u0 = u1;
                    u1 = knot(std::min(coarseX - 1, (i >> 2) + 1));
                }
                out[o++] = static_cast<float>(u0 + (u1 - u0) * s / 4);
            }
        }
    }
    return out;
}

std::vector<double> tabanOku() {
    auto read = okur(decode(tables::kafes_taban_tablo_TABAN));
    const auto coarse = sira(coarseX, coarseY, coarseZ, read,
                             [](int, int, int, int) { return true; });
    const auto s = yay(coarse);
    const auto q = sira(halfWidth, ny, nz, read, [&](int i, int j, int k, int o) {
        return std::abs(s[o]) < 8 || (i < 10 && j > 39 && j < 52 && k > 47 && k < 61);
    });
    std::vector<double> v(nx * ny * nz);
    for (int r = 0, o = 0; r < nx * ny * nz; r += nx) {
        for (int i = mirror; i < nx; ++i, ++o) v[r + i] = s[o] + fineStep * q[o];
        for (int i = 0; i < mirror; ++i) v[r + i] = v[r + 2 * mirror - i];
    }
    return v;
}
} // namespace

// Cubic B-spline. Mode 1 records a tangent plane for mode 2's nearby probes.
double taban(double x, double y, double z, int kip) {
    static const auto v = tabanOku();
    static thread_local std::array<double, 7> plane{};
    if (kip == 2) {
        return plane[3] + plane[4] * (x - plane[0]) + plane[5] * (y - plane[1])
                        + plane[6] * (z - plane[2]);
    }
    double w[24];
    const auto weights = [&](double t, int offset) {
        const double a = 1 - t;
        double* p = w + offset;
        p[0] = a * a * a / 6;
        p[1] = (3 * t * t * t - 6 * t * t + 4) / 6;
        p[2] = (3 * a * a * a - 6 * a * a + 4) / 6;
        p[3] = t * t * t / 6;
        if (kip) {
            p[12] = -a * a / 2 * invSpacing;
            p[13] = (1.5 * t * t - 2 * t) * invSpacing;
            p[14] = (2 * a - 1.5 * a * a) * invSpacing;
            p[15] = t * t / 2 * invSpacing;
        }
    };
    const double a = (x + 12) * invSpacing, b = (y + 268) * invSpacing, c = (z + 128) * invSpacing;
    const int i = std::clamp(static_cast<int>(a), 1, nx - 3);
    const int j = std::clamp(static_cast<int>(b), 1, ny - 3);
    const int k = std::clamp(static_cast<int>(c), 1, nz - 3);
    weights(a - i, 0);
    weights(b - j, 4);
    weights(c - k, 8);
    double t = 0, gx = 0, gy = 0, gz = 0;
    for (int r = 0; r < 4; ++r) {
        double p = 0, px = 0, py = 0;
        for (int q = 0; q < 4; ++q) {
            const int e = ((k + r - 1) * ny + j + q - 1) * nx + i - 1;
            const double row = v[e] * w[0] + v[e+1] * w[1] + v[e+2] * w[2] + v[e+3] * w[3];
            p += w[4 + q] * row;
            if (kip) {
                py += w[16 + q] * row;
                px += w[4 + q] * (v[e] * w[12] + v[e+1] * w[13] + v[e+2] * w[14] + v[e+3] * w[15]);
            }
        }
        t += w[8 + r] * p;
        if (kip) {
            gx += w[8 + r] * px;
            gy += w[8 + r] * py;
            gz += w[20 + r] * p;
        }
    }
    if (kip) plane = {x, y, z, t, gx, gy, gz};
    return t;
}
} // namespace nobody::head::sdf
