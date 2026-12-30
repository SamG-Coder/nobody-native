// src/giysi/oturt.ts. Fixed-step position-based cloth fitting in millimetres.
// JS Number intermediates are double. Match the rounding of Float32Array writes
// at every step, including the in-place constraint and contact projections.
#include "kalip.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace nobody::body {
namespace {

using Grid = std::vector<float>;

// Three-argument Math.hypot scales before summing and compensates the last term.
double length3(double x, double y, double z) {
    const double s = std::max({std::abs(x), std::abs(y), std::abs(z)});
    if (s == 0) return 0;
    x /= s;
    y /= s;
    z /= s;
    const double sum = x * x + y * y;
    const double correction = (x * x - sum) + y * y;
    return std::sqrt(sum + (z * z + correction)) * s;
}

// Shoulder line, parameterised by distance from the high point of the shoulder.
V3 omuz(double s, const Aski& aski) {
    const auto& line = aski.OMUZ;
    if (s < 0) {
        return {std::max(0.0, line[1][0] + s), line[1][1] + 4 * aski.s,
                line[1][2] - 0.35 * std::min(-s, 60 * aski.s)};
    }
    for (size_t k = 1; k + 1 < line.size(); ++k) {
        const auto& a = line[k];
        const auto& b = line[k + 1];
        const double len = length3(b[0] - a[0], b[1] - a[1], b[2] - a[2]);
        if (s <= len || k + 2 == line.size()) {
            const double t = s / len;
            return {a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1]),
                    a[2] + t * (b[2] - a[2])};
        }
        s -= len;
    }
    return line.back();
}

// Refine the grid with four-point interpolation. Columns wrap across the seam,
// whereas the two ends of the row axis use linear interpolation.
Grid incelt(const Grid& p, int cols, int rows) {
    const int cols2 = 2 * cols;
    const int rows2 = 2 * rows - 1;
    Grid horizontal(3 * cols2 * rows), out(3 * cols2 * rows2);
    for (int j = 0; j < rows; ++j) {
        for (int i = 0; i < cols; ++i) {
            for (int c = 0; c < 3; ++c) {
                const auto read = [&](int k) -> double {
                    return p[3 * ((i + k + cols) % cols + j * cols) + c];
                };
                const int v = 3 * (2 * i + j * cols2) + c;
                horizontal[v] = float(read(0));
                horizontal[v + 3] = float(0.5625 * (read(0) + read(1))
                                        - 0.0625 * (read(-1) + read(2)));
            }
        }
    }
    for (int j = 0; j < rows2; ++j) {
        for (int i = 0; i < 3 * cols2; ++i) {
            const auto read = [&](int k) -> double {
                return horizontal[i + 3 * cols2 * std::clamp(k, 0, rows - 1)];
            };
            const int k = j / 2;
            double value = read(k);
            if (j & 1) {
                value = k == 0 || k == rows - 2
                    ? 0.5 * (read(k) + read(k + 1))
                    : 0.5625 * (read(k) + read(k + 1)) - 0.0625 * (read(k - 1) + read(k + 2));
            }
            out[i + 3 * cols2 * j] = float(value);
        }
    }
    return out;
}

// Seed the direction in which the material buckles when stretch is enabled.
void burustur(Grid& p, const Beden& body, Zar& random, int cols, int band, double height) {
    std::array<std::array<double, 4>, 12> waves;
    for (auto& wave : waves) {
        wave = {(random() - 0.5) * 0.28, (random() - 0.5) * 0.09,
                (random() - 0.5) * 0.14, random() * 6.283};
    }
    for (size_t v = 3 * cols * (band + 1); v < p.size(); v += 3) {
        double q = 0;
        for (const auto& [x, y, z, phase] : waves) {
            q += std::sin(phase + x * p[v] + y * p[v + 1] + z * p[v + 2]);
        }
        std::array<double, 4> s;
        yokla(body, p[v], p[v + 1], p[v + 2], s);
        q = std::max(0.0, q) * 0.22 * height;
        for (int c = 0; c < 3; ++c) p[v + c] = float(p[v + c] + q * s[c + 1]);
    }
}

struct Stage {
    int stride, iterations;
    double gravity, stretch, friction;
};
constexpr std::array<Stage, 5> stages{{
    {4, 120, 0.30, 0, 0.6},
    {4,  80, 0.10, 0, 0.6},
    {2,  60, 0.07, 0, 0.6},
    {2,  90, 0.05, 1, 2.5},
    {1,  55, 0.05, 1, 2.5},
}};

void coz(Grid& p, const Kalip& pattern, const Beden& body, const Kumas& cloth,
         const Stage& stage, double gravityScale, bool last) {
    const int stride = stage.stride;
    const Kisit constraints = pattern.kisit(stride, stage.stretch);
    const size_t n = p.size(), m = constraints.boy.size();
    const double bandClearance = cloth.yaka.kalin / 2.0 + 0.25;
    const double bodyClearance = cloth.kalin + 0.15;
    const double gravity = stage.gravity * gravityScale * 9810 / (240 * 240);
    const size_t bandEnd = 3 * (A / stride) * (YK / stride + 1);
    Grid previous = p, checked(n), gap(n / 3);

    for (int t = 0; t < stage.iterations; ++t) {
        const double damping = last && t > 0.4 * stage.iterations ? 0.9 : 0.98;
        for (size_t v = 0; v < n; ++v) {
            const double x = p[v];
            const double d = std::clamp((x - previous[v]) * damping, -3.0, 3.0);
            previous[v] = p[v];
            p[v] = float(x + d);
        }
        for (size_t v = 1; v < n; v += 3) p[v] = float(p[v] - gravity);

        // Reverse the sweep every other step to avoid directional bias.
        for (size_t q0 = 0; q0 < m; ++q0) {
            const size_t q = (t & 1) ? m - 1 - q0 : q0;
            const int i = 3 * constraints.ij[2 * q], j = 3 * constraints.ij[2 * q + 1];
            const double x = double(p[j]) - p[i];
            const double y = double(p[j + 1]) - p[i + 1];
            const double z = double(p[j + 2]) - p[i + 2];
            const double len = std::sqrt(x * x + y * y + z * z);
            const double f = len - constraints.boy[q];
            const double w = (0.5 * f * (f > 0 ? constraints.k[q] : constraints.kb[q])) / len;
            if (w == 0) continue;
            p[i] = float(p[i] + w * x);
            p[i + 1] = float(p[i + 1] + w * y);
            p[i + 2] = float(p[i + 2] + w * z);
            p[j] = float(p[j] - w * x);
            p[j + 1] = float(p[j + 1] - w * y);
            p[j + 2] = float(p[j + 2] - w * z);
        }

        for (size_t v = 0; v < n; v += 3) {
            // Reuse a separation measurement until the point has moved half the gap.
            const double d = gap[v / 3];
            if (d > 0) {
                const double x = double(p[v]) - checked[v];
                const double y = double(p[v + 1]) - checked[v + 1];
                const double z = double(p[v + 2]) - checked[v + 2];
                if (x * x + y * y + z * z < 0.25 * d * d) continue;
            }
            std::array<double, 4> s;
            yokla(body, p[v], p[v + 1], p[v + 2], s);
            const double e = (v < bandEnd ? bandClearance : bodyClearance) - s[0];
            gap[v / 3] = float(-e);
            if (e <= 0) {
                for (int c = 0; c < 3; ++c) checked[v + c] = p[v + c];
                continue;
            }
            for (int c = 0; c < 3; ++c) p[v + c] = float(p[v + c] + e * s[c + 1]);
            const double x = double(p[v]) - previous[v];
            const double y = double(p[v + 1]) - previous[v + 1];
            const double z = double(p[v + 2]) - previous[v + 2];
            const double dot = x * s[1] + y * s[2] + z * s[3];
            const double tx = x - dot * s[1], ty = y - dot * s[2], tz = z - dot * s[3];
            const double len = std::sqrt(tx * tx + ty * ty + tz * tz);
            const double scale = std::min(1.0, stage.friction * e / (len + 1e-9));
            p[v] = float(p[v] - scale * tx);
            p[v + 1] = float(p[v + 1] - scale * ty);
            p[v + 2] = float(p[v + 2] - scale * tz);
        }
    }
}

} // namespace

std::vector<float> ilkYer(const Kumas& K, const Kalip& L, const Aski& aski) {
    Grid p(3 * N);
    const double angle = K.omuzEgim * std::numbers::pi / 180;
    const double ce = std::cos(angle), se = std::sin(angle);
    for (int j = YK; j < R; ++j) {
        for (int i = 0; i < A; ++i) {
            const bool front = i <= NF;
            const auto [x, y] = L.yer(i, j, front);
            const double ax = std::abs(x) - K.yaka.yari;
            const double s = ax * ce + y * se, t = std::max(0.0, y * ce - ax * se);
            const auto o = omuz(ax < 0 ? ax : s, aski);
            const double yt = ax < 0 ? y : t;
            const double arm = std::clamp((std::abs(o[0]) - 90 * aski.s) / (100 * aski.s), 0.0, 1.0);
            const double depth = (front ? 88 - 48 * arm : 46 - 6 * arm) * aski.s;
            const double slope = front ? 0.62 : 0.3;
            const double len = depth * std::sqrt(1 + slope * slope);
            const double u = std::min(1.0, yt / len), q = std::max(0.0, yt - len);
            const int v = 3 * (i + j * A);
            const double ratio = x / K.yaka.yari;
            const double nape = front || ax >= 0 ? 0 : 30 * aski.s * (1 - ratio * ratio);
            p[v] = float(((x > 0) - (x < 0)) * o[0]);
            p[v + 1] = float(o[1] + nape - u * depth * slope - q);
            p[v + 2] = float(o[2] + (front ? 1 : -1) * (u * depth + 0.08 * q));
        }
    }
    for (int j = YK - 1; j >= 0; --j) {
        for (int i = 0; i < A; ++i) {
            const int v = 3 * (i + j * A), a = v + 3 * A, b = a + 3 * A;
            const double d = length3(double(p[a]) - p[b], double(p[a + 1]) - p[b + 1],
                                     double(p[a + 2]) - p[b + 2]);
            const double k = K.yaka.bant / YK / (d == 0 ? 1 : d);
            for (int c = 0; c < 3; ++c) {
                p[v + c] = float(p[a + c] + k * (double(p[a + c]) - p[b + c]));
            }
        }
    }
    return p;
}

std::vector<float> oturt(const Kumas& K, const Beden& B, const Kalip& L, const Aski& aski) {
    Zar random{K.tohum};
    Grid initial = ilkYer(K, L, aski);
    std::array<std::array<double, 5>, 10> waves;
    for (auto& wave : waves) {
        wave = {random() * 6.283, (random() - 0.5) * 0.2, (random() - 0.5) * 0.12,
                (random() - 0.5) * 0.12, random() < 0.5 ? 1.0 : 0.6};
    }
    const double angle = K.don * std::numbers::pi / 180;
    const double cd = std::cos(angle), sd = std::sin(angle);
    for (int v = 0; v < 3 * N; v += 3) {
        const double x = initial[v], z = double(initial[v + 2]) + 30;
        initial[v] = float(cd * x + sd * z);
        initial[v + 2] = float(cd * z - sd * x - 30);
    }
    for (int v = 0; v < 3 * N; v += 3) {
        const double w = std::clamp((v / 3.0 / A - YK) / 5, 0.0, 1.0);
        double q = 0;
        for (const auto& [phase, a, b, c, gain] : waves) {
            q += gain * std::sin(phase + a * initial[v] + b * initial[v + 1] + c * initial[v + 2]);
        }
        // The JS assignment expression passed to yokla returns the unrounded sum.
        V3 moved;
        for (int c = 0; c < 3; ++c) {
            moved[c] = initial[v + c] + K.kay[c];
            initial[v + c] = float(moved[c]);
        }
        std::array<double, 4> s;
        yokla(B, moved[0], moved[1], moved[2], s);
        const double d = std::max(0.0, 3 - s[0]) + w * K.burus * (1 + 0.5 * q);
        for (int c = 0; c < 3; ++c) initial[v + c] = float(initial[v + c] + d * s[c + 1]);
    }

    int stride = stages.front().stride;
    Grid p(3 * (A / stride) * ((R - 1) / stride + 1));
    for (int j = 0, dst = 0; j < R; j += stride) {
        for (int i = 0; i < A; i += stride) {
            for (int c = 0; c < 3; ++c) p[dst++] = initial[3 * (i + j * A) + c];
        }
    }
    for (size_t d = 0; d < stages.size(); ++d) {
        const Stage& stage = stages[d];
        while (stride > stage.stride) {
            p = incelt(p, A / stride, (R - 1) / stride + 1);
            stride /= 2;
        }
        if (d && stage.stretch && !stages[d - 1].stretch) {
            burustur(p, B, random, A / stride, YK / stride, K.burus);
        }
        coz(p, L, B, K, stage, aski.agir, d + 1 == stages.size());
    }
    return p;
}

} // namespace nobody::body
