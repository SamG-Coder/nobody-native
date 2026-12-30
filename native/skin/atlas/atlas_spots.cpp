// src/doku/kirisik.ts, izKur. The five-value measured spots are already
// in atlas millimetres. All other marks start in the frontal head plane.
#include "kirisik.hpp"
#include "kirisik_internal.hpp"
#include "bolge.hpp"
#include "basta.hpp"

#include <algorithm>
#include <cmath>
#include <string>

namespace nobody::skin {

std::vector<std::array<double, 12>> izKur(const BasYuz& yuz) {
    const auto& tn = ten(ADAM);
    wrinkles::Random r(ADAM.tohum ^ 0x1f3u);
    std::vector<std::array<double, 12>> out;
    double id = 1;
    const double m = yuz.mm;

    // Assign a new ID before the seam rejection, as in the source.
    const auto koy = [&](N2 a, N2 b, double radius, double edge, double mel,
                         double blood, double h, double recess, double mask, double key) {
        const auto [u, v] = yuz.uv(a[0], a[1]);
        const auto [s, t] = yuz.uv(b[0], b[1]);
        if (wrinkles::length2(u - s, v - t) * m > 2 * wrinkles::uz(a,b) + 0.3)
            return;
        if (u > -0.2 && u < 1.2 && v > -0.2 && v < 1.2)
            out.push_back({u*m, v*m, s*m, t*m, radius, edge, mel, blood, h, recess, mask, key});
    };
    const auto leke = [&](N2 p, double radius, double edge, double mel, double blood,
                          double h, double recess, double mask = 0) {
        koy(p, p, radius, edge, mel, blood, h, recess, mask, id++);
    };

    const auto& spots = wrinkles::LEKE_ADAM;
    const double g = m / 400;
    for (std::size_t i = 0; i < spots.size(); i += 5) {
        const double x = spots[i] * g, y = spots[i + 1] * g, radius = spots[i + 2];
        out.push_back({x, y, x, y, 1.2 * radius, radius, std::pow(spots[i + 3], 0.9),
                       std::pow(spots[i + 4], 0.55), 0, 0.3, 0, id++});
    }

    // The first seven age marks are covered by the measured data for ADAM.
    // Sequence each draw explicitly to preserve the order of JavaScript calls.
    for (int i = 7; i < std::round(16 * tn.leke); ++i) {
        const double sign = r() < 0.5 ? -1 : 1;
        const double x = sign * (8 + 58 * r());
        const double y = r() < 0.55 ? 48 + 48 * r() : -32 + 52 * r();
        const double noise = r();
        const double onset = 0.1 + 0.8 * r();
        leke({x, y}, 0.7 + 3 * (noise * noise), 0.8,
             -std::min(1.0, 0.42 + 0.36 * (onset - 1)), 1, 0.012, 0.8);
    }
    for (const auto& p : tn.nokta)
        leke({p.x, p.y}, p.r, p.kenar, p.mel, p.kan, p.h, 0.4, 0.3);
    for (int side : {1, -1}) {
        for (int i = 0; i < 5 * tn.iz; ++i) {
            const N2 p{side * (36 + 26 * r()), -52 + 34 * r()};
            const double radius = 0.75 + 0.75 * r();
            leke(p, radius, 0.6, 1.1, 1.08, -(0.08 + 0.12 * r()), 0.35);
        }
    }
    for (int i = 0; i < 9 * tn.iz; ++i) {
        const double sign = r() < 0.5 ? -1 : 1;
        const N2 p{sign * (18 + 45 * r()), -70 + 50 * r()};
        const double radius = 0.7 + 1.1 * r();
        leke(p, radius, 1.3, 1, 1.2 + 0.25 * r(), 0, 0.3);
    }

    // Left brow scar.
    const auto brow = yuz.nokta("kas_orta_L").value_or(V3{28, 42.5, 0});
    constexpr N2 scar[]{{-4.5, -3}, {-1.8, -0.6}, {0.6, 0.9}, {2.6, 2.9}, {4.6, 3.9}};
    constexpr double widths[]{0.3, 0.45, 0.5, 0.35};
    const double scarKey = id++;
    if (tn.yara) {
        for (int i = 0; i < 4; ++i)
            koy({brow[0] + scar[i][0], brow[1] + scar[i][1]},
                {brow[0] + scar[i + 1][0], brow[1] + scar[i + 1][1]},
                widths[i], 0.45, 0.8, 0.82, -0.06, 0.5, 0.9, scarKey);
    }

    // Temporal skin relief and two branches of the superficial temporal artery.
    wrinkles::Random rs(ADAM.tohum ^ 0x5a4u);
    for (int side : {1, -1}) {
        const std::string suffix = side > 0 ? "L" : "R";
        const auto kt = yuz.nokta("k_tragus_" + suffix);
        const auto kf = yuz.nokta("ft_" + suffix);
        if (!kt || !kf) continue;
        const double dx = (*kf)[0] - (*kt)[0], dy = (*kf)[1] - (*kt)[1];
        const double len = wrinkles::length2(dx, dy);
        const auto sk = [&](double t, double d) -> N2 {
            return {(*kt)[0] + dx * t + (side * d * dy) / len,
                    (*kt)[1] + dy * t - (side * d * dx) / len};
        };
        const int count = static_cast<int>(std::round(90 * std::min(1.0, tn.sakakDamari * 2.5)));
        for (int i = 0; i < count; ++i) {
            const double t = 0.08 + 0.95 * rs();
            const N2 p = sk(t, 8 * (t - 0.4) - 8 + 16 * rs());
            const double noise = rs();
            const double radius = 0.7 + 1.1 * (noise * noise);
            const double edge = radius + 1 + 1.2 * rs();
            const double blood = 0.9 + 0.25 * rs();
            leke(p, radius, edge, 1, blood, 0.3 * (i % 2 ? 1 : -1) * (0.12 + 0.14 * rs()), 0.35);
        }
        if (!tn.sakakDamari) continue;
        const auto artery = [&](std::initializer_list<N2> path, double strength) {
            const double key = id++;
            std::vector<N2> w, points;
            for (const auto& [t, d] : path)
                w.push_back(sk(t, d + 1.2 * (rs() - 0.5)));
            const int n = static_cast<int>(w.size());
            for (int i = 0; i + 1 < n; ++i) {
                const auto a = w[std::max(0, i - 1)], b = w[i], c = w[i + 1], d = w[std::min(n - 1, i + 2)];
                for (int j = 0; j < 8; ++j) {
                    const double t = j / 8.0;
                    N2 p{};
                    for (int k = 0; k < 2; ++k)
                        p[k] = 0.5 * (2 * b[k] + (c[k] - a[k]) * t
                             + (2 * a[k] - 5 * b[k] + 4 * c[k] - d[k]) * t * t
                             + (3 * b[k] - a[k] - 3 * c[k] + d[k]) * t * t * t);
                    points.push_back(p);
                }
            }
            const double h = tn.sakakDamari * strength * (side < 0 ? 0.7 : 1);
            const int last = static_cast<int>(points.size()) - 1;
            for (int i = 0; i < last; ++i)
                koy(points[i], points[i + 1], 1.1, 2.2, 1, 1.06,
                    h * (0.52 + 0.48 * std::sin(i * 0.2 + 1.45 + (side < 0 ? 1.3 : 0)))
                      * std::min({1.0, i / 9.0, (last - i) / 12.0}), 0.12, 0, key);
        };
        artery({{0.06, 0}, {0.2, 1.5}, {0.34, -1}, {0.47, 0.5}, {0.58, 3.2},
                {0.7, 1.2}, {0.83, 4}, {0.95, 2}, {1.08, 3}}, 1);
        artery({{0.42, -0.4}, {0.55, -3.5}, {0.68, -5}, {0.82, -9}}, 0.6);
    }

    // Negative blood values select the age channel in the skin shader.
    const auto damar = [&](auto&& self, double x, double y, double angle, double radius,
                           double length, double blood, int depth) -> void {
        const double key = id++;
        for (double s = 0; s < length; s += 0.35) {
            angle += (r() - 0.5) * 0.75;
            const double x1 = x + 0.35 * std::cos(angle), y1 = y + 0.35 * std::sin(angle);
            const double f = 1 - 0.6 * (s / length);
            koy({x, y}, {x1, y1}, radius * f, 0.09, 1, -(blood / 2.5) * (0.55 + 0.45 * f),
                0, 0.25, 0, key);
            if (depth > 0 && r() < 0.07) {
                const double sign = r() < 0.5 ? -1 : 1;
                self(self, x1, y1, angle + sign * (0.5 + 0.5 * r()), radius * f * 0.75,
                     (length - s) * 0.6, blood * 0.8, depth - 1);
            }
            x = x1;
            y = y1;
        }
    };
    const auto start = [&](std::array<double, 6> values, int depth) {
        const auto [x, y, angle, radius, length, blood] = values;
        damar(damar, x, y, angle, radius, length, blood, depth);
    };
    for (int side : {1, -1}) {
        for (int i = 0; i < 24 * tn.alaca; ++i)
            start({side * (13 + 8 * r()), -29 + 12 * r(), 1.57 + (r() - 0.5) * 1.8,
                   0.05 + 0.05 * r(), 3 + 5 * r(), 2.2 + 1.2 * r()}, 2);
        for (int i = 0; i < 24 * tn.alaca; ++i)
            start({side * (38 + 24 * r()), -34 + 34 * r(), 6.28 * r(),
                   0.045 + 0.05 * r(), 3 + 8 * r(), 1.7 + 0.9 * r()}, 2);
    }
    for (int i = 0; i < 6 * tn.alaca; ++i)
        start({-6 + 12 * r(), -22 + 14 * r(), 6.28 * r(), 0.045 + 0.03 * r(),
               2 + 4 * r(), 1.7 + 0.6 * r()}, 1);
    std::erase_if(out, [&](const auto& z) { return !(yuz.dudak(z[0] / m, z[1] / m) < -0.5); });
    return out;
}

} // namespace nobody::skin
