#include "internal.hpp"
#include <stdexcept>

// src/goz/kapak_oynat.ts, kolon and tekKayma. Portrait and hair planting
// use the same calculations with the solver displacement and pull omitted.
namespace nobody::eyes::pose {
namespace {
struct Column {
    double corner, longitude, latitude, arc;
};
}

std::vector<float> kolon(const Kurgu& k, const KapakHal& h, const Pull* pull) {
    // The source reads Float32Array components as numbers, and rounds back
    // only when it writes the four packed outputs of each rim sample.
    const auto T = [&](int i) -> double { return k.tablo[i]; };
    std::vector<float> D(k.tablo.size());
    const double f = h.ust / KAPALI, ya = h.altYan / 12, al = h.alt / 12.6, dy = h.disKose;
    const double yq = D.size() > YAYT ? kis(h.kirp) * kis(h.kirp) : 0;
    std::array<Column, SUTUN> columns;

    // cekYay: the cheek can raise the lower edge as one arc. Measure the
    // gap to the chord between its two corners relative to column 30.
    using Angles = std::array<double, 2>;
    const auto kiris = [&](int j) -> Angles {
        const int a = tb(0, 1, 0), b = tb(0, 1, SUTUN - 1), t = tb(0, 1, j);
        const double s = (T(t) - T(a)) / (T(b) - T(a));
        const double chord = ara(T(a + 1) + T(tb(1, 1, 0) + 3),
                                 T(b + 1) + T(tb(1, 1, SUTUN - 1) + 3), s);
        return {std::max(0.0, chord - T(t + 1) - al * T(tb(0, 0, j) + 3) - T(tb(1, 1, j) + 3)), s};
    };
    Angles average{};
    if (pull) {
        for (const int i : {20, 28, 36, 44}) {
            average[0] += (*pull)[1][i][0] / 4;
            average[1] += (*pull)[1][i][1] / 4;
        }
    }
    const double yp = std::max(h.altYay, h.altGul * yum(0.6, 1.6, 13.2 * average[1])
                                         * (1 - yum(0.35, 0.80, h.kirp)) * (1 - yum(0.45, 0.75, f)));
    const auto cekYay = [&](int j) -> Angles {
        if (!pull) return {};
        const auto& o = (*pull)[1][j];
        if (!(yp > 0.001)) return o;
        const auto [kj, sj] = kiris(j);
        const auto km = kiris(30);
        const double ko = std::max(1e-3, km[0]), r = (0.4 * average[1]) / ko;
        const double u = kis((1 - sj) / (1 - km[1]));
        const double bend = ara(kj, std::min(kj, ko * u + 0.06 * u * (1 - u)), kis(5 * r));
        return {ara(o[0], 0.35 * average[0], yp), ara(o[1], (kj - (1 - r) * bend) / 0.4, yp)};
    };

    // Both rims share the same lower-lid movement. Close the medial corner
    // along a line at 30% of its opening, then narrow the tear lake.
    for (int j = 0; j < SUTUN; ++j) {
        const int q = tb(0, 0, j), z = tb(0, 1, j);
        const double w = T(q + 3);
        const double k1 = h.kose * (1 - yum(1, 7.5, j));
        const double k2 = (1 - k1) * h.pinar * (1 - yum(4, 20, j));
        const auto ca = cekYay(j);
        const double la = -ya * w * yum(1 + 3 * dy, 11 + 19 * dy, j) + 0.4 * ca[0] * w;
        const double be = al * w * (1 - yum(0.15, 0.6, f) * (1 - yum(2, 9, j)))
                        + 0.4 * ca[1] * w
                        + (k1 * 0.3 + k2 * 0.62) * std::max(0.0, T(q + 1) - T(z + 1));
        const double arc = yq ? yq * (T(YAYT + 4 * j) - T(z + 1) - be - T(tb(1, 1, j) + 3)) : 0;
        columns[j] = {k1 + k2, la, be, arc};
    }

    for (int j = 0; j < SUTUN; ++j) {
        const int q = tb(0, 0, j), z = tb(0, 1, j);
        const double w = T(q + 3);
        const auto [corner, la, be, arc] = columns[j];
        const double fk = f + corner * (1 - f);
        const double e = (T(tb(1, 0, j) + 3) - w) * yum(0, 0.5, f);
        const auto cu = pull ? (*pull)[0][j] : Angles{};
        const double cq = 0.22 * (1 - kis(f)) * w * (1 - corner);
        for (int ring = 0; ring != 2; ++ring) {
            const int o = tb(ring, 0, j), p = tb(ring, 1, j);
            D[p] = float(la);
            D[p + 1] = float(be + arc + T(tb(1, 1, j) + 3)
                             - (ring ? 0 : (h.altDudak / 12.6) * w * (1 - kis(f))));
            D[p + 3] = D[o + 3] = float(std::max(0.0, T(q + 1) - T(z + 1) - be));

            // Match upper and lower longitudes as the aperture decreases.
            double Al = T(p), Ab = T(p + 1), At = T(p + 2), As = T(tb(1, 1, j) + 3);
            double Dl = la, Db = be, Sy = arc;
            if (std::abs(e) > 1e-5) {
                const double x = kis(j + e, 0, SUTUN - 1);
                const int i = std::min(SUTUN - 2, int(std::floor(x)));
                const double g = x - i;
                const int a = tb(ring, 1, i), b = tb(ring, 1, i + 1);
                Al = ara(T(a), T(b), g);
                Ab = ara(T(a + 1), T(b + 1), g);
                At = ara(T(a + 2), T(b + 2), g);
                As = ara(T(tb(1, 1, i) + 3), T(tb(1, 1, i + 1) + 3), g);
                Dl = ara(columns[i].longitude, columns[i + 1].longitude, g);
                Db = ara(columns[i].latitude, columns[i + 1].latitude, g);
                Sy = ara(columns[i].arc, columns[i + 1].arc, g);
            }
            D[o] = float(fk * (Al + Dl - T(o)) + cq * cu[0]);
            D[o + 1] = float(fk * (Ab + Db - T(o + 1)) + cq * cu[1] + (1 - kis(f)) * ara(T(z + 3), As, fk)
                             + kis(f) * As + Sy - (ring ? 0 : (h.dudak / 12.6) * w * (1 - fk)));
            D[o + 2] = float(yum(0.55, 1, fk) * (At - T(o + 2)) + 0.55 * yum(1, 1.05, fk));
        }
    }

    // At the lateral corner the wet margin sits just behind the skin edge.
    constexpr int width = 14;
    if (dy > 0) {
        for (int j = SUTUN - 1 - width; j < SUTUN; ++j) {
            const double q = dy * yum(width, 4, SUTUN - 1 - j);
            for (int a = 0; a < 2; ++a) {
                const int o = tb(0, a, j), p = tb(1, a, j);
                const double lf = T(o) + D[o], bf = T(o + 1) + D[o + 1];
                const double Rf = OLCU.R + T(o + 2) + D[o + 2], Rb = OLCU.R + T(p + 2) + D[p + 2];
                double x = 1.03 * Rf * std::cos(bf) * std::sin(lf), y = Rf * std::sin(bf);
                const double m = std::min(1.0, (0.985 * Rb) / std::hypot(x, y));
                x *= m;
                y *= m;
                D[p] = float(ara(D[p], std::atan2(x, std::sqrt(Rb * Rb - x * x - y * y)) - T(p), q));
                D[p + 1] = float(ara(D[p + 1], std::asin(y / Rb) - T(p + 1), q));
            }
        }
    }
    return D;
}

std::vector<float> tekKayma(const Kurgu& k, const KapakHal& h, const std::vector<float>* F, const Pull* pull) {
    const auto& O = k.on;
    const auto D = kolon(k, h, pull);
    const size_t n = O.size() / KAYIT;
    if (F && F->size() != 3 * n) throw std::invalid_argument("Expected one solver displacement per eyelid record");
    std::vector<float> Y(3 * n);
    const auto& z = h.don[2];
    const double ex = z[0] * k.yon, ey = z[1], ez = z[2];
    const double kr = h.kirp, cm = h.kisma + KIRP_CEVRE * kr, geri = GERI * kr;
    for (size_t i = 0; i < n; ++i) {
        const size_t o = KAYIT * i;
        const int tur = int(O[o + 7]);
        const bool upper = (tur & 2) != 0, skin = (tur & 4) != 0;
        const int j = std::min(SUTUN - 2, int(std::floor(O[o + 4])));
        const double f = double(O[o + 4]) - j, kk = O[o + 5];
        const int a = tb(0, upper ? 0 : 1, j), b = tb(1, upper ? 0 : 1, j);
        V3 d{};
        for (int q = 0; q < 3; ++q) {
            d[q] = ara(ara(D[a + q], D[a + 4 + q], f), ara(D[b + q], D[b + 4 + q], f), kk);
        }
        double pay = O[o + 6], t = O[o + 2];
        if (upper && skin && -d[1] > 1e-5) {
            const double M = -d[1], sl = O[o + 8], hy = O[o + 9];
            const double A = arti(M - sl, hy) - arti(-sl, hy) + O[o + 10] * std::min(M, sl);
            pay = A / M;
            t += (O[o + 12] - t) * kis(A * O[o + 11]);
        }
        const double l = O[o] + d[0] * pay, B = O[o + 1] + d[1] * pay, cb = std::cos(B);
        const double x = cb * std::sin(l), y = std::sin(B), Z = cb * std::cos(l);
        const double R = OLCU.R + (yuzeyR(x * ex + y * ey + Z * ez) - OLCU.R) * O[o + 3] + t + d[2] * O[o + 15];
        const double m = O[o + 14], cp = cm * (skin && !F ? double(O[o + 13]) : 1.0);
        Y[3 * i] = float(((R * x - O[o + 16]) * m + 1e-3 * cp * O[o + 20]) * k.yon);
        Y[3 * i + 1] = float((R * y - O[o + 17]) * m + 1e-3 * (cp * O[o + 21] + h.kas * O[o + 19]));
        Y[3 * i + 2] = float((R * Z - O[o + 18]) * m + 1e-3 * cp * O[o + 22]
                             - geri * m * std::exp(-std::max(0.0, double(O[o + 2]) - 2) / 4));
        // Blend the rounded displacement with the corresponding solver
        // record before the closure correction, as in the Float32Array path.
        if (F) {
            const double p = O[o + 13];
            const double q = (!upper && skin ? 1.0 - O[o + 15] : 1.0 - p)
                           * (1 - std::max(0.0, -1.0 - O[o + 27]) * kr * kr);
            for (int c = 0; c < 3; ++c) {
                Y[3 * i + c] = float((*F)[3 * i + c] * q + Y[3 * i + c] * p);
            }
        }
        const double zp = 1e-3 * KIRP_CEVRE * kr * (1 - kis(-O[o + 27]) * (1 - kr));
        if (zp) {
            for (int c = 0; c < 3; ++c) {
                Y[3 * i + c] = float(Y[3 * i + c] + zp * O[o + 24 + c] * (c ? 1 : k.yon));
            }
        }
    }
    return Y;
}
}
