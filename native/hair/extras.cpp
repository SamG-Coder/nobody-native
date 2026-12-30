#include "hair.hpp"
#include "yon.hpp"

#include <algorithm>
#include <cmath>
#include <optional>

namespace nobody::hair {
namespace {
// Areas in cm², positions in metres. Distribution gates below use millimetres.
V3 faceCross(const auto& P, const auto& U, int i) {
    const auto a = 3 * U[3 * i], b = 3 * U[3 * i + 1], c = 3 * U[3 * i + 2];
    return capraz({P[b] - P[a], P[b + 1] - P[a + 1], P[b + 2] - P[a + 2]},
                  {P[c] - P[a], P[c + 1] - P[a + 1], P[c + 2] - P[a + 2]});
}

auto dye(bool white, const std::array<double,4>& colour) {
    return white ? std::nullopt : std::optional{colour};
}
}

// src/kil/kok.ts, mouth and jaw. These passes have independent random streams.
void Batch::moustache() {
    if (SAC_) return;
    const auto scatter = [&](const std::vector<Serp>& list, int roll, double xMax, double zMin, double yMax) {
        zarKur(roll, 0);
        for (int i = 0; i < nU; ++i) {
            const auto a = 3 * U[3 * i];
            const double x = 1000 * P[a], y = 1000 * P[a + 1], z = 1000 * P[a + 2];
            if (z < zMin || y > yMax || y < -134 || x > xMax || x < -xMax) continue;
            const double m0 = double(sakalM[U[3 * i]]) + sakalM[U[3 * i + 1]] + sakalM[U[3 * i + 2]];
            if (m0 < 0.02) continue;
            const V3 cross = faceCross(P, U, i);
            const double len = boyu(cross);
            const double area = 0.5e4 * len;
            const double underJaw = 1 - ALTKIYI * kis((-0.5 - cross[1] / len) / 0.25, 0, 1);
            for (const auto& g : list) {
                const double weight = g.yer(std::abs(x), y, z, x);
                if (weight <= 0.004) continue;
                const double bunch = kis(1 + g.obek * (
                    1.5 * (gurultu(0.3 * x, 0.3 * y, 0.3 * z, 111) - 0.5)
                  + 1.3 * (gurultu(0.11 * x, 0.11 * y, 0.11 * z, 112) - 0.5)), 0.15, 1.8);
                for (const auto& c : g.tur) {
                    const double count = area * c.sik * weight * bunch * (&g == &SERP[3] ? underJaw : 1) + R();
                    for (double e = count; e >= 1; --e) {
                        double b1 = R(), b2 = R();
                        if (b1 + b2 > 1) { b1 = 1 - b1; b2 = 1 - b2; }
                        const double m = kis(1.7 * mas(sakalM, i, b1, b2), 0, 1);
                        if (R() > m) continue;
                        const auto [p, N] = bol(i, b1, b2);
                        const double side = p[0] < 0 ? -1 : 1;
                        const double X = 1000 * std::abs(p[0]);
                        const bool ak = R() < c.ak * (g.akKose ? kis(X / g.akKose, 0.6, 2) : 1);

                        // All stateful draws are sequenced to match JS evaluation, including
                        // the short-hair branch, which skips the Gaussian draw entirely.
                        double L;
                        if (R() < 0.1) {
                            L = 0.19 * R();
                        } else {
                            const double nominal = c.boy[0] + c.boy[1] * R();
                            L = std::min(9.0, nominal * std::exp(0.22 * gauss()))
                              * kis(0.3 + 0.9 * m, 0, 1)
                              * (ak && p[0] < 0 ? SAKALAYAR.sagBoy[2] : 1)
                              * (&g == &SERP[0] ? kis(0.42 + (1000 * p[1] + 49 + 0.42 * std::max(0.0, X - 21)) / 9, 0.42, 1) : 1);
                        }
                        const double ks = (g.kavis[0] * 2.4 * (gurultu(210 * p[0], 210 * p[1], 210 * p[2], 113) - 0.5)
                                         + g.kavis[1] * gauss()) * std::min(1.0, 3 / L)
                                        - side * g.don * kis((X - 10) / 14, 0, 1);
                        const double f = (g.aci(X) + g.ortak * (gurultu(250 * p[0], 250 * p[1], 250 * p[2], 114) - 0.5)
                                        + g.sap * gauss() + (ak ? 25 * (gurultu(260 * p[0], 260 * p[1], 260 * p[2], 64) - 0.5) : 0)) * RAD;
                        const V3 H = birim({side * N[2], 0, -side * N[0]});
                        const V3 D = birim({-N[1] * N[0], 1 - N[1] * N[1], -N[1] * N[2]});
                        const auto q = tutamOrta(1.4 * p[0], 1.4 * p[1], 1.4 * p[2]);
                        V3 dir;
                        for (int j = 0; j < 3; ++j)
                            dir[j] = std::sin(f) * H[j] - std::cos(f) * D[j] + (g.tutam / 1.4) * q[j];
                        dir = teget(dir, N);
                        const double angle = -0.5 * ks * L * 1e-3;
                        const V3 s = capraz(N, dir);
                        for (int j = 0; j < 3; ++j)
                            dir[j] = std::cos(angle) * dir[j] + std::sin(angle) * s[j];
                        const double theta = kis(g.teta + 8 * gauss(), 5, 70);
                        const double width = (c.d[0] + c.d[1] * R()) * (ak ? 0.72 : 1);
                        const double kn = (-15 - 55 * R()) * g.yatis * std::min(1.0, 3 / L);
                        tel(i, b1, b2, N, dir, theta, 0, L, width, kn, ks, ak, TUR.sakal,
                            L < 1.9 ? 3 : L < 4 ? 4 : 5, c.sik * 5e-4, dye(ak, c.koyu));
                        if (!ak && N[1] < -0.25) {
                            const double w = kis((-0.25 - N[1]) / 0.3, 0, 1);
                            const auto off = 2 * (nT - 1) * KELIME;
                            Vh[off + 12] *= 1 - (1 - SAKALAYAR.altta[0]) * w;
                            Vh[off + 13] *= 1 - (1 - SAKALAYAR.altta[0]) * w;
                            Vh[off + 9]  *= 1 - (1 - SAKALAYAR.altta[1]) * w;
                        }
                    }
                }
            }
        }
    };
    scatter(SERP, 7, 44, 28, -20);
    scatter(KENAR, 17, 76, -4, -24);
}

// Late additions preserve the streams used by all earlier strands.
void Batch::extras() {
    const auto positionMM = [&](int i) -> V3 {
        const auto a = 3 * U[3 * i];
        return {1000 * P[a], 1000 * P[a + 1], 1000 * P[a + 2]};
    };
    const auto area = [&](int i) { return 0.5e4 * boyu(faceCross(P, U, i)); };
    if (!SAC_) {
        zarKur(966793, -0.97977808593344);
        const auto& ear = KULAKKIL;
        for (const int side : {1, -1}) {
            std::vector<V3> q;
            for (const auto& p : ear.iz)
                q.push_back({side * p[0], p[1] - (side < 0 ? ear.sag : 0), p[2]});
            std::vector<int> candidates;
            for (int i = 0; i < nU; ++i) {
                const auto a = 3 * U[3 * i];
                if (side * P[a] > 0.066 && P[a + 1] < 0.01 && P[a + 1] > -0.022
                  && P[a + 2] > -0.007 && P[a + 2] < 0.01) candidates.push_back(i);
            }
            const auto near = kutu(candidates, q, {0, 0, 0});
            for (int i = 0; i < ear.sayi; ++i) {
                // Keep tiny hairs and their random draws in the list.
                const bool keep = i % int(std::floor(ear.sayi / ear.kalan)) == 5;
                const double u = R() * (q.size() - 1.001);
                const int k = int(std::floor(u));
                const V3 c = kar(q[k], q[k + 1], u - k);
                const auto hit = enYakin(near, {1e-3 * c[0] + side * 1e-3 + 6e-4 * gauss(),
                                                 1e-3 * c[1] + 6e-4 * gauss(),
                                                 1e-3 * c[2] + 6e-4 * gauss()});
                if (!hit) continue;
                const V3 N = bol(hit->i, hit->b1, hit->b2).N;
                const V3 dir = teget({side * (1 + 0.35 * gauss()), -0.15 + 0.35 * gauss(), -0.8 + 0.3 * gauss()}, N);
                const double theta = 50 + 13 * gauss();
                const double L = (ear.boy[0] + ear.boy[1] * R()) * (keep ? 1 : 0.02);
                const double width = ear.cap * (1 + 0.18 * gauss()) * (keep ? 1 : 0.02);
                const double kn = -30 - 60 * R();
                const double ks = 60 * gauss();
                tel(hit->i, hit->b1, hit->b2, N, dir, theta, 0, L, width, kn, ks, 0, TUR.kulak, 8, 0.01, KULAKBOYA);
            }
        }
        // Sparse fine hairs just above the main beard on the cheek.
        std::vector<float> w(A);
        const auto& g = YANAKKIYI.tek;
        for (int i = 0; i < nU; ++i) {
            const auto [x, y, z] = positionMM(i);
            if (std::abs(x) < 36 || z < 40 || z > 86 || y > 24 || y < -40) continue;
            const double o = y - yanakUst(z) + g.alt;
            if (o < -5 || o > 3.5 * g.son) continue;
            if (R() > area(i) * g.sik * std::exp(-std::max(o, 0.0) / g.son)
                * kis(1.6 * gurultu(0.11 * x, 0.11 * y, 0.11 * z, 93) + 0.2, 0, 2)) continue;
            const double b1 = 0.5 * R(), b2 = 0.5 * R();
            const V3 N = bol(i, b1, b2).N;
            std::fill(w.begin(), w.end(), 0.0f);
            sakK(x, y, z, w, 0);
            duzelt(DUZ[1], x, y, z, N, w, 0);
            const V3 dir = teget({w[0] + 0.2 * gauss(), w[1] + 0.2 * gauss(), w[2] + 0.2 * gauss()}, N);
            const bool ak = R() < g.ak[x > 0 ? 0 : 1];
            const double theta = 16 + 5 * gauss();
            const double L = g.boy[0] + g.boy[1] * R();
            const double width = g.cap * (1 + 0.15 * gauss());
            const double kn = -30 - 40 * R();
            const double ks = 110 * gauss();
            tel(i, b1, b2, N, dir, theta, 0, L, width, kn, ks, ak, TUR.sakal, 5, 0.01, dye(ak, BOYA.sakal));
        }
        return;
    }

    gri = 0;
    sy_ = 0;
    koyuluk = koyulukN = 1;
    // Nape wisps use the bright white beard pigment.
    for (int i = 0; i < nU; ++i) {
        const auto& g = BOYUNTUY;
        const auto [x, y, z] = positionMM(i);
        if (y > -10 || y < -140 || z > -8 || kafa.bolge[U[3 * i]] == KULAK) continue;
        const double dz = (z + 50) / 6.5;
        if (R() > area(i) * g.sik * egri(g.yog, y) * kis((-8 - z) / 24, 0, 1)
                * (0.55 + 1.35 * std::exp(-0.5 * (dz * dz)))
                * kis(1.8 * gurultu(0.09 * x, 0.09 * y, 0.09 * z, 95) + 0.1, 0, 2)) continue;
        const double b1 = 0.5 * R(), b2 = 0.5 * R();
        const V3 N = bol(i, b1, b2).N;
        const double f = (egri(ENSE.aci, y) + 40 * (gurultu(0.12 * x, 0.12 * y, 0.12 * z, 97) - 0.5)
                       + 15 * gauss()) * RAD;
        const V3 dir = teget({0.25 * gauss(), -std::cos(f), std::sin(f)}, N);
        const double theta = 14 + 4 * kis((-58 - z) / 10, 0, 1) + 5 * gauss();
        const double L = g.boy[0] + g.boy[1] * R();
        const double width = g.cap[0] + g.cap[1] * R();
        const double kn = -20 - 40 * R();
        const double ks = 60 * gauss() + 60;
        const bool ak = R() < g.ak;
        tel(i, b1, b2, N, dir, theta, 0, L, width, kn, ks, ak, TUR.sakal, 5, 0.002, BOYA.tuy);
    }
    // Short curved strands beyond the hairline.
    for (int i = 0; i < nU; ++i) {
        const auto& o = ONCU;
        const auto [x, y, z] = positionMM(i);
        if (std::abs(x) > 40 || y < 66 || y > 114 || z < 40) continue;
        const double f = z - sacOnu(x, y) - 1;
        if (f < 0 || f > 3 * o.son) continue;
        if (R() > area(i) * o.sik * std::exp(-f / o.son)
                * kis(2.2 * gurultu(0.14 * x, 0.14 * y, 0.14 * z, 98) - 0.1, 0, 2)) continue;
        const double b1 = 0.5 * R(), b2 = 0.5 * R();
        const V3 N = bol(i, b1, b2).N;
        const double L = (o.boy[0] + o.boy[1] * R()) * (1 - f / (6 * o.son));
        const double ks = o.kavis * (1.6 * (gurultu(0.2 * x, 0.2 * y, 0.2 * z, 99) - 0.5) + 0.6 * gauss());
        const double w = (dipYon(x) + 26 * gauss()) * RAD - 0.5 * ks * L * 1e-3;
        const double theta = 12 + 4 * gauss();
        const double width = o.cap[0] + o.cap[1] * R();
        const double kn = -20 - 25 * R();
        tel(i, b1, b2, N, teget({std::cos(w), std::sin(w), 0}, N), theta, 0, L, width,
            kn, ks, 0, TUR.sac, 5, 0.002, BOYA.alin);
    }
    // Two overlapping temple patches.
    for (const auto& g : {SAKAK.ust, SAKAK.on}) {
        for (int i = 0; i < nU; ++i) {
            const auto [x, y, z] = positionMM(i);
            if (x < 30 || y < 6 || y > 124 || z < -20 || z > 64) continue;
            const double q = kutuda(g.kutu, g.en, y, z) * std::min(1.0, M.sac[U[3 * i]] * 1.2);
            if (q <= 0) continue;
            const double S1 = area(i);
            if (S1 <= 0) continue;
            const double count = S1 * g.sik * q * kis(1.5 * gurultu(0.16 * x, 0.16 * y, 0.16 * z, 101) + 0.25, 0.2, 1.8) + R();
            for (double e = count; e >= 1; --e) {
                double b1 = R(), b2 = R();
                if (b1 + b2 > 1) { b1 = 1 - b1; b2 = 1 - b2; }
                const V3 N = bol(i, b1, b2).N;
                const auto k = [&](int j) { return karis(sacA, i, b1, b2, j); };
                const V3 T = teget({k(0), k(1), k(2)}, N), B = capraz(N, T);
                const double f = 8 * RAD * gauss() + 0.5 * (gurultu(0.3 * x, 0.3 * y, 0.3 * z, 102) - 0.5);
                const double ks = 45 * gauss();
                const bool ak = R() < g.ak;
                V3 dir;
                for (int j = 0; j < 3; ++j) dir[j] = std::cos(f) * T[j] + std::sin(f) * B[j];
                const double theta = kis(k(3) + 5 * gauss(), 4, 75);
                const double L = k(6) * g.boy * kis(1 + 0.22 * gauss(), 0.4, 1.5);
                const double width = g.cap[0] + g.cap[1] * R();
                const double kn = -8 - 34 * R();
                tel(i, b1, b2, N, dir, theta, 0, L, width, kn, ks, ak, TUR.sac, 4, 0.004, dye(ak, BOYA.sakak));
            }
        }
    }
    // Silver along the left forehead.
    for (int i = 0; i < nU; ++i) {
        const auto& g = KOSEAK;
        const auto [x, y, z] = positionMM(i);
        if (x < 18 || x > 64 || y < 68 || y > 116 || z < 8) continue;
        const double f = z - sacOnu(x, y);
        const double q = kis((g.on - f) / g.en, 0, 1) * kis((f + g.arka) / 4, 0, 1)
                       * kis((y - g.y[0]) / 8, 0, 1) * kis((g.y[1] - y) / 8, 0, 1) * kis((x - 26) / 6, 0, 1);
        if (q <= 0.01) continue;
        const double count = area(i) * g.sik * q * kis(1.4 * gurultu(0.2 * x, 0.2 * y, 0.2 * z, 121) + 0.3, 0.3, 1.6) + R();
        for (double e = count; e >= 1; --e) {
            double b1 = R(), b2 = R();
            if (b1 + b2 > 1) { b1 = 1 - b1; b2 = 1 - b2; }
            const V3 N = bol(i, b1, b2).N;
            const double w = (dipYon(x) + 40 * (gurultu(0.25 * x, 0.25 * y, 0.25 * z, 122) - 0.5) + g.sap * gauss()) * RAD;
            const bool ak = R() < g.ak;
            const double theta = 14 + 4 * gauss();
            const double L = (g.boy[0] + g.boy[1] * R()) * (0.7 + 0.3 * q);
            const double width = (g.cap[0] + g.cap[1] * R()) * (0.75 + 0.25 * q);
            const double kn = -20 - 30 * R();
            const double ks = 70 * gauss();
            tel(i, b1, b2, N, teget({std::cos(w), std::sin(w), 0}, N), theta, 0, L,
                width, kn, ks, ak, TUR.sac, 3, 0.004, dye(ak, BOYA.sakak));
            if (ak) {
                const auto off = 2 * (nT - 1) * KELIME;
                Vh[off + 12] *= g.gri[0];
                Vh[off + 13] = -g.gri[1];
            }
        }
    }
}
}
