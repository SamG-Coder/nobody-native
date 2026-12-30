// Port of src/kil/kok.ts, kilYari's shuffled candidate pass.
// Keep the order of the calls to R() and gauss() explicit. In particular, C++
// function argument and arithmetic operand evaluation order cannot be relied on.
#include "hair.hpp"
#include "yon.hpp"
#include <algorithm>
#include <cmath>
#include <numbers>

namespace nobody::hair {
namespace {
void normalize3(double &x, double &y, double &z) {
    double d = std::sqrt(x * x + y * y + z * z);
    const double l = 1 / (d ? d : 1);
    x *= l;
    y *= l;
    z *= l;
}
double signum(double x) { return (x > 0) - (x < 0); }
double fraction(double x) { return x - std::floor(x); }
} // namespace

void Batch::grow() {
    using std::abs;
    using std::cos;
    using std::exp;
    using std::sin;
    using std::sqrt;
    constexpr double pi = std::numbers::pi;

    for (auto j : sira) {
        const int i = ad.u[j], t = ad.t[j];
        const double zar = R();
        if (t >= 2) continue;
        double b1 = ad.b[2 * j], b2 = ad.b[2 * j + 1], b0 = 1 - b1 - b2;
        const auto &F = t ? sakA : sacA;
        const auto &mk = t ? sakalM : M.sac;
        const int a = U[3 * i], b = U[3 * i + 1], c = U[3 * i + 2], A0 = 3 * a, B0 = 3 * b, C0 = 3 * c;
        const double multiplier = t ? 1.5 * SAKALCM2 : 1.13;
        const double tavan = (multiplier * std::max<double>({F[a * A + 4], F[b * A + 4], F[c * A + 4]}) *
                              (double(mk[a]) + mk[b] + mk[c])) /
                             3;
        if (zar * tavan > kis(1.7 * mas(mk, i, b1, b2), 0, 1) * karis(F, i, b1, b2, 4) * multiplier) continue;

        const double kat = t ? SAKALCM2 : 1;
        const double px = b0 * P[A0] + b1 * P[B0] + b2 * P[C0],
                     py = b0 * P[A0 + 1] + b1 * P[B0 + 1] + b2 * P[C0 + 1],
                     pz = b0 * P[A0 + 2] + b1 * P[B0 + 2] + b2 * P[C0 + 2];
        const auto al = [&](int e) { return b0 * F[a * A + e] + b1 * F[b * A + e] + b2 * F[c * A + e]; };
        double ense = 1;
        const double m = b0 * mk[a] + b1 * mk[b] + b2 * mk[c], birim_ = t ? 1.15 : 2.15, kn0 = 3.2 * m * (1 - m);
        double n = al(4) * kat;
        if (n * (t ? 1.5 : 1) < 0.5 || zar > (n * (t ? 1.5 : 1)) / tavan) continue;
        n *= kis(m + (kn0 > 0.001 ? (gurultu(px * 260, py * 260, pz * 260, 77 + t) - 0.62) * kn0 : 0), 0, 1);
        // A 30 mm falloff at the nape.
        if (!t && pz < -0.014 && py < 0.024) {
            const double w = enseMi(1000 * py, 1000 * pz);
            ense =
                1 - w * (1 - egri(ENSE.yog,
                                  1000 * py +
                                      ENSE.dalga * (gurultu(px * 110, py * 110, pz * 110, 5 + kisi.tohum) - 0.5)));
            n *= ense;
        }
        if (n < 0.3) continue;
        const double g = kis(1 + 1.7 * (gurultu(px * 90, py * 90, pz * 90, 1 + kisi.tohum + t) - 0.5) +
                                 (t ? 1.3 : 1) * (gurultu(px * 270, py * 270, pz * 270, 51 + t) - 0.5),
                             0.12, 1.5);
        n *= t ? g : 0.5 + g * 0.5;
        if (n < 0.5 || zar > n / tavan || !sigar(px, py, pz, (0.01 * ARALIK[t]) / sqrt(n / birim_))) continue;

        // Construct the local frame and pull direction toward the nearest tuft.
        double Nx = b0 * nor[A0] + b1 * nor[B0] + b2 * nor[C0],
               Ny = b0 * nor[A0 + 1] + b1 * nor[B0 + 1] + b2 * nor[C0 + 1],
               Nz = b0 * nor[A0 + 2] + b1 * nor[B0 + 2] + b2 * nor[C0 + 2];
        normalize3(Nx, Ny, Nz);
        double yx = al(0), yy = al(1), yz = al(2);
        const double kd = yx * Nx + yy * Ny + yz * Nz;
        yx -= kd * Nx;
        yy -= kd * Ny;
        yz -= kd * Nz;
        normalize3(yx, yy, yz);
        const auto clump = [&](const auto &q, double w) {
            const double o = q[0] * Nx + q[1] * Ny + q[2] * Nz;
            yx += w * (q[0] - o * Nx);
            yy += w * (q[1] - o * Ny);
            yz += w * (q[2] - o * Nz);
            normalize3(yx, yy, yz);
        };
        const bool biyik = t > 0 && abs(px) < 0.034 && py > -0.062;
        if (!t) {
            clump(tutamOrta(px, py, pz), 110 * (1 - (1 - YANSAC.tutam) * solYan(1000 * px, 1000 * py)) * ense);
        } else {
            // Moustache and chin hairs flow out and down in the surface frame.
            const double X = 1000 * abs(px), Y = 1000 * py;
            const bool ust = Y > -70;
            const double w =
                ust         ? kis((38 - X) / 8, 0, 1) * kis((Y + 66) / 8, 0, 1)
                : pz > 0.03 ? kis((44 - X) / 10, 0, 1) * kis((-73 - Y) / 6, 0, 1) * kis((Y + 114) / 8, 0, 1) * 0.35
                            : 0;
            if (w > 0) {
                const double f = (ust ? biyikAc(X) : ceneAc(X)) * RAD, d = std::hypot(Nx, Nz), h = 1 / (d ? d : 1),
                             cf = cos(f), sf = sin(f) * signum(px) * h;
                yx += w * (sf * Nz + cf * Nx * Ny * h - yx);
                yy += w * (-cf / h - yy);
                yz += w * (-sf * Nx + cf * Nz * Ny * h - yz);
                normalize3(yx, yy, yz);
            }
            clump(tutamOrta(1.5 * px, 1.5 * py, 1.5 * pz), (biyik ? BIYIK.tutam : BIYIK.tutamS) / 1.5);
        }
        const double sx = Ny * yz - Nz * yy, sy = Nz * yx - Nx * yz, sz = Nx * yy - Ny * yx;

        // Per-root length, age, pigment and correlated bends.
        const double te = al(3), d0 = al(5),
                     L0 = al(6) * (t ? 1 : 1 - (1 - SACAYAR.boyY) * kis((92 - 1000 * py) / 40, 0, 1));
        const double tn = t ? 0 : b0 * tonV[a] + b1 * tonV[b] + b2 * tonV[c];
        const double ak0 = kis((al(7) * (t ? 1 : SACAYAR.akS) + ton) * exp((tn < 0 ? 0.08 : 0.05) * tn) +
                                   0.008 * std::max(tn, 0.0) + (t ? 0 : SOLYAN.pay * solYan(1000 * px, 1000 * py)),
                               0, 1);
        const double q = R();
        const int adet = t ? (q < 0.85 ? 1 : 2) : q < 0.2 + 0.9 * (1 - ense) ? 1 : q < 0.7 ? 2 : q < 0.95 ? 3 : 4;
        const bool bogaz = py < -0.106 && py > -0.12;
        const double sa = (t ? (biyik ? BIYIK.sap : 15) : 10) * RAD, or1 = t ? 0.35 : 0.65, or2 = t ? 0.94 : 0.76;
        const double kv = t ? 2.4 * (gurultu(px * 200, py * 200, pz * 200, 61) - 0.5) : 0;
        const double inceP = t ? (biyik ? 0.15 : 0.3) + 0.45 * kis((-0.09 - py) / 0.02, 0, 1) +
                                     0.15 * kis((abs(px) - 0.03) / 0.02, 0, 1)
                               : 0;
        const bool alinda = !t && ((py > 0.075 && pz > 0.05 && R() > kis((abs(px) - 0.034) / 0.014, 0, 1)) ||
                                   (pz > 0.02 && R() < kis((1000 * py - 92) / 10, 0, 1)));
        const double og = t ? 1 : olgun(1000 * px, 1000 * py, 1000 * pz), tuy = alinda ? 0 : 1 - og;
        const double ga = gauss();
        const double gt = gauss();
        const double ge = gauss();
        const double kar_ = t && bogaz && R() < 0.35 ? pi : 0;
        const double tu =
            (gurultu(px * 330, py * 330, pz * 330, 21 + t) - 0.5) * (t ? (biyik ? BIYIK.tu : 1) : 0.4) +
            (gurultu(px * 110, py * 110, pz * 110, 31 + t) - 0.5) * (t ? (biyik ? BIYIK.tu : 1.1) : 1);

        const double koyulukT = t ? 0 : kis((1000 * py - 98) / 18, 0, 1) * (1 - 0.9 * yanlik(1000 * px));
        araPay = kis(ak0 / 0.25, 0.2, 1);
        const double kT = std::max(koyulukT, 0.32 * kis(-px / 0.03, 0, 1));
        koyuluk = t ? 1 : SACAYAR.tepe[0] + (SACAYAR.tepe[1] - SACAYAR.tepe[0]) * kT;
        koyulukN = SACAYAR.tepeN[0] + (SACAYAR.tepeN[1] - SACAYAR.tepeN[0]) * kT;
        if (!t) {
            gri = kis((1000 * py - 84) / 16, 0, 1) * (1 - 0.7 * yanlik(1000 * px));
            onde = kis((pz - 0.01) / 0.03, 0, 1) * (1 - yanlik(1000 * px));
            koyuluk *= (1 - 0.35 * gri) * (1 - 0.7 * onde * gri) * exp(-0.04 * tn);
            sy_ = solYan(1000 * px, 1000 * py);
            koyuluk *= 1 + SOLYAN.koyu * sy_;
            araPay *= 1 - SOLYAN.ara * sy_;
            koyulukN *= (1 + SOLYAN.koyu * sy_) * (1 - 0.2 * gri * onde) *
                        std::min(2.6, exp((tn < 0 ? -0.12 : -0.08) * tn));
        }
        // Thinner crossing hairs along the hairline, fine fuzz on the temples.
        const double fr = alinda ? 1.25 - og : 0;
        const double dk = fr ? 2 * (gurultu(px * 220, py * 220, pz * 220, 63) - 0.5) : 0;
        const double da = fr ? dipAci(1000 * px, Nx, Ny, Nz, yx, yy, yz) * kis(1.2 * fr - 0.3, 0, 1) : 0;
        const double uzakTuy = tuy && abs(px) > 0.036 ? kis((1000 * pz - sacOnu(1000 * px, 1000 * py) - 7 -
                                                             (px > 0 ? 10 * alinKose(1000 * px, 1000 * py) : 0)) /
                                                                6,
                                                            0, 1)
                                                      : 0;
        const double hF = sin(i * 19.713 + b1 * 53.17 + b2 * 91.3) * 28411.77;
        const int ekT =
            t && pz > 0.03 && fraction(hF) < CENETOPU.firca(1000 * px, 1000 * py) * kis((Ny + 0.78) / 0.2, 0, 1)
                ? 3
                : 0;
        // The extra tuft on the chin gets an independent random stream.
        auto savedZ = Z0;
        double savedY = 0;
        bool savedV = false;
        for (int e = 0; e < adet + ekT; e++) {
            if (e == adet) {
                savedZ = Z0;
                savedY = yedek;
                savedV = varmi;
                Z0 = rast(kisi.tohum + 90001 + i);
                varmi = false;
            }
            if (e) {
                const double o = 0.0001 + 0.00015 * R();
                const double w = 2 * pi * R();
                const double f0 = P[B0] - P[A0], f1 = P[B0 + 1] - P[A0 + 1], f2 = P[B0 + 2] - P[A0 + 2];
                const double l1 = sqrt(f0 * f0 + f1 * f1 + f2 * f2), y2 = (2e-4 * alanK[i]) / l1;
                const double x2 =
                    (f0 * (P[C0] - P[A0]) + f1 * (P[C0 + 1] - P[A0 + 1]) + f2 * (P[C0 + 2] - P[A0 + 2])) / l1;
                const double v = (o * sin(w)) / y2;
                b2 = kis(b2 + v, 0, 1);
                b1 = kis(b1 + (o * cos(w) - v * x2) / l1, 0, 1 - b2);
                b0 = 1 - b1 - b2;
            }

            double az = (or1 * ga + or2 * gauss()) * (1 + 3 * fr) * sa * (1 - 0.45 * tuy) + tu * (1 - 0.6 * tuy) +
                        kar_ + da +
                        (t ? 0
                           : yanlik(1000 * px) * (1.5 * (gurultu(px * 330, py * 250, pz * 330, 133) - 0.5) +
                                                  1.4 * (fraction(abs(sin(i * 3.717 + b2 * 47.3) * 7919.7)) - 0.5) +
                                                  (fraction(abs(sin(i * 7.913 + b1 * 61.7) * 9173.3)) < 0.12
                                                       ? 0.35 * signum(b2 - 0.33)
                                                       : 0)));
            const double th = te + (t ? 11 : 5) * (or1 * gt + or2 * gauss());
            const bool ince = t > 0 && R() < inceP;
            const int ak = R() < ((e >= adet ? 0.85 : 0) +
                                  ak0 *
                                      (t && pz > 0.03 ? (1 - CENETOPU.ak * CENETOPU.yer(1000 * px, 1000 * py)) *
                                                            (1 - CENETOPU.kose(1000 * px, 1000 * py))
                                                      : 1) *
                                      (biyik ? BIYIK.ak[0] * kis(0.6 + (1000 * abs(px) - 12) / 14, 0.6, 1.8) : 1) +
                                  tuy * SINIR.ak) *
                                       (1 - uzakTuy)
                               ? 1
                               : 0;
            double L;
            const auto &akTel = SAKALAYAR.akTel;
            if (!t) {
                const double spread = kis(1 + 0.22 * gauss(), 0.35, 1.5);
                L = L0 * spread * (R() < 0.1 ? 0.5 : 1) *
                    (alinda ? kis(0.55 + 0.8 * m, 0.7, 1) : (1 - 0.35 * tuy) * (1 - 0.3 * uzakTuy));
            } else if (!biyik) {
                const double z = R();
                L = z < (ak ? 0.19 : 0.13)
                        ? 0.19 * R()
                        : L0 *
                              kis(0.95 * exp((ak ? akTel.boySap : 0.38) * gauss()), ak ? 0.3 : 0.55,
                                  ak ? 2.3 : 2.6) *
                              (ak ? akTel.boy : SAKALAYAR.koyuBoy) * (px < -0.004 ? SAKALAYAR.sagBoy[1 - ak] : 1);
            } else {
                const double z = R();
                L = z < 0.82   ? L0 * kis(1 + 0.45 * gauss(), 0.3, 1.9)
                    : z < 0.95 ? 0.15 * R()
                               : L0 * (1.3 + 0.3 * R());
                L *= BIYIK.boy * (ak ? BIYIK.ak[1] : 1) * kis(0.12 + 1.1 * m, 0, 1);
            }

            if (e >= adet) L = std::min(2.0, 0.7 * L);
            if (t && !biyik)
                az = az * akTel.dag + (ak ? akTel.obek * (gurultu(px * 260, py * 260, pz * 260, 64) - 0.5) : 0) +
                     akTel.don(1000 * py) * RAD * kis((px - 0.028) / 0.01, 0, 1) * kis((-0.02 - py) / 0.02, 0, 1);
            const double ks = t ? (biyik ? BIYIK.kavis[0] * kv + BIYIK.kavis[1] * gauss()
                                         : SAKALAYAR.kivrim * (ak ? akTel.kivrim : 1) *
                                               (kv + (ak ? akTel.tek : 0.45) * gauss())) *
                                      std::min(1.0, (ak ? 2.6 : 2) / L)
                                : fr * (260 * dk + 150 * ge);
            if (t || fr) az -= 0.5 * ks * L * 1e-3;
            const double ca = cos(az), si = sin(az);
            const double teta = kis(alinda        ? th * (1 - 0.5 * kis(fr, 0, 1))
                                    : tuy         ? std::max(9.0, th)
                                    : t && !biyik ? (e >= adet ? 0.9 : akTel.kalk[1 - ak]) * th
                                    : t && ak     ? 0.75 * th
                                                  : th,
                                    4, 75);
            double scale;
            if (t) {
                scale = kis((ak ? akTel.cap
                                : 0.92 - (biyik ? 0
                                                : 0.1 * kis((0.05 - abs(px)) / 0.01, 0, 1) *
                                                      kis((py + 0.102) / 0.01, 0, 1))) *
                                exp((ak ? akTel.sap : 0.35) * gauss()),
                            ak ? 0.24 : 0.3, ak ? akTel.tavan : 1.6);
            } else {
                scale = R() < 0.27 ? 1.36 : 0.87;
                scale *= kis(1 + 0.16 * gauss(), 0.5, 1.5);
            }
            const double diameter =
                d0 * scale *
                (t ? 1
                   : (ak ? 0.92 : 1) * (alinda ? kis(0.42 + 0.72 * m, 0.4, 1) * (1 - 0.38 * fr)
                                               : (SINIR.ince + (1 - SINIR.ince) * og) * (1 - 0.55 * uzakTuy))) *
                (ince ? 0.5 : 1) *
                (t ? (biyik ? BIYIK.cap * (ak ? BIYIK.ak[2] : 1)
                      : ak  ? (e >= adet ? 0.66 : 1 - (1 - akTel.kenar) * kis((-0.072 - py) / 0.008, 0, 1)) *
                                  (1 - (1 - akTel.boyun) * kis((-0.094 - py) / 0.01, 0, 1)) *
                                  (1 + (akTel.yanak - 1) * kis((px - 0.034) / 0.01, 0, 1) *
                                           kis((py + 0.09) / 0.014, 0, 1))
                            : 1)
                   : 0.95 + 0.05 * koyulukT);

            double kn;
            if (t) {
                kn = biyik ? -10 - 40 * R() : (-40 - 130 * R()) * std::min(1.0, 2 / L);
            } else {
                kn = (-8 - 34 * R()) * (1 - 0.7 * tuy);
                kn -= 60 * fr * R();
            }
            const double side = t ? ks : 40 * (0.6 * ge + 0.8 * gauss()) + ks;
            const int points = t ? (L < 0.3 ? 2 : e >= adet ? 3 : L < 1.7 ? 3 : L < 4 ? 4 : 5) : L < 6.4 ? 3 : 4;
            std::optional<std::array<double, 4>> koyu;
            if (t) {
                koyu = ince                                                                 ? BOYA.sakalInce
                       : !ak && R() < (biyik ? (px < -0.004 ? 0.36 : 0.12) : SAKALAYAR.ara) ? BOYA.sakalAra
                       : biyik                                                              ? BOYA.biyik
                                                                                            : BOYA.sakal;
            } else if (alinda && og < 0.9) {
                koyu = BOYA.alin;
            } else if (!ak && R() < 1.4 * tuy + (ense < 1 ? egri(ENSE.acik, 1000 * py) : 0)) {
                koyu = BOYA.tuy;
            }
            telS(i, b1, b2, Nx, Ny, Nz, ca * yx + si * sx, ca * yy + si * sy, ca * yz + si * sz, teta, 0, L,
                 diameter, kn, side, ak, t, points, n * 1e-5 * d0, koyu);

            // Post-filter without any further random draws. Zero point count
            // suppresses drawing but preserves the ordering of the seed stream.
            if (!t) {
                for (const auto &zone : KULAKDIP)
                    if (px * zone[0] > zone[1] && py > zone[2] && py < zone[3] && pz > zone[4] && pz < zone[5])
                        kS[4 * nT - 1] = 0;
                if (px > 0.026 || px < -0.05) {
                    const auto zr = [&](double u) {
                        return fraction(sin(i * u + e * 71.13 + b1 * 47.71) * 28719.37);
                    };
                    const double X = 1000 * px, Y = 1000 * py, Z = 1000 * pz;
                    const int o = 2 * (nT - 1) * KELIME;
                    double sil = 0;
                    if (px > 0) {
                        const auto &left = YANLAR.sol;
                        const auto &k = YANLAR.kose;
                        const double w = sy_ * kis((left.z[1] - Z) / 10, 0, 1) * kis((Z - left.z[0]) / 14, 0, 1);
                        if (w > 0) {
                            if (zr(23.17) <
                                left.koyu * w * (0.65 + 0.7 * gurultu(0.4 * X, 0.4 * Y, 0.4 * Z, 115))) {
                                Vh[o + 12] = 0.65 + 0.6 * zr(19.31);
                                Vh[o + 13] = -0.05 - 0.15 * zr(29.87);
                                kS[4 * nT - 2] = 0;
                            } else if (ak) {
                                Vh[o + 12] *= 1 - (1 - left.pigment) * w;
                                Vh[o + 13] = Vh[o + 13] * (1 - (1 - left.sari) * w) - left.gri[3] * w;
                            } else {
                                const double eu = Vh[o + 12];
                                Vh[o + 12] *= 1 - (1 - left.gri[0]) * w;
                                Vh[o + 13] = std::min(double(Vh[o + 13]),
                                                      Vh[o + 13] * (1 - w) - (left.gri[1] + left.gri[2] * eu) * w);
                            }
                            Vh[o + 9] *= 1 - (1 - left.cap) * w;
                        }
                        if (X > k.x && Y > k.kutu[0] - 8 && Y < k.kutu[1] + 8)
                            sil = k.pay[ak] * kis((k.en + 4 - sacOnu(X, Y) + Z) / 8, 0, 1) *
                                  kis((Y - k.kutu[0]) / 8 + 0.5, 0, 1) * kis((k.kutu[1] - Y) / 8 + 0.5, 0, 1) *
                                  kis((X - k.x) / 8, 0, 1);
                    } else {
                        sil = YANLAR.sag.pay * kutuda(YANLAR.sag.kutu, YANLAR.sag.en, Y, Z) * (ak ? 0.3 : 1);
                    }
                    if (sil > 0 && zr(37.43) < sil) kS[4 * nT - 1] = 0;
                }
                if (px > 0.04 && py < 0.086 && pz > 0.01) {
                    const double w = kutuda(SAKAK.alt.kutu, SAKAK.alt.en, 1000 * py, 1000 * pz);
                    if (w > 0) {
                        const double h_ = sin(i * 31.4159 + e * 57.913 + b1 * 83.17) * 19541.321;
                        if (fraction(h_) < SAKAK.alt.pay * w * (ak ? 0.2 : 1)) kS[4 * nT - 1] = 0;
                        else Vh[2 * (nT - 1) * KELIME + 9] *= 1 + (SAKAK.alt.cap - 1) * w;
                    }
                }
            }

            // The moustache exception actually reuses the slot, as in kilYari.
            if (biyik && px < -0.002) {
                const double h_ = sin(i * 12.9898 + e * 78.233 + b1 * 37.7) * 43758.5453;
                if (fraction(h_) < 0.38 * kis((-px - 0.002) / 0.008, 0, 1)) --nT;
            }
            if (t && e < adet && pz > 0.02 && py < -0.08 && Ny < -0.5 && abs(px) > 0.02) {
                const double h_ = sin(i * 23.713 + e * 58.31 + b1 * 81.17) * 27183.551;
                if (fraction(h_) < ALTKIYI * kis((-0.5 - Ny) / 0.25, 0, 1)) kS[4 * nT - 1] = 0;
            }
            if (t && !ak && !biyik) {
                const double w =
                    px < 0
                        ? SAKALAYAR.koyuSil[0] * kis((-0.03 - px) / 0.01, 0, 1) * kis((py + 0.082) / 0.012, 0, 1)
                        : SAKALAYAR.koyuSil[1] * kis((px - 0.036) / 0.016, 0, 1) * kis((py + 0.084) / 0.02, 0, 1);
                const double h_ = sin(i * 33.171 + e * 39.17 + b1 * 57.13) * 24137.133;
                const double al_ = kis((-0.25 - Ny) / 0.3, 0, 1) * kis((-0.08 - py) / 0.01, 0, 1);
                const int o = 2 * (nT - 1) * KELIME;
                if (fraction(h_) < w) kS[4 * nT - 1] = 0;
                if (al_ > 0) {
                    Vh[o + 12] *= 1 - (1 - SAKALAYAR.altta[0]) * al_;
                    Vh[o + 13] *= 1 - (1 - SAKALAYAR.altta[0]) * al_;
                    Vh[o + 9] *= 1 - (1 - SAKALAYAR.altta[1]) * al_;
                }
            }
            if (t && pz > 0.05) {
                const double w = e < adet ? CENETOPU.yer(1000 * px, 1000 * py) : 0;
                if (w > 0) {
                    const double h_ = sin(i * 29.317 + e * 47.11 + b1 * 71.93) * 21473.271;
                    if (fraction(h_) < CENETOPU.seyrek * w) kS[4 * nT - 1] = 0;
                    if (!ak) Vh[2 * (nT - 1) * KELIME + 9] *= 1 - (1 - CENETOPU.cap) * w;
                }
            }
            if (t && pz > 0.03) {
                const double w = e < adet ? serpPay(1000 * abs(px), 1000 * py, 1000 * pz) : 0;
                if (w > 0) {
                    const double h_ = sin(i * 17.371 + e * 41.77 + b1 * 63.91) * 31871.913;
                    if (fraction(h_) < w) kS[4 * nT - 1] = 0;
                }
            }
            if (t && !biyik && py > -0.06 && abs(px) > 0.034) {
                const double h_ = sin(i * 45.164 + e * 94.673 + b1 * 61.13) * 24634.6345, h1 = fraction(h_);
                const double Z = 1000 * pz, Y = 1000 * py, fd = favDip(Y, Z) * kis((Y + 12) / 10, 0, 1);
                const double kal =
                    Z < 36 ? 1
                           : kis(YANAKKIYI.dip +
                                     (yanakUst(Z) - Y +
                                      YANAKKIYI.dalga * (gurultu(px * 130, py * 130, pz * 130, 87) - 0.62)) /
                                         YANAKKIYI.en,
                                 YANAKKIYI.dip, 1);
                if (h1 > kis(kal, 0, 1) * (ak ? 1 - fd * FAVORI.sakalAk[px > 0 ? 0 : 1] : 1) ||
                    (ak && L > 2.8 && Y > -6 && Z < 44))
                    kS[4 * nT - 1] = 0;
            }
        }
        if (ekT) {
            Z0 = savedZ;
            yedek = savedY;
            varmi = savedV;
        }
    }
}
} // namespace nobody::hair
