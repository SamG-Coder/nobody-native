#include "hair.hpp"
#include "yon.hpp"

#include <algorithm>
#include <cmath>

namespace nobody::hair {

namespace {
constexpr int nx = 56, ny = 96, nz = 64;
constexpr double spacing = 5; // mm

// Match Float32Array storage and double precision arithmetic between stores.
float f32(double x) { return static_cast<float>(x); }
double square(double x) { return x * x; }

// Mask diffusion in the mesh one-ring. Keep the same selected triangles,
// summation order and UV seam representatives as kok.ts/yumusat.
std::vector<float> yumusat(const std::vector<float>& m, const std::vector<uint32_t>& U,
                           const std::vector<uint32_t>& asil, int passes,
                           const std::vector<double>& P) {
    auto cell = [&](size_t a) {
        const int x = static_cast<int>(std::floor(P[a] / 0.01));
        const int y = static_cast<int>(std::floor(P[a+1] / 0.01));
        const int z = static_cast<int>(std::floor(P[a+2] / 0.01));
        return ((x + 24) * 64 + y + 40) * 48 + z + 24;
    };
    constexpr int count = 48 * 64 * 48;
    std::vector<uint8_t> selected(count);
    for (size_t i = 0; i < U.size(); i += 3) {
        const float x = m[U[i]], y = m[U[i+1]], z = m[U[i+2]];
        if (x == y && y == z && !(x > 0 && x < 1)) continue;
        const int h = cell(3 * U[i]);
        if (h >= 0 && h < count) {
            if (selected[h] == 1) continue;
            selected[h] = 1;
        }
        for (int e = 0; e < 27; ++e) {
            const int k = h + (e % 3 - 1) + 48 * (e / 3 % 3 - 1) + 3072 * (e / 9 - 1);
            if (k >= 0 && k < count && !selected[k]) selected[k] = 2;
        }
    }
    std::vector<uint32_t> L;
    L.reserve(U.size());
    std::vector<float> sums(m.size()), weights(m.size()), v(m);
    for (size_t i = 0; i < U.size(); i += 3) {
        const int h = cell(3 * U[i]);
        if (h < 0 || h >= count || !selected[h]) continue;
        for (size_t j = 0; j < 3; ++j) {
            const auto index = asil[U[i+j]];
            L.push_back(index);
            weights[index] += 3;
        }
    }
    for (int pass = 0; pass < passes; ++pass) {
        std::fill(sums.begin(), sums.end(), 0.f);
        for (size_t i = 0; i < L.size(); i += 3) {
            const auto a = L[i], b = L[i+1], c = L[i+2];
            const double t = double(v[a]) + v[b] + v[c];
            sums[a] = f32(sums[a] + t);
            sums[b] = f32(sums[b] + t);
            sums[c] = f32(sums[c] + t);
        }
        for (size_t i = 0; i < m.size(); ++i)
            if (weights[i] > 0) v[i] = f32(double(sums[i]) / weights[i]);
    }
    for (size_t i = 0; i < m.size(); ++i) v[i] = v[asil[i]];
    return v;
}
} // namespace

Grid::Grid(const YonRows& rows) : o(rows), yer(nx * ny * nz, -1) {}

// Sparse field of weighted arrows. Evaluate each grid node once, then sample
// the eight components by trilinear interpolation in the original corner order.
void Grid::operator()(double x, double y, double z, std::vector<float>& c, int k) {
    const double xd = x / spacing + nx / 2, yd = y / spacing + 60, zd = z / spacing + 32;
    const int X = static_cast<int>(kis(std::floor(xd), 0, nx-2));
    const int Y = static_cast<int>(kis(std::floor(yd), 0, ny-2));
    const int Z = static_cast<int>(kis(std::floor(zd), 0, nz-2));
    const double u = xd - X, w = yd - Y, t = zd - Z;
    for (int e = 0; e < 8; ++e) {
        const int a = X + (e & 1), b = Y + ((e >> 1) & 1), d = Z + (e >> 2);
        auto& index = yer[(a * ny + b) * nz + d];
        if (index < 0) {
            index = static_cast<int>(hucre.size());
            hucre.emplace_back(A);
            alan(o, (a - nx / 2) * spacing, (b - 60) * spacing, (d - 32) * spacing, hucre.back());
        }
        const auto& v = hucre[index];
        const double q = (e & 1 ? u : 1-u) * (e & 2 ? w : 1-w) * (e & 4 ? t : 1-t);
        for (int j = 0; j < A; ++j) c[k+j] = f32(c[k+j] + q * v[j]);
    }
}

std::vector<float> sacMaske(const Kafa& kafa, bool sakal) {
    const auto& P = kafa.konum;
    auto m = kafa.maske.at("sac");
    for (size_t i = 0; i < m.size(); ++i) {
        const double z = 1000.0 * P[3*i+2], y = 1000.0 * P[3*i+1];
        const bool ear = kafa.bolge[i] == KULAK;
        if (ear && !sakal) { m[i] = 0; continue; }
        if (!sakal && z < -10 && y < ENSE.bas[1]) {
            const double w = kis((ENSE.bas[1] - y) / (ENSE.bas[1] - ENSE.bas[0]), 0, 1);
            m[i] = f32((1-w) * m[i] + (y < -92 ? 0 : w * kis(0.5 + (egri(ENSE.on, y) - z) / ENSE.gec, 0, 1)));
            continue;
        }
        if (z < 12 || y < (sakal ? 6 : -10) || ear) continue;
        const double x = 1000.0 * P[3*i];
        if (std::abs(x) < 40 && y < 80) { m[i] = 0; continue; }
        const double w = kis((std::abs(x) - 36) / 12, 0, 1);
        const double edge = kis(0.5 + (sacOnu(x, y, sakal) + SINIR.alin[0] * (1-w) - z)
                                     / (SINIR.alin[1] * (1-w) + 15*w), 0, 1);
        const double fade = sakal ? kis((y-8) / 12, 0, 1)
            : kis((y - FAVORI.alt[0] + FAVORI.alt[2] * (gurultu(0.16*x, 0.16*y, 0.16*z, 83) - 0.5))
                  / FAVORI.alt[1], 0, 1);
        m[i] = f32(edge * fade);
    }
    return m;
}

// Per-triangle vellus field read by kil.wgsl. Pack two signed edge coefficients,
// then hairs per 500/cm² and length per 3 mm, each in one byte.
std::vector<uint32_t> ayvaTablo(const Kafa& kafa) {
    const auto& P = kafa.konum;
    const auto& U = kafa.ucgen;
    const auto& B = kafa.bolge;
    const auto sac = sacMaske(kafa, false);
    std::vector<uint32_t> table(U.size() / 3);
    Grid grid(AYVA);
    std::vector<float> c(A);
    auto excluded = [](uint8_t region) {
        return region == 12 || (region >= 18 && region <= 21); // lip, lid, inner lid, mouth, nostril
    };
    auto b8 = [](double x) {
        return static_cast<uint32_t>(static_cast<int>(std::floor(kis(x,-1,1)*127 + 0.5))) & 255u;
    };
    auto u8 = [](double x) { return static_cast<uint32_t>(std::floor(kis(x,0,1)*255 + 0.5)); };
    for (size_t i = 0; i < table.size(); ++i) {
        const auto a = U[3*i], b = U[3*i+1], d = U[3*i+2];
        const double s = (double(sac[a]) + sac[b] + sac[d]) / 3;
        if (excluded(B[a]) || excluded(B[b]) || excluded(B[d]) || s > 0.9) continue;
        const double X = P[3*a], Y = P[3*a+1], Z = P[3*a+2];
        std::fill(c.begin(), c.end(), 0.f);
        grid(1000*X, 1000*Y, 1000*Z, c, 0);
        if (B[a] == KULAK) { c[4] = 460; c[6] = std::max(c[6], 2.f); }
        const double ax = P[3*b]-X, ay = P[3*b+1]-Y, az = P[3*b+2]-Z;
        const double bx = P[3*d]-X, by = P[3*d+1]-Y, bz = P[3*d+2]-Z;
        const double q = ax*ax + ay*ay + az*az, r = ax*bx + ay*by + az*bz, w = bx*bx + by*by + bz*bz;
        const double x = c[0]*ax + c[1]*ay + c[2]*az, z = c[0]*bx + c[1]*by + c[2]*bz;
        const double u = w*x - r*z, v = q*z - r*x;
        double m = std::max(std::abs(u), std::abs(v));
        if (!m) m = 1;
        table[i] = b8(u/m) | (b8(v/m) << 8) | (u8(c[4] * (1-s) / 500) << 16) | (u8(c[6] / 3.0) << 24);
    }
    return table;
}

namespace {
// Apply the same separate Float32 stores to each optical or geometric
// component as in the worker. In particular the overlapping density factors
// affect the count of seeded candidates and every subsequent random draw.
void scalpField(std::vector<float>& f, int o, double x, double y, double z) {
    const double side = yanlik(x), yn = yanSac(x, y);
    const auto scale = [&](int j, double factor) { f[o+j] = f32(f[o+j] * factor); };
    const auto length = [&]() {
        const double r = std::hypot(double(f[o]), double(f[o+1]), double(f[o+2]));
        return r ? r : 1;
    };
    scale(7, 1 + 1.5 * side * kis((y-80)/12, 0, 1));
    f[o+3] = f32(std::min(f[o+3] * (1 - yn * (1 - YANSAC.yatik)), 60 - 36*side));
    scale(4, 1 + yn * (YANSAC.sik - 1));

    // Aim the high temple hairs forward and slightly down.
    const double us = side * kis((y-72)/12, 0, 1) * kis((118-y)/10, 0, 1);
    if (us > 0) {
        const double q = (x > 0 ? 0.8 : 0.4) * us, b = (1-q) / length();
        scale(0, b);
        f[o+1] = f32(b * f[o+1] + YANSAC.on[0] * q);
        f[o+2] = f32(b * f[o+2] + YANSAC.on[1] * q);
    }
    scale(5, 1 - yn * (1 - YANSAC.cap - 0.12*us));
    scale(6, 1 - yn * (1 - YANSAC.boy - 0.25*us));
    const double tp = kis((y-92)/25, 0, 1) * kis((z+38)/22, 0, 1);
    scale(4, 1 + 0.32*tp);
    scale(5, 1 - 0.2 * tp * (1 - side));
    scale(6, 1 - 0.32 * tp * (1 - 0.75*side));
    scale(7, 1 - 0.45 * tp * (1 - side));
    if (x > 0) {
        const double w = alinKose(x,y) * kis((z - sacOnu(x,y) + 2) / 6, 0, 1);
        f[o+7] = f32(f[o+7] + 0.6*w);
        scale(4, 1 + 0.5*w);
        scale(5, 1 + 0.22*w);
    }

    // Nape profiles are functions of height in head space.
    const double ew = enseMi(y, z);
    if (ew > 0) {
        const double a = egri(ENSE.aci, y) * RAD, L = 1 / length(), k = ew * kis((8-y)/16, 0, 1);
        scale(0, L * (1-k));
        f[o+1] = f32((1-k) * f[o+1] * L - k * std::cos(a));
        f[o+2] = f32((1-k) * f[o+2] * L + k * std::sin(a) * kis(std::abs(x)/25, 0, 1));
        f[o+3] = f32(f[o+3] + ew * (11.0 - f[o+3]));
        f[o+5] = f32(f[o+5] + ew * (egri(ENSE.cap, y) - f[o+5]));
        f[o+6] = f32(f[o+6] + ew * (egri(ENSE.boy, y) - f[o+6]));
    }

    const double q = yn * side * (x > 0 ? 1 : 0) * (1-ew);
    const auto& s = YANSAC.sol;
    const double kul = kis((48-y)/10, 0, 1) * kis((11-z)/8, 0, 1) * kis((z+34)/10, 0, 1);
    scale(6, 1 - 0.42 * kul * side * (1-ew));
    scale(5, 1 + q * (s[0]-1));
    scale(6, 1 + q * (s[1]-1) * (1-kul));
    scale(4, (1 + q * (s[2]-1)) * (1 + 0.45 * q * std::exp(-0.5 * (square((y-46)/9) + square((z-13)/11)))));
    scale(7, 1 - 0.35 * q * kis((22-z)/20, 0, 1));
    const double fd = favDip(y,z);
    if (fd > 0) {
        scale(7, 1 - fd * (1 - FAVORI.ak[x > 0 ? 0 : 1]));
        scale(5, 1 - fd * (1 - FAVORI.cap));
    }
}
} // namespace

void Batch::fields() {
    M.sac = sacMaske(kafa, !SAC_);
    sakalM.assign(nV, 0.f);
    if (SAC_) {
        M.sac = yumusat(M.sac, U, kafa.asil, 5, P);
        for (int i = 0; i < nV; ++i) {
            // Do not let the diffusion step extend the scalp onto the ears.
            if (kafa.bolge[i] == KULAK) { M.sac[i] = 0; continue; }
            const double x = 1000*P[3*i], y = 1000*P[3*i+1], z = 1000*P[3*i+2];
            if (z < 30 || y < 26 || y > 112 || std::abs(x) < 34) continue;
            const double d = z - sacOnu(x,y);
            const double w = kis((SINIR.tuy[1]-d)/SINIR.tuy[2], 0, 1) * kis((y-26)/10, 0, 1)
                           * (0.35 + 0.65 * kis((y-48)/14, 0, 1)) * kis((112-y)/12, 0, 1)
                           * kis((std::abs(x)-34)/8, 0, 1);
            M.sac[i] = f32(std::max(double(M.sac[i]), SINIR.tuy[0] * w * (1 - (x>0 ? 0 : 0.55) * alinKose(x,y))));
        }
    } else {
        const auto& moustache = kafa.maske.at("biyik");
        const auto& chin = kafa.maske.at("cenesakal");
        const auto& cheek = kafa.maske.at("yanaksakal");
        const auto& neck = kafa.maske.at("boyunsakal");
        const auto& sideburn = kafa.maske.at("favori");
        for (int i = 0; i < nV; ++i) {
            const double x = std::abs(P[3*i]) * 1000 - 67.5, y = P[3*i+1] * 1000, z = P[3*i+2] * 1000;
            const double h = double(moustache[i]) + chin[i] + cheek[i] + neck[i];
            double f = sideburn[i];
            if (!(y > 54 || z < -9 || z > 54 || x < -32 || y < -70)) {
                // Blend sideburn and cheek beard along the chin-side strip.
                const double t = kis((24-y)/64, 0, 1);
                const double d = std::sqrt(square(x-2.5+5*t) + square(y-24+64*t) + square(z-21-3*t));
                const double ac = kis((12-y)/26, 0, 1);
                const double strip = kafa.bolge[i] == KULAK ? 0 : kis((13+16*ac-d)/(7+16*ac), 0, 1)
                    * (1 - (P[3*i] > 0 ? 0.2 : 0.45) * ac);
                f = std::max(f, strip);
            }
            const double weight = h + f * (1.0 - M.sac[i]);
            if (weight > 0) sakalM[i] = f32(kisi.erkek * std::min(1.0, weight));
        }
        sakalM = yumusat(sakalM, U, kafa.asil, 12, P);
    }
    tonV.assign(SAC_ ? nV : 0, 0.f);
    sacA.assign(SAC_ ? nV*A : 0, 0.f);
    sakA.assign(SAC_ ? 0 : nV*A, 0.f);
    for (int i = 0; i < nV; ++i) {
        const int o = i*A;
        const double x = 1000*P[3*i], y = 1000*P[3*i+1], z = 1000*P[3*i+2];
        const V3 n{nor[3*i], nor[3*i+1], nor[3*i+2]};
        if (SAC_ && M.sac[i] > 0.001) {
            tonV[i] = f32(tonu(x, y, z));
            sacK(x, y, z, sacA, o);
            asim(x, y, sacA, o);
            girdap(x, y, z, n, sacA, o);
            duzelt(DUZ[0], x, y, z, n, sacA, o);
            tonV[i] = f32(tonV[i] * (1 - 0.55 * yanlik(x) * kis(x/20, 0, 1)));
            scalpField(sacA, o, x, y, z);
        }
        if (sakalM[i] > 0.001) {
            sakK(x, y, z, sakA, o);
            duzelt(DUZ[1], x, y, z, n, sakA, o);
            if (!DUZ2.rows.empty()) duzelt(DUZ2, x, y, z, n, sakA, o);
            const double b = std::abs(x) < 34 && y > -62 ? 0 : 1;
            sakA[o+5] = f32(sakA[o+5] * (1 - b * (1 - SAKALAYAR.cap)));
            sakA[o+6] = f32(sakA[o+6] * (1 - b * (1 - SAKALAYAR.boy)));
            sakA[o+7] = f32(sakA[o+7] * ((1 - b * (1 - SAKALAYAR.ak))
                * (1 - (1 - SAKALAYAR.sagAk) * kis((-x-25)/15, 0, 1))));
        }
    }
}

} // namespace nobody::hair
