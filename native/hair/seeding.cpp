// src/kil/kok.ts, kilYari's candidate seeding and spatial exclusion.
#include "hair.hpp"
#include <numeric>

namespace nobody::hair {
namespace {
constexpr int H = 1 << 18;
constexpr double HUC = 0.0014;

int cell(double x) { return static_cast<int>(std::floor(x / HUC)); }
uint32_t bucket(int a, int b, int c) {
    // Unsigned multiplication reproduces Math.imul's low 32 bits for cells
    // on either side of the head origin.
    return ((uint32_t(a) * 73856093u) ^ (uint32_t(b) * 19349663u) ^ (uint32_t(c) * 83492791u)) & (H - 1);
}
} // namespace

bool Batch::sigar(double x, double y, double z, double r) {
    const double q = std::min(r, 0.001), r2 = q * q;
    const int x1 = cell(x + q), y1 = cell(y + q), z1 = cell(z + q);
    for (int a = cell(x - q); a <= x1; ++a)
        for (int b = cell(y - q); b <= y1; ++b)
            for (int c = cell(z - q); c <= z1; ++c)
                for (int e = bas[bucket(a, b, c)]; e >= 0; e = son[e]) {
                    const double dx = kp[3 * e] - x, dy = kp[3 * e + 1] - y, dz = kp[3 * e + 2] - z;
                    if (dx * dx + dy * dy + dz * dz < r2) return false;
                }
    const auto h = bucket(cell(x), cell(y), cell(z));
    const int nk = static_cast<int>(son.size());
    kp.push_back(static_cast<float>(x));
    kp.push_back(static_cast<float>(y));
    kp.push_back(static_cast<float>(z));
    son.push_back(bas[h]);
    bas[h] = nk;
    return true;
}

void Batch::seed() {
    bas.assign(H, -1);
    son.clear();
    son.reserve(400000);
    kp.clear();
    kp.reserve(1200000);
    ad.u.clear();
    ad.b.clear();
    ad.t.clear();
    ad.u.reserve(1 << 18);
    ad.b.reserve(2 << 18);
    ad.t.reserve(1 << 18);
    alanK.assign(nU, 0.f);

    const auto& mask = SAC_ ? M.sac : sakalM;
    const auto& field = SAC_ ? sacA : sakA;
    const int t = SAC_ ? TUR.sac : TUR.sakal;
    for (int i = 0; i < nU; ++i) {
        const auto a = U[3 * i], b = U[3 * i + 1], c = U[3 * i + 2];
        if (!(mask[a] || mask[b] || mask[c])) continue;
        const V3 p = kose(a);
        // Area in cm². Preserve binary64 here, binary32 when read back from
        // alanK for the within-tuft barycentric jitter in grow().
        const double S = 0.5e4 * boyu(capraz(kose(b) - p, kose(c) - p));
        alanK[i] = static_cast<float>(S);
        const double m = (double(mask[a]) + mask[b] + mask[c]) / 3;
        if (m <= 0.001) continue;
        const double density = std::max({field[a * A + 4], field[b * A + 4], field[c * A + 4]});
        const double n = SAC_ ? (m * 1.13 * density) / 2.15 : (m * 1.5 * SAKALCM2 * density) / 1.15;
        for (double e = n * S * ADAY[t] + R(); e >= 1; --e) {
            double b1 = R();
            double b2 = R();
            if (b1 + b2 > 1) {
                b1 = 1 - b1;
                b2 = 1 - b2;
            }
            ad.u.push_back(i);
            ad.b.push_back(static_cast<float>(b1));
            ad.b.push_back(static_cast<float>(b2));
            ad.t.push_back(t);
        }
    }

    // The exact Fisher-Yates order determines which nearby candidates survive.
    sira.resize(ad.u.size());
    std::iota(sira.begin(), sira.end(), 0);
    for (int i = static_cast<int>(sira.size()) - 1; i > 0; --i) {
        const int j = static_cast<int>(std::floor(R() * (i + 1)));
        std::swap(sira[i], sira[j]);
    }
}
} // namespace nobody::hair
