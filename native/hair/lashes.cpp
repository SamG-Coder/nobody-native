// src/kil/kok.ts, kilYari: the dry lash rows and their attachments to the lid mesh.
#include "hair.hpp"
#include "yon.hpp"
#include <algorithm>
#include <cmath>
#include <utility>

namespace nobody::hair {
namespace {
// Measurements from src/goz/kirpik_olcu.ts. Lengths are millimetres, angles degrees.
using Pair = std::array<double, 2>;
struct LashRow {
    int sayi;
    std::array<int, 2> adet;
    Pair aralik, rafPay, sira, kok, uc;
    double islakUc;
    Pair boy, boyPay;
    double icKisa;
    V3 yelpaze;
    Pair yanKivrim;
    double cap;
};
constexpr LashRow upper{124, {93, 95}, {0.19, 0.965}, {0, 0.22}, {0, 0.45},
                        {-20, 9}, {44, 13}, -15, {7, 8.6}, {0.55, 1.1}, 0.45,
                        {0.62, 0.20, 0.10}, {0.20, 0}, 0.060};
constexpr LashRow lower{54, {41, 37}, {0.23, 0.965}, {-0.05, 0.18}, {0, -0.35},
                        {-46, 10}, {-14, 15}, 0, {4.6, 5.6}, {0.50, 1.1}, 0,
                        {0.62, 0.26, 0.05}, {0.32, 0.26}, 0.050};
struct Target { double boy, cap, pay; };
constexpr Target upperTarget{1, 1, 1}, lowerTarget{1, 1, 0.8};
constexpr struct { double pay; Pair boy; double cap; } shortLash{0.20, {0.40, 0.75}, 0.7};
constexpr double greyShare = 0;
constexpr struct { double pay; int en; Pair cek; } dryGroup{0.72, 4, {0.45, 0.94}};
constexpr struct { double ust, alt; } restAngle{14.8, -25.5};
constexpr struct { int sayi; Pair aralik; double boy; Pair asagi; double cap; }
    extraRow{0, {0.45, 0.92}, 0.5, {50, 88}, 0.85};

struct RowId { const char* eye; int sign; bool upperLid, extra; };
constexpr RowId rows[] = {
    {"L", 1, true, false}, {"L", 1, false, false},
    {"R", -1, true, false}, {"R", -1, false, false},
    {"L", 1, true, true}, {"R", -1, true, true}
};
constexpr int EN = 48;

// Arc length is measured in the frame of the eye, starting at the inner corner.
std::vector<V3> rim(const std::vector<uint32_t>& chain, const std::vector<double>& positions,
                    const V3& centre, int sign) {
    std::vector<V3> q(chain.size());
    for (size_t i = 0; i < q.size(); ++i) {
        for (int j = 0; j < 3; ++j)
            q[i][j] = 1000 * (positions[3 * chain[i] + j] - centre[j]);
    }
    if (sign * q.front()[0] > sign * q.back()[0]) std::reverse(q.begin(), q.end());
    std::vector<double> arc(q.size());
    for (size_t i = 1; i < q.size(); ++i) {
        arc[i] = arc[i - 1] + boyu({q[i][0] - q[i - 1][0], q[i][1] - q[i - 1][1],
                                    q[i][2] - q[i - 1][2]});
    }
    std::vector<V3> result(EN);
    size_t k = 0;
    for (int i = 0; i < EN; ++i) {
        const double distance = (double(i) / (EN - 1)) * arc.back();
        while (k < q.size() - 2 && arc[k + 1] < distance) ++k;
        const double span = arc[k + 1] - arc[k];
        result[i] = kar(q[k], q[k + 1], (distance - arc[k]) / (span ? span : 1));
    }
    return result;
}

// Octahedral coordinates of the eye's lateral axis in the strand frame.
uint32_t lateralAxis(int s, const V3& h, const V3& N, const V3& Bs) {
    const V3 v{s * h[0], s * N[0], s * Bs[0]};
    const double scale = 1 / (std::abs(v[0]) + std::abs(v[1]) + std::abs(v[2]));
    const double x = v[0] * scale, y = v[1] * scale;
    if (v[2] < 0)
        return sn((1 - std::abs(y)) * (x < 0 ? -1 : 1), (1 - std::abs(x)) * (y < 0 ? -1 : 1));
    return sn(x, y);
}
} // namespace

void Batch::lashes() {
    if (SAC_) return;

    // Two one-ring expansions, resolving UV duplicates to the original skin vertices.
    std::vector<uint8_t> kap(nV);
    for (const char* id : {"kapak_ust_on_L", "kapak_ust_on_R", "kapak_alt_on_L", "kapak_alt_on_R"}) {
        if (auto it = kafa.egri.find(id); it != kafa.egri.end())
            for (auto v : it->second) kap[kafa.asil[v]] = 1;
    }
    std::vector<int> yakin;
    for (int pass = 0; pass < 2; ++pass) {
        yakin.clear();
        for (int i = 0; i < nU; ++i) {
            if (kap[kafa.asil[U[3 * i]]] || kap[kafa.asil[U[3 * i + 1]]] ||
                kap[kafa.asil[U[3 * i + 2]]]) yakin.push_back(i);
        }
        if (pass == 0)
            for (int i : yakin)
                for (int j = 0; j < 3; ++j) kap[kafa.asil[U[3 * i + j]]] = 1;
    }

    for (const auto& [eye, s, ust, ek] : rows) {
        const std::string prefix = ust ? "kapak_ust_" : "kapak_alt_";
        const auto on = kafa.egri.find(prefix + "on_" + eye);
        const auto ar = kafa.egri.find(prefix + "arka_" + eye);
        if (on == kafa.egri.end() || ar == kafa.egri.end() ||
            on->second.size() < 3 || ar->second.size() < 2) continue;
        const auto& G = kafa.goz.at(eye).merkez;
        auto front = rim(on->second, P, G, s);
        const auto back = rim(ar->second, P, G, s);
        const auto& O = ust ? upper : lower;
        const auto& target = ust ? upperTarget : lowerTarget;
        const auto& mid = front[EN / 2];
        const double dn = std::atan2(mid[1], std::hypot(mid[0], mid[2])) / RAD
                          - (ust ? restAngle.ust : restAngle.alt) - (ek ? extraRow.asagi[0] : 0);
        const double dn1 = ek ? dn + extraRow.asagi[0] - extraRow.asagi[1] : dn;
        const int count = ek ? extraRow.sayi : O.sayi;
        const auto& interval = ek ? extraRow.aralik : O.aralik;
        auto candidates = kutu(yakin, front, G);
        std::vector<uint8_t> active(count);
        int remaining = 0;
        double pull = 0;
        V3 groupTip{};

        // Correlate missing lashes in groups without changing the count or the random stream.
        std::vector<std::pair<double, int>> ranked;
        for (int i = 0; i < count; ++i) {
            const double noise = gurultu(i * 0.23, ust ? 3 : 7, s * 5, 91 + kisi.tohum);
            ranked.emplace_back(R() - 1.3 * noise, i);
        }
        std::sort(ranked.begin(), ranked.end());
        for (int j = 0; j < std::min(count, O.adet[s > 0 ? 0 : 1]); ++j)
            active[ranked[j].second] = 1;

        for (int i = 0; i < count; ++i) {
            const double phase = i + 0.5 + 1.1 * (R() - 0.5)
                                + 0.8 * std::sin(i * 0.9 + 2 * std::sin(i * 0.37));
            const double q = kis(interval[0] + ((interval[1] - interval[0]) * phase) / count, 0, 1) * (EN - 1);
            const int k = std::min(EN - 2, int(std::floor(q)));
            const auto F = kar(front[k], front[k + 1], q - k);
            const auto B = kar(back[k], back[k + 1], q - k);
            const double shelf = O.rafPay[0] + (O.rafPay[1] - O.rafPay[0]) * R();
            V3 root = kar(F, B, shelf);
            const double jitter = R();
            root[1] += O.sira[0] + O.sira[1] * jitter * R();
            root[2] += 0.1;
            const double yay = (F[0] * s) / 13.5;
            const V3 dis = birim({s * (O.yelpaze[0] * yay + O.yelpaze[1] * gauss() + O.yelpaze[2]), 0, 1});
            const double kisa = R() < shortLash.pay ?
                shortLash.boy[0] + (shortLash.boy[1] - shortLash.boy[0]) * R() : 1;
            const double L = (O.boy[0] + (O.boy[1] - O.boy[0]) * kis(0.5 + (ust ? 0.55 : 0.5) * yay, 0, 1))
                           * (1 - O.icKisa * kis(-yay * 1.4 - 0.5, 0, 1))
                           * (O.boyPay[0] + (O.boyPay[1] - O.boyPay[0]) * R())
                           * kisa * target.boy * (ek ? extraRow.boy : 1);
            const auto direction = [&](double angle) -> V3 {
                return {dis[0] * std::cos(angle), std::sin(angle), dis[2] * std::cos(angle)};
            };
            const auto T0 = direction((O.kok[0] + O.kok[1] * gauss() + dn) * RAD);
            const auto d1 = direction((O.uc[0] + O.uc[1] * gauss() + dn1) * RAD);
            const double kv = gauss() * O.yanKivrim[0] + O.yanKivrim[1] * yay * s;
            const double z1 = R();
            const double z2 = R();
            V3 p1, p2;
            for (int j = 0; j < 3; ++j) {
                p1[j] = root[j] + 0.5 * L * T0[j];
                p2[j] = p1[j] + 0.52 * L * d1[j] + (j ? 0 : 0.5 * kv * L);
            }
            if (!active[i]) continue;
            if (remaining-- <= 0) {
                remaining = z1 < dryGroup.pay ? 1 + int(std::floor(z2 * dryGroup.en)) : 0;
                groupTip = p2;
                pull = dryGroup.cek[0] + (dryGroup.cek[1] - dryGroup.cek[0]) * R();
            } else {
                p2 = kar(p2, groupTip, pull * (0.85 + 0.15 * R()));
            }

            // Convert the quadratic to a circular arc with the same endpoint tangents.
            const double l2 = boyu({p2[0] - p1[0], p2[1] - p1[1], p2[2] - p1[2]});
            V3 T1;
            for (int j = 0; j < 3; ++j) T1[j] = (p2[j] - p1[j]) / l2;
            const double k1 = ic(T0, T1);
            const double th = std::acos(kis(k1, -1, 1));
            const double Lm = 0.5 * (0.5 * L + l2) * (th < 0.02 ? 2 : th / std::tan(th / 2));
            const double eg = th / (Lm * 1e-3);
            const auto Uy = birim({T1[0] - k1 * T0[0], T1[1] - k1 * T0[1], T1[2] - k1 * T0[2]});
            const auto hit = enYakin(candidates, {G[0] + root[0] * 1e-3, G[1] + root[1] * 1e-3,
                                                  G[2] + root[2] * 1e-3});
            if (!hit) continue;
            const auto N = bol(hit->i, hit->b1, hit->b2).N;
            const double ti = std::asin(kis(ic(T0, N), -0.98, 0.98));
            const auto h = teget(T0, N);
            V3 Bn;
            for (int j = 0; j < 3; ++j) Bn[j] = -std::sin(ti) * h[j] + std::cos(ti) * N[j];
            const auto Bs = capraz(N, h);
            const double diameter = 1000 * O.cap * target.cap * (0.8 + 0.4 * R())
                                  * (kisa < 1 ? shortLash.cap : 1) * (ek ? extraRow.cap : 1);
            const int grey = R() < greyShare ? 1 : 0;
            tel(hit->i, hit->b1, hit->b2, N, T0, ti / RAD, 0, Lm, diameter, eg * ic(Uy, Bn),
                eg * ic(Uy, Bs), grey, ust ? TUR.kirpikUst : TUR.kirpikAlt, 14, 0.03, KIRPIKBOYA);
            V[(nT - 1) * KELIME + 11] = lateralAxis(s, h, N, Bs);
        }
    }
}
} // namespace nobody::hair
