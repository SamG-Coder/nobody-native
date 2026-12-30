#include "basta.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace nobody::skin {
namespace {
// src/doku/basta.ts VADILI. A broad, shallow fold on the forehead needs
// a lower curvature threshold than a sharp crease on the cheek.
constexpr double valleyWeight(std::string_view region) {
    if (region == "alin") return 4;
    if (region == "sakak" || region == "kazayagi") return 2;
    if (region == "boyun") return 1.6;
    if (region == "kasarasi" || region == "elmacik" || region == "yanak" ||
        region == "cenealti") return 1.3;
    if (region == "gozalti" || region == "oluk") return 1;
    if (region == "cene" || region == "burunsirti") return 0.8;
    return 0;
}

// Match the scaled two-argument Math.hypot used for the UV walks.
double length2d(double x, double y) {
    x = std::abs(x);
    y = std::abs(y);
    const double scale = std::max(x, y);
    if (scale == 0) return 0;
    x /= scale;
    y /= scale;
    return std::sqrt(x * x + y * y) * scale;
}
} // namespace

std::vector<Vadi> vadiBul(const std::vector<float>& R,
                          const std::vector<uint8_t>& B, int N, double h) {
    if (N < 1 || N > 16384 || B.size() != static_cast<size_t>(N * N) ||
        R.size() != 7 * B.size())
        throw std::invalid_argument("vadiBul: incompatible UV raster dimensions");

    constexpr double ALT = 0.05, UST = 0.1;
    constexpr int A = 2; // central differences at +/- 0.8 mm on the 1024 grid
    std::vector<float> K(N * N), D(2 * N * N);
    std::array<double, 256> izin{};
    for (size_t i = 0; i < BOLGELER.size(); ++i) izin[i] = valleyWeight(BOLGELER[i]);

    // Principal curvature and tangent. Raster storage is single precision,
    // but all differences and the eigensystem are computed as JS numbers.
    for (int y = A; y < N - A; ++y) for (int x = A; x < N - A; ++x) {
        const int o = y * N + x;
        if (!izin[B[o]]) continue;
        const int l = o - A, r = o + A, a = o - A * N, b = o + A * N;
        if (B[l] == 255 || B[r] == 255 || B[a] == 255 || B[b] == 255) continue;
        double E = 0, F = 0, G = 0, L = 0, M = 0, H = 0;
        for (int e = 0; e < 3; ++e) {
            const double pu = double(R[7 * r + e]) - R[7 * l + e];
            const double pv = double(R[7 * b + e]) - R[7 * a + e];
            const double nu = double(R[7 * r + 3 + e]) - R[7 * l + 3 + e];
            const double nw = double(R[7 * b + 3 + e]) - R[7 * a + 3 + e];
            E += pu * pu;
            F += pu * pv;
            G += pv * pv;
            L += nu * pu;
            M += (nu * pv + nw * pu) / 2;
            H += nw * pv;
        }
        const double p = std::sqrt(E), q = F / p;
        const double s = std::sqrt(std::max(1e-9, G - q * q));
        const double s11 = L / E, s12 = (M - (q / p) * L) / (p * s);
        const double s22 = (H - (2 * q * M) / p + ((q * q) / E) * L) / (s * s);
        const double t = (s11 + s22) / 2, f = length2d((s11 - s22) / 2, s12);
        const double k = -(t - f) * izin[B[o]];
        if (k < ALT * 0.7) continue;
        const double th = 0.5 * std::atan2(2 * s12, s11 - s22) + std::numbers::pi / 2;
        const double dv = std::cos(th) / s, du = (-std::sin(th) - q * dv) / p;
        const double dl = length2d(du, dv);
        K[o] = static_cast<float>(k);
        D[2 * o] = static_cast<float>(du / (dl ? dl : 1));
        D[2 * o + 1] = static_cast<float>(dv / (dl ? dl : 1));
    }

    auto oku = [&](double x, double y) -> double {
        if (!(x >= 1 && y >= 1 && x < N - 2 && y < N - 2)) return 0;
        const int i = static_cast<int>(x), j = static_cast<int>(y), o = j * N + i;
        const double a = x - i, b = y - j;
        return (K[o] * (1 - a) + K[o + 1] * a) * (1 - b)
             + (K[o + N] * (1 - a) + K[o + N + 1] * a) * b;
    };
    auto oturt = [&](double x, double y, double dx, double dy) -> V3 {
        double en = -1, t = 0;
        for (int i = -4; i <= 4; ++i) {
            const double k = oku(x - dy * i * 0.25, y + dx * i * 0.25);
            if (k > en) {
                en = k;
                t = i * 0.25;
            }
        }
        return {x - dy * t, y + dx * t, en};
    };

    // Seed at transverse maxima. Equal magnitudes are visited in raster order.
    std::vector<int> aday;
    for (int o = 0; o < N * N; ++o) if (K[o] > UST) {
        const double dx = D[2 * o], dy = D[2 * o + 1], x = o % N, y = o / N;
        if (K[o] >= oku(x - dy, y + dx) && K[o] >= oku(x + dy, y - dx))
            aday.push_back(o);
    }
    std::stable_sort(aday.begin(), aday.end(), [&](int a, int b) { return K[a] > K[b]; });
    std::vector<uint8_t> gor(N * N);
    std::vector<Vadi> cik;
    auto pixel = [N](double x, double y) {
        return static_cast<int>(std::round(y)) * N + static_cast<int>(std::round(x));
    };
    for (const int o : aday) {
        if (gor[o]) continue;
        auto yol = [&](double yan) {
            double x = o % N, y = o / N, dx = yan * D[2 * o], dy = yan * D[2 * o + 1];
            std::vector<V3> path;
            for (int i = 0; i < 400; ++i) {
                const auto [a, b, k] = oturt(x + dx, y + dy, dx, dy);
                if (k < ALT || gor[pixel(a, b)]) break;
                x = a;
                y = b;
                path.push_back({x, y, k});
                const int e = pixel(x, y);
                const double sg = D[2 * e] * dx + D[2 * e + 1] * dy < 0 ? -1 : 1;
                const double ex = 0.6 * dx + 0.4 * sg * D[2 * e];
                const double ey = 0.6 * dy + 0.4 * sg * D[2 * e + 1];
                const double l = length2d(ex, ey);
                dx = ex / (l ? l : 1);
                dy = ey / (l ? l : 1);
            }
            return path;
        };
        auto p = yol(-1);
        std::reverse(p.begin(), p.end());
        p.push_back({double(o % N), double(o / N), K[o]});
        const auto positive = yol(1);
        p.insert(p.end(), positive.begin(), positive.end());

        // Mask even short paths before rejecting them. JS typed arrays ignore
        // out-of-range writes to the flattened raster at the top and bottom.
        for (const auto& point : p) {
            const int center = pixel(point[0], point[1]);
            for (int j = -4; j <= 4; ++j) for (int i = -4; i <= 4; ++i) {
                const int dest = center + j * N + i;
                if (i * i + j * j <= 16 && dest >= 0 && dest < N * N) gor[dest] = 1;
            }
        }
        if (p.size() * h < 6) continue;

        // In-place order is significant: each previous point was already updated.
        for (int t = 0; t < 6; ++t) for (size_t i = 1; i + 1 < p.size(); ++i)
            for (int e = 0; e < 3; ++e)
                p[i][e] = 0.5 * p[i][e] + 0.25 * (p[i - 1][e] + p[i + 1][e]);
        const auto& m = p[p.size() / 2];
        const uint8_t region = B[pixel(m[0], m[1])];
        auto& valley = cik.emplace_back();
        valley.bolge = region < BOLGELER.size() ? BOLGELER[region] : "yanak";
        valley.n.reserve(p.size());
        valley.k.reserve(p.size());
        const double weight = valleyWeight(valley.bolge);
        for (const auto& [x, y, k] : p) {
            valley.n.push_back({(x + 0.5) * h, (y + 0.5) * h});
            valley.k.push_back(k / (weight ? weight : 1));
        }
    }
    return cik;
}
} // namespace nobody::skin
