#include "spots.hpp"
#include "shared.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace nobody::skin::ages {
namespace {
// Preserve the floating-point seed, including the fractional stride along a vessel.
double spotRandom(double i, double k) {
    const double s = std::sin(i * 127.1 + k * 311.7) * 43758.5453;
    return s - std::floor(s);
}
double h(std::string_view t, size_t i) {
    return KOD64.at(static_cast<unsigned char>(t[i]));
}
double h2(std::string_view t, size_t i) {
    return (h(t,i) * 64 + h(t,i + 1)) / 4095;
}
double square(double x) { return x*x; }
}

std::vector<uint8_t> spotMap(int ad, std::string_view leke, std::string_view damar,
                             int n, int nB, const std::vector<uint8_t>& olcu) {
    if ((ad != 8 && ad != 24 && ad != 90) || n <= 0 || nB <= 0 ||
        olcu.size() != size_t(n)*n*4 || leke.size()%7 || damar.size()%7)
        throw std::invalid_argument("Invalid skin spot data");
    const double limit = ad == 8 ? 0.3 : ad == 24 ? 0.21 : 0.6;
    const auto tekSinir = [limit](double m) { return m > 0 ? limit * std::tanh(m / limit) : m; };
    const double kb = nB / (400 * YAS_BENEK[2]);
    std::vector<uint8_t> K(size_t(nB)*nB*4,128);
    // As with Uint8Array in the original, round and saturate after each increment.
    const auto ekle = [&](size_t o, double v) {
        K[o] = static_cast<uint8_t>(std::clamp(K[o] + 100 * v + 0.5, 1.0, 255.0));
    };

    // A spot occupies seven base-64 digits. Its two low-order harmonics
    // perturb the outline more on the larger and more irregular marks.
    for (size_t i = 0; i < leke.size(); i += 7) {
        const double x = h2(leke,i) * nB, y = h2(leke,i+2) * nB;
        if (x < 3 || y < 3 || x > nB - 3 || y > nB - 3) continue;
        const double q = h(leke,i+4) / 63, r = 0.35 + 6.65 * q * q;
        const double R = std::max(1.1,1.25 * r * kb);
        const double mel = tekSinir(((h(leke,i+5) - 24) / 32) * (ad == 24 ? 0.8 : 1));
        const double kan = tekSinir(((h(leke,i+6) - 24) / 32) * (ad == 24 ? 0.5 : 1));
        const double buyuk = std::clamp((r - 0.9) / 1.6, 0.0, 1.0);
        const double a = 6.283 * spotRandom(double(i),1), b = 6.283 * spotRandom(double(i),2);
        const double e = 0.1 + 0.14 * buyuk;
        const double ca = e * std::cos(a), sa = e * std::sin(a);
        const double cb = 0.7 * e * std::cos(b), sb = 0.7 * e * std::sin(b);
        const double s = square(std::min(1.0,(1.25 * r * kb) / R));

        // dPk(4) stores the square root of the metric in the head's UV chart.
        const int oy = std::min(n - 1, int(std::floor((YAS_BENEK[1] + (y / nB) * YAS_BENEK[3]) * n)));
        const int ox = std::min(n - 1, int(std::floor((YAS_BENEK[0] + (x / nB) * YAS_BENEK[2]) * n)));
        const size_t oz = 4 * (size_t(oy) * n + ox);
        const double a1 = std::max(0.35,(olcu[oz] / 255.0) * 3);
        const double a2 = (olcu[oz+1] / 255.0) * 3 - 1.5;
        const double a3 = std::max(0.35,(olcu[oz+2] / 255.0) * 3);
        const double dt = std::max(0.15,a1 * a3 - a2 * a2);
        const double Rx = 1.3 * R * std::min(3.0,std::hypot(a3,a2) / dt);
        const double Ry = 1.3 * R * std::min(3.0,std::hypot(a1,a2) / dt);
        const int jmax = std::min(nB-1,int(std::ceil(y+Ry)));
        const int cmax = std::min(nB-1,int(std::ceil(x+Rx)));
        for (int j = std::max(0,int(std::floor(y-Ry))); j <= jmax; ++j) {
            for (int c = std::max(0,int(std::floor(x-Rx))); c <= cmax; ++c) {
                const double U = (c + 0.5 - x) / R, W = (j + 0.5 - y) / R;
                const double X = a1 * U + a2 * W, Y = a2 * U + a3 * W;
                const double d2 = X * X + Y * Y;
                if (d2 > 1.69) continue;
                const double D = std::sqrt(d2) + 1e-6, cx = X / D, cy = Y / D;
                const double c2 = cx * cx - cy * cy, s2 = 2 * cx * cy;
                const double d = D / (1 + c2 * ca + s2 * sa + (c2 * cx - s2 * cy) * cb + (s2 * cx + c2 * cy) * sb);
                if (d >= 1) continue;
                const double w = square(1 - d * d), g = s * std::min(1.0,w * (1 + 0.9 * buyuk));
                const size_t o = 4 * (size_t(j) * nB + c);
                ekle(o,mel * g);
                ekle(o+1,kan * g);
            }
        }
    }

    // Draw two curving branches per vessel, distributing each step bilinearly.
    for (size_t i = 0; i < damar.size(); i += 7) {
        const double boy = 1.5 + (h(damar,i+5) / 63) * 10, g = h(damar,i+6) / 63;
        for (int dal = 0; dal < 2; ++dal) {
            double x = h2(damar,i) * nB, y = h2(damar,i+2) * nB;
            double a = (h(damar,i+4) / 64) * 6.283 + dal * (0.5 + 0.5 * spotRandom(double(i),9));
            double z = spotRandom(double(i),3 + dal) - 0.5;
            const double L = (boy * (dal ? 0.55 : 1)) * kb;
            for (double t = 0; t < L; t += 0.8) {
                const int c = int(std::floor(x)), j = int(std::floor(y));
                if (c < 2 || j < 2 || c > nB - 3 || j > nB - 3) break;
                const double u = x - c, v = y - j, f = g * (1 - 0.7 * (t / L));
                const size_t o = 4 * (size_t(j) * nB + c) + 1;
                ekle(o,          0.8 * f * ((1-u) * (1-v)));
                ekle(o+4,        0.8 * f * (u * (1-v)));
                ekle(o+4*nB,     0.8 * f * ((1-u) * v));
                ekle(o+4*nB+4,   0.8 * f * (u * v));
                x += 0.8 * std::cos(a);
                y += 0.8 * std::sin(a);
                z += 0.5 * (spotRandom(double(i) + t,7 + dal) - 0.5);
                a += 0.22 * z;
                z *= 0.85;
            }
        }
    }
    return K;
}
}
