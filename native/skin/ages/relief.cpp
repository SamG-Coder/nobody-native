#include "skin/ages/relief.hpp"
#include "skin/ages/shared.hpp"
#include "common.hpp"
#include "head/kod.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

namespace nobody::skin::ages {
namespace {

constexpr int KG = 32;
constexpr double KAB_MM = 0.003;

// The predictor and its contexts operate on unscaled integers. Use the JS
// nearest-integer rule (ties toward +infinity, including negative values).
std::vector<float> kabAc(const KabTablo& table) {
    const int n = table.n;
    auto read = head::kodOku(decode(table.kod), 16);
    std::vector<int32_t> q(n*n);
    std::vector<float> heights(n*n);
    for (int y = 0; y < n; ++y) {
        for (int x = 0; x < n; ++x) {
            const int i = y*n + x;
            const int w = x ? q[i-1] : 0;
            const int k = y ? q[i-n] : 0;
            const int kw = x && y ? q[i-n-1] : 0;
            const int ke = y && x+1<n ? q[i-n+1] : 0;
            const int w2 = x>1 ? q[i-2] : 0;
            const double b = std::abs(w) + std::abs(k)
                           + 0.5 * (std::abs(kw) + std::abs(ke) + std::abs(w2));
            const int c = b<0.4 ? 0 : b<1.1 ? 1 : b<2.1 ? 2 : b<3.6 ? 3
                        : b<6 ? 4 : b<10 ? 5 : b<18 ? 6 : 7;
            const double prediction = 0.95*w + 0.8*k - 0.6*kw - 0.2*w2;
            const double lo = std::floor(prediction);
            const int t = int(lo) + int(prediction-lo >= 0.5);
            q[i] = t + read(c + (t ? 8 : 0));
            heights[i] = float(q[i] * table.adim);
        }
    }
    return heights;
}

// Jittered 1 mm grid. Distance to the two nearest centres supplies the
// isotropic relief between the measured folds. Round at Float32Array stores.
std::vector<float> puturler(int side, double L) {
    const int m = int(std::ceil(side/L)) + 3;
    std::vector<float> X(m*m), Y(m*m), result(side*side);
    auto jitter = [](int index, int axis) {
        const double v = std::sin(index*12.9898 + axis*78.233) * 43758.5453;
        return v - std::floor(v);
    };
    for (int i = 0; i < m*m; ++i) {
        X[i] = float((i%m - 1 + jitter(i, 1)) * L);
        Y[i] = float((i/m - 1 + jitter(i, 2)) * L);
    }
    for (int j = 0; j < side; ++j) {
        const int b = int(std::floor(j/L)) + 1;
        for (int i = 0; i < side; ++i) {
            const int a = int(std::floor(i/L)) + 1;
            double first = 1e9, second = 1e9;
            for (int q = b-1; q <= b+1; ++q) {
                for (int p = a-1; p <= a+1; ++p) {
                    const int k = q*m + p;
                    const double dx = double(X[k]) - i, dy = double(Y[k]) - j;
                    const double d = dx*dx + dy*dy;
                    if (d < first) { second = first; first = d; }
                    else if (d < second) second = d;
                }
            }
            const double f = (std::sqrt(second) - std::sqrt(first)) / L;
            result[j*side+i] = float(0.016 * (f<0.5 ? 2*f - 2*f*f - 0.32 : 0.18));
        }
    }
    return result;
}

struct Cubic {
    std::array<int,4> indices;
    std::array<float,4> weights;
};

} // namespace

double kaplama(double x, double y) {
    static const auto coverage = [] {
        if (KAB90.kap.size() != KG*KG)
            throw std::runtime_error("Invalid KAB90 coverage dimensions");
        std::array<uint8_t,KG*KG> v{};
        for (int i=0; i<KG*KG; ++i)
            v[i] = uint8_t(KOD64[static_cast<unsigned char>(KAB90.kap[i])]);
        return v;
    }();
    const double X = std::clamp(x*KG - 0.5, 0.0, KG - 1.001);
    const double Y = std::clamp(y*KG - 0.5, 0.0, KG - 1.001);
    const int i = int(X), j = int(Y), o = j*KG + i;
    const double f = X-i, g = Y-j;
    return ((coverage[o]*(1-f) + coverage[o+1]*f)*(1-g)
          + (coverage[o+KG]*(1-f) + coverage[o+KG+1]*f)*g) / 63;
}

void writeRelief(std::vector<uint8_t>& tile, int side, double texelsPerMm) {
    if (side <= 0 || tile.size() != size_t(side)*side*4 || !(texelsPerMm > 0))
        throw std::invalid_argument("Invalid age relief tile");
    const int n = KAB90.n;
    const auto heights = kabAc(KAB90);
    const auto grain = puturler(side, texelsPerMm);

    // Separable Catmull-Rom interpolation with edge replication.
    std::vector<Cubic> taps(side);
    for (int i = 0; i < side; ++i) {
        const double x = (i + 0.5) * (double(n) / side) - 0.5;
        const int a = int(std::floor(x));
        const double t = x-a, t3 = t*t*t;
        for (int e=0; e<4; ++e) taps[i].indices[e] = std::clamp(a + e-1, 0, n-1);
        taps[i].weights = {float((-t + 2*t*t - t3)/2), float((2 - 5*t*t + 3*t3)/2),
                           float((t + 4*t*t - 3*t3)/2), float((t3 - t*t)/2)};
    }
    std::vector<float> rows(n*side);
    for (int j = 0; j < n; ++j) {
        for (int i = 0; i < side; ++i) {
            const auto& [index, weight] = taps[i];
            double v = 0;
            for (int e=0; e<4; ++e) v += double(weight[e])*heights[j*n + index[e]];
            rows[j*side + i] = float(v);
        }
    }
    for (int j = 0; j < side; ++j) {
        const auto& [index, weight] = taps[j];
        for (int i = 0; i < side; ++i) {
            double v = grain[j*side + i];
            for (int e=0; e<4; ++e) v += double(weight[e])*rows[index[e]*side + i];
            tile[4*(j*side+i)+3] = uint8_t(std::clamp(128.5 + v/KAB_MM, 1.0, 255.0));
        }
    }
}

} // namespace nobody::skin::ages
