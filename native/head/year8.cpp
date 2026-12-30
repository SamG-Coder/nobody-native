// Native equivalents of src/yas/boyun8.ts and src/yas/yanak8.ts.
// Coordinates are millimetres. Float32Array writes round separately after
// the neck fill, the ridge correction and the cheek correction.
#include "head.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iterator>
#include <numbers>
#include <vector>

namespace nobody::head {
namespace {

// src/sayfa/boyun.ts, height of the child's collar every 5 degrees, in -0.1 mm.
constexpr int YAKA8[] = {
    1470, 1465, 1455, 1443, 1427, 1408, 1388, 1367, 1345, 1323, 1302, 1279,
    1255, 1228, 1197, 1163, 1124, 1081, 1034, 990, 949, 916, 889, 869,
    854, 844, 837, 831, 827, 824, 822, 820, 819, 818, 818, 817,
    815, 815, 814, 814, 814, 815, 817, 821, 827, 835, 846, 860,
    877, 900, 925, 954, 985, 1019, 1051, 1082, 1112, 1142, 1170, 1198,
    1228, 1259, 1290, 1322, 1353, 1383, 1409, 1431, 1448, 1461, 1468, 1471,
};
static_assert(std::size(YAKA8) == 72);

// Move the muscle outwards, tapering the fill 1 mm above the shirt.
double dolgu8(double x, double y, double z) {
    if (y > -30 || y < -105) return 0;
    const double angle = std::atan2(x, z + 20);
    const double a = std::abs(angle) * 180 / std::numbers::pi;
    const double da = (a - 110) / 22;
    const double dy = (y + 70) / 12;
    const double h = 2.5 * std::exp(-(da * da) - dy * dy);
    if (h < 0.004) return 0;
    constexpr int n = static_cast<int>(std::size(YAKA8));
    const double k = std::fmod(angle / (2 * std::numbers::pi) + 1, 1.0) * n;
    const int i = static_cast<int>(std::floor(k));
    const double collar = (YAKA8[i % n] * (1 - k + i) + YAKA8[(i + 1) % n] * (k - i)) / 10;
    const double t = std::clamp((y + collar - 1) / 10, 0.0, 1.0);
    return h * t * t * (3 - 2 * t);
}

// Cubic B-spline basis shared by the two displacement fields.
std::array<double, 4> weights(double t) {
    const double u = 1 - t;
    return {u * u * u / 6, (3 * t * t * t - 6 * t * t + 4) / 6,
            (3 * u * u * u - 6 * u * u + 4) / 6, t * t * t / 6};
}

// Neck ridge, 1.5 mm spacing and coefficients in 0.01 mm.
constexpr int SK[] = {
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 2, 2, 2, 1, -1, -3, -3, -2, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1, -1, -1, 0, 1, 2, 1, 1, -1, -1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 0, -1, -1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -2, -6, -10, -11, -10, -7, -5, -2, -2, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -4, -9, -15, -19, -18, -16, -13, -10, -9, -4, -2, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 2, 0, -4, -14, -25, -25, -18, -11, -6, -2, -1, -3, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 2, 5, 4, -3, -17, -30, -29, -23, -10, 1, 10, 10, 4, -5, -7, -3, -1, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, -1, 1, 7, 3, -1, -15, -17, -20, -19, -18, -12, -6, -3, -17, -18, -11, -4, 0, 0, 0, 0, 0, 0, 0, 0,
    0, -1, 1, 0, 1, -1, -4, -5, -3, 1, -11, -16, -13, -6, 1, -1, -4, -11, -24, -27, -10, 4, 14, 12, 5, 1, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, -4, -13, -20, -17, -15, -13, -16, -12, -12, -8, 1, -5, -15, -26, 1, 24, 34, 30, 19, 6, 2, 0, 0, -1, 0, 0,
    0, 1, -1, 1, -1, -11, -28, -42, -43, -21, -22, -10, -5, -5, -4, -7, -8, -20, 12, 36, 36, 34, 28, 17, 2, 1, -1, 1, -2, 0, 0,
    0, -1, 0, 1, -3, -21, -38, -48, -49, -52, -33, -21, -17, 15, 4, 12, -3, 24, 53, 37, 33, 31, 20, 6, -4, -4, -2, 1, -1, 0, 0,
    0, -1, 0, 1, -6, -22, -32, -47, -71, -60, -43, -18, -7, 12, 33, 31, 28, 46, 41, 34, 30, 24, 10, -4, -10, -8, -3, 0, 0, 0, 0,
    0, 3, -1, 1, -8, -15, -34, -48, -48, -28, -26, -10, 6, 26, 37, 48, 51, 39, 33, 27, 24, 16, 2, -11, -14, -11, -5, 0, 1, 0, 0,
    0, 4, -1, 1, -5, -17, -31, -25, -14, -11, 0, -2, 21, 31, 53, 57, 39, 30, 26, 23, 18, 9, -5, -15, -17, -13, -6, 0, 1, 0, 0,
    0, 1, -1, 1, -8, -21, -19, -16, 1, 9, 17, 26, 32, 53, 58, 38, 24, 22, 20, 17, 11, 1, -10, -18, -18, -13, -5, 0, 1, 0, 0,
    0, -2, 2, -1, -1, -5, 1, 10, 22, 35, 41, 53, 63, 65, 43, 18, 17, 13, 15, 11, 4, -6, -15, -20, -18, -12, -5, 0, 0, 0, 0,
    0, 1, -1, 1, -1, 4, 10, 26, 38, 49, 54, 57, 56, 50, 21, 12, 7, 8, 8, 2, -6, -15, -21, -21, -17, -10, -3, 1, 0, 0, 0,
    0, 1, 0, 0, 0, 1, 8, 23, 39, 51, 49, 41, 41, 25, 9, 0, -1, -2, -3, -9, -16, -23, -24, -20, -15, -8, -1, 1, -1, 0, 0,
    0, 1, -1, 0, 0, 2, 8, 22, 41, 47, 41, 32, 21, 6, -5, -9, -11, -11, -14, -20, -27, -28, -24, -17, -11, -4, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 1, 7, 18, 26, 23, 20, 18, 6, -7, -14, -17, -19, -22, -26, -30, -31, -28, -21, -13, -6, -1, 1, 0, 1, 0, 0,
    0, 0, 0, 0, 0, -1, 2, 3, 2, 5, 7, 4, -5, -16, -22, -25, -29, -32, -34, -33, -29, -23, -14, -7, -2, 1, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 1, 1, -1, -5, -12, -20, -26, -30, -34, -35, -33, -29, -22, -14, -7, -2, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, -1, -2, -4, -8, -13, -20, -26, -30, -31, -30, -26, -20, -13, -6, -2, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -3, -6, -11, -16, -20, -22, -22, -19, -15, -9, -4, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -2, -4, -7, -10, -11, -10, -7, -4, -1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 0, -1, 0, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1, -1, 0, 1, 1, 0, 0, -1, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, -1, -1, -1, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
};
constexpr int SN = 31;
static_assert(std::size(SK) == SN * SN);
constexpr std::array<double, 3> ridgeNormal = {-0.6355, 0.2642, 0.7255};

double sirt8(double x, double y, double z) {
    const auto project = [=](const std::array<double, 3>& e) {
        return (x + 37.07) * e[0] + (y + 113.3) * e[1] + (z - 1.323) * e[2];
    };
    const double a = project({0.7522, 0, 0.6589}) / 1.5 + (SN - 1) / 2;
    const double b = project({0.1741, 0.9645, -0.1987}) / 1.5 + (SN - 1) / 2;
    if (a < 1 || b < 1 || a >= SN - 2 || b >= SN - 2 || std::abs(project(ridgeNormal)) > 15) return 0;
    const int i = static_cast<int>(std::floor(a));
    const int j = static_cast<int>(std::floor(b));
    const auto wa = weights(a - i), wb = weights(b - j);
    double h = 0;
    for (int q = 0; q < 4; ++q)
        for (int r = 0; r < 4; ++r)
            h += wb[q] * wa[r] * SK[(j + q - 1) * SN + i + r - 1];
    return h / 100;
}

template<class T, class Skip>
void sirtDuz(std::vector<T>& X, int direction, Skip skip) {
    for (std::size_t i = 0; i < X.size(); i += 3) {
        if (X[i] > 0 || X[i + 1] > -90 || X[i + 1] < -140 || skip(i / 3)) continue;
        const double h = sirt8(X[i], X[i + 1], X[i + 2]);
        if (h != 0)
            for (int e = 0; e < 3; ++e)
                X[i + e] = static_cast<T>(X[i + e] + direction * h * ridgeNormal[e]);
    }
}

template<class T, class Skip>
void boyunDoldur(std::vector<T>& X, int direction, Skip skip) {
    if (direction < 0) sirtDuz(X, -1, skip);
    for (std::size_t i = 0; i < X.size(); i += 3) {
        const double x = X[i], y = X[i + 1], z = X[i + 2];
        double h = dolgu8(x, y, z);
        if (h == 0 || skip(i / 3)) continue;
        const double length = std::hypot(x, z + 20);
        if (direction < 0) h = dolgu8(x * (1 - h / length), y, (z + 20) * (1 - h / length) - 20);
        X[i] = static_cast<T>(x + direction * h * x / length);
        X[i + 2] = static_cast<T>(z + direction * h * (z + 20) / length);
    }
    if (direction > 0) sirtDuz(X, 1, skip);
}

// Cheek displacement towards the midline, 8 mm spacing and coefficients in 0.1 mm.
constexpr int K[] = {
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 3, 8, 11, 10, 6, 2, 0, 0,
    0, 0, 8, 22, 30, 26, 14, 4, 0, 0,
    0, 0, 11, 33, 45, 39, 23, 7, 0, 0,
    0, 0, 12, 34, 44, 39, 25, 10, 0, 0,
    0, 0, 10, 25, 32, 29, 20, 11, 1, 0,
    0, 0, 6, 13, 17, 17, 14, 11, 2, 0,
    0, 0, 3, 8, 10, 9, 6, 4, 0, 0,
    0, 0, 1, 4, 4, 4, 2, 1, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
};
static_assert(std::size(K) == 12 * 10);

double yanak8(double x, double y, double z) {
    const double s = (62 - y) / 8, k = (z - 6) / 8;
    const int i = static_cast<int>(std::floor(s)), j = static_cast<int>(std::floor(k));
    const double g = (std::abs(x) - 48) / 8;
    if (g <= 0 || i < -1 || j < -1 || i > 12 || j > 10) return 0;
    const auto a = weights(s - i), b = weights(k - j);
    double t = 0;
    for (int p = 0; p < 4; ++p) {
        const int r = i - 1 + p;
        if (r < 0 || r >= 12) continue;
        for (int q = 0; q < 4; ++q) {
            const int c = j - 1 + q;
            if (c >= 0 && c < 10) t += a[p] * b[q] * K[r * 10 + c];
        }
    }
    return (t / 10) * (g >= 1 ? 1 : g * g * (3 - 2 * g));
}

template<class T>
void yanakOturt(std::vector<T>& X, int direction = 1) {
    for (std::size_t i = 0; i < X.size(); i += 3) {
        const double x = X[i], y = X[i + 1], z = X[i + 2];
        const int sign = (x > 0) - (x < 0);
        double h = yanak8(x, y, z);
        if (direction < 0)
            for (int t = 0; t < 12; ++t) h = yanak8(x + sign * h, y, z);
        if (h != 0) X[i] = static_cast<T>(x - direction * sign * h);
    }
}

} // namespace

void correctChild(std::vector<float>& X) {
    boyunDoldur(X, 1, [](std::size_t) { return false; });
    yanakOturt(X);
}

} // namespace nobody::head
