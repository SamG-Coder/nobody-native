#include "yon.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace nobody::hair {
// Measured control points from src/kil/yon.ts in their original summation
// order. Each strand field stores x/y/z, direction, pitch, strands per cm²,
// diameter in µm, length in mm and unpigmented fraction.
const YonRows SAC = {
    {0, 97, 78, 0.05, -0.1, 1, 28, 42, 66, 6.8, 0.1},
    {30, 98, 70, 0.1, -0.25, 1, 26, 42, 66, 6.6, 0.14},
    {46, 86, 66, 0, -0.5, 0.85, 16, 175, 60, 6.6, 0.42},
    {0, 110, 58, 0, 0, 1, 27, 146, 60, 6.4, 0.24},
    {36, 104, 48, 0.05, -0.3, 1, 20, 195, 60, 6.2, 0.5},
    {0, 124, 24, 0, 0, 1, 54, 188, 60, 6.2, 0.12},
    {40, 112, 24, 0.35, -0.3, 0.9, 40, 175, 60, 6, 0.56},
    {0, 131, -10, 0, 0, 1, 50, 152, 60, 6, 0.12},
    {45, 112, -20, 0.5, -0.5, 0.6, 36, 165, 61, 6, 0.52},
    {74, 95, -15, 0.1, -0.95, 0.1, 28, 200, 68, 6.4, 0.6},
    {77, 62, -18, 0, -0.95, -0.3, 24, 202, 67, 6, 0.32},
    {72, 60, 20, 0, -0.95, -0.2, 20, 190, 68, 6.2, 0.62},
    {66, 80, 40, 0, -0.85, 0.35, 20, 190, 65, 6.6, 0.5},
    {62, 50, 55, 0, -0.9, -0.3, 12, 125, 54, 5.6, 0.55},
    {75, 32, 2, 0, -1, 0.05, 20, 180, 66, 5.6, 0.26},
    {68, 10, -30, 0, -0.85, -0.5, 22, 190, 68, 5.6, 0.4},
    {62, 30, -62, -0.2, -1, -0.3, 25, 200, 70, 5.6, 0.25},
    {0, 68, -90, 0, -1, -0.2, 30, 190, 69, 6, 0.18},
    {40, 70, -75, 0.3, -1, -0.1, 28, 195, 69, 6, 0.25},
    {0, 35, -95, 0, -1, 0, 25, 200, 70, 5.6, 0.15},
    {0, 3, -88, 0, -1, 0, 20, 200, 68, 5.2, 0.12},
    {35, 0, -78, 0.2, -1, 0.3, 20, 200, 68, 5.2, 0.14},
    {0, -40, -69, 0, -1, 0, 18, 150, 64, 4.4, 0.1},
    {35, -40, -62, 0.25, -1, 0.35, 18, 150, 64, 4.4, 0.1},
    {0, -62, -68, 0, 0.6, 0.1, 15, 80, 56, 3.4, 0.1},
};

const YonRows SAKAL = {
    {4, -40, 104, 0.42, -0.9, 0, 23, 50, 79, 1.6, 0.035},
    {18, -44, 99, 0.45, -0.9, -0.1, 22, 51, 79, 1.6, 0.05},
    {27, -50, 90, 0.35, -0.95, -0.1, 23, 38, 80, 1.6, 0.15},
    {0, -69, 95, 0, -1, 0, 40, 95, 98, 1.2, 0.25},
    {14, -68, 93, -0.3, -1, 0, 36, 56, 84, 1.2, 0.35},
    {0, -78, 103, 0, -0.9, 0.4, 36, 20, 74, 1.3, 0.2},
    {13, -82, 99, 0.05, -0.9, 0.4, 34, 32, 82, 1.4, 0.4},
    {0, -94, 99, 0, -0.8, 0.6, 30, 58, 112, 2.3, 0.88},
    {21, -92, 88, 0.05, -0.85, 0.5, 30, 58, 108, 2.2, 0.8},
    {22, -80, 88, 0.1, -0.9, 0.35, 34, 92, 92, 1.5, 0.6},
    {46, -83, 42, 0, -0.8, -0.3, 27, 66, 98, 1.6, 0.45},
    {47, -50, 77, 0.1, -0.95, -0.3, 27, 32, 98, 1.5, 0.36},
    {62, -35, 50, 0, -0.95, -0.05, 27, 44, 98, 1.6, 0.4},
    {50, -22, 78, 0.05, -0.95, -0.3, 26, 10, 94, 1.8, 0.45},
    {71, 26, 20, 0, -1, 0.1, 20, 145, 57, 4.6, 0.45},
    {70, 14, 20, 0, -1, 0, 23, 70, 74, 2.8, 0.42},
    {70, 0, 20, 0, -1, 0, 26, 29, 92, 1.9, 0.44},
    {66, -30, 25, 0, -1, 0.05, 25, 26, 98, 1.7, 0.38},
    {57, -66, 12, 0, -0.95, -0.1, 26, 44, 98, 1.6, 0.4},
    {0, -101, 71, 0.2, -0.25, 0.9, 28, 62, 92, 1.7, 0.55},
    {38, -101, 40, -0.6, -0.6, 0.4, 24, 50, 84, 1.7, 0.45},
    {0, -109, 52, 0.4, -0.3, 0.6, 24, 46, 90, 2, 0.55},
    {0, -130, 52, 1, -0.1, 0, 14, 38, 80, 2.1, 0.5},
    {30, -125, 40, -0.95, -0.28, 0.1, 14, 40, 80, 1.9, 0.4},
    {52, -118, 0, -0.4, -0.85, 0.2, 18, 34, 72, 1.7, 0.4},
    {0, -150, 43, 0.9, -0.2, 0, 16, 25, 80, 2, 0.5},
};

const YonRows AYVA = {
    {0, 60, 99, 0.25, 1, 0, 25, 440, 17, 0.8, 1},
    {32, 68, 90, 0.8, 0.7, -0.2, 25, 430, 17, 0.9, 1},
    {52, 62, 74, 0.45, -0.6, -0.65, 16, 260, 24, 3.4, 1},
    {58, 44, 68, 0.4, -0.45, -0.8, 16, 300, 23, 2.8, 1},
    {0, 36, 99, 0, 1, 0, 25, 380, 17, 0.7, 1},
    {0, 10, 110, 0, -0.9, 0.4, 25, 300, 15, 0.5, 1},
    {0, -19, 126, 0, -0.8, 0.2, 40, 220, 16, 0.5, 1},
    {15, -8, 98, 0.4, -0.9, 0, 25, 340, 16, 0.6, 1},
    {30, 4, 88, 0.6, -0.7, -0.2, 20, 300, 14, 0.6, 1},
    {48, -8, 78, 0.5, -0.75, -0.4, 25, 400, 18, 1.1, 1},
    {62, -5, 50, 0.1, -0.85, -0.5, 25, 420, 20, 1.7, 1},
    {70, 5, 22, 0, -0.9, -0.4, 25, 420, 21, 2, 1},
    {36, -40, 90, 0.4, -0.9, -0.2, 25, 400, 18, 1.1, 1},
    {58, -45, 55, 0.1, -0.95, -0.3, 25, 400, 19, 1.4, 1},
    {6, -42, 104, 0.45, -0.9, 0, 25, 420, 20, 1, 1},
    {0, -85, 97, 0, -0.8, 0.5, 30, 380, 18, 0.9, 1},
    {30, -90, 65, 0, -0.6, 0.6, 28, 330, 18, 1.1, 1},
    {20, -130, 45, 0.2, -0.8, 0, 25, 200, 17, 1.1, 1},
    {55, -120, -10, 0.1, -0.9, -0.3, 25, 220, 18, 1.2, 1},
    {92, 34, -15, 0.2, 0.4, -0.9, 40, 260, 18, 1.1, 1},
    {96, 12, -25, 0.5, -0.1, -0.9, 40, 260, 18, 1.2, 1},
    {80, -28, 2, 0.4, -0.8, 0, 35, 240, 17, 0.9, 1},
    {60, -170, 0, 0.2, -1, 0.2, 25, 60, 18, 1.4, 1},
    {0, -70, -66, 0, -0.9, 0.2, 34, 430, 24, 2.3, 1},
    {38, -80, -52, 0.1, -0.85, 0.45, 28, 400, 22, 2, 1},
    {0, -115, -70, 0, -0.95, 0.1, 34, 380, 22, 2, 1},
    {50, -110, -35, 0.1, -0.85, 0.4, 28, 330, 20, 1.7, 1},
};

// Tone corrections in L* at signed positions.
const YonRows TON = {
    {0, 131, -12, 4},
    {45, -30, -61, 3},
    {-71, 12, 43, -4},
    {64, 35, 61, -11},
    {-55, 41, -76, -2},
    {73, 65, -37, 18},
    {-16, 94, 80, -12},
    {-72, 85, -3, 0},
    {-59, -30, -30, 14},
    {10, 88, -79, 6},
    {46, 103, 39, -4},
    {9, 20, -93, -2},
    {-42, 108, -52, -26},
    {79, 3, -22, 5},
    {-76, 27, -20, 10},
    {-17, -30, -73, 1},
    {-61, 69, 53, -6},
    {-36, 116, 31, -1},
    {53, 113, -16, -9},
    {59, 23, -69, -2},
    {71, 63, 16, 2},
    {73, 9, 24, -2},
    {-54, -3, -67, -2},
    {50, 67, -75, -4},
    {-70, 71, -46, 0},
    {22, 118, -49, 10},
    {5, 118, 49, 18},
    {-16, 55, -91, 1},
    {-74, 47, 18, 15},
    {-46, 118, -11, -25},
    {56, 73, 62, -2},
    {-29, 16, -90, 0},
    {54, 96, -51, 3},
    {28, 125, 13, -8},
    {-44, 78, -76, -7},
    {16, -15, -81, 0},
    {79, 39, -11, 22},
    {26, 98, 72, 1},
    {63, -30, -28, 5},
    {20, 54, -92, 0},
    {-43, 97, 59, 7},
    {-11, 123, -43, 0},
    {72, 86, -9, -3},
    {-60, 92, 29, -9},
};

// Azimuth and pitch corrections fitted separately to each side of the head.
const Duz DUZ[3] = {
    {17, {
        {4, 95, 83, -57, 1},
        {53, -48, -39, -42, -1},
        {-74, 7, 19, 31, -8},
        {79, 63, -4, -5, 5},
        {-56, 114, -4, 35, 6},
        {-38, -19, -71, 12, 6},
        {26, 128, -23, -50, 15},
        {-73, 49, -48, 50, 4},
        {54, 22, -76, -13, 6},
        {-61, 67, 60, -35, -6},
        {59, 58, 65, 49, 0},
        {55, 85, -65, 60, -18},
        {42, 113, 35, -21, 1},
        {-26, 117, -55, 28, 21},
        {73, 11, 31, -35, 6},
        {-16, 125, 36, 49, 14},
        {73, 7, -26, -26, -18},
        {17, -20, -79, 0, 6},
        {-61, -35, -23, 62, -16},
        {-78, 63, 4, 16, 6},
        {-37, 31, -90, -22, 6},
        {11, 26, -95, 0, 6},
        {-49, 81, -74, -40, 6},
        {65, 105, -12, -42, 6},
        {-71, 7, -35, 77, 0},
        {16, 108, -68, -72, 12},
        {-17, 132, -14, 39, 9},
        {74, 51, -48, -8, 6},
        {-70, 90, -37, 13, 6},
        {-52, 103, 37, -57, 1},
        {64, 80, 32, 9, 6},
        {54, -16, -62, -11, 6},
        {33, 61, -89, 5, -1},
        {14, 131, 13, -40, 8},
        {-70, 36, 41, 21, -14},
        {-12, -1, -87, -8, 6},
        {-62, 21, -67, 25, 4},
        {-78, 34, -15, -76, -11},
        {15, -53, -69, -4, -1},
        {71, 46, 35, -44, -3},
        {-30, 106, 62, -66, 32},
        {46, 112, -46, -40, 6},
        {16, 115, 57, -40, 27},
        {76, 31, 5, 19, 6},
        {72, 83, -35, -45, -18},
    }},
    {15, {
        {-21, -76, 93, -40, -4},
        {75, 25, 11, -32, 1},
        {55, -130, -11, -8, 0},
        {-74, 24, 14, 26, -3},
        {-56, -101, -9, 59, -4},
        {61, -57, 52, 12, 1},
        {-3, -143, 44, 40, -7},
        {-63, -45, 42, 12, -3},
        {22, -31, 91, 66, -2},
        {60, -72, -13, -24, 1},
        {-37, -97, 43, 40, -12},
        {26, -99, 67, 40, 1},
        {69, -26, 12, -14, -2},
        {-43, -137, 18, 43, 1},
        {45, -102, 25, -2, 1},
        {-63, -40, -3, 20, -2},
        {-44, -40, 85, -22, -12},
        {37, -144, 25, -24, 1},
        {20, -71, 93, 40, -5},
        {-55, -72, 16, -16, -4},
        {-71, -13, 23, 9, -1},
        {-10, -105, 70, 29, -2},
        {-50, -70, 65, -36, -5},
        {-11, -42, 103, 21, -6},
        {58, -72, 21, -37, 1},
        {45, -54, 81, 8, -2},
        {73, -2, 33, 4, 1},
        {47, -84, 49, -8, 1},
        {-26, -124, 39, -4, -2},
        {57, -98, -1, -31, 1},
        {-59, -69, -12, 62, -3},
        {-49, -103, 18, -18, -4},
    }},
    {7, {
        {47, 36, 90, -2, 1},
        {-63, 30, 70, -50, -2},
        {-14, 44, 104, 23, 1},
        {-36, 25, 90, 50, 1},
        {18, 36, 105, 2, 1},
        {-51, 40, 86, -42, 1},
        {-35, 44, 98, -4, 1},
        {29, 28, 91, -40, 1},
        {34, 43, 100, -10, 1},
        {-22, 29, 100, 5, 1},
        {-51, 25, 81, -34, -1},
        {55, 40, 79, 48, -2},
        {43, 47, 91, 21, 1},
    }}
};
const Duz DUZ2 = {9, {
        {-60, -108, -1, -65, 0},
        {-60, -84, 4, 33, 0},
        {-60, -76, 17, 4, 0},
        {-60, -68, 27, -9, 0},
        {-60, -60, 27, 0, 0},
        {-60, -52, 24, 11, 0},
        {-50, -116, 10, -26, 0},
        {-50, -92, 21, -34, 0},
        {-50, -76, 42, -3, 0},
        {-50, -68, 60, -9, 0},
        {-50, -60, 68, 7, 0},
        {-50, -52, 67, -11, 0},
        {-40, -116, 26, -6, 0},
        {-40, -108, 28, -15, 0},
        {-40, -100, 34, 48, 0},
        {-40, -92, 50, 30, 0},
        {-40, -84, 69, -52, 0},
        {-40, -76, 77, -55, 0},
        {-40, -68, 80, 11, 0},
        {-40, -60, 77, 14, 0},
        {-40, -52, 76, -7, 0},
        {-30, -116, 36, -45, 0},
        {-30, -68, 85, -20, 0},
        {-20, -116, 45, -22, 0},
        {-20, -68, 93, -45, 0},
        {10, -116, 49, 6, 0},
        {20, -116, 45, -24, 0},
        {30, -116, 39, 24, 0},
        {40, -116, 29, 28, 0},
        {40, -100, 38, 43, 0},
        {40, -92, 53, 18, 0},
        {40, -84, 71, 23, 0},
        {40, -76, 76, 48, 0},
        {40, -68, 79, 16, 0},
        {40, -60, 80, 15, 0},
        {40, -52, 80, 21, 0},
        {50, -116, 12, 29, 0},
        {50, -108, 14, 17, 0},
        {50, -100, 17, -24, 0},
        {50, -92, 22, 25, 0},
        {50, -84, 37, 18, 0},
        {50, -76, 53, 7, 0},
        {50, -68, 67, -8, 0},
        {50, -60, 71, 3, 0},
        {50, -52, 74, 9, 0},
        {60, -100, 1, 0, 0},
        {60, -92, 2, 54, 0},
        {60, -84, 3, 56, 0},
        {60, -76, 23, 1, 0},
        {60, -68, 31, 5, 0},
        {60, -60, 35, 2, 0},
        {60, -52, 39, 5, 0},
        {-10, -116, 53, 3, 0},
        {60, -116, -1, -10, 0},
        {60, -108, 0, 3, 0},
    }, 4};

namespace {
double square(double x) { return x * x; }
double unitInterval(double t) { return std::clamp(t, 0.0, 1.0); }
double kutup(double a, double en) {
    const double t = unitInterval(0.5 + a / en);
    return t * t * (3 - 2 * t);
}
} // namespace

double tonu(double x, double y, double z) {
    double W = 0, t = 0;
    for (const auto& d : TON) {
        const double r = square(x - d[0]) + square(y - d[1]) + square(z - d[2]);
        if (r > 2601) continue;
        const double w = std::exp(r / -578);
        W += w;
        t += w * d[3];
    }
    return t / std::max(W, 0.3);
}

double solYan(double x, double y) {
    return unitInterval((x - 34) / 16) * unitInterval((112 - y) / 14) * unitInterval((y - 14) / 14);
}

double ChinSettings::kose(double x, double Y) const {
    return 0.75 * kutup(x - 22, 6) * kutup(42 - x, 8) * kutup(-73 - Y, 6) * kutup(Y + 98, 8);
}
double ChinSettings::yer(double x, double Y) const {
    return kutup(x + 38, 10) * kutup(8 - x, 9) * kutup(-64 - Y, 6) * kutup(Y + 85, 6);
}
double ChinSettings::firca(double x, double Y) const {
    return kutup(44 - std::abs(x), 8) * kutup(-75 - Y, 7) * kutup(Y + 102, 8);
}
double yanlik(double x) { return unitInterval((std::abs(x) - 26) / 18); }
double yanSac(double x, double y) { return unitInterval((106 + 16 * yanlik(x) - y) / 16); }

void asim(double x, double y, std::vector<float>& c, int k) {
    const double on = unitInterval((y - 75) / 25), tepe = unitInterval((y - 111) / 9);
    c[k] = float(c[k] + on * (0.28 - 0.6 * tepe));
    if (x < 0) c[k + 2] = float(c[k + 2] - 0.35 * (1 - on) * std::min(1.0, -x / 40));
}

void duzelt(const Duz& q, double x, double y, double z, const V3& N, std::vector<float>& c, int k) {
    const double s = q.sigma, u = -0.5 / (s * s);
    double W = 0, a = 0, t = 0;
    for (const auto& d : q.rows) {
        const double r = square(x - d[0]) + square(y - d[1]) + square(z - d[2]);
        if (r > q.range * s * s) continue;
        const double w = std::exp(u * r);
        W += w;
        a += w * d[3];
        t += w * d[4];
    }
    W = std::max(W, 0.6);
    a *= std::numbers::pi / 180 / W;
    c[k + 3] = float(c[k + 3] + t / W);
    const double m = c[k] * N[0] + c[k + 1] * N[1] + c[k + 2] * N[2];
    const double X = c[k] - m * N[0], Y = c[k + 1] - m * N[1], Z = c[k + 2] - m * N[2];
    const double C = std::cos(a), S = std::sin(a);
    c[k] = float(C * X + S * (N[1] * Z - N[2] * Y));
    c[k + 1] = float(C * Y + S * (N[2] * X - N[0] * Z));
    c[k + 2] = float(C * Z + S * (N[0] * Y - N[1] * X));
}

// Inverse distance cubed. The central band samples both hemispheres. Reflect
// the x component of the direction when evaluating the opposite hemisphere.
void alan(const YonRows& o, double x, double y, double z, std::vector<float>& c, int k) {
    const double X = std::abs(x);
    double W = 0;
    std::array<double,OK - 3> t{};
    for (const auto& q : o) {
        const double d2 = square(X - q[0]) + square(y - q[1]) + square(z - q[2]) + 4;
        const double w = 1 / (d2 * std::sqrt(d2));
        W += w;
        for (int i = 0; i < OK - 3; ++i) t[i] += w * q[i + 3];
        if (X < 40) {
            const double e = square(X + q[0]) + d2 - square(X - q[0]);
            const double v = 1 / (e * std::sqrt(e));
            W += v;
            t[0] -= v * q[3];
            for (int i = 1; i < OK - 3; ++i) t[i] += v * q[i + 3];
        }
    }
    if (x < 0) t[0] = -t[0];
    double l = std::hypot(t[0], t[1], t[2]);
    if (!l) l = 1;
    for (int i = 0; i < 3; ++i) c[k + i] = float(t[i] / l);
    for (int i = 3; i < OK - 3; ++i) c[k + i] = float(t[i] / W);
}

// Clockwise crown whorl with its centre 12 mm to his right and 35 mm behind the crown.
void girdap(double x, double y, double z, const V3& N, std::vector<float>& c, int k) {
    const double a = x + 12, b = z + 45, r = std::hypot(a, b);
    if (y < 60 || r > 75) return;
    const double t = unitInterval((r - 38) / 34);
    const double w = 1 - t * t * (3 - 2 * t), B = (std::numbers::pi / 3) * std::exp(-r / 28);
    const V3 R{a / (r + 0.1), 0, b / (r + 0.1)};
    const V3 T{N[1] * R[2] - N[2] * R[1], N[2] * R[0] - N[0] * R[2], N[0] * R[1] - N[1] * R[0]};
    for (int i = 0; i < 3; ++i) {
        c[k + i] = float((1 - w) * c[k + i] + w * (std::cos(B) * R[i] + std::sin(B) * T[i]));
    }
    const double m = std::exp(-r / 25);
    c[k + 3] = float(c[k + 3] + m * (40.0 - c[k + 3]));
    c[k + 4] = float(c[k + 4] + m * (106.0 - c[k + 4]));
    c[k + 5] = float(c[k + 5] + m * (56.0 - c[k + 5]));
}

double parca(double s, std::span<const double> d) {
    std::size_t i = 0;
    while (i + 4 < d.size() && d[i + 2] < s) i += 2;
    const double t = unitInterval((s - d[i]) / (d[i + 2] - d[i]));
    return d[i + 1] + t * (d[i + 3] - d[i + 1]);
}
double egri(std::span<const double> d, double x) { return parca(x, d); }

double sacOnu(double x, double y, bool sakal) {
    constexpr double orta[]{0, 76, 10, 73, 20, 66, 28, 57.5, 34, 49, 40, 40, 45, 35};
    constexpr double yan[]{0, 38, 12, 40, 26, 41, 34, 42.5, 46, 47.5, 58, 50, 66, 48.5, 74, 42, 82, 34, 93, 32, 101, 34, 110, 42};
    // Preserve the previous hairline for sideburn attachment and beard distribution.
    constexpr double ortaS[]{0, 76, 10, 73, 20, 66, 30, 58, 38, 51, 45, 46};
    constexpr double yanS[]{12, 36, 19, 33, 26, 34, 34, 38, 46, 45, 58, 46.5, 67, 46.5, 80, 41, 93, 42, 100, 44, 110, 47};
    const double X = std::abs(x), w = unitInterval((X - 38) / 12);
    const double centre = sakal ? egri(ortaS, X) : egri(orta, X);
    const double side = sakal ? egri(yanS, y) : egri(yan, y);
    return (1 - w) * centre + w * (side + (sakal || x < 0 ? 0 : 6 * std::exp(-0.5 * square((y - 59) / 6.5))));
}

double enseMi(double y, double z) {
    return unitInterval((ENSE.bas[1] - y) / (ENSE.bas[1] - ENSE.bas[0])) * unitInterval((-14 - z) / 10);
}
double alinKose(double x, double y) {
    return std::exp(-0.5 * (square((std::abs(x) - 46) / 13) + square((y - 88) / 17)));
}
double favDip(double y, double z) { return unitInterval((44 - y) / 20) * unitInterval((z - 2) / 10); }
double yanakUst(double z) { return egri(YANAKKIYI.ust, z); }
double biyikAc(double x) { return parca(x, BIYIK.ac); }
double ceneAc(double x) { return parca(x, {0, 0, 12, 8, 20, 19, 28, 32, 40, 42}); }
double dipYon(double x) { return parca(x, {-40, -4, -28, -10, -16, -18, -4, -45, 4, -65, 12, -85, 24, -98, 40, -90}); }

// Separate stochastic passes for the moustache, patch below the lower lip,
// front and underside of the chin. The main beard uses serpPay for exclusion.
const std::vector<Serp> SERP{
    {
        [](double X, double Y, double Z, double) {
            return kutup(39 - X, 6) * kutup(Y + 49 + 0.42 * std::max(0.0, X - 21), 4)
                * kutup(Z - 62, 8) * (1 - 0.55 * std::exp(-X * X / 20));
        },
        biyikAc,
        {{100, {32, 14}, {1.6, 1.7}, {0.18, 0.3, 0.02, 0.16}, 0.12},
         {120, {48, 18}, {1.1, 1.5}, {0.8, 0.8, 0.12, 0.35}, 0.1},
         {70, {58, 22}, {1.6, 1.7}, {0.95, 0.9, 0.12, 0.35}, 0.05}},
        20, 100, 30, {330, 220}, 40, 30, 0.35, 34, 2
    },
    {
        [](double X, double Y, double, double) {
            return kutup(12.5 - X, 7) * kutup(-57 - Y, 3) * kutup(Y + 67, 6);
        },
        [](double X) { return 0.8 * X; },
        {{260, {54, 20}, {1.2, 1.3}, {0.9, 0.85, 0.08, 0.25}, 0},
         {62, {48, 18}, {0.8, 0.9}, {0.8, 0.8, 0, 0}, 1}},
        17, 26, 30, {130, 100}, 0, 200, 0.3
    },
    {
        [](double X, double Y, double Z, double x) {
            return kutup((x > 0 ? 25 : 38) - X, 12) * kutup(-87 - Y, 8) * kutup(Y + 99, 6) * kutup(Z - 52, 14);
        },
        [](double X) { return 0.8 * ceneAc(X); },
        {{122, {36, 34}, {0.8, 1.5}, {0.6, 0.9, 0, 0.1}, 0.95},
         {38, {42, 16}, {1.3, 1.6}, {0.7, 0.8, 0.05, 0.2}, 0}},
        19, 60, 40, {120, 100}, 0, 60, 1.5
    },
    {
        [](double X, double Y, double Z, double) {
            return 0.8 * kutup(34 - X, 12) * kutup(-101 - Y, 5) * kutup(Y + 122, 10) * kutup(Z - 38, 12);
        },
        [](double X) { return 0.4 * X; },
        {{100, {36, 16}, {1.8, 1.7}, {0.3, 0.45, 0.05, 0.2}, 0.42}},
        16, 34, 22, {130, 100}, 0, 60, 0.8
    }
};

const std::vector<Serp> KENAR{{
    [](double X, double Y, double Z, double x) {
        double e = 1e9;
        const auto& I = CENEKENAR.iz;
        for (std::size_t i = 0; i + 1 < I.size(); ++i) {
            const auto &a = I[i], &b = I[i + 1];
            const V3 q{b[0] - a[0], b[1] - a[1], b[2] - a[2]};
            const double t = unitInterval(((X - a[0]) * q[0] + (Y - a[1]) * q[1] + (Z - a[2]) * q[2])
                / (square(q[0]) + square(q[1]) + square(q[2])));
            e = std::min(e, square(X - a[0] - t * q[0]) + square(Y - a[1] - t * q[1]) + square(Z - a[2] - t * q[2]));
        }
        return std::exp((-0.5 * e) / square(CENEKENAR.en)) * (x < 0 ? CENEKENAR.sag : 1);
    },
    [](double) { return 6.0; },
    {{66, {15, 22}, {1.2, 3.2}, {0.12, 0.2, 0.02, 0.15}, 0.8}},
    13, 26, 25, {120, 110}, 0, 40, 0.5
}};

double serpPay(double X, double Y, double Z) {
    if (X > 44 || Y > -20 || Y < -134) return 0;
    double k = 1;
    for (const auto& s : SERP) {
        k *= 1 - std::min(1.0, s.yer(X, Y, Z, X) * (&s == &SERP[0] ? 1 / (1 - 0.55 * std::exp(-X * X / 20)) : 1));
    }
    return 1 - k;
}

double DIPYAY(double x, double y, double z) {
    if (y > -56 && z > 75 && std::abs(x) < 34) return 0.12;
    if (x < 8 && z > 20) return 1 - 0.85 * kutup(8 - x, 10) * kutup(y + 86, 10);
    return (1 + 1.6 * kutup(x - 57, 6) * kutup(y + 52, 8))
        * (1 - 0.85 * kutup(x - 40, 8) * kutup(-54 - y, 8) * kutup(y + 92, 8));
}

double kutuda(const std::array<double,4>& k, double en, double y, double z) {
    return kutup(y - k[0], 2 * en) * kutup(k[1] - y, 2 * en)
        * kutup(z - k[2], 2 * en) * kutup(k[3] - z, 2 * en);
}

double olgun(double x, double y, double z) {
    if (z < 12 || y < 20) return 1;
    const double w = unitInterval((std::abs(x) - 34) / 12) * unitInterval((104 - y) / 14);
    return unitInterval((1 + 11 * w - (z - sacOnu(x, y))) / (24 - 14 * yanlik(x) * unitInterval((y - 74) / 14)));
}

} // namespace nobody::hair
