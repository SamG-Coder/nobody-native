// src/yas/{yas,bicim}.ts and src/kafes/{kulak_yas,kulak_ek}.ts
// The three non-reference heads use their own multiresolution offsets from the
// symmetric template. Only the buried detail and collar come from the base mesh.
#include "head.hpp"
#include "hedef.hpp"
#include "tables.hpp"

#include <regex>

namespace nobody::head {
void correctChild(F32& x);

namespace {
using Levels = std::vector<Bolum>;
constexpr int keys[] = {8, 24, 58, 90};
constexpr int slots[] = {0, 1, 3};
constexpr double tilt[] = {0.12, 0, 0.28};
constexpr double steps[] = {0.2, 0.12, 0.08, 0.06};
constexpr V3 scale[] = {{0.73, 0.8, 0.77}, {0.95, 0.95, 0.95}, {1, 1, 1}, {1, 1, 1}};
constexpr V3 shift[] = {{0, 0.013, -0.005}, {0, 0.007, -0.002}, {0, 0, 0}, {0, 0.016, 0}};
constexpr V3 eyeShift[3][2] = {
    {{-3.9632, -1.8638, -3.3364}, {2.4867, -1.4664, -4.2714}},
    {{0, 0, 0}, {0, 0, 0}},
    {{0.94, 0.08, 3.52}, {-0.28, 1.29, 1.61}}
};

double ramp(double u) {
    constexpr double a = 0.16;
    u = std::clamp(u, 0.0, 1.0);
    const double t = u < 0.5 ? u : 1-u;
    const double y = (t < a ? t*t/(2*a) : t-a/2)/(1-a);
    return u < 0.5 ? y : 1-y;
}

double yakaAlti(double y, double z) {
    constexpr double zGrid[] = {-85, -75, -47, -38, 4, 10, 35, 45};
    constexpr double yGrid[] = {-120, -125, -130, -137, -158, -166, -186, -188};
    int i = 0;
    while (i < 6 && z > zGrid[i+1]) ++i;
    const double t = std::clamp((z-zGrid[i])/(zGrid[i+1]-zGrid[i]), 0.0, 1.0);
    return yGrid[i] + t*(yGrid[i+1]-yGrid[i]) - y;
}

struct YasAg {
    F32 U, ayr, g, g8;
};

YasAg yasAg(const Kafes& cage, const Levels& d, const F64& S, const F64& Y58) {
    // Fit the smooth shape by correcting level 1 with its own reconstruction
    // error. The original rounds to float after each map and each subdivision.
    F32 U(3*d[0].n);
    for (size_t i = 0; i < U.size(); ++i) U[i] = float(S[i]);
    auto subdivide = [&] { return d[2].tasi(d[1].tasi(U)); };
    for (int pass = 0; pass < 4; ++pass) {
        const F32 Y = subdivide();
        for (size_t i = 0; i < U.size(); ++i) U[i] = float(U[i] + S[i] - Y[i]);
    }
    F32 Y = subdivide();
    const std::regex smooth(R"(^(g|t|goz/[SHCFP]|agiz/[DVM]\d?)(/|$))");
    const std::regex protectedDetail(R"(^(kulak|delik|goz/[BI]|agiz/[Cgbi]))");
    F32 mask(3*cage.n);
    U8 keep(cage.n);
    for (int i = 0; i < cage.n; ++i) {
        const auto& name = cage.adlar[i];
        mask[3*i] = std::regex_search(name, smooth) ? 1.f : name.starts_with("burun/N") ? 0.55f : 0.f;
        keep[i] = std::regex_search(name, protectedDetail);
    }
    const U32& q = cage.q;
    for (size_t f = 0; f < q.size(); f += 4) {
        if (keep[q[f]] || keep[q[f+1]] || keep[q[f+2]] || keep[q[f+3]])
            for (int c = 0; c < 4; ++c) mask[3*q[f+c]] = 0;
    }
    for (const auto& b : d) mask = b.tasi(mask);
    F32 g(d[2].n), g8(d[2].n);
    for (int v = 0; v < d[2].n; ++v) {
        const double pay = std::clamp(double(mask[3*v]), 0.0, 1.0);
        for (int c = 0; c < 3; ++c) {
            const int i = 3*v+c;
            Y[i] = float((S[i] - Y[i]) * (1-pay));
        }
        const double yy = yakaAlti(Y58[3*v+1], Y58[3*v+2]);
        g[v] = float(yum(0, 8, yy+1));
        g8[v] = 1.f - float(yum(0, 9, yy+10));
    }
    return {std::move(U), std::move(Y), std::move(g), std::move(g8)};
}

// Orthonormal local frame per vertex: surface normal followed by two tangents.
F32 cati(const Ag4& b, const F32& X) {
    const F64 N = normaller(b.n, b.q, X);
    F32 C(9*b.n);
    for (int v = 0; v < b.n; ++v) {
        const double x = N[3*v], y = N[3*v+1], z = N[3*v+2];
        const bool vertical = std::abs(y) > 0.9;
        double a = vertical ? 0 : -z, c = vertical ? z : 0, e = vertical ? -y : x;
        const double len = hypot3(a, c, e);
        const double u = 1 / (len ? len : 1);
        a *= u; c *= u; e *= u;
        const double frame[] = {x, y, z, a, c, e, y*e-z*c, z*a-x*e, x*c-y*a};
        for (int i = 0; i < 9; ++i) C[9*v+i] = float(frame[i]);
    }
    return C;
}

F32 quantized(const Ag4& b, int layer, KodReader& read, double step) {
    const I32 values = katman(b.n, b.q, 3, layer, read);
    F32 result(values.size());
    for (size_t i = 0; i < values.size(); ++i) result[i] = float(values[i] * step);
    return result;
}

F32 yasYer(const Kafes& cage, const Levels& d, const YasAg& a, const F64& Y58, int j) {
    const std::string_view data[] = {
        tables::yas_tablo08_FARK, tables::yas_tablo24_FARK, tables::yas_tablo90_FARK
    };
    auto read = kodOku(decode(data[j]), 64);
    const int s = slots[j];
    const auto& b1 = d[0];
    const auto& b2 = d[1];
    const auto& b3 = d[2];
    F32 X = b1.tasi(quantized(cage, 0, read, steps[0]));
    for (size_t i = 0; i < X.size(); ++i) X[i] += a.U[i];
    const I32 Q1 = katman(b1.n, b1.q, 3, 1, read);
    for (size_t i = 0; i < X.size(); ++i) X[i] = float(X[i] + steps[1]*Q1[i]);
    X = b2.tasi(X);
    auto C = cati(b2, X);
    const I32 Q2 = katman(b2.n, b2.q, 3, 2, read);
    for (int v = 0; v < b2.n; ++v) {
        for (int e = 0; e < 3; ++e) {
            const double q = Q2[3*v+e] * steps[2] * (e ? 2.5 : 1);
            if (!q) continue;
            for (int c = 0; c < 3; ++c)
                X[3*v+c] = float(X[3*v+c] + q*C[9*v+3*e+c]);
        }
    }
    X = b3.tasi(X);
    for (int v = 0; v < b3.n; ++v) {
        const double g = a.g[v];
        for (int c = 0; c < 3; ++c) {
            const int i = 3*v+c;
            const double x = double(X[i]) + a.ayr[i];
            X[i] = float(g ? x + g*(Y58[i]*scale[s][c] + 1000*shift[s][c] - x) : x);
        }
    }
    C = cati(b3, X);
    const I32 Q3 = katman(b3.n, b3.q, 1, 3, read);
    for (int v = 0; v < b3.n; ++v) {
        if (!Q3[v]) continue;
        const double h = Q3[v] * steps[3] * (s ? 1.0 : a.g8[v]);
        for (int c = 0; c < 3; ++c) X[3*v+c] = float(X[3*v+c] + h*C[9*v+c]);
    }
    return X;
}

F32 kulakIci(const Kafes& cage, const Levels& d) {
    const std::regex innerEar(R"(^kulak/(K[3-7]|ic))");
    F32 mask(cage.n);
    for (int i = 0; i < cage.n; ++i) mask[i] = std::regex_search(cage.adlar[i], innerEar) ? 1.f : 0.f;
    for (const auto& b : d) mask = b.tasi(mask, 1);
    for (float& v : mask) v = float(yum(0, 0.3, v - 0.5));
    return mask;
}

// Ear displacement streams each store a coarse layer, then a dot-delimited
// residual on the next finer level. The second pair starts one level later.
F32 earLayer(const Levels& d, std::string_view data, int level, int layer, double step) {
    const auto dot = data.find('.');
    auto read = kodOku(decode(data.substr(0, dot)), layer ? 32 : 16);
    const Bolum& next = d[level+1];
    F32 D = next.tasi(quantized(d[level], layer, read, step));
    if (dot != std::string_view::npos && dot+1 < data.size()) {
        auto residual = kodOku(decode(data.substr(dot+1)), 32);
        const auto R = katman(next.n, next.q, 3, 1, residual);
        for (size_t i = 0; i < D.size(); ++i) D[i] = float(D[i] + R[i]*0.06);
    }
    return D;
}

void kulakYas(const Levels& d, int j, F32& X, const F64& Y58, const F32& inner) {
    const auto data = tables::kafes_kulak_tablo_KULAK_YAS[j];
    if (data.empty()) return;
    const F32 D = d[2].tasi(earLayer(d, data, 0, 1, 0.12));
    for (size_t i = 0; i < X.size(); ++i) {
        const double m = inner[i/3];
        if (m) X[i] = float(X[i] + m*(Y58[i] + D[i] - X[i]));
    }
    const auto extra = tables::kafes_kulak_ek_KULAK_EK[j];
    if (!extra.empty()) {
        const F32 E = earLayer(d, extra, 1, 0, 0.08);
        for (size_t i = 0; i < X.size(); ++i) X[i] += E[i];
    }
}
} // namespace

Agirlik agirlik(double age) {
    const double y = std::clamp(age, 8.0, 90.0);
    if (y == 58) return {0, 0, 1, 0};
    int i = 0;
    while (i < 2 && y > keys[i+1]) ++i;
    const double u = (y - keys[i]) / (keys[i+1] - keys[i]);
    const double t = ramp(u + tilt[i]*u*(1-u));
    Agirlik w{};
    w[i] = 1-t;
    w[i+1] = t;
    return w;
}

std::array<V3, 2> gozKay(const Agirlik& w) {
    std::array<V3, 2> offsets{};
    for (int g = 0; g < 2; ++g)
        for (int c = 0; c < 3; ++c)
            for (int j = 0; j < 3; ++j) offsets[g][c] += w[slots[j]] * eyeShift[j][g][c];
    return offsets;
}

std::array<F32, 3> yasFark(const Kafes& k, const Levels& d, const F64& S, const F64& Y58) {
    const YasAg a = yasAg(k, d, S, Y58);
    const F32 inner = kulakIci(k, d);
    std::array<F32, 3> deltas;
    for (int j = 0; j < 3; ++j) {
        auto X = yasYer(k, d, a, Y58, j);
        if (j == 0) correctChild(X);
        kulakYas(d, j, X, Y58, inner);
        for (size_t i = 0; i < X.size(); ++i) X[i] = float(X[i] - Y58[i]);
        deltas[j] = std::move(X);
    }
    return deltas;
}

F64 yasKat(const F64& Y58, const std::array<F32, 3>& deltas, double age) {
    F64 Y = Y58;
    const auto w = agirlik(age);
    for (int j = 0; j < 3; ++j) {
        const double c = w[slots[j]];
        if (c) for (size_t i = 0; i < Y.size(); ++i) Y[i] += c*deltas[j][i];
    }
    return Y;
}
} // namespace nobody::head
