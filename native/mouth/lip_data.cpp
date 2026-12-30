// src/agiz/dudak_renk.ts and dudakboya.ts. Each shader entry holds log RGB
// gains and an unused fourth component. Age 58 is the zero-gain reference.
#include "lip_shader.hpp"
#include "tables.hpp"
#include <stdexcept>

namespace nobody::mouth {
namespace {
constexpr int rows = 11, columns = 25;
constexpr int lipCells = 2*rows*columns;
constexpr int bandCells = 25, cornerCells = 21*17, faceCells = 41*30;
constexpr int totalCells = lipCells + bandCells + cornerCells + faceCells;

// Lower lip highlight compensation, log RGB x 1000 at k = 16,20,...,112.
constexpr int band[2][bandCells*3] = {
    {0,0,0, 14,21,28, 0,19,21, -41,-32,-45, -49,-59,-76,
     -22,-40,-53, 5,3,-10, -1,14,4, -24,-20,-25, -38,-55,-58,
     -27,-57,-59, -17,-45,-47, -5,-4,-4, -7,15,15, -11,5,0,
     -7,-5,-13, -6,-14,-21, -3,-15,-17, 15,11,5, 41,42,23,
     51,47,25, 52,44,52, 34,31,64, 6,7,22, 0,0,0},
    {0,0,0, 5,0,2, -15,-23,-14, -50,-52,-40, -41,-38,-29,
     -4,1,4, -1,-4,-6, -39,-63,-67, -40,-61,-62, -10,-6,-2,
     -3,-2,0, -28,-55,-58, -31,-53,-56, -22,-21,-25, -12,9,-3,
     -1,28,13, -5,27,13, -1,36,23, 21,59,54, 63,96,103,
     79,89,115, 54,37,64, 20,0,13, 2,-6,-3, 0,0,0}
};

using Gains = std::vector<float>;

Gains unpack(std::string_view text, int cells) {
    const auto bytes = decode(text);
    if (bytes.size() != size_t(cells*3))
        throw std::runtime_error("Unexpected lip colour grid dimensions");
    Gains values(bytes.size());
    for (size_t i = 0; i < bytes.size(); ++i) values[i] = (int(bytes[i])-128)/64.f;
    return values;
}

Gains lipGrid(int profile) {
    auto v = unpack(tables::agiz_dudak_tablo_TABLO[profile],lipCells);
    // At 24, cap the brightest channel just above the closed lip seam.
    if (profile == 1) {
        for (int r = 0; r <= 3; ++r) {
            for (int c = 6; c <= 18; ++c) {
                const int i = 3*(r*columns+c);
                const double excess = std::max(0., std::max({v[i],v[i+1],v[i+2]})-0.4);
                for (int e = 0; e < 3; ++e) v[i+e] = float(v[i+e]-excess);
            }
        }
    }
    // Smooth the lower lip laterally at 8 and 24. Start each pass from a
    // separate copy so columns on the right see the original left neighbour.
    if (profile < 2) {
        for (int pass = 0; pass < 2; ++pass) {
            const auto src = v;
            for (int r = 4; r <= 8; ++r) {
                for (int c = 5; c <= 19; ++c) {
                    for (int e = 0; e < 3; ++e) {
                        const int i = 3*((rows+r)*columns+c)+e;
                        v[i] = float(0.5*src[i]+0.25*(double(src[i-3])+src[i+3]));
                    }
                }
            }
        }
    }
    return v;
}

std::vector<F4> dudakKazanc(const V4& w) {
    std::vector<F4> values(totalCells);
    const double weights[] = {w[0],w[1],w[3]};
    for (int profile = 0; profile < 3; ++profile) {
        const double a = weights[profile];
        if (a == 0) continue;
        const auto src = lipGrid(profile);
        for (int i = 0; i < lipCells; ++i)
            for (int e = 0; e < 3; ++e)
                values[i][e] = float(values[i][e]+a*src[3*i+e]);
    }
    for (int i = 0; i < bandCells; ++i) {
        for (int e = 0; e < 3; ++e) {
            const int j = 3*i+e;
            values[lipCells+i][e] = float((w[0]*band[0][j]+w[1]*band[1][j])/1000);
        }
    }
    // The shader applies the age envelope separately for the corners.
    const double young = w[0]+w[1];
    if (young > 0) {
        auto blend = [&](const auto& table, int offset, int cells, double divisor) {
            const auto a = unpack(table[0],cells), b = unpack(table[1],cells);
            for (int i = 0; i < cells; ++i)
                for (int e = 0; e < 3; ++e)
                    values[offset+i][e] = float((w[0]*a[3*i+e]+w[1]*b[3*i+e])/divisor);
        };
        blend(tables::agiz_kose_tablo_KOSE,lipCells+bandCells,cornerCells,young);
        blend(tables::agiz_dudak_yuz_YUZ,lipCells+bandCells+cornerCells,faceCells,1.);
    }
    return values;
}
} // namespace

LipColour dudakBoya(double age) {
    const auto w = ageWeights(age);
    auto mix = [&](double a, double b, double c, double d) {
        return float(w[0]*a + w[1]*b + w[2]*c + w[3]*d);
    };
    LipColour u{};
    u.alt = {mix(1.2,1.12,1,0.88), mix(0.445,0.43,0.27,0.33),
             mix(0.392,0.445,0.27,0.35), mix(1,0.8,1,0.4)};
    u.ust = {mix(1.4,1.25,1,0.98), mix(0.455,0.31,0.27,0.40),
             mix(0.395,0.29,0.27,0.42), mix(0.5,0.6,1,0.4)};
    u.dis = {mix(0.16,0.12,0.28,0.10), mix(1.25,2.2,1.6,1.6), mix(0,0,0,0.5), mix(1,1,0,1)};
    u.k0 = {1,0.27f,0.27f,mix(1,0.35,0,0)};
    u.ciz = {mix(1,0.78,0,0.55), mix(0.62,0.66,1.4,1.9), mix(4.6,5,7,6), mix(0.16,0.16,0.16,0.22)};
    u.sin = {mix(1.13,1,1,0.72), mix(0.42,0.24,0.1,0.42), mix(3,3,3,3), mix(0.28,0.25,0,0.2)};
    u.ten = {mix(1.3,1,1,1.46), mix(0.56,0.27,0.27,0.73),
             mix(0.35,0.27,0.27,0.585), mix(0.45,0.45,0,0.35)};
    u.ust2 = {mix(0.45,0.45,0.45,2.4), mix(0.06,0.25,0,0), mix(0.45,0.9,1.4,0.8), mix(0,0,0.9,0)};
    u.yakin = {mix(0.85,1,1,1), mix(0,0,0,1), float(w[2]), mix(0.7,0.35,0,0.45)};
    u.kos = {mix(0.16,0.34,0,0.22), mix(0.10,0.06,0,0.18), mix(0.5,1,0,0), mix(10,10,0,10)};
    u.ic = {mix(0.30,0.24,0.42,0.30), mix(0.26,0.24,0.15,0.20), mix(1,0,0,0), 0};
    u.gains = dudakKazanc(w);
    return u;
}
} // namespace nobody::mouth
