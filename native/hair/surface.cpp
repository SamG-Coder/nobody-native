#include "hair.hpp"
#include "yon.hpp"

namespace nobody::hair {

// Coordinate and field sampling in the original drawing mesh (src/kil/kok.ts).
Root Batch::bol(int i, double b1, double b2) const {
    const auto a = 3 * U[3 * i], b = 3 * U[3 * i + 1], c = 3 * U[3 * i + 2];
    const double b0 = 1 - b1 - b2;
    const auto sample = [&](const std::vector<double>& d) {
        V3 value;
        for (int e = 0; e < 3; ++e)
            value[e] = b0 * d[a + e] + b1 * d[b + e] + b2 * d[c + e];
        return value;
    };
    return {sample(P), birim(sample(nor))};
}

double Batch::karis(const std::vector<float>& d, int i, double b1, double b2, int e) const {
    return (1 - b1 - b2) * d[U[3 * i] * A + e]
                    + b1 * d[U[3 * i + 1] * A + e]
                    + b2 * d[U[3 * i + 2] * A + e];
}

double Batch::mas(const std::vector<float>& d, int i, double b1, double b2) const {
    return (1 - b1 - b2) * d[U[3 * i]]
                    + b1 * d[U[3 * i + 1]]
                    + b2 * d[U[3 * i + 2]];
}

// Signed angle to the shared hairline direction in the skin's tangent plane.
double dipAci(double x, double Nx, double Ny, double Nz, double yx, double yy, double yz) {
    const double b = dipYon(x) * RAD;
    const double c = std::cos(b), s = std::sin(b);
    const double k = c * Nx + s * Ny;
    const V3 h{c - k * Nx, s - k * Ny, -k * Nz};
    const V3 y{yx, yy, yz};
    return std::atan2(ic(h, capraz({Nx, Ny, Nz}, y)), ic(h, y));
}

// Search within 4 mm of a landmark chain expressed relative to G.
std::vector<int> Batch::kutu(const std::vector<int>& triangles, const std::vector<V3>& chain, V3 G) const {
    std::vector<int> matches;
    for (int i : triangles) {
        const V3 centre = 1000 * (kose(U[3 * i]) - G);
        for (const auto& p : chain) {
            const V3 d = p - centre;
            if (ic(d, d) < 16) {
                matches.push_back(i);
                break;
            }
        }
    }
    return matches;
}

// The reference clamps each barycentric coordinate independently, then
// normalises their sum only if the point lies beyond the opposite edge.
std::optional<Hit> Batch::enYakin(const std::vector<int>& triangles, V3 p) const {
    double best = 1e9;
    std::optional<Hit> hit;
    for (int i : triangles) {
        const V3 a = kose(U[3 * i]);
        const V3 e1 = kose(U[3 * i + 1]) - a;
        const V3 e2 = kose(U[3 * i + 2]) - a;
        const V3 w = p - a;
        const double q = ic(e1, e1), r = ic(e1, e2), t = ic(e2, e2);
        const double x = ic(w, e1), y = ic(w, e2);
        const double det = q * t - r * r;
        const double D = det ? det : 1e-30;
        double u = kis((t * x - r * y) / D, 0, 1);
        double v = kis((q * y - r * x) / D, 0, 1);
        const double m = u + v;
        if (m > 1) { u /= m; v /= m; }
        const V3 delta = w - u * e1 - v * e2;
        const double distance = ic(delta, delta);
        if (distance < best) {
            best = distance;
            hit = Hit{i, u, v};
        }
    }
    return hit;
}

} // namespace nobody::hair
