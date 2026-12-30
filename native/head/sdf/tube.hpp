#pragma once

#include "../head.hpp"
// src/yontu/sdf.ts: egri(), yol() with boru=true, and boru(). All lengths
// including the radius carried in component 3 are in head-space millimetres.
#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <utility>
#include <vector>

namespace nobody::head::sdf {

extern thread_local int kip;

class Tube {
    using Point = std::array<double, 4>;
    static constexpr double H = 2.0;

    static double step(const Point& a, const Point& b) {
        // Centripetal Catmull-Rom. Preserve the scaling and compensated
        // summation of V8's Math.hypot(x, y, z) before the outer sqrt.
        const double distance = hypot3(a[0] - b[0], a[1] - b[1], a[2] - b[2]);
        return distance == 0 ? 1e-6 : std::sqrt(distance);
    }

    static std::vector<Point> egri(std::vector<Point> p, int alt) {
        if (p.size() < 2 || alt <= 0)
            throw std::invalid_argument("Tube requires two or more points and positive subdivisions");
        const auto n = p.size();
        Point first{}, last{};
        for (int k = 0; k < 4; ++k) {
            first[k] = 2 * p[0][k] - p[1][k];
            last[k] = 2 * p[n - 1][k] - p[n - 2][k];
        }
        p.insert(p.begin(), first);
        p.push_back(last);
        std::vector<Point> out;
        out.reserve((n - 1) * alt + 1);
        for (std::size_t i = 1; i < n; ++i) {
            const auto &a = p[i - 1], &b = p[i], &c = p[i + 1], &d = p[i + 2];
            const double t1 = step(a, b), t2 = t1 + step(b, c), t3 = t2 + step(c, d);
            for (int j = 0; j < alt; ++j) {
                const double t = t1 + (t2 - t1) * j / alt;
                Point q{};
                for (int k = 0; k < 4; ++k) {
                    const double a1 = (a[k] * (t1 - t) + b[k] * t) / t1;
                    const double a2 = (b[k] * (t2 - t) + c[k] * (t - t1)) / (t2 - t1);
                    const double a3 = (c[k] * (t3 - t) + d[k] * (t - t2)) / (t3 - t2);
                    const double b1 = (a1 * (t2 - t) + a2 * t) / t2;
                    const double b2 = (a2 * (t3 - t) + a3 * (t - t1)) / (t3 - t1);
                    q[k] = (b1 * (t2 - t) + b2 * (t - t1)) / (t2 - t1);
                }
                out.push_back(q);
            }
        }
        out.push_back(p[n]);
        return out;
    }

    std::vector<Point> points;
    double uzak;
    std::array<double, 3> lo{}, hi{};
    std::array<int, 3> dims{};
    std::vector<int> cells;
    std::vector<double> distances;
    std::array<double, 7> sample{};
    int previous = 0;

    double parca(int j, double x, double y, double z) const {
        const auto &a = points[j], &b = points[j + 1];
        const double ux = b[0] - a[0], uy = b[1] - a[1], uz = b[2] - a[2];
        const double px = x - a[0], py = y - a[1], pz = z - a[2];
        const double t = std::clamp((px * ux + py * uy + pz * uz)
                                    / (ux * ux + uy * uy + uz * uz), 0., 1.);
        const double qx = px - t * ux, qy = py - t * uy, qz = pz - t * uz;
        return std::sqrt(qx * qx + qy * qy + qz * qz) - a[3] - t * (b[3] - a[3]);
    }

    // Each cell lazily learns the range of segments close enough to matter.
    int range(double x, double y, double z) {
        const auto [nx, ny, nz] = dims;
        const int ix = static_cast<int>((x - lo[0]) / H);
        const int iy = static_cast<int>((y - lo[1]) / H);
        const int iz = static_cast<int>((z - lo[2]) / H);
        const auto q = (std::min(nz - 1, iz) * ny + std::min(ny - 1, iy)) * nx + std::min(nx - 1, ix);
        int& h = cells[q];
        if (h != 0) return h;
        const double X = lo[0] + (ix + 0.5) * H;
        const double Y = lo[1] + (iy + 0.5) * H;
        const double Z = lo[2] + (iz + 0.5) * H;
        double best = 1e9;
        const int count = static_cast<int>(distances.size());
        for (int j = 0; j < count; ++j) {
            distances[j] = parca(j, X, Y, Z);
            best = std::min(best, distances[j]);
        }
        if (best > uzak + H) return h = -1;
        int first = -1, last = 0;
        for (int j = 0; j < count; ++j) {
            if (distances[j] <= best + 1.95 * H) {
                if (first < 0) first = j;
                last = j;
            }
        }
        return h = (first + 1) * 4096 + last;
    }

    double miss() {
        previous = -1;
        return uzak;
    }

public:
    Tube(std::vector<Point> p, int alt = 6, double limit = 14)
        : points(egri(std::move(p), alt)), uzak(limit) {
        double radius = points.front()[3];
        for (const auto& v : points) radius = std::max(radius, v[3]);
        const double margin = uzak + radius;
        for (int k = 0; k < 3; ++k) {
            lo[k] = hi[k] = points.front()[k];
            for (const auto& v : points) {
                lo[k] = std::min(lo[k], v[k]);
                hi[k] = std::max(hi[k], v[k]);
            }
            lo[k] -= margin;
            hi[k] += margin;
        }
        if (uzak < 60 && points.size() >= 5) {
            for (int k = 0; k < 3; ++k)
                dims[k] = static_cast<int>(std::ceil((hi[k] - lo[k]) / H));
            cells.resize(static_cast<std::size_t>(dims[0]) * dims[1] * dims[2]);
            distances.resize(points.size() - 1);
        }
    }

    double operator()(double x, double y, double z) {
        if (kip == 2) {
            if (previous < 0) return uzak;
            return sample[3] + sample[4] * (x - sample[0]) + sample[5] * (y - sample[1])
                             + sample[6] * (z - sample[2]);
        }
        if (x < lo[0] || y < lo[1] || z < lo[2] || x > hi[0] || y > hi[1] || z > hi[2])
            return miss();
        const int n = static_cast<int>(points.size());
        int i = 0, m = n - 2;
        if (!cells.empty()) {
            const int h = range(x, y, z);
            if (h == -1) return miss();
            i = (h >> 12) - 1;
            m = h & 4095;
        }

        // Closest vertex first, then only the segments on either side.
        double nearest = 1e18;
        int j = i;
        for (int l = i; l <= m + 1; ++l) {
            const auto& v = points[l];
            const double px = x - v[0], py = y - v[1], pz = z - v[2];
            const double d = std::sqrt(px * px + py * py + pz * pz) - v[3];
            if (d < nearest) {
                nearest = d;
                j = l;
            }
        }
        double best = j < n - 1 ? parca(j, x, y, z) : 1e9;
        if (j > 0) {
            const double d = parca(j - 1, x, y, z);
            if (d < best) {
                best = d;
                --j;
            }
        }
        if (best > uzak) return miss();
        previous = j;
        if (!kip) return best;

        // Save the derivative along the changing radius for kip=2 samples.
        const auto &a = points[j], &b = points[j + 1];
        const double ux = b[0] - a[0], uy = b[1] - a[1], uz = b[2] - a[2];
        const double u2 = ux * ux + uy * uy + uz * uz;
        const double t0 = ((x - a[0]) * ux + (y - a[1]) * uy + (z - a[2]) * uz) / u2;
        const double t = std::clamp(t0, 0., 1.);
        const double qx = x - a[0] - t * ux, qy = y - a[1] - t * uy, qz = z - a[2] - t * uz;
        const double len = std::sqrt(qx * qx + qy * qy + qz * qz);
        const double inv = len == 0 ? 1 : 1 / len;
        const double r = t == t0 ? (b[3] - a[3]) / u2 : 0;
        sample = {x, y, z, best, qx * inv - r * ux, qy * inv - r * uy, qz * inv - r * uz};
        return best;
    }
};

} // namespace nobody::head::sdf
