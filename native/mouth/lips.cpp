// src/agiz/dudak.ts. Distances in the lip charts and ring fit are in mm.
// Positions, age offsets and the final deformation of Kafa are in metres.
#include "oral.hpp"
#include <bit>
#include <stdexcept>
#include <unordered_map>
#include <utility>

namespace nobody::mouth {
namespace {
constexpr int count = 129; // each lip includes both shared corners
constexpr int last = count - 1;
constexpr int ringSize = 2 * last;
constexpr int lipRegion = 12, mouthInterior = 20; // BOLGELER
constexpr std::array<double,3> sections{2.4, 4.4, 7.4};
using Copies = std::vector<std::pair<uint32_t,int>>;
using Strip = std::array<double, count>;
using Ring = std::array<V3, ringSize>;
using Floats = std::vector<float>;

int nearest(double x) { return int(std::floor(x + 0.5)); }
int column(int k) { return std::clamp(k, 0, last); }
int fromCorner(int k) { return std::min(k, last - k); }
double squared(double a) { return a * a; }
// Unlike BK's numeric vertex id, T's id occupies the bits of its first float.
uint32_t vertex(const Dudak& d, int row) { return std::bit_cast<uint32_t>(d.T[8*row]); }
double distance(const V3& a, const V3& b) {
    return std::hypot(a[0]-b[0], a[1]-b[1], a[2]-b[2]);
}
V3 mm(const Floats& x, uint32_t v) {
    return {1000.0 * x[3*v], 1000.0 * x[3*v+1], 1000.0 * x[3*v+2]};
}
} // namespace

Dudak dudakKur(const Kafa& base) {
    const auto& X = base.konum;
    const auto& F = base.ucgen;
    const auto& B = base.bolge;
    const auto& upper = base.egri.at("dudak_ust_ic");
    const auto& lower = base.egri.at("dudak_alt_ic");
    if (upper.size() != count || lower.size() != count)
        throw std::invalid_argument("Expected 129 vertices on each lip edge");

    // Weld across UV seams for geodesic traversal. Save the original order of
    // the copies so every seam vertex gets the same displacement.
    std::vector<int> id(B.size(), -1);
    std::unordered_map<int64_t,int> welded;
    std::vector<V3> points;
    std::vector<bool> inside;
    Copies copies;
    auto weld = [&](uint32_t v) {
        if (id[v] >= 0) return id[v];
        const auto p = mm(X,v);
        const int64_t key = int64_t(nearest(p[0]*1e4) + 500000) * 1048576
                          + (nearest(p[1]*1e3) & 1023) * 1024 + (nearest(p[2]*1e3) & 1023);
        const auto [it, inserted] = welded.emplace(key, int(points.size()));
        if (inserted) {
            points.push_back(p);
            inside.push_back(B[v] == mouthInterior);
        }
        copies.emplace_back(v, it->second);
        id[v] = it->second;
        return id[v];
    };
    auto inBox = [&](uint32_t v) {
        // cheek, fold, upper lip skin, lip, chin, mouth interior
        return ((B[v] >= 9 && B[v] <= 13) || B[v] == mouthInterior)
            && std::abs(X[3*v]) < 0.042 && std::abs(X[3*v+1]+0.055) < 0.0135 && X[3*v+2] > 0.07;
    };
    std::vector<std::array<int,3>> triangles;
    for (size_t f = 0; f < F.size(); f += 3) {
        if (inBox(F[f]) && inBox(F[f+1]) && inBox(F[f+2]))
            triangles.push_back({weld(F[f]), weld(F[f+1]), weld(F[f+2])});
    }
    const int n = int(points.size());
    std::vector<std::vector<int>> neighbours(n);
    for (const auto& triangle : triangles) {
        for (int e = 0; e < 3; ++e) {
            const int i = triangle[e], j = triangle[(e+1)%3];
            neighbours[i].push_back(j);
            neighbours[j].push_back(i);
        }
    }
    for (auto& row : neighbours) {
        std::sort(row.begin(), row.end());
        row.erase(std::unique(row.begin(), row.end()), row.end());
    }

    // Bucketed shortest paths. A coordinate on the lower edge is encoded
    // with an additional 256, except for the corners owned by the upper edge.
    std::vector<double> s(n, 1e9);
    std::vector<int> source(n, -1);
    std::array<std::vector<int>,141> buckets;
    auto put = [&](int i, double d, int k) {
        if (i < 0) throw std::invalid_argument("Lip edge outside reference mouth chart");
        if (d >= s[i] || d > 14) return;
        s[i] = d;
        source[i] = k;
        buckets[int(d*10)].push_back(i);
    };
    for (int k = 0; k < count; ++k) put(id[upper[k]], 0, k);
    for (int k = 1; k < last; ++k) put(id[lower[k]], 0, 256+k);
    for (int q = 0; q < int(buckets.size()); ++q) {
        for (size_t j = 0; j < buckets[q].size(); ++j) {
            const int i = buckets[q][j];
            if (int(s[i]*10) != q) continue;
            for (int m : neighbours[i])
                put(m, s[i] + distance(points[m], points[i]), source[i]);
        }
    }

    // Relax the fractional coordinate independently on each lip.
    std::vector<double> u(n);
    for (int i = 0; i < n; ++i) u[i] = source[i] & 255;
    for (int t = 0; t < 8; ++t) {
        auto next = u;
        for (int i = 0; i < n; ++i) {
            if (source[i] < 0 || s[i] == 0) continue;
            double sum = u[i];
            int m = 1;
            for (int j : neighbours[i]) {
                if (source[j] >= 0 && (source[j] >> 8) == (source[i] >> 8)) {
                    sum += u[j];
                    ++m;
                }
            }
            next[i] = kar(u[i], sum/m, yum(0.8, 3.5, s[i]));
        }
        u.swap(next);
    }

    // Each chart column stores edge, outer and inner anchors and three
    // additional outer anchors used to enforce cross-section ordering.
    Copies rows;
    std::vector<int> first(n, -1);
    for (const auto& [v,i] : copies) {
        if (source[i] >= 0 && s[i] < (inside[i] ? 11 : 10)) {
            if (first[i] < 0) first[i] = int(rows.size());
            rows.emplace_back(v,i);
        }
    }
    Dudak d;
    d.n = int(rows.size());
    d.K.resize(12*count);
    std::array<std::vector<int>, 2*count> columns;
    for (int i = 0; i < n; ++i) {
        if (first[i] >= 0)
            columns[(source[i] >> 8)*count + (source[i]&255)].push_back(i);
    }
    for (int y = 0; y < 2; ++y) {
        for (int k = 0; k < count; ++k) {
            const int start = 3*(count*y + k);
            d.K[start] = first[id[(y ? lower : upper)[k]]];
            for (int side = 0; side < 2; ++side) {
                int best = -1;
                double score = 1e9;
                for (int r = 0; r < 12 && best < 0; ++r) {
                    for (int q : {k-r, k+r}) {
                        for (int i : columns[count*y + column(q)]) {
                            if (inside[i] != bool(side) || s[i] == 0) continue;
                            const double error = std::abs(s[i] - 5.5);
                            if (error < score && error < 2) {
                                score = error;
                                best = i;
                            }
                        }
                    }
                }
                if (best < 0) throw std::runtime_error("Missing lip anchor");
                d.K[start+1+side] = first[best];
            }
            for (int a = 0; a < 3; ++a) {
                int best = -1;
                double score = 1e9;
                for (int r = 0; r < 4; ++r) {
                    for (int q : {k-r, k+r}) {
                        for (int i : columns[count*y + column(q)]) {
                            if (inside[i] || s[i] == 0) continue;
                            const double error = std::abs(s[i] - sections[a]) + 0.4*r;
                            if (error < score) {
                                score = error;
                                best = i;
                            }
                        }
                    }
                }
                d.K[6*count+start+a] = best < 0 ? d.K[start+1] : uint32_t(first[best]);
            }
        }
    }

    // The red lip boundary is measured on the same graph as the deformation.
    std::array<Strip,2> height{}, red{};
    for (auto& h : height) h.fill(-1);
    d.T.resize(8*d.n);
    for (int r = 0; r < d.n; ++r) {
        const auto [v,i] = rows[r];
        const int side = source[i] >> 8;
        d.T[8*r] = std::bit_cast<float>(v);
        d.T[8*r+1] = float(std::clamp(u[i], 0., count-1.001) + 256*side);
        d.T[8*r+2] = float(std::exp(-squared(s[i]/6.5)) * yum(11, 7, s[i]));
        d.T[8*r+7] = float(inside[i] ? -s[i] : s[i]);
        if (!inside[i] && B[v] == lipRegion) {
            auto& h = height[side][column(nearest(u[i]))];
            h = std::max(h,s[i]);
        }
    }
    for (int y = 0; y < 2; ++y) {
        for (int k = 0; k < count; ++k) {
            double sum = 0;
            int m = 0;
            for (int q = column(k-5); q <= column(k+5); ++q) {
                const double h = height[y][q];
                if (h >= 0) { sum += h; ++m; }
            }
            red[y][k] = m ? std::max(1.2, sum/m) : 1.2;
        }
    }

    // Extra painted triangles high on the upper lip follow the common set.
    for (const auto& [v,i] : copies) {
        if (source[i] >= 0 && (source[i] >> 8) == 0 && !inside[i] && s[i] >= 10 && s[i] < 13.5)
            rows.emplace_back(v,i);
    }
    d.BK.resize(8*rows.size());
    std::vector<int> paint(B.size(), -1);
    for (int r = 0; r < int(rows.size()); ++r) {
        const auto [v,i] = rows[r];
        paint[v] = r;
        const int y = source[i] >> 8;
        const double k = std::clamp(u[i], 0., double(last)), o = inside[i] ? -s[i] : s[i];
        d.BK[8*r] = float(v);
        d.BK[8*r+1] = float(k + 256*y);
        d.BK[8*r+2] = float(o);
        d.BK[8*r+3] = float(o / red[y][nearest(k)]);
        for (int e = 0; e < 3; ++e) d.BK[8*r+4+e] = float(points[i][e]);
    }
    std::vector<uint32_t> extra;
    for (size_t f = 0; f < F.size(); f += 3) {
        const int a = paint[F[f]], b = paint[F[f+1]], c = paint[F[f+2]];
        if (a < 0 || b < 0 || c < 0) continue;
        auto& dst = (a < d.n && b < d.n && c < d.n) ? d.BU : extra;
        dst.insert(dst.end(), {uint32_t(a), uint32_t(b), uint32_t(c)});
    }
    d.BU58 = int(d.BU.size());
    d.BU.insert(d.BU.end(), extra.begin(), extra.end());
    return d;
}

namespace {
// Triangular kernel on a chart strip, truncated and renormalized at the ends.
template<class F> double smoothColumn(int k, F sample) {
    double sum = 0, norm = 0;
    for (int j = -4; j <= 4; ++j) {
        if (k+j < 0 || k+j >= count) continue;
        const int w = 5-std::abs(j);
        sum += w * sample(k+j);
        norm += w;
    }
    return sum/norm;
}

// Estimate the visible lip slope in a 129 x 10 chart. Sweep each cross
// section from the outside towards the edge, then smooth the forward lift.
void limitSlope(const Dudak& d, const Floats& x, Floats& E, double slope) {
    constexpr int N = 10;
    constexpr double spacing = 0.3;
    using Grid = std::array<double, count*N>;
    Grid gy{}, gz{}, gw{}, lift{}, filtered{};
    for (int r = 0; r < d.n; ++r) {
        const double kk = d.T[8*r+1], o = d.BK[8*r+2];
        if (kk >= 256 || o < -0.01 || o > 2.95) continue;
        const uint32_t v = 3*vertex(d,r);
        const double q = std::max(0., o/spacing);
        const int k = nearest(kk), b = std::min(N-1, nearest(q));
        const double y = double(x[v+1]) + E[4*r+1], z = double(x[v+2]) + E[4*r+2];
        for (int j = -4; j <= 4; ++j) {
            for (int u = -1; u <= 1; ++u) {
                const int kj = k+j, bu = b+u;
                if (kj < 0 || kj >= count || bu < 0 || bu >= N) continue;
                const double w = (5-std::abs(j)) * std::max(0.02, 1-std::abs(q-bu));
                const int i = kj*N + bu;
                gy[i] += w*y;
                gz[i] += w*z;
                gw[i] += w;
            }
        }
    }
    for (int k = 0; k < count; ++k) {
        const int corner = fromCorner(k);
        const double m = 0.3 + (slope-0.3) * yum(24, 40, corner);
        double yy = 0, zz = 0;
        bool first = true;
        for (int b = N-1; b >= 0; --b) {
            const int i = k*N+b;
            if (gw[i] == 0) continue;
            const double y = gy[i]/gw[i], z = gz[i]/gw[i];
            if (first) {
                first = false;
                yy = y;
                zz = z;
                continue;
            }
            const double limit = zz - m*std::max(0., yy-y) - 0.03e-3;
            lift[i] = std::clamp(limit-z, 0., 1.5e-3) * yum(0, 2, corner);
            zz = std::max(z, limit);
            yy = std::min(yy, y);
        }
    }
    for (int k = 0; k < count; ++k) {
        for (int b = 0; b < N; ++b) {
            filtered[k*N+b] = smoothColumn(k, [&](int j){ return lift[j*N+b]; });
        }
    }
    for (int r = 0; r < d.n; ++r) {
        const double k = d.T[8*r+1], o = d.BK[8*r+2];
        if (k >= 256 || o < -2 || o > (N-1)*spacing) continue;
        const double q = std::max(0.,o)/spacing;
        const int i = std::min(count-2, int(k)), b = std::min(N-2, int(q));
        const double f = k-i, g = q-b;
        auto at = [&](int j) { return filtered[j*N+b]*(1-g) + filtered[j*N+b+1]*g; };
        const double shift = (at(i)*(1-f)+at(i+1)*f) * (o < 0 ? yum(2, 0, -o) : 1);
        E[4*r+2] = float(E[4*r+2] + shift);
    }
}

// Close only the measured gap of the age-adjusted lips, sharing vertical
// travel equally. Recess the inner surface and cap overhang at both corners.
Floats dudakKapa(const Dudak& d, const Kafa& base, const Floats& x, double overlap, double slope) {
    const auto& upper = base.egri.at("dudak_ust_ic");
    const auto& lower = base.egri.at("dudak_alt_ic");
    auto delta = [&](uint32_t v, int axis) {
        return double(x[3*v+axis]) - base.konum[3*v+axis];
    };
    Floats E(4*d.n);
    std::array<V2,count> gap{}, excess{};
    for (int k = 0; k < count; ++k) {
        for (int e = 0; e < 2; ++e)
            gap[k][e] = double(x[3*upper[k]+1+e]) - x[3*lower[k]+1+e];
    }
    for (int k = 0; k < count; ++k) {
        double y = 0, z = 0, m = 0;
        for (int j = -5; j <= 5; ++j) {
            if (k+j < 0 || k+j >= count) continue;
            const int w = 6-std::abs(j);
            const double l = yum(1, 10, fromCorner(k+j));
            y += w * std::max(0., gap[k+j][0]+overlap*l);
            z += w * std::max(0., gap[k+j][1]+0.5e-3*l);
            m += w;
        }
        excess[k] = {y/m, z/m};
    }

    std::array<V4, count> bands{};
    for (int r = 0; r < d.n; ++r) {
        const double o = d.BK[8*r+2], q = d.BK[8*r+1];
        if (o < 1.2 || o > 2.2) continue;
        const int side = q >= 256 ? 1 : 0;
        auto& band = bands[nearest(q-256*side)];
        band[2*side] += x[3*vertex(d,r)+2];
        ++band[2*side+1];
    }
    Strip raw{}, overhang{};
    for (int k = 0; k < count; ++k) {
        V4 t{};
        for (int q = column(k-4); q <= column(k+4); ++q)
            for (int e = 0; e < 4; ++e) t[e] += bands[q][e];
        if (t[1] && t[3]) raw[k] = std::max(0., t[0]/t[1]-t[2]/t[3]-0.3e-3);
    }
    for (int k = 0; k < count; ++k) {
        const int c = fromCorner(k);
        const double t = smoothColumn(k, [&](int q){ return raw[q]; });
        overhang[k] = std::min(1.8e-3,t) * yum(0,6,c) * yum(36,20,c);
    }
    for (int r = 0; r < d.n; ++r) {
        const double w = d.T[8*r+2];
        if (w < 1e-3) continue;
        const double kk = d.T[8*r+1], o = d.BK[8*r+2];
        const bool bottom = kk >= 256;
        const double k = kk - (bottom ? 256 : 0);
        const int i = int(k), i1 = std::min(last, i+1);
        const double f = k-i;
        auto offset = E.data()+4*r;
        for (int e = 0; e < 2; ++e)
            offset[1+e] = float(w*(bottom ? 0.5 : -0.5)*(excess[i][e]*(1-f)+excess[i1][e]*f));
        const double step = bottom ? 0.4*yum(0.9,2.6,o) : -0.7*yum(0.4,1.4,o);
        offset[2] = float(offset[2] + w*step*(overhang[i]*(1-f)+overhang[i1]*f));
        if (o < 0) {
            const double follow = yum(7,3,-o);
            if (follow > 0) {
                const auto& edge = bottom ? lower : upper;
                for (int e = 0; e < 3; ++e) {
                    const double shift = delta(edge[i],e)*(1-f)+delta(edge[i1],e)*f-delta(vertex(d,r),e);
                    offset[e] = float(offset[e] + follow*shift);
                }
            }
            const double g = yum(0,1.5,-o);
            offset[1] = float(offset[1] + (bottom ? -0.5e-3 : 0.5e-3)*g);
            offset[2] = float(offset[2] - 1e-3*g);
        }
    }
    limitSlope(d,x,E,slope);
    return E;
}

// Local quadratic regression around the closed edge loop. The independent
// variable follows arc length. A closed part of the mouth stays stationary.
Ring dudakHalka(const Ring& L) {
    Strip opening{};
    for (int k = 0; k < count; ++k) opening[k] = L[k][1]-L[(ringSize-k)%ringSize][1];
    Ring result{};
    for (int j = 0; j < ringSize; ++j) {
        const int k = j < count ? j : ringSize-j;
        double gap = -9;
        for (int i = -14; i <= 14; i += 2) gap = std::max(gap, opening[column(k+i)]);
        const double influence = yum(0.6,2.5,gap);
        if (influence == 0) continue;
        const double sigma = 1.2 + (5.5-1.2)*yum(34,14,fromCorner(j%last));
        std::array<double,5> s{1};
        std::array<V3,3> t{L[j]};
        for (int dir : {1,-1}) {
            double length = 0;
            V3 previous = L[j];
            for (int i = 1; i <= 48; ++i) {
                const auto& point = L[(j+dir*i+ringSize)%ringSize];
                length += distance(point,previous);
                previous = point;
                if (length > 2.6*sigma) break;
                const double w = std::exp(-0.5*squared(length/sigma)), a = (dir*length)/sigma;
                s[0] += w;
                s[1] += w*a;
                s[2] += w*a*a;
                s[3] += w*std::pow(a,3);
                s[4] += w*std::pow(a,4);
                for (int c = 0; c < 3; ++c) {
                    t[0][c] += w*point[c];
                    t[1][c] += w*a*point[c];
                    t[2][c] += w*a*a*point[c];
                }
            }
        }
        const double a = s[2]*s[4]-s[3]*s[3], b = s[2]*s[3]-s[1]*s[4], c = s[1]*s[3]-s[2]*s[2];
        const double det = s[0]*a+s[1]*b+s[2]*c;
        for (int e = 0; e < 3; ++e)
            result[j][e] = influence*((a*t[0][e]+b*t[1][e]+c*t[2][e])/det - L[j][e]);
    }
    return result;
}

void dudakUygula(const Dudak& d, Floats& x, const Floats& E) {
    if (!E.empty()) {
        for (int r = 0; r < d.n; ++r) {
            const uint32_t v = 3*vertex(d,r);
            for (int e = 0; e < 3; ++e) x[v+e] += E[4*r+e];
        }
    }
    Ring L{};
    for (int j = 0; j < ringSize; ++j)
        L[j] = mm(x, vertex(d, d.K[3*(j < count ? j : count+ringSize-j)]));
    const auto D = dudakHalka(L);
    for (int r = 0; r < d.n; ++r) {
        const double q = d.T[8*r+1], j = q >= 256 ? 512-q : q;
        const int i = int(j);
        const double f = j-i, w = d.T[8*r+2];
        const uint32_t v = 3*vertex(d,r);
        for (int e = 0; e < 3; ++e)
            x[v+e] = float(x[v+e] + w*(D[i%ringSize][e]*(1-f)+D[(i+1)%ringSize][e]*f)/1000);
    }
}

// In the younger profiles the upper lip should still cover the gum line.
void dudakUst(const Dudak& d, Floats& x, double limit) {
    if (!limit) return;
    Strip adjustments{};
    for (int k = 0; k < count; ++k) {
        double sum = 0, m = 0;
        for (int j = -9; j <= 9; j += 3) {
            const auto p = mm(x, vertex(d,d.K[3*column(k+j)]));
            const int w = 12-std::abs(j);
            const double f = p[1]-limit+0.0036*p[0]*p[0];
            sum += w*0.5*(f + std::sqrt(f*f+0.16));
            m += w;
        }
        adjustments[k] = std::clamp(sum/m-0.06,0.,4.)*yum(8,30,fromCorner(k));
    }
    for (int r = 0; r < d.n; ++r) {
        const double k = d.T[8*r+1], o = d.T[8*r+7];
        if (k >= 256) continue;
        const int q = int(std::min(k,127.99));
        const double f = k-q;
        const double h = (adjustments[q]*(1-f)+adjustments[q+1]*f)*yum(9.8,3,o)*yum(-11,-8,o);
        const uint32_t v = 3*vertex(d,r);
        x[v+1] = float(x[v+1]-h/1000);
        x[v+2] = float(x[v+2]+0.2*h/1000);
    }
}

// Keep the lower inner surface behind the corresponding outer profile.
void dudakSirala(const Dudak& d, Floats& x, double strength) {
    if (!strength) return;
    auto height = [&](int side, int k) {
        return 1000.0*x[3*vertex(d,d.K[3*(count*side + column(k))])+1];
    };
    for (int r = 0; r < d.n; ++r) {
        const double o = d.T[8*r+7], q = d.T[8*r+1], edge = std::min(q-256,384-q);
        if (q < 256 || o > 2.2 || edge > 56) continue;
        const int i = int(q-256);
        const uint32_t v = 3*vertex(d,r);
        const double y = 1000.0*x[v+1];
        double gap = 0;
        for (int j = -12; j <= 12; j += 4)
            gap = std::max(gap, height(0,i+j)-height(1,i+j));
        auto outer = [&](int k) {
            auto anchor = [&](int a) { return mm(x,vertex(d,d.K[3*(3*count+k)+a])); };
            const auto a = anchor(0), b = anchor(1), c = anchor(2);
            auto depth = [&](const V3& p, const V3& t) {
                return p[2]+(t[2]-p[2])*(p[1]-y)/std::max(0.3,p[1]-t[1]);
            };
            return y > a[1] ? a[2] : y > b[1] ? depth(a,b) : std::max(depth(b,c),c[2]-2);
        };
        double limit = 0;
        for (int j = -2; j <= 3; ++j) limit += outer(column(i+j))/6;
        limit = limit - 1.3*yum(2.2,0,o) - 1.2*yum(0,3,-o);
        const double shift = std::max(0.,1000.0*x[v+2]-limit)*strength*yum(0.6,3,gap)
                           * yum(2.2,1.2,o)*yum(11,8,-o)*yum(56,44,edge);
        x[v+2] = float(x[v+2]-shift/1000);
    }
}
} // namespace

void placeLips(Kafa& atAge, const Kafa& base, double age, double upperLimit) {
    const auto chart = dudakKur(base);
    const auto w = ageWeights(age);
    const double pay = w[0]+w[1]+w[3];
    Floats closure;
    if (pay > 0) {
        const double overlap = 0.3e-3*w[0]+0.3e-3*w[1]+0.6e-3*w[3];
        const double slope = 3.2*w[0]+3.2*w[1]+3.2*w[2]+1.4*w[3];
        closure = dudakKapa(chart,base,atAge.konum,overlap,slope);
        for (auto& f : closure) f = float(f*std::min(1.,pay));
    }
    dudakUygula(chart,atAge.konum,closure);
    dudakUst(chart,atAge.konum,upperLimit);
    dudakSirala(chart,atAge.konum,w[0]+w[3]);
}
} // namespace nobody::mouth
