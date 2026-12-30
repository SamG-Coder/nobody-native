// src/kil/kok.ts (kasEksen) and src/kil/kas.ts (kasTel).
#include "hair.hpp"
#include "age/brow.hpp"
#include "yon.hpp"
#include "tables.hpp"
#include <algorithm>
#include <cmath>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <unordered_map>

namespace nobody::hair {
namespace {
constexpr int browCount = 1957, browSlots = 2057;
constexpr int NS = 12, NV = 10;
constexpr double AS = -0.1, HS = 0.1, AV = -10, HV = 2;
static_assert(tables::kil_kas_TABLO.size() == 4 * 2 * NS * NV);
constexpr double AKI[5 * NS] = {
     65, 23, 24, 18,  9,   1,  -1,   5,   1,   0,  -3,  -4,
     75, 42, 35, 26, 13,   0,  -1,   1,  -4,  -1,  -2,  -1,
     93, 62, 48, 27,  5, -10, -17, -22, -24, -18, -17, -12,
     99, 72, 52, 22, -2, -18, -27, -32, -32, -27, -22, -19,
    110, 90, 58, 21, -4, -16, -21, -26, -23, -24, -23, -19
};
constexpr double BOY[NS] = {5.6, 6.8, 8.2, 9.4, 10, 10.2, 10.2, 10, 9.7, 9.3, 8.8, 8};
constexpr double KAVIS = 46;

template<class Sample>
double ara(Sample sample, double x, double y, int ny) {
    x = kis(x, 0, NS - 1.001);
    y = kis(y, 0, ny - 1.001);
    const int i = int(x), j = int(y), k = j * NS + i;
    const double a = x - i, b = y - j;
    return (1 - b) * ((1 - a) * sample(k) + a * sample(k + 1)) +
            b * ((1 - a) * sample(k + NS) + a * sample(k + NS + 1));
}

double kasSik(int ageIndex, bool sol, double s, double v) {
    const double x = (s - AS) / HS - 0.5, y = (v - AV) / HV - 0.5;
    if (x < -0.8 || x > NS - 0.2 || y < -0.8 || y > NV - 0.2) return 0;
    const int offset = (2 * ageIndex + (sol ? 0 : 1)) * NS * NV;
    auto digit = [offset](int i) {
        const char c = tables::kil_kas_TABLO[offset + i];
        return c > 96 ? c - 87 : c - 48;
    };
    return 10 * kis((s + 0.13) / 0.12, 0, 1) * ara(digit, x, y, NV);
}

double density58(bool sol, double s, double v, V3 p) {
    if (sol) {
        const double obek = kis(4 * gurultu(p[0] * 430, p[1] * 430, p[2] * 430, 45) - 0.85, 0.2, 2.2);
        return 1.05 * kasSik(2, sol, s, v) * obek * (s > 0.72 ? 0.8 : 1);
    }
    const double dis = 0.36 * kis((s - 0.42) / 0.16, 0, 1) * kasSik(1, false, s, v);
    const double obek = kis(3 * gurultu(p[0] * 520, p[1] * 520, p[2] * 520, 45) - 0.5, 0.15, 1.9);
    return 0.82 * std::max(kasSik(2, sol, s, v), dis) * obek;
}

// Match the source distinction between JS Math.hypot and sqrt(dot(v,v)).
double browHypot(V3 v) {
    const double m = std::max({std::abs(v[0]), std::abs(v[1]), std::abs(v[2])});
    if (m == 0) return 0;
    double sum = 0, error = 0;
    for (double x : v) {
        const double q = x / m, y = q * q - error, t = sum + y;
        error = (t - sum) - y;
        sum = t;
    }
    return m * std::sqrt(sum);
}

struct Axis {
    bool sol;
    std::vector<V3> n;
    std::vector<double> u;
};

std::vector<Axis> kasEksen(const Kafa& kafa) {
    std::vector<Axis> axes;
    for (bool sol : {true, false}) {
        auto iter = kafa.egri.find(sol ? "kas_L" : "kas_R");
        if (iter == kafa.egri.end() || iter->second.size() < 2) continue;
        std::vector<V3> n;
        const auto& P = kafa.konum;
        for (auto i : iter->second) n.push_back({P[3*i], P[3*i+1], P[3*i+2]});
        while (n.size() > 8 && std::abs(n.front()[0]) < 0.0175) n.erase(n.begin());
        const auto outer = std::find_if(n.begin(), n.end(), [](V3 p) { return std::abs(p[0]) > 0.025; });
        if (outer != n.end()) {
            const double y0 = (*outer)[1] - 0.002;
            for (auto i = n.begin(); i != outer; ++i) (*i)[1] = std::max((*i)[1], y0);
        }
        for (int q = 0; q < 6; ++q) {
            const auto prev = n;
            for (size_t i = 1; i + 1 < n.size(); ++i)
                for (int e = 0; e < 3; ++e)
                    n[i][e] = 0.5 * prev[i][e] + 0.25 * (prev[i-1][e] + prev[i+1][e]);
        }
        std::vector<double> u(n.size());
        for (size_t i = 1; i < n.size(); ++i) u[i] = u[i-1] + browHypot(n[i] - n[i-1]);
        axes.push_back({sol, std::move(n), std::move(u)});
    }
    return axes;
}

struct Place {
    bool sol;
    double s, v, h, uzak;
    V3 tangent;
};
std::optional<Place> kasYer(const std::vector<Axis>& axes, V3 p, V3 N) {
    const Axis* best = nullptr;
    size_t i = 0;
    double t = 0, m = 1;
    for (const auto& c : axes) {
        for (size_t j = 0; j + 1 < c.n.size(); ++j) {
            const V3 a = c.n[j], d = c.n[j+1] - a, w = p - a;
            const double len2 = ic(d, d);
            const double q = kis(ic(w, d) / (len2 ? len2 : 1e-12), j ? 0 : -9, j + 2 < c.n.size() ? 1 : 9);
            const V3 r = w - q * d;
            const double l = ic(r, r);
            if (l < m) { m = l; best = &c; i = j; t = q; }
        }
    }
    if (!best) return std::nullopt;
    const V3 a = best->n[i], d = best->n[i+1] - a, T = birim(d);
    const V3 r = p - a - t * d;
    V3 u = birim(capraz(N, T));
    if (u[1] < 0) for (auto& x : u) x = -x;
    const double s = (best->u[i] + t * (best->u[i+1] - best->u[i])) / best->u.back();
    const double y = 1000 * ic(r, u) + KAS.asagi(s), h = KAS.yukseklik(kis(s, 0, 1)) / 2;
    return Place{best->sol, s, y / h, h, 1000 * std::sqrt(ic(r,r)), T};
}

// Stratified by density times area. Of three samples in each stratum, take
// the one farthest from already placed roots in neighbouring 1.2 mm cells.
template<class Density, class Count>
std::vector<BrowRoot> serp(const Kafa& kafa, const std::vector<double>& nor, Random& R,
                       Density density, Count count) {
    const auto axes = kasEksen(kafa);
    const auto& U = kafa.ucgen;
    const auto& P = kafa.konum;
    auto sample = [&U](const auto& data, int i, double b1, double b2) {
        V3 result{};
        for (int e = 0; e < 3; ++e)
            result[e] = (1 - b1 - b2) * data[3*U[3*i]+e] + b1 * data[3*U[3*i+1]+e] + b2 * data[3*U[3*i+2]+e];
        return result;
    };
    auto normal = [&](int i, double b1, double b2) {
        V3 n = sample(nor, i, b1, b2);
        const double length = browHypot(n);
        if (length) for (auto& x : n) x /= length;
        return n;
    };
    std::vector<int> triangles;
    std::vector<double> cdf{0};
    for (int i = 0; i < int(U.size()/3); ++i) {
        const int a = 3 * U[3*i];
        const double x = std::abs(double(P[a])), y = P[a+1];
        if (x < 0.006 || x > 0.075 || y < 0.012 || y > 0.06 || P[a+2] < 0.04) continue;
        const V3 p = sample(P, i, 1./3, 1./3);
        auto k = kasYer(axes, p, normal(i, 1./3, 1./3));
        if (!k || k->uzak > 13) continue;
        const double w = density(k->sol, k->s, k->v * k->h, p);
        if (w <= 0) continue;
        auto edge = [&](int b) {
            V3 e{};
            for (int j = 0; j < 3; ++j) e[j] = double(P[b+j]) - P[a+j];
            return e;
        };
        const V3 e = edge(3 * U[3*i+1]), f = edge(3 * U[3*i+2]);
        triangles.push_back(i);
        cdf.push_back(cdf.back() + w * 0.5e4 * browHypot(capraz(e, f)));
    }
    if (triangles.empty()) return {};
    const int n = count(cdf.back());
    std::vector<int> order(n);
    std::iota(order.begin(), order.end(), 0);
    for (int i = n - 1; i > 0; --i) std::swap(order[i], order[int(R() * (i + 1))]);
    std::vector<BrowRoot> roots;
    roots.reserve(n);
    std::unordered_map<int, std::vector<int>> grid;
    auto cell = [](V3 p) {
        return int(std::floor(p[0] / 0.0012)) * 4096 + int(std::floor(p[1] / 0.0012));
    };
    for (int q : order) {
        double best = -1;
        std::optional<BrowRoot> choice;
        for (int d = 0; d < 3; ++d) {
            const double t = ((q + R()) / n) * cdf.back();
            const auto index = std::upper_bound(cdf.begin(), cdf.end() - 1, t) - cdf.begin() - 1;
            const int i = triangles[index];
            double b1 = R();
            double b2 = R();
            if (b1 + b2 > 1) { b1 = 1 - b1; b2 = 1 - b2; }
            const V3 p = sample(P, i, b1, b2);
            double nearest = 1;
            const int c = cell(p);
            for (int x = -1; x <= 1; ++x) for (int y = -1; y <= 1; ++y) {
                const auto it = grid.find(c + x * 4096 + y);
                if (it == grid.end()) continue;
                for (int j : it->second) {
                    const V3 offset = roots[j].p - p;
                    nearest = std::min(nearest, ic(offset, offset));
                }
            }
            if (nearest > best) {
                const V3 N = normal(i, b1, b2);
                auto k = kasYer(axes, p, N);
                if (!k) continue;
                best = nearest;
                const double v = k->v * k->h;
                choice = BrowRoot{i, b1, b2, k->s, v, k->sol, p, N, density(k->sol, k->s, v, p)};
            }
        }
        if (choice) {
            grid[cell(choice->p)].push_back(int(roots.size()));
            roots.push_back(*choice);
        }
    }
    return roots;
}

struct BrowStrand {
    BrowRoot root;
    V3 y;
    double teta, kaldir, L, d, kn, ks;
    bool ak;
    double nd;
    Palette koyu;
};

std::vector<BrowStrand> kasTel(const Kafa& kafa, const std::vector<double>& nor, uint32_t seed) {
    // Each row is length multiplier, diameter in micrometres, two pigments.
    enum Kind { ana, gri, acik, tuy };
    constexpr double TUR58[4][4] = {
        {1.06, 85, 1.1, 0.9}, {0.98, 64, 0.5, 0.35},
        {1.12, 88, 0.165, 0.1}, {0.8, 40, 0.6, 0.4}
    };
    constexpr double ACIK58[2][2] = {{0.05, 0.1}, {0.1, 0.24}};
    constexpr double AK58[2][2] = {{0.03, 0.03}, {0.03, 0.06}};
    Random R = rast(seed);
    auto gs = [&]() {
        const double a = R();
        const double b = R();
        return a + b + R() - 1.5;
    };
    const auto roots = serp(kafa, nor, R, density58, [](double total) {
        return std::min(browCount, int(std::floor(total + 0.5)));
    });
    std::unordered_map<int, double> clump;
    std::vector<BrowStrand> strands;
    strands.reserve(roots.size());
    for (const auto& k : roots) {
        const V3 N = k.N;
        const int yan = k.sol ? 1 : -1, g = k.sol ? 1 : 0;
        const double dy = kis((k.s - 0.35) / 0.3, 0, 1), ku = kis((k.s - 0.45) / 0.3, 0, 1);
        const bool ak = R() < (AK58[g][0] + (AK58[g][1] - AK58[g][0]) * dy) * kis(3 * k.s, 0, 1);
        const double u = R(), pAcik = ACIK58[g][0] + (ACIK58[g][1] - ACIK58[g][0]) * dy;
        const double pAna = (1 - pAcik) * kis(1.6 * gurultu(k.p[0]*340, k.p[1]*340, k.p[2]*340, 46) - 0.2, 0.3, 0.8);
        const Kind tur = ak || u < pAcik ? acik : u < pAcik + pAna ? ana :
            u < pAcik + pAna + 0.55 * (1 - pAcik - pAna) ? gri : tuy;
        const auto& [cb, cd, p0, p1] = TUR58[tur];
        const bool uc = R() < (k.s > 0.25 ? 0.15 : 0.05);
        const double x = (k.s - AS) / HS - 0.5;
        const double length = ara([](int i) { return BOY[i % NS]; }, x, 0, 2);
        const double kisa = 1 - 0.42 * kis((0.42 - k.s) / 0.25, 0, 1) * kis((k.v - 0.5) / 5, 0, 1);
        const double L = length * (uc ? 1.14 : cb) * (k.v < -3 ? 0.82 : 1) * kisa * kis(1 + 0.36 * gs(), 0.5, 1.5);
        const int ob = int(std::floor(k.p[0] / 0.0022)) * 7919 + int(std::floor(k.p[1] / 0.0022));
        double kv = KAVIS * (uc ? -0.9 : 1.25) * (1 + 0.6 * gs());
        auto [it, inserted] = clump.try_emplace(ob, 0.0);
        if (inserted) it->second = (13 + 19 * ku) * gs();
        const double t = it->second, en = 1.15e3 / L;
        kv = kis(kv * (1.25 + ku * (0.3 + 0.02 * t)), -en, en);

        const double flow = ara([](int i) { return AKI[i]; }, x, k.v / 4 + 2, 5);
        const double correction = k.sol ? 0 : 14 * kis((0.5 - k.s)/0.15, 0, 1) * kis((k.v + 3)/4, 0, 1);
        const double spread = (tur == ana ? 8 : 12) * gs();
        const double stray = R() < 0.05 + 0.1 * ku ? 40 * gs() : 0;
        const double a = (flow - correction + t + (uc ? 9 : 0) + spread + stray) * RAD + 0.5 * kv * L * 1e-3;
        const double c = std::cos(a) * yan, w = std::sin(a);
        const double h = browHypot({0, N[0], N[2]});
        const V3 H = {N[2] / (h ? h : 1), 0, -N[0] / (h ? h : 1)};
        const V3 D = {-N[1] * N[0], 1 - N[1] * N[1], -N[1] * N[2]};
        const double q = browHypot(D);
        V3 y{};
        for (int e = 0; e < 3; ++e) y[e] = c * H[e] + (w * D[e]) / (q ? q : 1);
        const double teta = (tur == acik ? 12 : 9) + 4 * kis(1 - 4 * k.s, 0, 1) + 3 * gs();
        const double kaldir = kis(0.03 * (k.v + 5), 0, 0.35);
        const double d = (cd + (tur == ana ? 10 * ku : 0)) * kis(1 + 0.3 * gs(), 0.55, 1.5);
        const double kn = -26 - 26 * kis(k.s / 0.6, 0, 1) - 16 * R();
        strands.push_back({k, y, teta, kaldir, L, d, kn, -yan * kv, ak, k.n * 5.5e-4,
                           {p0, p1, 0, tur == acik ? 0.05 : 0.1}});
    }
    return strands;
}
} // namespace

std::vector<BrowRoot> gencKasKok(const Kafa& kafa, const std::vector<double>& nor, uint32_t seed) {
    Random R = rast(seed);
    const auto density = [](bool sol, double s, double v, V3) {
        return std::max({kasSik(0, sol, s, v), kasSik(1, sol, s, v), kasSik(3, sol, s, v)});
    };
    return serp(kafa, nor, R, density, [](double) { return 5579; });
}

void Batch::brow() {
    if (SAC_) return;
    const auto strands = kasTel(kafa, nor, kisi.tohum + 2525);
    if (strands.empty()) throw std::runtime_error("Missing eyebrow roots");
    // The original interleaves zero-width slots to preserve LOD and the
    // number of random draws consumed before the lash and ear passes.
    auto emptySlot = [&](bool keep) {
        const auto& k = strands.front();
        const auto& r = k.root;
        tel(r.i, r.b1, r.b2, r.N, k.y, 9, 0, 0.03, 0, 0, 0, 0, TUR.kas,
            keep ? 8 : 0, 0, Palette{1, 0, 0, 0});
    };
    const int count = int(strands.size());
    int dn = 0;
    for (int j = 0; j < count; ++j) {
        for (; dn < ((j + 1) * (browCount - count)) / count; ++dn) emptySlot(true);
        const auto& k = strands[j];
        const auto& r = k.root;
        tel(r.i, r.b1, r.b2, r.N, k.y, k.teta, k.kaldir, k.L, k.d, k.kn, k.ks, k.ak, TUR.kas, 8, k.nd, k.koyu);
    }
    for (int n = count + dn; n < browSlots; ++n) emptySlot(n < browCount);
    zarKur(5012345, 0);
}
} // namespace nobody::hair
