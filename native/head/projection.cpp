// Native translation of src/kafes/izdus.ts. Coordinates and SDF distances are in mm.
#include "head.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <string_view>
#include <unordered_map>
#include <vector>

namespace nobody::head {
namespace {

bool disDeri(std::string_view p) {
    return p == "g" || p == "t" || p.starts_with("burun") || p.starts_with("kulak")
        || (p.starts_with("goz/") && p.size() > 4 && std::string_view("BFPCHS").find(p[4]) != std::string_view::npos)
        || (p.starts_with("agiz/") && p.size() > 5 && std::string_view("CMVD").find(p[5]) != std::string_view::npos)
        || p.starts_with("delik/d1");
}

// Exclude lid shelves and the inner lip when building surface normals.
U32 disYuz(const U32& q, const F32& w) {
    U32 out;
    out.reserve(q.size());
    for (size_t i = 0; i < q.size(); i += 4) {
        if (w[q[i]] && w[q[i+1]] && w[q[i+2]] && w[q[i+3]])
            out.insert(out.end(), q.begin()+i, q.begin()+i+4);
    }
    return out;
}

// Spread the displacement to the inside of the mouth, nostrils and eyelids.
// Read the old ring values throughout a sweep, then apply the entire update.
void yay(F64& D, const Ag4& c, const F32& w, int iterations) {
    const auto& q = c.q;
    U32 faces, inner;
    std::vector<int> index(c.n, -1);
    for (uint32_t i = 0; i < q.size(); i += 4) {
        if (w[q[i]] >= 1 && w[q[i+1]] >= 1 && w[q[i+2]] >= 1 && w[q[i+3]] >= 1) continue;
        faces.push_back(i);
        for (int j = 0; j < 4; ++j) {
            const auto v = q[i+j];
            if (w[v] < 1 && index[v] < 0) {
                index[v] = static_cast<int>(inner.size());
                inner.push_back(v);
            }
        }
    }
    const size_t m = inner.size();
    F64 E(3*m), D0(3*m);
    U16 k(m);
    for (auto i : faces) {
        for (int j = 0; j < 4; ++j) {
            const int y = index[q[i+j]];
            if (y >= 0) k[y] += 2;
        }
    }
    for (size_t i = 0; i < m; ++i)
        for (int a = 0; a < 3; ++a) D0[3*i+a] = w[inner[i]] * D[3*inner[i]+a];

    for (int t = 0; t < iterations; ++t) {
        std::fill(E.begin(), E.end(), 0.0);
        for (auto i : faces) {
            for (int j = 0; j < 4; ++j) {
                const int y = index[q[i+j]];
                if (y < 0) continue;
                const auto a = 3*q[i+((j+1)&3)], b = 3*q[i+((j+3)&3)];
                for (int l = 0; l < 3; ++l) E[3*y+l] += D[a+l] + D[b+l];
            }
        }
        for (size_t i = 0; i < m; ++i) {
            const auto v = inner[i];
            const double s = (1.0 - w[v]) * 0.97 / k[i];
            for (int a = 0; a < 3; ++a) D[3*v+a] = D0[3*i+a] + s * E[3*i+a];
        }
    }
}

struct Gradient {
    double x, y, z;
    double sample(double X, double Y, double Z) {
        constexpr double h = 0.03;
        const double u = alan(std::abs(X), Y, Z);
        x = (alan(std::abs(X+h), Y, Z) - u) / h;
        y = (alan(std::abs(X), Y+h, Z) - u) / h;
        z = (alan(std::abs(X), Y, Z+h) - u) / h;
        return u;
    }
    double squared() const { return x*x + y*y + z*z; }
    double step(double u, double limit) const {
        const double norm = squared();
        return std::clamp(u, -limit, limit) / (norm ? norm : 1.0);
    }
};

// Reopen folds by moving vertices to their neighbours' average and reprojecting.
// Preserve Map insertion order: a mirrored pair can occur twice in the same pass.
void ac(F64& x, const U32& q, size_t n, const F64& M, const Es& es, const U8& sus) {
    U8 active(n, 1), bad(n);
    if (!sus.empty())
        for (size_t v = 0; v < n; ++v) active[v] = 1 - sus[v];
    Gradient g;
    constexpr int iterations = 8;
    for (int t = 0; t <= iterations; ++t) {
        std::fill(bad.begin(), bad.end(), uint8_t{0});
        bool any = false;
        for (size_t i = 0; i < q.size(); i += 4) {
            if (!(active[q[i]] | active[q[i+1]] | active[q[i+2]] | active[q[i+3]])) continue;
            const auto a = 3*q[i], b = 3*q[i+1], d = 3*q[i+2], e = 3*q[i+3];
            if (x[a] + x[b] + x[d] + x[e] < 0) continue;
            const double u0 = x[d]-x[a], u1 = x[d+1]-x[a+1], u2 = x[d+2]-x[a+2];
            const double v0 = x[e]-x[b], v1 = x[e+1]-x[b+1], v2 = x[e+2]-x[b+2];
            const double X = u1*v2-u2*v1, Y = u2*v0-u0*v2, Z = u0*v1-u1*v0;
            const auto sum = [=](const F64& values, int j) {
                return values[a+j]+values[b+j]+values[d+j]+values[e+j];
            };
            const double m0 = sum(M, 0), m1 = sum(M, 1), m2 = sum(M, 2);
            const double k = X*m0 + Y*m1 + Z*m2;
            const double norm = X*X + Y*Y + Z*Z;
            if (k > 0 && k*k > 0.3 * norm * (m0*m0 + m1*m1 + m2*m2)) continue;
            g.sample(sum(x, 0)/4, sum(x, 1)/4, sum(x, 2)/4);
            const double dot = X*g.x + Y*g.y + Z*g.z;
            if (dot > 0.1 * std::sqrt(norm * g.squared())) continue;
            any = true;
            for (int j = 0; j < 4; ++j) bad[q[i+j]] = 1;
        }
        if (!any || t == iterations) break;
        U32 order;
        std::unordered_map<uint32_t, std::array<double, 4>> sums;
        for (size_t i = 0; i < q.size(); i += 4) {
            for (int j = 0; j < 4; ++j) {
                const auto v = q[i+j];
                if (!bad[v]) continue;
                auto& s = sums[v];
                if (s[3] == 0) order.push_back(v);
                for (auto u : {q[i+((j+1)&3)], q[i+((j+3)&3)]}) {
                    for (int a = 0; a < 3; ++a) s[a] += x[3*u+a];
                    ++s[3];
                }
            }
        }
        for (auto v : order) {
            const auto& s = sums.at(v);
            const auto e = es.v[v];
            double X = s[0]/s[3], Y = s[1]/s[3], Z = s[2]/s[3];
            if (e == v) X = 0;
            for (int i = 0; i < 6; ++i) {
                const double u = g.sample(X, Y, Z);
                const double k = g.step(u, 0.8);
                X -= k*g.x;
                Y -= k*g.y;
                Z -= k*g.z;
                if (e == v) X = 0;
                if (std::abs(u) < 4e-3) break;
            }
            x[3*v] = X;
            x[3*v+1] = Y;
            x[3*v+2] = Z;
            if (e != v) {
                x[3*e] = -X;
                x[3*e+1] = Y;
                x[3*e+2] = Z;
            }
        }
        active.swap(bad);
    }
}

} // namespace

ParcaAdlari parcaAdlari(const Kafes& k) {
    ParcaAdlari out;
    std::unordered_map<std::string_view, uint16_t> ids;
    out.yuz.reserve(k.parca.size());
    for (const auto& name : k.parca) {
        const auto [it, added] = ids.emplace(name, static_cast<uint16_t>(ids.size()));
        if (added) out.adlar.push_back(name);
        out.yuz.push_back(it->second);
    }
    return out;
}

// Give outer rings priority over the grid and inner rings at shared vertices.
U16 parcalar(const Kafes& k, const U32& q, int duzey, int n) {
    const auto parts = parcaAdlari(k);
    std::vector<int8_t> rank;
    for (const auto& p : parts.adlar)
        rank.push_back(p == "g" || p == "t" ? 1 : disDeri(p) ? 2 : 0);
    U16 P(n);
    std::vector<int8_t> best(n, -1);
    for (size_t i = 0; i < q.size(); ++i) {
        const auto f = parts.yuz[i >> (2 + 2*duzey)];
        const auto v = q[i];
        if (rank[f] > best[v]) {
            best[v] = rank[f];
            P[v] = f;
        }
    }
    return P;
}

U8 yarikKur(const Kafes& k) {
    U8 out;
    out.reserve(k.adlar.size());
    for (const auto& name : k.adlar) out.push_back(name.starts_with("agiz/C/"));
    return out;
}

U8 yarikBol(const U8& y, const Bolum& b) {
    U8 out(b.n);
    std::copy(y.begin(), y.end(), out.begin());
    for (size_t i = 0; i < b.a.size(); ++i) out[b.n0+i] = y[b.a[i]] & y[b.b[i]];
    return out;
}

F32 paylar(const Kafes& k, const U16& P, const F64& x, const U8& yarik) {
    const auto parts = parcaAdlari(k);
    U8 t;
    for (const auto& p : parts.adlar) t.push_back(disDeri(p) ? 1 : p == "goz/I1" ? 2 : 0);
    F32 out(P.size());
    for (size_t v = 0; v < P.size(); ++v) {
        const auto level = t[P[v]];
        if (!yarik[v]) out[v] = static_cast<float>(level < 2 ? level : yum(23, 21.4, std::abs(x[3*v])));
    }
    return out;
}

Es esKafes(const Kafes& k) {
    Es es;
    es.v.reserve(k.adlar.size());
    for (const auto& name : k.adlar) {
        if (name.ends_with("/L") || name.ends_with("/R")) {
            auto twin = name;
            twin.back() = name.back() == 'L' ? 'R' : 'L';
            es.v.push_back(k.ad.at(twin));
        } else {
            es.v.push_back(static_cast<uint32_t>(es.v.size()));
        }
    }
    const auto h = static_cast<uint32_t>(k.parca.size()/2);
    es.f.resize(2*h);
    for (uint32_t i = 0; i < 2*h; ++i) es.f[i] = i < h ? i+h : i-h;
    return es;
}

Es esBol(const Es& e, const Bolum& b) {
    const auto F = static_cast<uint32_t>(e.f.size());
    const auto o = b.n - F;
    Es out{U32(b.n), U32(4*F)};
    std::copy(e.v.begin(), e.v.end(), out.v.begin());
    for (size_t i = 0; i < b.a.size(); ++i)
        out.v[b.n0+i] = b.kenar(e.v[b.a[i]], e.v[b.b[i]]);
    for (uint32_t i = 0; i < F; ++i) {
        out.v[o+i] = o + e.f[i];
        for (uint32_t j = 0; j < 4; ++j) out.f[4*i+j] = 4*e.f[i] + ((4-j)&3);
    }
    return out;
}

U8 susBul(const F32& kay, const U32& q, const U32& qi, int n, double esik) {
    U8 out(n, 1);
    for (size_t i = 0; i < q.size(); i += 4) {
        if (kay[q[i]] > esik || kay[q[i+1]] > esik || kay[q[i+2]] > esik || kay[q[i+3]] > esik)
            for (size_t e = 4*i; e < 4*i+16; ++e) out[qi[e]] = 0;
    }
    return out;
}

F32 izdus(F64& x, const Ag4& c, const F32& w, const Es& es, const U8& sus) {
    const auto n = static_cast<uint32_t>(c.n);
    for (uint32_t v = 0; v < n; ++v) if (es.v[v] == v) x[3*v] = 0;
    const auto q = disYuz(c.q, w);
    const auto N = normaller(n, q, x);
    F64 M(3*n), D(3*n);
    constexpr double F0 = 4e-3;
    for (size_t i = 0; i < q.size(); i += 4) {
        for (int a = 0; a < 3; ++a) {
            const double t = N[3*q[i]+a] + N[3*q[i+1]+a] + N[3*q[i+2]+a] + N[3*q[i+3]+a];
            for (int j = 0; j < 4; ++j) M[3*q[i+j]+a] += t;
        }
    }
    for (uint32_t v = 0; v < n; ++v) {
        const auto e = es.v[v];
        if (e < v || !w[v] || (!sus.empty() && sus[v])) continue;
        const double X = x[3*v], Y = x[3*v+1], Z = x[3*v+2];
        if (X < -1e-6) throw std::runtime_error("izdus: vertex on opposite side");
        double a = N[3*v] + 0.15*M[3*v];
        double b = N[3*v+1] + 0.15*M[3*v+1];
        double g = N[3*v+2] + 0.15*M[3*v+2];
        if (e == v) a = 0;
        const double length = std::sqrt(a*a+b*b+g*g);
        const double divisor = length ? length : 1.0;
        a /= divisor;
        b /= divisor;
        g /= divisor;

        // Newton search along the smoothed normal. Modes 1 and 2 pair an exact
        // evaluation with its local derivative approximation at most 0.08 mm away.
        double t = 0, en = 0, ev = 1e9;
        for (int i = 0; i < 6; ++i) {
            kipKur(1);
            const double v1 = alan(std::abs(X+t*a), Y+t*b, Z+t*g);
            const double m = std::abs(v1);
            if (m < ev) {
                ev = m;
                en = t;
            }
            if (m < F0) break;
            const double h = v1 > 0 ? -std::min(0.08, v1) : std::min(0.08, -v1);
            kipKur(2);
            const double s = (alan(std::abs(X+(t+h)*a), Y+(t+h)*b, Z+(t+h)*g) - v1) / h;
            if (s < 0.6 && X < 60) break;
            t = std::clamp(t - std::clamp(v1/std::max(0.35, s), -1.5, 1.5), -3.0, 3.0);
            if (m < 0.1 && s > 0.5) {
                en = t;
                ev = 0;
                break;
            }
        }
        kipKur(0);

        // In a narrow fold the normal can skim the surface. Try the gradient.
        if (ev > 0.03) {
            double p = X, r = Y, z = Z;
            Gradient grad;
            for (int i = 0; i < 6; ++i) {
                const double u = grad.sample(p, r, z);
                const double k = grad.step(u, 1.0);
                p -= k*grad.x;
                r -= k*grad.y;
                z -= k*grad.z;
                if (std::abs(u) < F0) break;
            }
            if (e == v) p = 0;
            const double d = std::sqrt((p-X)*(p-X) + (r-Y)*(r-Y) + (z-Z)*(z-Z));
            if (d < 3) {
                en = d ? d : 1e-9;
                a = (p-X)/en;
                b = (r-Y)/en;
                g = (z-Z)/en;
            }
        }
        en *= w[v];
        D[3*v] = en*a;
        D[3*v+1] = en*b;
        D[3*v+2] = en*g;
        if (e != v) {
            D[3*e] = -D[3*v];
            D[3*e+1] = D[3*v+1];
            D[3*e+2] = D[3*v+2];
        }
    }
    yay(D, c, w, n > 100000 ? 5 : 14);
    F32 kay(n);
    for (uint32_t v = 0, i = 0; v < n; ++v, i += 3) {
        const double a = D[i], b = D[i+1], g = D[i+2];
        x[i] += a;
        x[i+1] += b;
        x[i+2] += g;
        kay[v] = static_cast<float>(std::sqrt(a*a+b*b+g*g));
    }
    ac(x, q, n, M, es, sus);
    return kay;
}

} // namespace nobody::head
