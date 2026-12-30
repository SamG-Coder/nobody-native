// Native reconstruction of kafes/{ag,bolme,kesik,tablo,kosegen}.ts.
#include "head.hpp"
#include "dizi.hpp"
#include "tables.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace nobody::head {
namespace {
constexpr int columns = 23, crown = 8, rows = 31;
using Point = std::pair<int, int>;
using Loop = std::vector<Point>;

// Walk clockwise from the inner midpoint. A half loop begins and ends on the
// facial midline, where left and right share the same vertex IDs.
Loop cevre(int c0, int c1, int r0, int r1, bool half) {
    Loop p;
    const int m = (r0 + r1) / 2;
    if (!half) for (int j = m; j > r0; --j) p.emplace_back(c0, j);
    for (int i = c0; i < c1; ++i) p.emplace_back(i, r0);
    for (int j = r0; j < r1; ++j) p.emplace_back(c1, j);
    for (int i = c1; i > c0; --i) p.emplace_back(i, r1);
    if (half) p.emplace_back(c0, r1);
    else for (int j = r1; j > m; --j) p.emplace_back(c0, j);
    return p;
}

bool inside(int i, int j, int c0, int c1, int r0, int r1) {
    return i >= c0 && i < c1 && j >= r0 && j < r1;
}

using std::string;
using std::to_string;
constexpr uint64_t edgeKey(uint32_t a, uint32_t b) {
    return uint64_t(std::min(a,b)) * 0x200000 + std::max(a,b);
}
} // namespace

Kafes kafesKur() {
    Kafes k;
    const auto eye = cevre(3, 8, 5, 9, false), mouth = cevre(0, 5, 12, 18, true),
               nose = cevre(0, 3, 8, 12, true), nostril = cevre(1, 3, 2, 4, false),
               ear = cevre(13, 15, 6, 12, false);
    const auto id = [&](const string& name) -> uint32_t {
        auto [it, added] = k.ad.try_emplace(name, uint32_t(k.adlar.size()));
        if (added) k.adlar.push_back(name);
        return it->second;
    };
    for (const int side : {1, -1}) {
        const string suffix = side > 0 ? "/L" : "/R";
        const auto quad = [&](const string& group, uint32_t a, uint32_t b,
                              uint32_t c, uint32_t d) {
            if (side < 0) std::swap(b, d);
            k.q.insert(k.q.end(), {a, b, c, d});
            k.parca.push_back(group);
        };
        const auto g = [&](int i, int j) {
            return id("g/" + to_string(i) + "/" + to_string(j)
                      + (i == 0 || i == columns ? "" : suffix));
        };
        const auto grid = [&](const string& group, auto at, int c0, int c1,
                              int r0, int r1, auto skip) {
            for (int j = r0; j < r1; ++j) for (int i = c0; i < c1; ++i) {
                if (skip(i, j)) continue;
                // Evaluation order is part of the table format. Do not pass
                // calls to at() as unsequenced function arguments.
                uint32_t a = at(i, j), b = at(i, j+1);
                uint32_t c = at(i+1, j+1), d = at(i+1, j);
                quad(group, a, b, c, d);
            }
        };
        const auto all = [](int, int) { return false; };
        grid("g", g, 0, columns, 0, rows, [](int i, int j) {
            return inside(i,j,3,8,5,9) || inside(i,j,0,5,12,18)
                || inside(i,j,0,3,8,12) || inside(i,j,13,15,6,12);
        });
        constexpr int top = columns - 2 * crown;
        grid("t", [&](int i, int j) {
            int t = top - j;
            if (t == 0) return g(i, 0);
            if (t == top) return g(columns - i, 0);
            if (i == crown) return g(crown + t, 0);
            return id("t/" + to_string(i) + "/" + to_string(t) + (i ? suffix : ""));
        }, 0, crown, 0, top, all);

        const auto rings = [&](const string& group, const Loop& loop,
                               const std::vector<string>& layers, auto at, bool half) {
            const int m = int(loop.size());
            std::vector<std::vector<uint32_t>> points(layers.size() + 1);
            for (auto [i,j] : loop) points.back().push_back(at(i,j));
            for (size_t h = 0; h < layers.size(); ++h) {
                const string base = group + "/" + layers[h] + "/";
                for (int j = 0; j < m; ++j) {
                    bool center = half && (j == 0 || j == m-1);
                    points[h].push_back(id(base + to_string(j) + (center ? "" : suffix)));
                }
            }
            for (size_t h = layers.size(); h > 0; --h) {
                const auto& outer = points[h];
                const auto& inner = points[h-1];
                for (int j = 0; j < m - int(half); ++j) {
                    const int l = (j+1) % m;
                    quad(group + "/" + layers[h-1], outer[j], inner[j], inner[l], outer[l]);
                }
            }
            return points.front();
        };
        const auto cap = [&](const string& group, const Loop& loop,
                             const std::vector<uint32_t>& inner, int c0, int c1,
                             int r0, int r1, bool half) {
            std::unordered_map<int, uint32_t> boundary;
            for (size_t j = 0; j < loop.size(); ++j)
                boundary[loop[j].first*100 + loop[j].second] = inner[j];
            grid(group + "/ic", [&](int i, int j) {
                auto it = boundary.find(i*100 + j);
                if (it != boundary.end()) return it->second;
                return id(group + "/ic/" + to_string(i) + "/" + to_string(j)
                          + (half && i == c0 ? "" : suffix));
            }, c0, c1, r0, r1, all);
        };
        rings("goz", eye, {"I2","I1","B","F","P","C","H","S"}, g, false);
        auto lips = rings("agiz", mouth, {"b2","b1","g4","g3","g2","g1","i3","i2",
                                           "i1","C","M","V","D1","D2","D3"}, g, true);
        cap("agiz", mouth, lips, 0, 5, 12, 18, true);
        auto base = rings("burun", nose, {"N0","N1"}, g, true);
        std::unordered_map<int, uint32_t> border;
        for (size_t j = 0; j < nose.size(); ++j)
            border[nose[j].first * 100 + nose[j].second - 8] = base[j];
        const auto bat = [&](int i, int j) {
            auto it = border.find(i*100 + j);
            if (it != border.end()) return it->second;
            return id("burun/ic/" + to_string(i) + "/" + to_string(j) + (i ? suffix : ""));
        };
        grid("burun/ic", bat, 0, 3, 0, 4, [](int i, int j) { return inside(i,j,1,3,2,4); });
        auto opening = rings("delik", nostril, {"d3","d2","d1"}, bat, false);
        cap("delik", nostril, opening, 1, 3, 2, 4, false);
        auto helix = rings("kulak", ear, {"K7","K6","K5","K4","K3","K2","K1"}, g, false);
        cap("kulak", ear, helix, 13, 15, 6, 12, false);
    }
    for (const string& side : {string("/L"), string("/R")}) {
        const auto crease = [&](const string& prefix, int start, int stop, int modulus,
                                double sharpness) {
            uint32_t prev = 0;
            for (int j = start; j <= stop; ++j) {
                string name = prefix + to_string(j % modulus);
                uint32_t v = k.ad.at(k.ad.contains(name) ? name : name + side);
                if (j > start) k.sert[edgeKey(prev,v)] = sharpness;
                prev = v;
            }
        };
        crease("goz/F/", 0, 18, 18, 1);
        crease("goz/B/", 0, 18, 18, 1);
        crease("goz/C/", 1, 9, 18, 0.9);
        crease("agiz/V/", 0, 16, 99, 0.35);
        uint32_t prev = 0;
        for (int j = 4; j <= 7; ++j) {
            auto [x,y] = nose[j];
            uint32_t v = k.ad.at("g/" + to_string(x) + "/" + to_string(y) + (x ? side : ""));
            if (j > 4) k.sert[edgeKey(prev,v)] = 0.6;
            prev = v;
        }
        crease("delik/d1/", 0, 8, 8, 0.4);
    }
    k.n = int(k.adlar.size());
    return k;
}

// Topology and weights are shared by all the attributes transported through
// the same Catmull-Clark level. Edge indices follow first occurrence in q.
struct Stencil {
    U32 q, f0;
    std::vector<int> f1, buckets;
    std::vector<uint16_t> valence, sharpCount;
    F32 edgeWeight, vertexWeight;

    uint32_t bucket(uint32_t i, uint32_t j, const U32& a, const U32& b) const {
        uint32_t mask = uint32_t(buckets.size()-1);
        uint32_t h = (i * 0x9e3779b1U) ^ (j * 0x85ebca6bU);
        h = (h ^ (h >> 15)) & mask;
        for (;;) {
            int e = buckets[h];
            if (e < 0 || (a[e] == i && b[e] == j)) return h;
            h = (h + 1) & mask;
        }
    }
};

int Bolum::kenar(int i, int j) const {
    if (i > j) std::swap(i, j);
    int e = stencil->buckets[stencil->bucket(i, j, a, b)];
    return e < 0 ? -1 : n0 + e;
}

Bolum bolum(const Ag4& c) {
    Bolum out;
    auto s = std::make_shared<Stencil>();
    out.n0 = c.n;
    s->q = c.q;
    auto& q = s->q;
    const uint32_t n = c.n, len = uint32_t(q.size()), faces = len / 4;
    s->buckets.assign(std::bit_ceil(2U * len), -1);
    U32 edges(len);
    for (uint32_t i = 0; i < len; ++i) {
        uint32_t a = q[i], b = q[(i & 3) == 3 ? i-3 : i+1];
        if (a > b) std::swap(a, b);
        int& e = s->buckets[s->bucket(a,b,out.a,out.b)];
        if (e < 0) {
            e = int(out.a.size());
            out.a.push_back(a);
            out.b.push_back(b);
            s->f0.push_back(i >> 2);
            s->f1.push_back(-1);
        } else s->f1[e] = int(i >> 2);
        edges[i] = n + e;
    }
    const uint32_t m = uint32_t(out.a.size()), offset = n + m;
    out.n = int(offset + faces);
    out.q.reserve(4 * len);
    for (uint32_t f = 0; f < faces; ++f) {
        const uint32_t i = 4*f, z = offset + f;
        const uint32_t e0 = edges[i], e1 = edges[i+1], e2 = edges[i+2], e3 = edges[i+3];
        out.q.insert(out.q.end(), {q[i],e0,z,e3, e0,q[i+1],e1,z,
                                    z,e1,q[i+2],e2, e3,z,e2,q[i+3]});
    }
    s->valence.resize(n);
    s->sharpCount.resize(n);
    s->edgeWeight.resize(m);
    s->vertexWeight.resize(n);
    F32 sum(n);
    for (uint32_t e = 0; e < m; ++e) {
        const uint32_t a = out.a[e], b = out.b[e];
        float sharp = 0;
        if (s->f1[e] < 0) sharp = 9;
        else if (auto it = c.sert.find(edgeKey(a,b)); it != c.sert.end()) {
            sharp = float(it->second);
            if (sharp > 1) {
                out.sert[edgeKey(a,n+e)] = double(sharp)-1;
                out.sert[edgeKey(b,n+e)] = double(sharp)-1;
            }
        }
        ++s->valence[a];
        ++s->valence[b];
        if (sharp) {
            sum[a] += sharp;
            sum[b] += sharp;
            ++s->sharpCount[a];
            ++s->sharpCount[b];
        }
        s->edgeWeight[e] = std::min(1.f, sharp);
    }
    for (uint32_t i = 0; i < n; ++i) {
        const int r = s->sharpCount[i];
        if (r >= 2) s->vertexWeight[i] = float(std::min(1., double(sum[i]) / r));
    }
    out.stencil = std::move(s);
    return out;
}

namespace {
// TypeScript arithmetic is binary64 even for values read from Float32Array.
// Round only when storing the destination channel or a typed intermediate.
template<class T>
std::vector<T> refine(const Bolum& level, const std::vector<T>& x, int d) {
    const auto& s = *level.stencil;
    const auto& q = s.q;
    const int faces = int(q.size()/4), n = level.n0, m = int(level.a.size());
    if (d <= 0 || x.size() < size_t(d)*n)
        throw std::invalid_argument("Invalid control mesh attribute size");
    std::vector<T> y(d * level.n);
    F64 edges(d*n), diagonal(d*n), sharp(d*n), sums(d*faces);
    for (int f = 0; f < faces; ++f) {
        const int i = 4*f, a = d*q[i], b = d*q[i+1], u = d*q[i+2], v = d*q[i+3];
        const int z = d*f, w = d*(n+m+f);
        for (int j = 0; j < d; ++j) {
            const double xa = x[a+j], xb = x[b+j], xu = x[u+j], xv = x[v+j];
            const double t = xa + xb + xu + xv;
            sums[z+j] = t;
            y[w+j] = T(0.25*t);
            diagonal[a+j] += xu;
            diagonal[b+j] += xv;
            diagonal[u+j] += xa;
            diagonal[v+j] += xb;
        }
    }
    for (int e = 0; e < m; ++e) {
        const int a = d*level.a[e], b = d*level.b[e], z = d*(n+e);
        const int g0 = d*s.f0[e], g1 = d*s.f1[e];
        const double t = s.edgeWeight[e], p = 0.375 + 0.125*t, w = (1-t)/16;
        for (int j = 0; j < d; ++j) {
            const double xa = x[a+j], xb = x[b+j];
            edges[a+j] += xb;
            edges[b+j] += xa;
            if (t) {
                sharp[a+j] += xb;
                sharp[b+j] += xa;
            }
            y[z+j] = T(p*(xa+xb) + (t < 1 ? w*(sums[g0+j] + sums[g1+j] - 2*(xa+xb)) : 0));
        }
    }
    for (int v = 0; v < n; ++v) {
        const double k = s.valence[v], t = s.vertexWeight[v];
        const double c0 = 1 - 7/(4*k), c1 = 1.5/(k*k), c2 = 0.25/(k*k);
        for (int j = d*v; j < d*(v+1); ++j) {
            const double X = x[j];
            double r = t < 1 ? (1-t)*(X*c0 + c1*edges[j] + c2*diagonal[j]) : 0;
            if (t > 0) r += t*(s.sharpCount[v] == 2 ? 0.75*X + 0.125*sharp[j] : X);
            y[j] = T(r);
        }
    }
    return y;
}
} // namespace

F64 Bolum::tasi(const F64& x, int d) const { return refine(*this, x, d); }
F32 Bolum::tasi(const F32& x, int d) const { return refine(*this, x, d); }

F64 normaller(int n, const U32& q, const F64& x) {
    F64 normals(3*n);
    for (size_t i = 0; i < q.size(); i += 4) {
        const auto a = 3*q[i], b = 3*q[i+1], c = 3*q[i+2], d = 3*q[i+3];
        const double ux = x[c]-x[a], uy = x[c+1]-x[a+1], uz = x[c+2]-x[a+2];
        const double vx = x[d]-x[b], vy = x[d+1]-x[b+1], vz = x[d+2]-x[b+2];
        const double nx = uy*vz - uz*vy, ny = uz*vx - ux*vz, nz = ux*vy - uy*vx;
        for (const auto v : {a,b,c,d}) {
            normals[v] += nx;
            normals[v+1] += ny;
            normals[v+2] += nz;
        }
    }
    for (int i = 0; i < 3*n; i += 3) {
        const double a = normals[i], b = normals[i+1], c = normals[i+2];
        double l = std::sqrt(a*a + b*b + c*c);
        if (!l) l = 1;
        normals[i] /= l;
        normals[i+1] /= l;
        normals[i+2] /= l;
    }
    return normals;
}

F64 normaller(int n, const U32& q, const F32& x) {
    return normaller(n, q, F64(x.begin(),x.end()));
}

Ag4 kesikAg(const Kafes& k) {
    // Split the central back seam up to t/0/3 and give the inner mouth
    // its own island. The UV lookup table is indexed in this two-pass order.
    U8 seam(k.n);
    for (int j = rows; j >= 0; --j) seam[k.ad.at("g/23/" + to_string(j))] = 1;
    for (int j = 6; j > 3; --j) seam[k.ad.at("t/0/" + to_string(j))] = 1;
    constexpr std::array<std::string_view,8> bag = {
        "agiz/ic","agiz/b2","agiz/b1","agiz/g4","agiz/g3","agiz/g2","agiz/g1","agiz/i3"
    };
    Ag4 out;
    out.q.resize(k.q.size());
    I32 indices(4*k.n, -1);
    for (int pass = 0; pass < 2; ++pass) {
        for (size_t f = 0; f < k.parca.size(); ++f) {
            const bool mouth = std::find(bag.begin(), bag.end(), k.parca[f]) != bag.end();
            const bool right = f >= k.parca.size()/2;
            for (size_t j = 4*f; j < 4*f+4; ++j) {
                const auto v = k.q[j];
                const int island = mouth ? 2 : (seam[v] && right ? 1 : 0);
                if (pass == 0 && island) continue;
                auto& i = indices[v*4 + island];
                if (i < 0) i = out.n++;
                out.q[j] = i;
            }
        }
    }
    return out;
}

namespace {
uint16_t u16(const U8& bytes, size_t index) {
    return uint16_t(bytes.at(index * 2) | (bytes.at(index * 2 + 1) << 8));
}
} // namespace

F64 tabloKonum(const Kafes& k) {
    const auto bytes = decode(tables::kafes_tablo_K);
    F64 x(3*k.n);
    size_t offset = 0;
    for (int i = 0; i < k.n; ++i) {
        const auto& name = k.adlar[i];
        if (name.ends_with("/R")) continue;
        for (int j = 0; j < 3; ++j) {
            x[3*i+j] = std::bit_cast<int16_t>(u16(bytes,offset++)) / 100.;
        }
        if (name.ends_with("/L")) {
            const auto mirror = k.ad.at(name.substr(0, name.size()-1) + "R");
            x[3*mirror] = -x[3*i];
            x[3*mirror+1] = x[3*i+1];
            x[3*mirror+2] = x[3*i+2];
        }
    }
    if (offset*2 != bytes.size()) throw std::runtime_error("Head cage position table size mismatch");
    return x;
}

F64 tabloUv() {
    const auto bytes = decode(tables::kafes_tablo_U);
    F64 uv(bytes.size()/2);
    for (size_t i = 0; i < uv.size(); ++i) uv[i] = u16(bytes,i) / 65535.;
    return uv;
}

U8 kosegen(int faces) {
    U8 y(faces);
    auto read = okur(decode(tables::kafes_kosegen_D));
    int v = 0;
    for (int i = read(); i < faces;) {
        v ^= 1;
        const int n = read()+1;
        if (v) std::fill(y.begin()+i, y.begin()+std::min(i+n, faces), uint8_t{1});
        i += n;
    }
    return y;
}
} // namespace nobody::head
