// src/kafes/kafa.ts. The three subdivision levels use a single watertight
// control net and a second net cut at UV seams. Keep their indices separate
// until after projection and the measured displacements.
#include "head.hpp"
#include "hedef.hpp"
#include "dizi.hpp"
#include "tables.hpp"
#include <numbers>
#include <regex>

namespace nobody::head {
namespace {
constexpr int levels = 3;
constexpr double projectionThreshold = 0.03, eyeRadius = 11.6;
constexpr std::array<int,3> ages{8, 24, 90};
constexpr std::array<double,3> nostrilScale{0, 0.85, 0.7};
constexpr std::array<const char*,9> masks{
    "sac", "kas_L", "kas_R", "biyik", "cenesakal", "yanaksakal",
    "boyunsakal", "favori", "kulakkil"
};
using Names = std::vector<std::string>;
using EyesMM = std::array<V3,2>;
using AgeFields = std::array<F32,3>;

// Shape data in original (unseamed) vertex order and millimetres. The draw
// mesh Kafa::asil maps to a representative *draw* vertex. Here asil instead
// maps from draw order back to the unduplicated geometry, as in Temel.
struct Temel {
    Kafa sabit;
    Kafes k;
    std::vector<Bolum> d;
    U32 asil;
    Names adlar;
    U16 son;
    F64 Y58, B0, dk, Be, bk;
};

EyesMM yasGoz(double age) {
    auto centres = GOZLER;
    const auto delta = gozKay(agirlik(age));
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 3; ++j) centres[i][j] += delta[i][j];
    return centres;
}

double gozYuzey(double angle) {
    const double s = 4.8 * std::sin(angle);
    if (angle < std::numbers::pi / 2 && std::abs(s) < 7.8)
        return std::max(eyeRadius, 4.8 * std::cos(angle) + std::sqrt(60.84 - s*s));
    return eyeRadius;
}

// Preserve 0.3 mm of clearance above the corneal bulge. Fade the correction
// at the inner corner, where the duct drops below the globe.
void kapakAc(F64& Y, const F64& S, const U16& P, const Names& names, const EyesMM& centres) {
    U8 ic;
    for (const auto& name : names) {
        ic.push_back(name.starts_with("goz/I") ? 2 :
                    (name.starts_with("goz/B") || name.starts_with("goz/F")) ? 1 : 0);
    }
    for (size_t v = 0; v < P.size(); ++v) {
        const int kind = ic[P[v]];
        if (!kind) continue;
        const auto i = 3*v;
        const V3& m = centres[Y[i] > 0 ? 0 : 1];
        const double a = Y[i] - m[0], b = Y[i+1] - m[1], c = Y[i+2] - m[2];
        const double l = std::sqrt(a*a + b*b + c*c);
        const double r = gozYuzey(std::acos(c/l)) + 0.3;
        if (l >= r) continue;
        const double k = kind == 2 ? yum(22.8, 25, std::abs(S[i])) : 1;
        if (!k) continue;
        const double scale = 1 + k * (r/l - 1);
        Y[i] = m[0] + a * scale;
        Y[i+1] = m[1] + b * scale;
        Y[i+2] = m[2] + c * scale;
    }
}

F64 burunKay(const Bolum& b) {
    F64 x(3 * b.n0);
    auto read = okur(decode(tables::kafes_burun_tablo_BURUN));
    for (int i = read(), v = -1; i > 0; --i) {
        v += read() + 1;
        for (int a = 0; a < 3; ++a) x.at(3*v+a) = 0.03 * isaretli(read());
    }
    return b.tasi(x);
}

F64 delikKay(const F64& Y, const U16& P, const Names& names) {
    F64 out(Y.size());
    for (size_t v = 0; v < P.size(); ++v) {
        const auto& name = names[P[v]];
        if (!(name.starts_with("delik") || name.starts_with("burun") || name == "g")) continue;
        const double x = std::abs(Y[3*v]), y = Y[3*v+1], z = Y[3*v+2];
        if (x > 20 || y > -8 || y < -36 || z < 92) continue;
        const double a = (x - 8.6) / 3.9, b = (z - 113) / 5.2;
        out[3*v+1] = 1.5 * std::exp(-(a*a + b*b)/2) * (1 - yum(-21, -9, y));
    }
    return out;
}

void targetShape(Temel& t, const std::vector<F64>& positions, const U16& firstParts) {
    const auto& S = positions.back();
    const auto [coarse, detail] = hedefKay(t.k, t.d, positions, [&](int v) {
        const auto& p = t.adlar[firstParts[v]];
        return !(p.starts_with("goz") || p.starts_with("agiz") ||
                 p.starts_with("kulak") || p.starts_with("delik"));
    });
    t.Y58.resize(S.size());
    for (size_t i = 0; i < S.size(); ++i) t.Y58[i] = S[i] + coarse[i] + detail[i];
    // kafes/duzelt.ts contains an empty correction stream (D='', N=0).
    static_assert(tables::kafes_duzelt_D.empty(), "New intersection corrections require decoding");
    t.B0 = t.Y58;
    kapakAc(t.B0, S, t.son, t.adlar, GOZLER);
    t.dk = delikKay(t.Y58, t.son, t.adlar);
    t.Be.resize(S.size());
    for (size_t i = 0; i < S.size(); ++i) t.Be[i] = t.B0[i] + t.dk[i];
    t.bk = burunKay(t.d[2]);
}

// Level-one quads form the physics mesh. For the ray proxy, subdivide the
// delicate parts once more and insert their edge midpoints into neighbouring
// low-resolution quads. The centre fans keep these boundaries crack-free.
void proxies(Kafa& out, const Kafes& k, const std::vector<Bolum>& levels_,
             const F64& x1, const U32& kopya) {
    const auto& f1 = levels_[0];
    const auto& f2 = levels_[1];
    const size_t count = f1.q.size()/4;
    U8 fine(count), edge(f2.n);
    U32 physics, proxy;
    auto pairOfTriangles = [](U32& tri, const U32& q, size_t i) {
        tri.insert(tri.end(), {q[i], q[i+1], q[i+2], q[i], q[i+2], q[i+3]});
    };
    auto mid = [&](size_t f, int j) {
        return f2.kenar(f1.q[4*f+j], f1.q[4*f+(j+1)%4]);
    };
    for (size_t f = 0; f < count; ++f) {
        pairOfTriangles(physics, f1.q, 4*f);
        const auto& p = k.parca[f >> 2];
        const auto v = 3 * f1.q[4*f];
        fine[f] = p != "t" && !p.starts_with("agiz/b") && !p.starts_with("agiz/ic") &&
                  (p != "g" || (x1[v+2] > 10 && x1[v+1] > -100 && x1[v+1] < 60));
        if (fine[f]) for (int j = 0; j < 4; ++j) edge.at(mid(f,j)) = 1;
    }
    U32 ring;
    for (size_t f = 0; f < count; ++f) {
        if (fine[f]) {
            for (int s = 0; s < 4; ++s) pairOfTriangles(proxy, f2.q, 16*f+4*s);
            continue;
        }
        ring.clear();
        for (int j = 0; j < 4; ++j) {
            ring.push_back(f1.q[4*f+j]);
            const int e = mid(f,j);
            if (edge.at(e)) ring.push_back(e);
        }
        if (ring.size() == 4) pairOfTriangles(proxy, ring, 0);
        else {
            const auto centre = f2.q[16*f+2];
            for (size_t j = 0; j < ring.size(); ++j)
                proxy.insert(proxy.end(), {centre, ring[j], ring[(j+1)%ring.size()]});
        }
    }
    auto compact = [&](Coarse& mesh, U32& triangles) {
        I32 index(kopya.size(), -1);
        for (auto& v : triangles) {
            auto& i = index[v];
            if (i < 0) {
                i = static_cast<int>(mesh.kose.size());
                mesh.kose.push_back(kopya[v]);
            }
            v = i;
        }
        mesh.ucgen = std::move(triangles);
    };
    compact(out.fizik, physics);
    compact(out.vekil, proxy);
}

// Interpolate the upper/lower jaw attachment through mouth rings. Unlike
// skin attributes, this edge/face interpolation leaves old vertices fixed.
F32 altlar(const Kafes& k, const std::vector<Bolum>& d) {
    const std::regex mouth(R"(^agiz/(\w+)/(\d+)(?:/(\d+))?)");
    F32 a(k.n);
    for (int v = 0; v < k.n; ++v) {
        std::smatch m;
        if (!std::regex_search(k.adlar[v], m, mouth)) continue;
        const int id = std::stoi(m[2]);
        a[v] = m[1] == "ic" ? static_cast<float>((std::stoi(m[3])-12)/6.0) :
               id > 8 ? 1.0f : id == 8 ? 0.5f : 0.0f;
    }
    for (int i = 0; i < 2; ++i) {
        const auto& b = d[i];
        a.resize(b.n);
        for (size_t e = 0; e < b.a.size(); ++e)
            a[b.n0 + e] = static_cast<float>((double(a[b.a[e]]) + a[b.b[e]]) / 2);
        const size_t count = b.q.size()/16;
        for (size_t f = 0; f < count; ++f) {
            const auto* q = b.q.data() + 16*f;
            const double sum = double(a[q[0]]) + a[q[5]] + a[q[10]] + a[q[15]];
            a[b.n - count + f] = static_cast<float>(sum/4);
        }
    }
    return a;
}

void attributes(Temel& t, const F64& x2, const U16& P2, const U32& mirror2,
                const F64& S, const U32& mirror) {
    const auto alt = altlar(t.k, t.d);
    constexpr int stride = 2 + int(masks.size());
    F32 nit(stride * t.d[1].n);
    for (size_t v = 0; v < mirror2.size(); ++v) {
        const auto e = mirror2[v];
        if (e < v) continue;
        const V3 p{x2[3*v], x2[3*v+1], x2[3*v+2]};
        const auto& part = t.adlar[P2[v]];
        const auto m = maskeBul(part, p);
        auto* src = nit.data() + stride*v;
        src[0] = static_cast<float>(kalinlikBul(part, p) / 1000);
        src[1] = static_cast<float>(ceneBul(part, p, alt[v]));
        for (size_t i = 0; i < m.size(); ++i) src[i+2] = static_cast<float>(m[i]);
        if (v != e) {
            auto* dst = nit.data() + stride*e;
            std::copy_n(src, stride, dst);
            std::swap(dst[3], dst[4]); // swap left/right brow masks
        }
    }
    nit = t.d[2].tasi(nit, stride);
    auto column = [&](size_t offset) {
        F32 a(t.asil.size());
        for (size_t i = 0; i < a.size(); ++i) a[i] = nit[stride*t.asil[i]+offset];
        return a;
    };
    auto& out = t.sabit;
    out.kalinlik = column(0);
    out.cene = column(1);
    for (size_t i = 0; i < masks.size(); ++i) out.maske.emplace(masks[i], column(i+2));
    U8 region(mirror.size());
    for (size_t v = 0; v < mirror.size(); ++v) if (mirror[v] >= v) {
        const V3 p{S[3*v], S[3*v+1], S[3*v+2]};
        region[v] = region[mirror[v]] = bolgeBul(t.adlar[t.son[v]], p);
    }
    out.bolge.resize(t.asil.size());
    for (size_t i = 0; i < out.bolge.size(); ++i) out.bolge[i] = region[t.asil[i]];
}

U32 seamMesh(Temel& t) {
    const auto& c = t.d.back();
    Ag4 cut = kesikAg(t.k);
    F64 uv = tabloUv();
    if (uv.size() != 2 * size_t(cut.n)) throw std::runtime_error("stale head UV table");
    for (int i = 0; i < levels; ++i) {
        auto b = bolum(cut);
        uv = b.tasi(uv, 2);
        cut = std::move(static_cast<Ag4&>(b));
    }
    auto& out = t.sabit;
    out.uv.resize(uv.size());
    std::transform(uv.begin(), uv.end(), out.uv.begin(), [](double x) { return static_cast<float>(x); });
    t.asil.resize(cut.n);
    U32 kopya(c.n);
    if (cut.q.size() != c.q.size()) throw std::runtime_error("head UV topology mismatch");
    for (size_t i = 0; i < c.q.size(); ++i) t.asil[cut.q[i]] = c.q[i];
    for (int i = cut.n - 1; i >= 0; --i) kopya[t.asil[i]] = i;
    out.asil.resize(cut.n);
    for (int i = 0; i < cut.n; ++i) out.asil[i] = kopya[t.asil[i]];
    const auto diagonal = kosegen(static_cast<int>(c.q.size()/4));
    out.ucgen.reserve(6*diagonal.size());
    for (size_t f = 0; f < diagonal.size(); ++f) {
        const auto* q = cut.q.data() + 4*f;
        out.ucgen.insert(out.ucgen.end(), {q[0], q[1], diagonal[f] ? q[2] : q[3],
                                           diagonal[f] ? q[0] : q[1], q[2], q[3]});
    }
    return kopya;
}

Temel temelKur() {
    Temel t;
    t.k = kafesKur();
    t.adlar = parcaAdlari(t.k).adlar;
    alan(30, 0, 90);
    auto yarik = yarikKur(t.k);
    std::array<U16,levels> parts;
    std::array<Es,levels+1> es;
    es[0] = esKafes(t.k);
    F32 kay;
    std::vector<F64> positions;
    t.d.reserve(levels);
    positions.reserve(levels);
    const Ag4* previous = &t.k;
    for (int i = 0; i < levels; ++i) {
        auto& b = t.d.emplace_back(bolum(*previous));
        auto x = i ? b.tasi(positions.back()) : b.tasi(tabloKonum(t.k));
        es[i+1] = esBol(es[i], b);
        parts[i] = parcalar(t.k, b.q, i+1, b.n);
        yarik = yarikBol(yarik, b);
        const auto weight = paylar(t.k, parts[i], x, yarik);
        const auto sus = i ? susBul(kay, previous->q, b.q, b.n, projectionThreshold) : U8{};
        kay = izdus(x, b, weight, es[i+1], sus);
        positions.push_back(std::move(x));
        previous = &b;
    }
    t.son = std::move(parts.back());
    targetShape(t, positions, parts[0]);
    const auto kopya = seamMesh(t);
    const auto& S = positions.back();
    const auto& mirror = es.back().v;
    attributes(t, positions[1], parts[1], es[2].v, S, mirror);
    landmarks(t.sabit, t.k, t.d, kopya, S, t.son, t.adlar, mirror);
    proxies(t.sabit, t.k, t.d, positions[0], kopya);
    t.sabit.S = std::move(positions.back());
    return t;
}

const Temel& temel() {
    static const Temel data = temelKur();
    return data;
}

// Each age gets its own lid and fold corrections before interpolation. The
// 58-year-old nose offset bk is applied later, with the remaining weight.
AgeFields ageFields(const Temel& t) {
    auto fields = yasFark(t.k, t.d, t.sabit.S, t.Y58);
    const std::regex lips(R"(^agiz/[DVM]\d?$)");
    U8 dis, skin;
    for (const auto& name : t.adlar) {
        dis.push_back(name == "g" ? 1 : std::regex_match(name, lips) ? 2 : 0);
        skin.push_back(!name.starts_with("agiz") && !name.starts_with("delik") &&
                       name.find("goz/I") == std::string::npos);
    }
    for (size_t i = 0; i < ages.size(); ++i) {
        auto& field = fields[i];
        F64 y(t.Y58.size());
        for (size_t j = 0; j < y.size(); ++j) y[j] = t.Y58[j] + field[j];
        kapakAc(y, t.sabit.S, t.son, t.adlar, yasGoz(ages[i]));
        yasDuzle(ages[i], y, t.d.back().q, [&](int v) { return dis[t.son[v]]; },
                [&](int v) { return skin[t.son[v]] != 0; });
        for (size_t j = 0; j < y.size(); ++j)
            field[j] = static_cast<float>(y[j] - t.B0[j] + (nostrilScale[i]-1)*t.dk[j]);
    }
    return fields;
}

const AgeFields& farkE() {
    static const AgeFields fields = ageFields(temel());
    return fields;
}
} // namespace

F32 yasKonum(double yas) {
    const auto& t = temel();
    auto y = yas == 58 ? t.Be : yasKat(t.Be, farkE(), yas);
    const auto w = agirlik(yas);
    const double amount = 1 - (w[0] + w[1] + w[3]);
    if (amount) for (size_t j = 0; j < y.size(); ++j) y[j] += amount * t.bk[j];
    F32 result(3*t.asil.size());
    for (size_t i = 0; i < t.asil.size(); ++i)
        for (int a = 0; a < 3; ++a)
            result[3*i+a] = static_cast<float>(y[3*t.asil[i]+a] / 1000);
    return result;
}

std::array<V3,2> yasGozler(double yas) {
    auto result = yasGoz(yas);
    for (auto& eye : result) for (auto& v : eye) v /= 1000;
    return result;
}

F32 yasAlan() {
    const auto& t = temel();
    const auto& fields = farkE();
    const auto n = 3*t.asil.size();
    F32 out(3*n);
    for (size_t s = 0; s < fields.size(); ++s)
        for (size_t i = 0; i < t.asil.size(); ++i)
            for (int a = 0; a < 3; ++a) {
                const auto v = 3*t.asil[i]+a;
                const float mm = static_cast<float>(fields[s][v] - t.bk[v]);
                out[s*n+3*i+a] = static_cast<float>(mm / 1000.0);
            }
    return out;
}
} // namespace nobody::head

namespace nobody {
Kafa kafaKur(double age) {
    auto result = head::temel().sabit;
    result.konum = head::yasKonum(age);
    const auto centres = head::yasGozler(age);
    result.goz = {{"L", {centres[0], head::eyeRadius / 1000}},
                  {"R", {centres[1], head::eyeRadius / 1000}}};
    return result;
}
} // namespace nobody
