#include "head.hpp"

namespace nobody::head {
namespace {

// src/kafes/kafa.ts zincir: refine the same named cage edges as the head,
// then take the first drawing copy of each vertex along the chain.
U32 chain(U32 vertices, const std::vector<Bolum>& levels, const U32& kopya) {
    for (const auto& level : levels) {
        U32 refined;
        refined.reserve(2 * vertices.size() - 1);
        refined.push_back(vertices.front());
        for (size_t i = 1; i < vertices.size(); ++i) {
            const int middle = level.kenar(vertices[i - 1], vertices[i]);
            if (middle < 0) throw std::runtime_error("Missing cage edge in landmark chain");
            refined.push_back(middle);
            refined.push_back(vertices[i]);
        }
        vertices = std::move(refined);
    }
    for (auto& v : vertices) v = kopya.at(v);
    return vertices;
}

void rings(Kafa& out, const Kafes& k, const std::vector<Bolum>& levels, const U32& kopya) {
    auto& curves = out.egri;
    for (const std::string side : {"L", "R"}) {
        for (const std::string ring : {"F", "B"}) {
            const std::string suffix = (ring == "F" ? "on_" : "arka_") + side;
            auto lid = [&](int i) {
                return k.ad.at("goz/" + ring + "/" + std::to_string(i) + "/" + side);
            };
            U32 upper, lower;
            for (int i = 0; i <= 9; ++i) {
                upper.push_back(lid(i));
                lower.push_back(lid((18 - i) % 18));
            }
            curves["kapak_ust_" + suffix] = chain(std::move(upper), levels, kopya);
            curves["kapak_alt_" + suffix] = chain(std::move(lower), levels, kopya);
        }
        // CEVRE.goz[1..7] follows the inner corner and top of the eye block.
        U32 brow;
        for (const char* cell : {"3/6", "3/5", "4/5", "5/5", "6/5", "7/5", "8/5"})
            brow.push_back(k.ad.at(std::string("g/") + cell + "/" + side));
        curves["kas_" + side] = chain(std::move(brow), levels, kopya);
    }
    for (const std::string ring : {"V", "C"}) {
        const std::string suffix = ring == "V" ? "sinir" : "ic";
        const std::string prefix = "agiz/" + ring + "/";
        for (const bool lower : {false, true}) {
            U32 lip;
            for (int i = -8; i <= 8; ++i) {
                const int id = lower ? 16 - std::abs(i) : std::abs(i);
                lip.push_back(k.ad.at(prefix + std::to_string(id) + (i < 0 ? "/R" : i > 0 ? "/L" : "")));
            }
            curves[(lower ? "dudak_alt_" : "dudak_ust_") + suffix] = chain(std::move(lip), levels, kopya);
        }
    }
}

// src/kafes/yuzey.ts egri, with the open, unit-spaced knots of sac_siniri.
V3 hairline(double k) {
    constexpr V3 knots[] = {
        {0,97,78}, {22,100,75}, {46,86,66}, {57,62,60},
        {66,45,40}, {70,30,22}, {73,21.5,6}
    };
    int i = 0;
    while (i < 5 && k > i + 1) ++i;
    const double u = k - i, u3 = std::pow(u, 3.0);
    V3 p{};
    for (int a = 0; a < 3; ++a) {
        const double p1 = knots[i][a], p2 = knots[i + 1][a];
        const double m1 = i == 0 ? p2 - p1 : ((p1 - knots[i - 1][a]) + (p2 - p1)) / 2;
        const double m2 = i == 5 ? p2 - p1 : ((p2 - p1) + (knots[i + 2][a] - p2)) / 2;
        p[a] = (2*u3 - 3*u*u + 1) * p1 + (u3 - 2*u*u + u) * m1
             + (3*u*u - 2*u3) * p2 + (u3 - u*u) * m2;
    }
    return p;
}

// Nearest in 4 mm vertical slices, retaining the smaller index on ties.
class Yakin {
    const F64& S;
    std::array<U32,128> slices;
    static int slice(double y) {
        return std::clamp(static_cast<int>(std::floor((y + 260) / 4)), 0, 127);
    }
public:
    explicit Yakin(const F64& s) : S(s) {}
    void add(uint32_t v) { slices[slice(S[3*v + 1])].push_back(v); }
    uint32_t operator()(const V3& p, bool flat = false) const {
        const int m = slice(p[1]);
        double best = 1e9;
        uint32_t selected = UINT32_MAX;
        auto visit = [&](int i) {
            if (i < 0 || i >= 128) return;
            for (uint32_t v : slices[i]) {
                const double a = flat ? 0 : S[3*v] - std::abs(p[0]);
                const double b = S[3*v + 1] - p[1], c = S[3*v + 2] - p[2];
                const double q = a*a + b*b + c*c;
                if (q < best || (q == best && v < selected)) {
                    best = q;
                    selected = v;
                }
            }
        };
        visit(m);
        for (int r = 1; r < 128; ++r) {
            const int distance = 4 * (r - 1);
            if (distance * distance > best) break;
            visit(m - r);
            visit(m + r);
        }
        if (selected == UINT32_MAX) throw std::runtime_error("Empty landmark search");
        return selected;
    }
};

bool exterior(std::string_view name) {
    return !name.starts_with("agiz/b") && !name.starts_with("agiz/i") && !name.starts_with("agiz/g")
        && !name.starts_with("delik/d2") && !name.starts_with("delik/d3") && !name.starts_with("delik/ic")
        && name.find("goz/I") == std::string_view::npos;
}

} // namespace

void landmarks(Kafa& out, const Kafes& k, const std::vector<Bolum>& d, const U32& kopya,
               const F64& S, const U16& son, const std::vector<std::string>& adlar, const U32& esS) {
    rings(out, k, d, kopya);
    Yakin scalp(S), skin(S), ear(S), midline(S);
    uint32_t highest = UINT32_MAX, lowest = UINT32_MAX;
    for (uint32_t v = 0; v < son.size(); ++v) {
        const auto& part = adlar[son[v]];
        const bool visible = exterior(part);
        if (visible && esS[v] == v) midline.add(v);
        if (S[3*v] <= -1e-6) continue;
        if (part == "g" || part == "t") scalp.add(v);
        if (part == "g" || part.starts_with("kulak")) ear.add(v);
        if (visible) skin.add(v);
        if (S[3*v] > 0 && (part == "kulak/K2" || part == "kulak/K3" || part == "kulak/K4")) {
            if (highest == UINT32_MAX || S[3*v + 1] > S[3*highest + 1]) highest = v;
            if (lowest == UINT32_MAX || S[3*v + 1] < S[3*lowest + 1]) lowest = v;
        }
    }
    U32 z;
    for (int i = 0; i <= 60; ++i) {
        const auto v = scalp(hairline(i / 10.0));
        if (z.empty() || z.back() != v) z.push_back(v);
    }
    U32 curve;
    for (size_t i = z.size() - 1; i > 0; --i) curve.push_back(kopya[esS[z[i]]]);
    for (auto v : z) curve.push_back(kopya[v]);
    out.egri["sac_siniri"] = std::move(curve);

    auto& point = out.nokta;
    for (const auto& [name, p] : ORTA) {
        if (name == "hyoid_kemik") continue;
        const auto v = skin({0,p[1],p[2]});
        point[name] = kopya[midline({0,S[3*v + 1],S[3*v + 2]}, true)];
    }
    auto paired = [&](const std::string& name, uint32_t v) {
        point[name + "_L"] = kopya.at(v);
        point[name + "_R"] = kopya.at(esS.at(v));
    };
    for (const auto& [name, p] : YAN) {
        if (name.find("kure_merkez") != std::string::npos || name.find("kornea_tepe") != std::string::npos)
            continue;
        paired(name, name.starts_with("k_") ? ear(p) : skin(p));
    }
    // The named cage vertices take precedence over the nearest sample.
    auto fixed = [&](const std::string& name) { return kopya.at(k.ad.at(name)); };
    point["ls"] = fixed("agiz/V/0");
    point["li"] = fixed("agiz/V/16");
    point["sto"] = fixed("agiz/C/0");
    point["prn"] = fixed("burun/ic/0/1");
    point["sn"] = fixed("burun/N1/10");
    for (const std::string side : {"L", "R"}) {
        point["ch_" + side] = fixed("agiz/V/8/" + side);
        point["en_" + side] = fixed("goz/F/0/" + side);
        point["ex_" + side] = fixed("goz/F/9/" + side);
    }
    paired("k_sa", highest);
    paired("k_sba", lowest);
}
} // namespace nobody::head
