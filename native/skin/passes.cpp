// Native full-resolution deriKart. Preserve the packed tables and shader
// interfaces so src/doku/uret.wgsl and harita.wgsl can run unchanged.
#include "passes.hpp"
#include "atlas/bolge.hpp"
#include "half.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <stdexcept>

namespace nobody::skin {
namespace {

constexpr uint32_t cells = 2048, regionSize = cells / 4;
constexpr uint32_t tiles = cells / 32, levels = std::bit_width(cells);
constexpr double mm = 400., pitch = mm / cells;
constexpr double overlap = 1. / 128., tileWidth = .5 + 2 * overlap;
constexpr uint32_t seed = ADAM.tohum * 2654435761u;
constexpr uint32_t f32(double v) { return std::bit_cast<uint32_t>(static_cast<float>(v)); }

// Weight of the 90-year key in yas/yas.ts::agirlik.
double seniorWeight(double age) {
    const double x = std::clamp((age - 58) / 32, 0., 1.);
    const double u = x + .28 * x * (1 - x);
    const double t = u < .5 ? u : 1 - u;
    const double y = (t < .16 ? t * t / .32 : t - .08) / .84;
    return u < .5 ? y : 1 - y;
}

// Per-tile lists preserve the input order and repeated membership of strokes.
struct StrokeBuffers {
    Resource ranges, indices, values;
};
template<typename Padding>
StrokeBuffers liste(Gpu& g, const std::vector<std::array<double,12>>& strokes, Padding padding) {
    std::vector<std::vector<uint32_t>> bins(tiles * tiles);
    std::vector<float> values;
    constexpr double step = mm / tiles;
    constexpr int end = tiles - 1;
    const auto tile = [](double v) { return int(std::floor(v / step)); };
    for (uint32_t i = 0; i < strokes.size(); ++i) {
        const auto& z = strokes[i];
        const double e = padding(z);
        const int x0 = std::max(0, tile(std::min(z[0], z[2]) - e));
        const int x1 = std::min(end, tile(std::max(z[0], z[2]) + e));
        const int y0 = std::max(0, tile(std::min(z[1], z[3]) - e));
        const int y1 = std::min(end, tile(std::max(z[1], z[3]) + e));
        for (int y = y0; y <= y1; ++y)
            for (int x = x0; x <= x1; ++x) bins[y * tiles + x].push_back(i);
        for (double v : z) values.push_back(float(v));
    }
    std::vector<uint32_t> ranges, indices;
    for (const auto& b : bins) {
        ranges.push_back(uint32_t(indices.size()));
        ranges.push_back(uint32_t(b.size()));
        indices.insert(indices.end(), b.begin(), b.end());
    }
    if (indices.empty()) indices.resize(1);
    if (values.empty()) values.resize(12);
    return {g.storage(ranges), g.storage(indices), g.storage(values)};
}

// One node per UV cell. The first root landing in it determines diameter
// and depth. A zero low byte identifies an empty location in the original.
std::vector<uint32_t> roots(const DeriData& data) {
    if (data.uv.size() != 2 * data.cap.size())
        throw std::invalid_argument("Skin root UV and diameter counts differ");
    std::vector<uint32_t> first(cells * cells);
    for (size_t i = 0; i < data.cap.size(); ++i) {
        const double x = double(data.uv[2*i]) * cells;
        const double y = double(data.uv[2*i + 1]) * cells;
        if (!(x >= 0 && x < cells && y >= 0 && y < cells)) continue;
        const uint32_t ix = uint32_t(x), iy = uint32_t(y);
        auto& node = first[iy * cells + ix];
        if (node) continue;
        const double d = std::clamp(data.cap[i] / 1000. * 2.6, .1, .5);
        node = uint32_t(std::clamp((x - ix) * 256., 1., 255.))
             | (uint32_t((y - iy) * 256.) << 8)
             | (uint32_t(std::round(d / .004)) << 16)
             | (uint32_t(std::round(d * .28 / .002)) << 24);
    }
    return first;
}

Resource nodeBuffer(Gpu& g, const DeriData& data) {
    // D is shared between pore generation and material evaluation. Its tail
    // contains the physical-space surface grid and the age/crease lookups.
    constexpr size_t tileOffset = cells * cells * 4;
    constexpr size_t kubOffset = tileOffset + tiles * tiles * 4;
    constexpr size_t surfaceOffset = kubOffset + 256 * 256 * 8 * 4;
    constexpr size_t surfaceWords = 2 * 200 * 216;
    constexpr size_t agOffset = surfaceOffset + surfaceWords * 4;
    if (data.tablo.size() != tiles * tiles || data.kub.size() != 256 * 256 * 8 ||
        (!data.yuzey.empty() && data.yuzey.size() != surfaceWords))
        throw std::invalid_argument("Invalid skin lookup table dimensions");
    if (data.ks > tiles * tiles ||
        *std::max_element(data.tablo.begin(), data.tablo.end()) > data.ks)
        throw std::invalid_argument("Skin tile number exceeds allocated map");
    const Resource D = g.buffer(agOffset + data.ag.size() * 4 + data.cgBytes);
    g.write(D, tileOffset, data.tablo);
    g.write(D, kubOffset, data.kub);
    if (!data.ag.empty()) g.write(D, agOffset, data.ag);
    if (!data.yuzey.empty()) g.write(D, surfaceOffset, data.yuzey);
    if (!data.cap.empty()) g.write(D, 0, roots(data));
    return D;
}

std::vector<float> grooveMask(const DeriData& data) {
    std::vector<float> out;
    const auto append = [&](std::array<double,8> row) {
        for (double v : row) out.push_back(float(v));
    };
    for (const auto& z : data.oluk) {
        const double t = std::min(1., 2.5 * z[10]);
        append({z[0], z[1], z[2], z[3], t, t, z[11] ? 3. : .95, z[11] ? -1. : 0.});
    }
    if (data.leke.size() % 5) throw std::invalid_argument("Truncated measured spot");
    for (size_t i = 0; i < data.leke.size(); i += 5) {
        const double x = data.leke[i], y = data.leke[i+1], r = data.leke[i+2];
        if (r * data.leke[i+3] > 1.35) append({x, y, x+.05, y, 0, 0, r+.7, r});
    }
    return out;
}

int quadCount(const std::vector<float>& records) {
    if (records.empty() || records.size() % 8)
        throw std::invalid_argument("Malformed skin atom or stroke list");
    return int(records.size() / 8);
}

} // namespace

std::array<uint32_t,24> ayarVeri(std::array<double,4> kay) {
    const auto& tn = ten();
    const auto& lip = BOLGE[idx("dudak")];
    return {cells, f32(pitch), seed, tiles,
            f32(tn.cilKoyu), f32(tn.alaca), f32(1 / tileWidth), f32(1),
            f32(lip.mel * ADAM.melanin * tn.dudak[1]),
            f32(lip.kan * ADAM.kan * tn.dudak[0]), f32(lip.yag), f32(tn.kuru),
            f32(kay[0]), f32(kay[1]), f32(kay[2]), f32(kay[3]),
            f32(tn.kubbe), f32(tn.kubRenk), f32(tn.kubYag), f32(tn.ortak),
            f32(tn.benek), f32(tn.capraz), f32(tn.yagInce), f32(tn.leke2)};
}

std::array<uint32_t,36> ayar(double age, std::array<double,8> boya, std::array<double,4> hazir) {
    const auto y = yasCarpan(age);
    const double beard = (1 - .75 * y.ak) * std::clamp((age - 11) / 10, 0., 1.)
                       * (1 - .85 * seniorWeight(age));
    std::array<uint32_t,36> a{
        f32(mm), f32(cells), f32(pitch), seed,
        f32(y.ikincil), f32(.195), f32(tileWidth * pitch), f32(pitch),
        f32(y.D0 / yasCarpan(75).D0), f32(y.D), f32(y.a), f32(y.uzama),
        f32(y.gozenek * ten().gozenek), f32(y.yag), f32(beard), f32(y.leke),
        f32(y.damar), f32(y.mel), f32(y.kan), f32(y.ok),
        f32(1), f32(1), f32(1), f32(1)
    };
    std::transform(boya.begin(), boya.end(), a.begin() + 24, f32);
    std::transform(hazir.begin(), hazir.end(), a.begin() + 32, f32);
    return a;
}

Passes deriKart(Gpu& g, const DeriData& data, double age) {
    const Resource P = g.texture(Format::rgba16, regionSize, regionSize, 8);
    const Resource base = g.texture(Format::rgba16, regionSize, regionSize, 5);
    g.upload(P, data.P, 0, 0, 0, regionSize, regionSize, 8);
    g.upload(base, data.B, 0, 0, 0, regionSize, regionSize, 5);
    const Resource orn = g.sampler();
    const auto pk = liste(g, data.parca, [](const auto& z) { return z[6] * 3.2 + .4; });
    const auto ik = liste(g, data.iz, [](const auto& z) { return z[4] * 1.6 + 2 * z[5] + .1; });

    // uret.wgsl. Preserve the 8 x 16 scatter order. Each phase reads the
    // previously accepted points of the same directed Poisson process.
    const Resource D = nodeBuffer(g, data);
    const Resource K = g.buffer(cells * cells * 8);
    const Resource H = g.buffer(std::max(1u, data.ks) * 1024 * 16);
    const Resource S = g.buffer(64), G = g.buffer(cells * cells);
    const auto phase = [&](uint32_t x, uint32_t y, uint32_t round) {
        return g.uniform(std::array<uint32_t,8>{cells, f32(pitch), seed, 0, x, y, round, 0});
    };
    for (uint32_t k = 0; k < 8; ++k) {
        for (uint32_t f = 0; f < 16; ++f) {
            const uint32_t s = (f * 5 + k * 3) % 16;
            g.compute("serp", {{0,phase(s % 4, s >> 2, k)}, {1,P}, {2,orn}, {3,D}}, tiles, tiles);
        }
    }
    const Resource u = phase(0, 0, 0);
    constexpr uint32_t groups = cells / 8;
    g.compute("goz", {{0,u}, {1,P}, {2,orn}, {3,D}, {4,K}}, groups, groups);
    g.compute("gozyaz", {{0,u}, {3,D}, {4,K}, {6,S}, {7,G}}, groups, groups);
    g.finish();
    g.compute("gabriel", {{0,u}, {1,P}, {2,orn}, {3,D}, {4,K}, {6,S}}, groups, groups);
    g.finish();
    g.compute("hucre", {{0,u}, {1,P}, {2,orn}, {3,D}, {4,K}, {5,H}, {6,S}}, groups, groups);
    const auto counters = g.read<uint32_t>(S);
    const uint32_t poreCount = std::min(counters.at(2), cells * cells / 4);

    // harita.wgsl. Layer order and mip kernels are part of the material ABI.
    const Resource A = g.texture(Format::r16, cells, cells, age == 58 ? 8 : 11, levels);
    const Resource B = g.texture(Format::rgba8, cells, cells, age == 58 ? 3 : 6, levels);
    const Resource U = g.uniform(ayarVeri());
    const auto layer = [&](Resource tex, uint32_t k) { return g.view(tex, 0, k); };
    const auto mips = [&](Resource tex, uint32_t k) {
        for (uint32_t m = 1; m < levels; ++m)
            g.draw("tam", tex == A ? "mip" : "mip8", g.view(tex, m, k),
                   {{12,g.view(tex, m-1, k)}}, Blend::none, 0, true);
    };
    for (uint32_t k = 0; k < 4; ++k) {
        const Resource corner = g.uniform(ayarVeri({
            (.5 * (k % 2) - overlap) * mm, (.5 * (k >> 1) - overlap) * mm, tileWidth * pitch, 0}));
        const Bindings strokes{{0,corner}, {1,P}, {2,orn}, {5,base},
                               {6,pk.ranges}, {7,pk.indices}, {8,pk.values}};
        const Resource target = layer(A, k);
        for (uint32_t y = 0; y < cells; y += 1024)
            for (uint32_t x = 0; x < cells; x += 1024)
                g.draw("tam", "kirisik", target, strokes, Blend::none, 0, !x && !y, x, y, 1024, 1024);
        mips(A, k);
    }
    g.finish();

    constexpr uint32_t quarter = cells / 4, halfSize = cells / 2, earSize = 244;
    constexpr size_t regionBytes = quarter * quarter * 4;
    if (data.Y.size() != regionBytes * 8) throw std::invalid_argument("Malformed Y tiles");
    for (uint32_t k = 0; k < 8; ++k) {
        g.upload(B, std::span(data.Y).subspan(k * regionBytes, regionBytes),
                 quarter * (k % 4), quarter * (k >> 2), 1, quarter, quarter);
    }
    g.upload(B, data.kulakIzi, halfSize + 16, halfSize + 16 + earSize, 2, earSize, earSize);
    const Resource offset = g.uniform(ayarVeri({0, 0, 0, halfSize}));
    const Resource regions = layer(B, 1);
    g.draw("tam", "moment", regions,
           {{0,offset}, {1,P}, {2,orn}, {9,ik.ranges}, {10,ik.indices}, {11,ik.values}, {14,A}},
           Blend::none, 0, false, halfSize, halfSize, halfSize, halfSize);
    mips(B, 1);
    g.finish();

    const Bindings marks{{0,U}, {1,P}, {2,orn}, {5,base},
                         {9,ik.ranges}, {10,ik.indices}, {11,ik.values}};
    const Resource relief = layer(A, 4);
    g.draw("tam", "kabarti", relief, marks, Blend::none, 0, true);
    if (!data.sozluk.empty()) {
        const Resource lines = g.texture(Format::r16, cells, cells);
        g.draw("szdort", "sozluk", layer(lines, 0), {{0,U}, {1,P}, {2,orn}, {15,g.storage(data.sozluk)}},
               Blend::min, quadCount(data.sozluk));
        g.draw("tam", "ekle", relief, {{12,lines}}, Blend::add);
    }
    const Resource mask = g.texture(Format::rgba16, cells, cells);
    const auto grooves = grooveMask(data);
    if (!grooves.empty()) {
        g.draw("szdort", "olukM", layer(mask, 0), {{0,U}, {1,P}, {2,orn}, {15,g.storage(grooves)}},
               Blend::max, quadCount(grooves));
    }
    constexpr uint32_t Gsize = 96;
    const Resource og = g.texture(Format::rgba16, Gsize, Gsize, 4);
    std::vector<uint16_t> grid;
    grid.reserve(data.ogr.izgara.size());
    for (float f : data.ogr.izgara) grid.push_back(half(f));
    g.upload(og, grid, 0, 0, 0, Gsize, Gsize, 4);

    // The same measured strokes are projected into the main atlas and a
    // second, enlarged map of the eyelids. Alpha controls the replacement.
    const auto atom = [&](const std::vector<float>& v, bool color, std::string_view finalPass,
                          Resource target, Bindings bindings, Blend blend = Blend::pay) {
        const Resource tmp = g.texture(color ? Format::rg16 : Format::r16, cells, cells);
        g.draw(finalPass == "cevreT" ? "cvdort" : "atdort", color ? "atomR" : "atomH",
               layer(tmp, 0), {{0,U}, {16,g.storage(v)}}, Blend::add, quadCount(v));
        bindings.emplace(0, U);
        bindings.emplace(12, tmp);
        g.draw("tam", finalPass, target, bindings, blend);
    };
    const Bindings measured{{1,P}, {2,orn}, {5,base}, {17,og}, {18,mask}};
    atom(data.ogr.kab, false, "ogrH", relief, measured);
    const Resource eyeGrid = g.storage(data.cv.ince);
    atom(data.cv.kab, false, "cevreH", relief, {{21,eyeGrid}});
    atom(data.cv.kab, false, "cevreT", layer(A, 6), {{2,orn}, {20,relief}, {21,eyeGrid}}, Blend::none);
    mips(A, 6);
    g.draw("tam", "kapakH", layer(A, 7), {{0,U}}, Blend::none, 0, true);
    mips(A, 7);
    mips(A, 4);

    const Resource pores = layer(A, 5);
    if (poreCount)
        g.draw("gozdort", "gozenek", pores, {{0,U}, {1,P}, {2,orn}, {3,D}, {12,regions}, {13,G}},
               Blend::add, int(poreCount));
    if (data.ks)
        g.draw("tam", "cizgi", pores, {{0,U}, {1,P}, {2,orn}, {3,D}, {4,H}, {12,regions}}, Blend::add);
    mips(A, 5);
    g.finish();

    const Resource pigment = layer(B, 0);
    g.draw("tam", "renk", pigment, marks, Blend::none, 0, true);
    atom(data.ogr.renk, true, "ogrR", pigment, measured);
    atom(data.cv.renk, true, "cevreR", pigment, {{21,eyeGrid}}, Blend::carp);
    mips(B, 0);
    g.finish();
    Passes out{A, B, D, H, orn, g.uniform(ayar(age)), P, {}};
    std::copy_n(counters.begin(), out.counters.size(), out.counters.begin());
    return out;
}

} // namespace nobody::skin
