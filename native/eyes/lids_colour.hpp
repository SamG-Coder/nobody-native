#pragma once

#include "eyes/lids.hpp"
#include "eyes/optics.hpp"
#include "eyes/sclera.hpp"
#include <algorithm>
#include <cmath>

// Resting close-up material from src/goz/goz.wgsl, in socket millimetres.
// Albedo and opacity stay separate. EnglandRPG computes illumination, reflection
// and visibility using its own lights and camera, including specular highlights.
namespace nobody::eyes::lids {
namespace lining {

using Weights = std::array<double, 4>;
// Lower lining reflectances, then measured correction samples per eye and lid.

inline constexpr V3 GZ_KEN[12] = {
    {0.343, 0.251, 0.241}, {0.323, 0.209, 0.196}, {0.304, 0.183, 0.159}, {0.345, 0.238, 0.233},
    {0.351, 0.213, 0.194}, {0.330, 0.186, 0.157}, {0.300, 0.190, 0.168}, {0.310, 0.190, 0.165},
    {0.310, 0.190, 0.160}, {0.290, 0.150, 0.135}, {0.300, 0.145, 0.130}, {0.321, 0.177, 0.159},
};

inline constexpr V3 RF8[48] = {
    {2.41, 2.46, 2.44}, {2.04, 2.33, 2.15}, {1.69, 1.37, 1.14}, {1.55, 1.44, 1.11}, {1.54, 1.45, 1.15},
    {1.43, 1.32, 1.18}, {1.21, 1.12, 1.03}, {1.06, 1.05, 1.00}, {0.93, 0.99, 0.98}, {0.78, 0.87, 0.82},
    {0.50, 0.51, 0.48}, {0.47, 0.47, 0.44}, {2.44, 2.45, 2.45}, {2.21, 2.31, 2.30}, {1.35, 1.29, 1.24},
    {0.86, 0.86, 0.86}, {0.65, 0.74, 0.78}, {0.67, 0.85, 1.00}, {0.90, 1.05, 1.14}, {0.86, 0.87, 0.92},
    {0.80, 0.82, 0.87}, {0.81, 0.77, 0.80}, {1.02, 0.97, 0.98}, {1.05, 1.00, 1.00}, {0.95, 0.49, 0.35},
    {0.93, 0.52, 0.37}, {1.03, 0.63, 0.46}, {0.99, 0.70, 0.55}, {1.21, 1.06, 0.97}, {0.49, 0.48, 0.46},
    {0.36, 0.36, 0.36}, {0.35, 0.35, 0.35}, {0.37, 0.37, 0.36}, {0.48, 0.46, 0.39}, {0.38, 0.37, 0.36},
    {0.35, 0.35, 0.35}, {1.83, 1.94, 1.94}, {1.67, 1.89, 2.03}, {1.80, 1.95, 2.03}, {1.57, 1.67, 1.71},
    {1.49, 1.60, 1.63}, {1.25, 1.37, 1.36}, {1.05, 1.12, 1.06}, {0.85, 0.81, 0.76}, {0.71, 0.66, 0.64},
    {0.51, 0.46, 0.43}, {0.45, 0.37, 0.36}, {0.44, 0.36, 0.35},
};

inline constexpr V3 RF90[48] = {
    {0.70, 0.36, 0.36}, {0.83, 0.39, 0.38}, {1.24, 0.52, 0.50}, {0.99, 0.54, 0.50}, {1.67, 1.35, 1.17},
    {1.86, 1.48, 1.40}, {2.12, 1.83, 1.80}, {1.88, 1.62, 1.60}, {2.36, 2.33, 2.33}, {2.04, 2.21, 2.21},
    {1.06, 0.99, 1.02}, {0.70, 0.55, 0.57}, {2.18, 2.31, 2.30}, {1.41, 1.57, 1.51}, {1.40, 1.71, 1.53},
    {1.15, 1.54, 1.42}, {1.01, 1.39, 1.26}, {1.04, 1.27, 1.22}, {1.03, 1.11, 1.16}, {1.08, 0.95, 1.10},
    {1.00, 0.90, 0.95}, {0.95, 0.82, 0.90}, {0.47, 0.39, 0.41}, {0.41, 0.36, 0.38}, {0.79, 0.52, 0.54},
    {0.51, 0.38, 0.39}, {1.04, 0.46, 0.45}, {1.94, 1.02, 0.94}, {0.89, 0.50, 0.45}, {0.40, 0.36, 0.36},
    {0.36, 0.36, 0.36}, {0.39, 0.38, 0.36}, {0.58, 0.51, 0.47}, {1.71, 1.26, 1.10}, {1.56, 0.99, 0.86},
    {0.90, 0.45, 0.43}, {0.91, 0.88, 1.00}, {1.19, 1.12, 1.29}, {1.84, 2.10, 2.26}, {1.94, 2.39, 2.41},
    {1.67, 2.04, 2.08}, {1.36, 1.58, 1.66}, {1.21, 1.48, 1.52}, {1.19, 1.43, 1.42}, {1.28, 1.69, 1.55},
    {1.17, 1.48, 1.36}, {1.17, 1.42, 1.37}, {1.17, 1.41, 1.38},
};

constexpr V3 white{1, 1, 1};
constexpr double waterF0 = ((OLCU.n - 1) / (OLCU.n + 1)) * ((OLCU.n - 1) / (OLCU.n + 1));
inline double sq(double x) {
    return x * x;
}
inline double fract(double x) {
    return x - std::floor(x);
}
inline V3 mix(V3 a, V3 b, double t) {
    return {ara(a[0], b[0], t), ara(a[1], b[1], t), ara(a[2], b[2], t)};
}
inline V3 mul(V3 a, V3 b) {
    return {a[0] * b[0], a[1] * b[1], a[2] * b[2]};
}
inline V3 tint(V3 a, V3 b, double amount) {
    return mul(a, mix(white, b, amount));
}
inline std::array<float, 3> reflectance(V3 a) {
    return {float(kis(a[0])), float(kis(a[1])), float(kis(a[2]))};
}
inline double randomGland(double z) {
    // At integer coordinates gzGur is exactly 2 * gzRas - 1.
    return .5 + .5 * gzGur(std::floor(z / .85), 5);
}
inline double relief(double x, double y) {
    return .030 * gzGur(x * 1.1 + 23, y * 2.6 + 23) + .016 * gzGur(x * 3.2 + 7, y * 5.5 + 7) +
           .006 * gzGur(x * 8 + 3, y * 11 + 3);
}
inline double lowerDistance(const LidVertex& v, const LidContext& ctx) {
    const double x = v.p[0], slope = (ctx.egri(x + .7)[3] - ctx.egri(x - .7)[3]) / 1.4;
    return (ctx.egri(x)[3] - v.p[1]) / std::sqrt(1 + slope * slope);
}
inline double opening(double x, const LidContext& ctx) {
    const auto center = ctx.linear(0);
    const double g = 1 - yum(.4, 3, center[0] - center[2]);
    if (g <= 0)
        return 1;
    const auto curve = ctx.egri(x);
    return ara(1, yum(.15, 1.3, curve[0] - curve[2]), g * yum(3, 5, ctx.inner(x)));
}
inline V3 edgeColour(double d, Weights w) {
    V3 c{};
    for (int i = 0; i < 4; ++i) {
        if (w[i] <= .002)
            continue;
        const V3* row = &GZ_KEN[3 * i];
        const V3 colour = mix(mix(row[0], row[1], yum(.05, .50, d)), row[2], yum(.50, 1.2, d));
        c = top(c, kat(colour, w[i]));
    }
    return c;
}

// Stretched lower rim with pigment variation and fine vessels.
inline V3 lowerColour(V3 a, double du, double z, double x, double inner, double g, double yk, bool left,
                      Weights w) {
    const auto [w8, w24, w58, w90] = w;
    const double kz = w90 * (left ? .25 : .30) * yum(1, 5.5, x + 1.5 * g) * yum(.05, .5, du);
    const double tintNoise = gzGur(z * .62 + 3, 2 * du) + .7 * gzGur(z * 2.3 + 31, 3 * du + 7);
    const auto noise = top(white, kat({.05, .10, .09}, tintNoise));
    const auto edge = kat(edgeColour(du, w), 1 - .24 * w24 * (left ? 0 : yum(14, 8, inner)));
    a = mix(a, kat(mul(mix(edge, {.300, .075, .068}, .8 * kz), noise), 1 - .14 * std::exp(-sq(du / .1))), yk);
    a = kat(a, ara(1, .8, (w8 + w24) * yk));
    const double dl = 1 - std::abs(gzGur(z * .9 + .7 * gzGur(z * 1.6, du * 2), du * 1.5 + 50));
    const double be = gzGur(z * 1.35 + 77, 2.2 * du) + .6 * gzGur(z * 3.4 + 5, 4.5 * du);
    const double vein = yum(.90, .99, dl);
    const V3 absorption{std::exp(-.12 * vein), std::exp(-.55 * vein), std::exp(-.50 * vein)};
    a = tint(a, mul(top(white, kat({.13, .24, .24}, (1 - .5 * w90) * be)), absorption),
             yk * (1 - w58) * (1 - .75 * w8));
    a = tint(a, top(top(kat({1.12, 1.06, .98}, w8), kat({1.05, .95, .89}, w24)), kat(white, w58 + w90)), yk);
    return tint(a, left ? V3{.96, .74, .74} : V3{.86, .62, .63}, yk * w90);
}

} // namespace lining

// rafParca. u runs from the globe (0) to the anterior margin (1), then onto
// skin. z runs along the margin in mm. Fold the age-specific ectropion into
// the distance field before evaluating coverage, as in the fragment shader.
inline double colourRaf(Vertex& out, const LidVertex& v, const LidContext& ctx) {
    using namespace lining;
    const auto w = weights(ctx.age);
    const auto [w8, w24, w58, w90] = w;
    const double youth = w8 + .6 * w24, young = w8 + w24, away = 1 - w58;
    const bool left = ctx.side > 0;
    const auto [u, upper, z, fade] = v.ek;
    const double lower = 1 - upper;
    const double x = v.p[0], inner = ctx.inner(x), outer = ctx.outer(x);
    const auto curve = ctx.linear(x), center = ctx.linear(0);
    const double gap = center[0] - center[2];
    const double width =
        kis(ara(std::abs(curve[2] - curve[3]), std::abs(curve[0] - curve[1]), upper), 1, 3.5);
    const double en = (std::min(u, 1.) * width + std::max(u - 1., 0.)) * (1 - .52 * w90 * lower);
    const double g = gzGur(z * 1.7, en * 2 + 9 * upper), g2 = gzGur(z * 5 + 40, en * 5);
    const double h = relief(z, en);
    const auto n = bir(cik(v.n, {(relief(z + .05, en) - h) / .05 * ctx.side,
                                 (relief(z, en + .05) - h) / .05 * (upper > .5 ? 1 : -1), 0}));
    out.normal = {float(n[0]), float(n[1]), float(n[2])};

    const double closed = yum(1.2, .2, gap) * yum(4.5, 2, inner);
    const double open = 1 - closed, kos = yum(4, 8.5, inner);
    const double roll = 2.5 * w90 * lower * open * yum(9, 17, inner + 1.2 * g) * yum(.5, 3, outer);
    const double ex = std::min(u, std::max(1., u - roll));
    const double ko = yum(3, .8, inner) * yum(1.3, .5, u) * open;
    const double dk = yum(5, 2.5, outer) * w58;
    const double ka = ara(std::max(ko, yum(ara(1, 1.7, dk), ara(.15, .6, dk), en + .30 * g + .12 * g2)),
                          yum(1.9, 1.05, ex + .12 * g), upper) *
                      fade *
                      std::max(ko * yum(-.6, .2, inner),
                               yum(0, .8, inner) * ara(1, yum(2, .8, en + .25 * g), yum(1.05, 1.7, width)) *
                                   ara(1, yum(5.5, 11, inner + .8 * g), upper));
    const double aa = lower * open * (1 - ko);
    double kt = ka * ara(1, yum(.85, .30, en + .10 * g + .08 * g2), aa * yum(11.5, 8, inner)) *
                ara(1, yum(1.5, .6, en + .30 * g), .85 * youth * aa);
    const double rf = away * aa * fade * yum(.6, 2, inner), ry = rf * (1 - w90);
    kt = std::max({kt, ry * yum(.92, .45, u + .10 * g + .05 * g2), rf * w90 * yum(1.25, .85, u + .10 * g)});
    const double du = lowerDistance(v, ctx);
    const double yk = lower * open * yum(.8, 2.6, inner) * yum(.2, 1.6, outer);
    const double front = (w8 * .70 + w24 * .80 + w58 * 1.05 + w90 * 1.35) * (1 - .60 * w8 * yum(9, 3, inner));
    kt = ara(kt,
             yum(-.12, .05, du + .02 * g) *
                 yum(front + .55, front - .10, du + (.12 * g + .05 * g2) * (1 - .75 * w8)),
             yk);
    const double whiteEdge = yum(4.2, 3.2, outer) * yum(-.1, .3, outer) * yum(1.1, .9, u) *
                             yum(.08, -.05, upper > .5 ? v.p[1] - ctx.egri(x)[1] : du) * open;
    kt = std::max(kt, whiteEdge);
    const double ten = (w8 + .85 * (w24 + w58) + .7 * w90) * open * yum(2.7, 1.5, inner + .3 * g);
    kt = std::max(kt * ara(yum(1.3, 2.6, inner + 1.2 * w90 + .15 * g) *
                               ara(1, yum(2.4, 6, inner + .4 * g), young * lower * yum(.15, .55, du)),
                           1, closed),
                  ten * yum(1.15, .45, u) * yum(ara(.2, 0, w8), ara(1, .6, w8), inner));
    kt *= opening(x, ctx);

    // Moist mucosa, transition through the meibomian orifices to dry skin.
    V3 a = kat(mix({.42, .205, .165}, {.445, .265, .207}, yum(.1, 1, u)), 1 + .10 * g + .05 * g2);
    a = mix(a, {.485, .330, .280}, .65 * lower * open * yum(.75, .05, u));
    a = tint(a, {.70, .60, .53}, w8 * upper * open * yum(1.5, 5, inner));
    a = tint(a, {.52, .42, .40}, w24 * upper * open * yum(12, 20, inner));
    a = kat(a, 1 - .22 * upper * yum(.2, .9, u) * yum(2, 1.2, u));
    const V3 lowerTint = kat(mix({.92, .80, .74}, {.78, .65, .63}, kos), 1 + .10 * g + .16 * g2);
    const V3 upperTint = kat(mix({.60, .60, .60}, {.82, 1.08, 1.20}, kos),
                             (1 + .22 * g + .12 * g2) * (1 - .24 * yum(-.1, .7, gzGur(z * 2.6 + 9, 3 + u))));
    a = kat(mul(a, mix(lowerTint, upperTint, upper)), ara(1, .86, yum(.9, 1.5, u)));
    const double mei = yum(.35, 0, std::abs(fract(z / .85 + .45 * gzGur(z * .9, 77)) - .5) * 2) *
                       yum(.42, .55, u) * yum(.8, .66, u);
    a = mix(a, {.52, .35, .27}, .35 * (.35 + .65 * randomGland(z)) * mei);
    a = mix(a, {.405, .258, .195},
            std::max(closed, yum(ara(.50, .95, upper), ara(1.30, 1.4, upper), u + .15 * g)));
    a = tint(a, mix({.62, .62, .61}, {.74, .68, .65}, yum(.8, 1.6, u)),
             yum(8, 2, outer + .5 * g) * yum(2.15, 1.6, u));
    a = tint(a,
             top(white, kat({.12, .20, .19}, gzGur(z * .62 + 3, 2 * u) + .6 * gzGur(z * 1.9 + 31, 1.5 * en))),
             away * lower * open);
    a = kat(a, ara(1, .82, lower * open * yum(.7, 1.1, u)));
    a = tint(a,
             mix(mix({.34, .34, .35}, {.39, .45, .49}, kis(u / 1.9)), {.70, .68, .67},
                 .75 * yum(12, 6.5, inner) * yum(.05, .6, u)),
             upper * (1 - .25 * (1 - kos)) * open * (1 - .62 * youth * yum(.35, 1, u)));
    a = mix(a, {.485, .325, .285}, .60 * youth * lower * open);
    const V3 red = mix({.505, .235, .205}, mix({.470, .130, .115}, {.420, .085, .080}, kis(roll)),
                       (left ? .30 : .45) * yum(9, 16, inner + 1.5 * g));
    a = mix(a, kat(red, 1 + .10 * g + .06 * g2),
            .93 * w90 * lower * open * yum(3, 8, inner) * yum(.5, 3.5, outer) *
                kis(.92 + .25 * gzGur(x * .6 + 21, 5), .3, 1) * yum(2, 1.2, ex + .2 * g));

    // Root shadows, nasal cap and the darker outer canthus.
    const V3 root =
        mix({.290, .150, .122}, mix({.095, .056, .047}, {.230, .125, .100}, away * yum(10, 5, outer)),
            yum(8, 14, inner));
    a = mix(a, root, .80 * upper * open * yum(1.1, .3, u) * yum(1.5, 4, inner));
    a = mix(a,
            kat(mix({.470, .235, .200}, {.430, .250, .205}, yum(.1, 1, u + .1 * g)), 1 + .08 * g + .05 * g2),
            .92 * ko);
    a = mix(a, kat({.255, .168, .140}, 1 + .10 * g), open * yum(.17, 0, u) * yum(2.6, 1.5, outer));
    a = mix(a, kat(mix({.150, .066, .055}, {.330, .190, .160}, away), 1 + .10 * g),
            .9 * open * yum(5.8, 2.2, outer + .5 * g) * yum(1.7, .7, u));
    a = mix(a, kat({.330, .205, .178}, 1 + .08 * g),
            .85 * youth * open * yum(7.8, 5, outer) * yum(1, 0, u + .15 * g));
    a = kat(a, ara(1, .38, upper * open * yum(8.4, 6, gap) * yum(1.35, .95, u)));
    a = kat(a, 1 - .50 * lower * yum(1.6, .3, curve[0] - curve[2]) * yum(1.2, .2, (u - 1) * .93 + .22 * g));
    a = tint(a, {.80, .70, .66}, away * upper * open * yum(1.95, 1.25, u) * yum(3, 6, inner));

    // Per-age measured corrections, evaluated at the highest detail level.
    if (left)
        a = kat(a, 1 - .55 * aa * away * yum(3, 8, x));
    a = tint(a, {.70, .80, .90}, w8 * aa);
    a = tint(a, {.98, 1.10, 1.24}, w24 * aa);
    a = tint(a, mix({.98, .72, .80}, {.60, .66, .64}, yum(5, 10, inner)), w90 * aa);
    a = kat(a, ara(1, .55, away * upper * open * yum(7.5, 3.5, outer)));
    a = mix(a, kat({.400, .262, .222}, 1 + .08 * g),
            .80 * young * open * yum(6.5, 3.5, outer) * yum(1.9, 1.2, u));
    a = tint(a, {.48, .42, .42}, (1 - .55 * yum(2, -5, x * ctx.side)) * ry * yum(.62, 0, u + .06 * g));
    a = tint(a, {.52, .41, .37}, young * upper * open * ara(.70, 1, yum(12, 7, outer)) * yum(2.5, 5, inner));
    const V3 outerYoung = left ? mix({.150, .098, .084}, {.400, .275, .248}, w24)
                               : mix({.330, .200, .160}, {.440, .310, .280}, w24);
    a = mix(a, kat(outerYoung, 1 + .08 * g), .85 * young * open * yum(7, 4.5, outer) * yum(2.4, 1.4, u));
    if (yk > 0)
        a = lowerColour(a, du, z, x * ctx.side, inner, g, yk, left, w);
    if (w8 > 0 || w90 > 0) {
        const double q = kis(inner / std::max(inner + outer, 1.)) * 10.999;
        const int j = (left ? 24 : 0) + (upper < .5 ? 12 : 0) + int(q);
        a = tint(a, mix(RF8[j], RF8[j + 1], fract(q)), w8 * open);
        a = tint(a, mix(RF90[j], RF90[j + 1], fract(q)), w90 * open);
    }
    a = kat(a, ara(1, .88, upper * (1 - kos) * yum(.95, 1.4, u) * open));

    // Fine moisture flecks in the diffuse channel and the wet-line Fresnel
    // amplitude for the engine's specular lobe. No studio lamps are baked in.
    const double wet = (1 + .1 * w90 - .7 * youth) * lower * open * fade * yum(3, 7, inner) *
                       yum(2, 8, outer) *
                       (.018 * yum(.1, .4, u) * yum(1.1, .7, u) +
                        .15 * std::exp(-sq((en - .95 - .16 * g - .08 * g2) / .065)) *
                            yum(-.05, .45, gzGur(z * .9 + 60, 3) + .75 * gzGur(z * 3.4 + 8, 9)));
    const double near58 = .20 * std::exp(-sq((du - .80 * front - .16 * g - .08 * g2) / .12)) *
                          yum(.10, .55, gzGur(z * 2.2 + 60, 3) + .6 * gzGur(z * 5.9 + 8, 9 + 2 * du));
    const double nearAge = .17 * (1 - (.75 * w8 + .70 * w24 + .50 * w90)) * yum(.02, .18, du) *
                           yum(1.35, .75, du / front) *
                           yum(.42 - .12 * w90, .80 - .10 * w90,
                               gzGur(z * 2.7 + 60, 5.5 * du + 3) + .7 * gzGur(z * 6.7 + 8, 9 + 11 * du));
    const double isY = (1 + .9 * w90) * (.012 + ara(near58, nearAge, away));
    a = top(a, kat({.95, .92, .92}, ara(wet, isY, yk)));
    const double pul =
        .30 + 1.25 * yum(-.15, .50, gzGur(z * 2.4 + 13, en * 3.2) + .5 * gzGur(z * 6.1, en * 7 + 4));
    const double spec = pul * 1.7 * waterF0 * (1 - .6 * upper) * ara(.25, 1, yum(5, 11, inner)) *
                        ara(.2, 1, yum(3, 9, outer)) *
                        yum(1.2, .3, ara(u, .8, .8 * kis(roll - .3) * yum(2.6, 1.8, u))) * (1 - .45 * yk);
    if (whiteEdge > .004) {
        const auto projected = kat(v.p, std::min(1., 11.62 / boy(v.p)));
        a = mix(a, ctx.sclera(projected), whiteEdge);
    }
    out.colour = reflectance(a);
    out.roughness = .16f;
    out.specular = float(ara(spec, waterF0, whiteEdge));
    return kt < .004 ? 0 : kt;
}

// siviParca. The source overlays a translucent film. The mesh format stores
// opaque surfaces, so mix the underlying eye and rim in linear reflectance,
// preserving the thin-film footprint for triangle coverage. The reflected
// light itself is evaluated on the curved geometry by the Vulkan renderer.
inline double colourSivi(Vertex& out, const LidVertex& v, const LidContext& ctx) {
    using namespace lining;
    const auto w = weights(ctx.age);
    const double x = v.p[0], inner = ctx.inner(x), outer = ctx.outer(x);
    const double away = 1 - w[2], lower = 1 - v.ek[2];
    const double ic = ara(yum(7.6, 11.5, inner), yum(2.8, 4.6, inner), away);
    const double uc = yum(0, .12, v.ek[0]) * yum(1, .85, v.ek[0]) * v.ek[3] * ic;
    const double dk = lowerDistance(v, ctx);
    const double kiyi = .5 * lower * ic * std::exp(-sq((dk + .06) / .10)) *
                        (.80 + .45 * gzGur(x * .7, 21) + .25 * gzGur(x * 2.6, 23)) * yum(.3, 1.6, outer);
    const double ort = .16 * lower * uc;
    const double alpha = kis((.05 + waterF0) * uc + ort + .22 * kiyi);
    V3 base = lower > .5 ? edgeColour(dk, w) : V3{.095, .056, .047};
    if (alpha > 0 && v.ek[0] < 1) {
        const auto projected = kat(v.p, std::min(1., 11.62 / boy(v.p)));
        base = mix(ctx.sclera(projected), base, yum(.05, .70, v.ek[0]));
    }
    V3 c = kat(base, 1 - alpha);
    c = top(c, kat({.24, .165, .150}, kiyi * ara(.45, .52 - .14 * w[3], away)));
    c = top(c, kat({.52, .36, .31}, .8 * ort));
    out.colour = reflectance(c);
    out.roughness = .05f;
    out.specular = float(waterF0 * uc * ara(1, .35, lower));
    return alpha * opening(x, ctx);
}

} // namespace nobody::eyes::lids
