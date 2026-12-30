#include "curve.hpp"

#include <algorithm>
#include <cmath>

namespace nobody::hair::curve {
namespace {

float side(float x) {
    return x < 0.f ? -1.f : (x > 0.f ? 1.f : 0.f);
}

// kirpikYon in src/kil/kil.wgsl. Both the roots and output curves are in
// head space, so the shader's transforms into and out of that space cancel.
void kirpikYon(float packed, float openY, F3 root, bool lower, uint32_t i, float L,
               F3& T, F3& KK) {
    const float ageBits = std::floor(0.5f * packed);
    const float child = std::floor(ageBits / 9.f) / 8.f;
    const float young = (ageBits - 72.f * child) / 8.f;
    const float weight = packed - 2.f * ageBits;
    const float lower24 = lower ? young - child : 0.f;
    const float s = side(root[0]);
    const float x = 1e3f * std::abs(root[0]);
    const F3 r{random01(i * 5u + 71u) - 0.5f,
               random01(i * 5u + 72u) - 0.5f,
               random01(i * 5u + 73u) - 0.5f};

    // A shared direction and a lateral bend bring neighbouring tips together.
    const float b = lower
        ? x / 1.35f + 0.42f * std::sin(1.15f * x + 2.6f * s)
                    + 0.20f * std::sin(2.9f * x + s) + 0.4f
        : x / 0.95f + 0.33f * std::sin(1.7f * x + 2.f * s)
                    + 0.15f * std::sin(4.1f * x + s);
    const float offset = std::floor(b) + 0.5f - b;
    const auto group = uint32_t(int(std::floor(b)) + 64 * int(2.f + s))
                     + (lower ? 977u : 0u);
    const float tb = random01(group) - 0.5f;
    const float tc = random01(group + 4001u) - 0.5f;
    const float outer = lower ? 0.f : smooth(37.f, 44.f, x);
    const float inner = smooth(20.f, 34.f, x) - 1.f;
    const float fan = (lower
        ? 0.75f * inner + 1.05f * smooth(31.f, 44.f, x)
          + mix(0.55f, 1.f, young) * tb + mix(0.35f, 0.65f, young) * r[0]
        : mix(0.45f, 0.85f, young) * inner + mix(0.40f, 1.50f, young) * smooth(31.f, 44.5f, x)
          + 1.05f * tb * (1.f - 0.6f * young * outer)
          + 0.65f * r[0] + 0.35f * child * smooth(33.f, 43.f, x))
        + lower24 * 0.22f * smooth(30.f, 42.f, x);

    // DON is a column-major rotation about the head's X axis.
    const float tilt = lower ? 0.f : std::clamp((openY - 1e3f * root[1] - 1.8f) / 7.5f, 0.f, 1.05f);
    const float sn = std::sin(tilt), cs = std::cos(tilt);
    const auto rotate = [=](F3 v) -> F3 {
        return {v[0], cs * v[1] - sn * v[2], sn * v[1] + cs * v[2]};
    };
    const float open = 1.f - smooth(0.f, 0.45f, tilt);
    const F3 t = rotate(unit(lower
        ? F3{s * 1.15f * std::sin(fan), -0.30f + 0.2f * r[1], 1.f}
        : F3{s * (0.35f + 0.55f * outer + 0.50f * child) * std::sin(fan) + 0.5f * child * tc,
             -open * (mix(0.12f, mix(0.08f, 0.12f, child), young)
                      + 0.04f * child + 0.85f * child * outer)
             * (1.f - 0.25f * outer) + 0.25f * r[1] + 0.2f * tc, 1.f}));
    const float tip = fan * (1.f - 0.35f * child);
    const F3 y = rotate(lower
        ? F3{s * std::sin(0.6f * fan), -std::cos(0.6f * fan), -0.1f}
        : F3{s * std::sin(tip), std::cos(tip) + 0.12f * outer, -0.05f});
    const F3 u = unit(y - dot(y, t) * t);
    const float curl = lower ? 1.15f
        : mix(1.f - 0.45f * tilt, mix(1.60f, mix(1.85f, 1.70f, child), young)
               * (1.f - (0.15f + 0.62f * child) * outer), open);
    F3 k = u * (curl + lower24 * (0.75f + 0.5f * r[1]) + 0.7f * r[2] + 0.4f * tc) / L;
    k[0] += s * offset * (lower ? 3.e-3f : 2.e-3f * (1.f - 0.75f * young * outer)) / (L * L)
          + (lower ? 0.f : 0.45f * s * std::sin(fan) + 0.5f * tc) / L;
    T = unit(T * (1.f - weight) + t * weight);
    KK = KK * (1.f - weight) + (k - dot(k, t) * t) * weight;
}

// kirpikKapali. Reproject the upper lash into the closed-lid frame, reducing
// its vertical curl as the gap between the lids narrows from 6 mm to 1 mm.
void kirpikKapali(float closure, uint32_t i, float y58, float x, F3& T, F3& KK) {
    const float e = std::max(std::sqrt(T[0] * T[0] + T[2] * T[2]), 1.e-3f);
    const F3 y0{T[0] / e, 0.f, T[2] / e};
    const float a0 = std::atan2(T[1], e);
    const float r = random01(i * 5u + 74u) - 0.5f;
    const float a1 = mix(a0, mix(-(0.92f + 0.30f * r) + 0.15f * a0,
                                  -(0.52f + 0.26f * r) + 0.04f * a0, y58), closure);
    const float b = x / 1.25f + 0.22f * std::sin(1.7f * x);
    const float offset = b - std::floor(b) - 0.5f;
    const float outward = side(x) * mix(0.46f, 0.24f, y58)
                         + 0.16f * (random01(i * 5u + 75u) - 0.5f) - 0.26f * offset;
    const F3 y = unit(F3{y0[0] + closure * outward, 0.f, y0[2]});
    const F3 u0{-y0[0] * std::sin(a0), std::cos(a0), -y0[2] * std::sin(a0)};
    const F3 u1{-y[0] * std::sin(a1), std::cos(a1), -y[2] * std::sin(a1)};
    const float ku = dot(KK, u0);
    T = {y[0] * std::cos(a1), std::sin(a1), y[2] * std::cos(a1)};
    KK = u1 * (ku * mix(1.f, 0.18f, closure) - 95.f * y58 * closure)
       + (KK - ku * u0) * mix(1.f, 0.6f, closure);
}

} // namespace

void orientLashes(float sx, float sy, F3 root, bool lower, uint32_t i, float L,
                  float closure, F3& T, F3& KK, float& radius) {
    if (sx < 0.f) {
        kirpikYon(-sx, sy, root, lower, i, std::max(L, 1.e-3f), T, KK);
    }
    if (!lower && closure > 0.f) {
        kirpikKapali(closure, i, saturate(1.f + sx), 1e3f * root[0], T, KK);
        const float young = std::min(std::floor(std::max(-0.5f * sx, 0.f)), 8.f);
        radius *= 1.f + 0.9f * closure * (1.f - 0.085f * young);
    }
}

} // namespace nobody::hair::curve
