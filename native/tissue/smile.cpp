#include "smile.hpp"
#include "denetim.hpp"

namespace nobody::tissue {
namespace {
// src/fizik/kivrim.ts kosePay and gulYanPay, src/huy/yas.ts column 58.
// Jaw and muscle data are in the Float32 frame record. Compute the CPU
// weights in double, then round at the same boundary as the Ara uniform.
struct Smile {
    float left, right, side, strip, close;
};

Smile weights(const F32& frame) {
    auto activity = [&](std::string_view name, int side) {
        return alanPay(frame[KARE.kas + 2 * kasNo(name, side)]);
    };
    auto corner = [&](int side) {
        return yum(0.12, 0.4, activity("elmacik_buyuk", side))
             * yum(0.1, 0.24, activity("dudak_kaldiran", side)) / 1000;
    };
    const double a = corner(0), b = corner(1), mid = (a + b) / 2;
    const double g = std::min(1., (activity("elmacik_buyuk", 0)
                                + activity("elmacik_buyuk", 1)) / 1.2);
    return {float(a * 0.5), float(b * 0.4), float(mid * 0.3), float(mid * 0.),
            float(g * 3.5 / 1000)};
}

float smoothstep(float lo, float hi, float value) {
    const float t = std::clamp((value - lo) / (hi - lo), 0.f, 1.f);
    return t * t * (3.f - 2.f * t);
}

// src/fizik/cikis.wgsl koseDuz. Distances in the profile are millimetres.
float koseDuz(const float* X, float jaw, const Smile& w) {
    const float x = 1000.f * std::abs(X[0]), v = 1000.f * X[1] + 55.3f;
    if (x < 13.f || x > 31.f || v < -9.f || v > 8.5f || X[2] < 0.055f) return 0.f;
    const bool left = X[0] > 0.f;
    const float a = (x - 25.2f) / 1.6f, b = (x - 20.3f) / 2.3f;
    const float c = (x - 24.6f) / 1.5f, e = (x - 26.3f) / 1.3f;
    const float K = left ? w.left : w.right;
    const float lower = 0.3f * K * std::exp(-e * e) * smoothstep(0.45f, 0.7f, jaw);
    return smoothstep(0.055f, 0.07f, X[2]) * smoothstep(-9.f, -6.f, v)
         * (1.f - smoothstep(1.f, 8.5f, v))
         * (lower + (1.f - smoothstep(0.35f, 0.65f, jaw))
            * ((left ? 1.f : 0.35f) * w.side * std::exp(-b * b) - K * std::exp(-a * a)
                - w.strip * smoothstep(0.f, 1.f, v) * std::exp(-c * c)));
}

// Close the fold beside the nostril as the cheek lifts.
float kanatKapa(const float* X, float jaw) {
    const float x = std::abs(X[0]);
    return (X[0] > 0.f ? 1.f : 0.5f) * smoothstep(0.0195f, 0.022f, x)
         * (1.f - smoothstep(0.023f, 0.038f, x)) * smoothstep(-0.036f, -0.025f, X[1])
         * (1.f - smoothstep(-0.01f, 0.004f, X[1])) * smoothstep(0.06f, 0.075f, X[2])
         * (1.f - smoothstep(0.35f, 0.65f, jaw));
}
}

void adjustSmile(const Kafa& k, const Denetim& d, F64& U) {
    const auto w = weights(d.kare);
    const bool corner = w.left != 0 || w.right != 0;
    if (!corner && w.close == 0) return;
    for (size_t i = 0; i < k.fizik.kose.size(); ++i) {
        if (d.ag.deri[i] < 0) continue;
        const auto index = k.fizik.kose[i];
        const float* X = k.konum.data() + 3 * index;
        const float jaw = k.cene[index];
        if (corner) U[3 * i + 1] += koseDuz(X, jaw, w);
        if (w.close > 0)
            U[3 * i] -= (X[0] > 0 ? 1.f : -1.f) * w.close * kanatKapa(X, jaw);
    }
}
}
