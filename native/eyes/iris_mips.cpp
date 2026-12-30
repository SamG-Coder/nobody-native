#include "iris.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace nobody::eyes {
namespace {
// src/goz/iris.ts, bula. The angular axis wraps, the radial axis clamps.
// Only the two Float32Array stores round the rolling sums to float.
std::vector<float> blur(const std::vector<float>& src, int w, int h, int rx, int ry) {
    std::vector<float> rows(src.size()), result(src.size());
    for (int j = 0; j < h; ++j) {
        auto read = [&](int i) -> double { return src[j * w + (i + w) % w]; };
        double sum = 0;
        for (int i = -rx; i <= rx; ++i) sum += read(i);
        for (int i = 0; i < w; ++i) {
            rows[j * w + i] = static_cast<float>(sum / (2 * rx + 1));
            sum += read(i + rx + 1) - read(i - rx);
        }
    }
    for (int i = 0; i < w; ++i) {
        auto read = [&](int j) -> double { return rows[std::clamp(j, 0, h - 1) * w + i]; };
        double sum = 0;
        for (int j = -ry; j <= ry; ++j) sum += read(j);
        for (int j = 0; j < h; ++j) {
            result[j * w + i] = static_cast<float>(sum / (2 * ry + 1));
            sum += read(j + ry + 1) - read(j - ry);
        }
    }
    return result;
}

// Float16Array.from rounds binary32 to binary16 (ties to even). Return the
// exactly representable expanded value so CPU samplers need no half support.
float halfRoundTrip(float value) {
    static_assert(std::numeric_limits<float>::is_iec559 && sizeof(float) == 4);
    const auto bits = std::bit_cast<uint32_t>(value);
    const auto exponent = (bits >> 23) & 255u;
    if (exponent == 255) return value;
    if (exponent < 113) {
        // Binary16 subnormals are multiples of 2^-24. The midpoint to zero
        // is 2^-25 (biased binary32 exponent 102).
        if (exponent < 102) return std::copysign(0.0f, value);
        const uint32_t mantissa = (bits & 0x7fffffu) | 0x800000u;
        const auto shift = 126 - exponent;
        const auto bias = (1u << (shift - 1)) - 1u + ((mantissa >> shift) & 1u);
        const auto units = (mantissa + bias) >> shift;
        return std::copysign(static_cast<float>(units) * 0x1p-24f, value);
    }
    const auto rounded = (bits + 0xfffu + ((bits >> 13) & 1u)) & ~0x1fffu;
    if (((rounded >> 23) & 255u) > 142)
        return std::copysign(std::numeric_limits<float>::infinity(), value);
    return std::bit_cast<float>(rounded);
}

uint8_t colourByte(double x) {
    x = std::clamp(x, 0.0, 1.0);
    const double encoded = x <= 0.0031308 ? 12.92 * x : 1.055 * std::pow(x, 1 / 2.4) - 0.055;
    return static_cast<uint8_t>(std::round(255 * encoded));
}
} // namespace

Iris finishIris(const std::vector<float>& C, std::vector<float> Y) {
    Iris out;
    const auto count = static_cast<std::size_t>(out.w) * out.h;
    if (Y.size() != count || C.size() != count * 3)
        throw std::invalid_argument("iris colour and relief dimensions do not match");
    {
        const auto b0 = blur(Y, out.w, out.h, 1, 1);
        for (std::size_t o = 0; o < count; ++o)
            Y[o] = static_cast<float>(0.35 * Y[o] + 0.65 * b0[o]);
    }
    {
        const auto b1 = blur(Y, out.w, out.h, 5, 7);
        const auto b2 = blur(Y, out.w, out.h, 18, 24);
        out.renk.resize(4 * count);
        for (std::size_t o = 0; o < count; ++o) {
            const double height = Y[o];
            const double ao = std::clamp(1 - 9 * std::max(0.0, b1[o] - height)
                                           - 5 * std::max(0.0, b2[o] - height), 0.18, 1.0);
            for (int q = 0; q < 3; ++q)
                out.renk[4 * o + q] = colourByte(C[3 * o + q]);
            out.renk[4 * o + 3] = static_cast<uint8_t>(std::round(255 * ao));
        }
    }

    // src/goz/olcu.ts boylar averages encoded RGBA8. The parallel relief
    // pyramid takes each new level from float32, before binary16 conversion.
    IrisLevel* level = &out;
    for (;;) {
        level->yukseklik.resize(Y.size());
        std::transform(Y.begin(), Y.end(), level->yukseklik.begin(), halfRoundTrip);
        const int w = level->w, h = level->h;
        if (w == 1 && h == 1) break;
        const int sx = w > 1 ? 1 : 0, sy = h > 1 ? w : 0;
        IrisLevel next;
        next.w = std::max(1, w / 2);
        next.h = std::max(1, h / 2);
        std::vector<float> reduced(next.w * next.h);
        next.renk.resize(reduced.size() * 4);
        for (int j = 0; j < next.h; ++j) {
            for (int i = 0; i < next.w; ++i) {
                const int o = 2 * (j * w + i), dst = j * next.w + i;
                reduced[dst] = static_cast<float>((double(Y[o]) + Y[o + sx] +
                                                   Y[o + sy] + Y[o + sx + sy]) / 4);
                for (int q = 0; q < 4; ++q) {
                    auto read = [&](int p) { return level->renk[4 * p + q]; };
                    const int sum = read(o) + read(o + sx) + read(o + sy) + read(o + sx + sy);
                    next.renk[4 * dst + q] = static_cast<uint8_t>((sum + 2) >> 2);
                }
            }
        }
        Y = std::move(reduced);
        level = &out.mips.emplace_back(std::move(next));
    }
    return out;
}
} // namespace nobody::eyes
