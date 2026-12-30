#include "knit.hpp"
#include "kalip.hpp"

#include <algorithm>
#include <numbers>

namespace nobody::body {
namespace {

// src/giysi/orgu.wgsl: one 256 x 256 periodic tile for each fabric.
constexpr int size = 256;
constexpr int lastLevel = 8;
constexpr float pi = std::numbers::pi_v<float>;
struct Point { float x, y, z; };
struct Yarn { float height, tx, ty; };

struct Tile {
    float width, height, radius;
    bool rib;
    std::array<std::vector<Knit>, lastLevel + 1> mips;

    explicit Tile(const Orgu& cloth)
        : width(float(cloth.en) * (cloth.ribana ? 2.f : 1.f)),
          height(float(cloth.boy)), radius(float(cloth.ip)), rib(cloth.ribana != 0) {
        const float spacing = float(cloth.en);
        const float base = -0.9f * radius * 2.f - (rib ? 0.25f * spacing : 0.f);
        std::vector<Yarn> yarn(size * size, {base, 1.f, 0.f});
        // Rasterize in the shader's j,i,k order, so overlapping stitches
        // choose the same uppermost strand even when their heights tie.
        for (int j = -2; j <= 3; ++j) {
            for (int i = -1; i <= 2; ++i) {
                Point a = axis(0.f, i, j, spacing);
                for (int k = 1; k <= 48; ++k) {
                    const Point b = axis(float(k) / 48.f * 2.f * pi, i, j, spacing);
                    segment(yarn, a, b, k, cloth.kat > 1);
                    a = b;
                }
            }
        }
        slopes(yarn);
        reduce();
    }

    Point axis(float t, int i, int j, float w) const {
        const float sign = rib && (i & 1) ? -1.f : 1.f;
        const float offset = rib ? (sign > 0.f ? 0.12f : -0.34f) * w : 0.f;
        const float h = 0.5f * height + 1.75f * radius;
        return {
            (float(i) + t / (2.f * pi)) * w + 0.24f * w * std::sin(2.f * t),
            float(j) * height + h * std::cos(t),
            offset - sign * 0.95f * radius * std::cos(2.f * t)
        };
    }

    void segment(std::vector<Yarn>& yarn, Point a, Point b, int k, bool twisted) const {
        // Only visit texel centres inside the segment bounds inflated by
        // one yarn radius. The distance test is still the shader's r < 1.
        const int x0 = std::max(0, int(std::floor((std::min(a.x, b.x) - radius) * size / width)));
        const int x1 = std::min(size, int(std::ceil((std::max(a.x, b.x) + radius) * size / width)));
        const int y0 = std::max(0, int(std::floor((std::min(a.y, b.y) - radius) * size / height)));
        const int y1 = std::min(size, int(std::ceil((std::max(a.y, b.y) + radius) * size / height)));
        if (x0 >= x1 || y0 >= y1) return;
        const Point e{b.x - a.x, b.y - a.y, b.z - a.z};
        const float den = std::max(e.x * e.x + e.y * e.y, 1e-9f);
        const float ex = e.x + 1e-6f, len = std::sqrt(ex * ex + e.y * e.y);
        const float tx = ex / len, ty = e.y / len;
        for (int y = y0; y < y1; ++y) {
            const float v = (float(y) + 0.5f) / size * height;
            for (int x = x0; x < x1; ++x) {
                const float u = (float(x) + 0.5f) / size * width;
                const float t = std::clamp(((u - a.x) * e.x + (v - a.y) * e.y) / den, 0.f, 1.f);
                const float dx = u - (a.x + t * e.x), dy = v - (a.y + t * e.y);
                const float r = std::sqrt(dx * dx + dy * dy) / radius;
                if (r >= 1.f) continue;
                float z = a.z + t * e.z + radius * 0.8f * std::sqrt(1.f - r * r);
                if (twisted) {
                    const float s = std::clamp((dy * tx - dx * ty) / radius, -1.f, 1.f);
                    const float phase = (float(k) + t) / 48.f * 2.f * pi * 2.f;
                    z += 0.16f * radius * (std::cos(2.f * std::asin(s) * 1.4f + phase) - 0.4f);
                }
                auto& strand = yarn[y * size + x];
                if (z > strand.height) strand = {z, tx, ty};
            }
        }
    }

    void slopes(const std::vector<Yarn>& yarn) {
        const float mmX = width / size, mmY = height / size;
        const auto at = [&](int x, int y) -> float {
            return yarn[(y & (size - 1)) * size + (x & (size - 1))].height;
        };
        // Occlusion probes share the same 12 rays and 10 distances at every pixel.
        struct Probe { int dx, dy; float rr; };
        std::array<std::array<Probe, 10>, 12> rays;
        for (int a = 0; a < 12; ++a) {
            const float theta = float(a) * pi / 6.f;
            for (int k = 1; k <= 10; ++k) {
                const float r = 0.03f * radius / 0.118f * float(k);
                rays[a][k - 1] = {
                    int(std::nearbyint(std::cos(theta) * r / mmX)),
                    int(std::nearbyint(std::sin(theta) * r / mmY)), r * r
                };
            }
        }
        auto& texels = mips[0];
        texels.resize(size * size);
        for (int y = 0; y < size; ++y) {
            for (int x = 0; x < size; ++x) {
                const auto [z, tx, ty] = yarn[y * size + x];
                float sx = 0, sy = 0;
                for (int k = 1; k <= 4; ++k) {
                    sx += (at(x + k, y) - at(x - k, y)) / (2.f * mmX);
                    sy += (at(x, y + k) - at(x, y - k)) / (2.f * mmY);
                }
                sx = std::clamp(sx / 10.f, -2.2f, 2.2f);
                sy = std::clamp(sy / 10.f, -2.2f, 2.2f);
                float visibility = 0;
                for (const auto& ray : rays) {
                    float horizon = 0;
                    for (const auto [dx, dy, rr] : ray) {
                        const float h = at(x + dx, y + dy) - z;
                        horizon = std::max(horizon, h / std::sqrt(h * h + rr));
                    }
                    visibility += 1.f - horizon;
                }
                auto& texel = texels[y * size + x];
                texel.g = {sx, sy, std::clamp((z + 0.25f) / 0.6f, 0.f, 1.f), visibility / 12.f};
                texel.b = {sx * sx, sy * sy, tx * tx - ty * ty, 2.f * tx * ty};
                for (float& channel : texel.g) channel = fabricHalf(channel);
                for (float& channel : texel.b) channel = fabricHalf(channel);
            }
        }
    }

    void reduce() {
        // Both RGBA16F layers are independently averaged, preserving E[s²].
        for (int l = 1; l <= lastLevel; ++l) {
            const int n = size >> l;
            const auto& src = mips[l - 1];
            auto& dst = mips[l];
            dst.resize(n * n);
            for (int y = 0; y < n; ++y) {
                for (int x = 0; x < n; ++x) {
                    const int k = 2 * x + 4 * y * n;
                    auto& d = dst[x + n * y];
                    for (auto layer : {&Knit::g, &Knit::b}) {
                        for (int c = 0; c < 4; ++c) {
                            (d.*layer)[c] = fabricHalf(0.25f * (
                                (src[k].*layer)[c] + (src[k + 1].*layer)[c] +
                                (src[k + 2 * n].*layer)[c] + (src[k + 2 * n + 1].*layer)[c]));
                        }
                    }
                }
            }
        }
    }

    static Knit mix(const Knit& a, const Knit& b, float t) {
        Knit z;
        for (int c = 0; c < 4; ++c) {
            z.g[c] = (1.f - t) * a.g[c] + t * b.g[c];
            z.b[c] = (1.f - t) * a.b[c] + t * b.b[c];
        }
        return z;
    }

    Knit bilinear(int level, float u, float v) const {
        const int n = size >> level;
        const auto& texels = mips[level];
        auto at = [&](int i, int j) -> const Knit& {
            return texels[(i & (n - 1)) + n * (j & (n - 1))];
        };
        const float x = u * float(n) - 0.5f, y = v * float(n) - 0.5f;
        const int i = int(std::floor(x)), j = int(std::floor(y));
        const float a = x - float(i), b = y - float(j);
        return mix(mix(at(i, j), at(i + 1, j), a),
                   mix(at(i, j + 1), at(i + 1, j + 1), a), b);
    }

    Knit sample(float x, float y, float fx, float fy) const {
        // textureSampleGrad at the supplied axial footprint. As in ek.ts,
        // repeat at tile edges and allow up to eight anisotropic taps.
        const float u = x / width, v = y / height;
        const float du = 0.85f * std::abs(fx) / width, dv = 0.85f * std::abs(fy) / height;
        const float major = std::max(du, dv) * size, minor = std::min(du, dv) * size;
        const int taps = int(std::ceil(std::clamp(major / std::max(1.f, minor), 1.f, 8.f)));
        const float lod = std::log2(std::max({1.f, minor, major / float(taps)}));
        if (lod >= lastLevel) return mips[lastLevel][0];
        const int level = int(lod);
        Knit result{};
        for (int t = 0; t < taps; ++t) {
            const float along = (float(t) + 0.5f) / float(taps) - 0.5f;
            const float s = u + (du > dv ? along * du : 0.f);
            const float r = v + (du > dv ? 0.f : along * dv);
            const auto sample = mix(bilinear(level, s, r), bilinear(level + 1, s, r), lod - float(level));
            for (int c = 0; c < 4; ++c) {
                result.g[c] += sample.g[c] / float(taps);
                result.b[c] += sample.b[c] / float(taps);
            }
        }
        return result;
    }
};
} // namespace

Knit sampleKnit(bool collar, float x, float y, float fx, float fy) {
    static const Tile main(TISORT.govde), welt(TISORT.ribana);
    return (collar ? welt : main).sample(x, y, fx, fy);
}
} // namespace nobody::body
