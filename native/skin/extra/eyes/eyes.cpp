// src/goz/cevre_izgara.ts and src/goz/cevre.ts
#include "eyes.hpp"
#include "head/head.hpp"
#include "tables.hpp"

#include <numbers>
#include <optional>

namespace nobody::skin::extra {
namespace {
constexpr int GX = 48, GY = 32, area = GX * GY;
constexpr int cells = 16 * 12;
constexpr double pi = std::numbers::pi;
using Sample = std::function<V3(double, double)>;
using Grid = std::vector<std::optional<V3>>;

// These are the sampling boxes from cevre_izgara, distinct from both the
// integer measurement boxes below and the larger draw boxes in cevre_yer.
constexpr double origins[2][2] = {{0.3105, 0.606}, {0.5085, 0.601}};
constexpr double width = 0.178, height = 0.12;

double distance(const V3& p, const V3& q) {
    return head::hypot3(p[0] - q[0], p[1] - q[1], p[2] - q[2]);
}

bool separate(const V3& p, const V3& q) {
    return std::abs(p[0] - q[0]) + std::abs(p[1] - q[1]) + std::abs(p[2] - q[2]) > 0.02;
}

std::optional<V3> sampleCell(const Sample& yer, double u0, double v0, int i, int j) {
    constexpr double h = 1.0 / 1024;
    V3 sum{};
    int count = 0;
    for (int q = 0; q < 9; ++q) {
        const double u = u0 + (i + (0.5 + q % 3) / 3) / GX * width;
        const double v = v0 + (j + (0.5 + q / 3) / 3) / GY * height;
        const auto p = yer(u, v);
        // Repeated neighbouring positions are samples off the UV island.
        if (p[2] > 40 && separate(p, yer(u + h, v)) && separate(p, yer(u, v + h)) &&
            separate(p, yer(u - h, v)) && separate(p, yer(u, v - h))) {
            for (int e = 0; e < 3; ++e) sum[e] += p[e];
            ++count;
        }
    }
    if (count <= 7) return std::nullopt;
    for (double& v : sum) v /= count;
    return sum;
}

// Project two valid neighbours across the eyelid gap in each direction.
// A round can only read the preceding round, as in Array.map.
void extendGrid(Grid& points) {
    constexpr int directions[4][2] = {{1, 0}, {-1, 0}, {0, 1}, {0, -1}};
    for (int pass = 0; pass < GX; ++pass) {
        Grid next = points;
        bool changed = false;
        for (int q = 0; q < area; ++q) {
            if (points[q]) continue;
            V3 sum{};
            int count = 0;
            for (const auto& [dx, dy] : directions) {
                const int x = q % GX + 2 * dx, y = q / GX + 2 * dy;
                if (x < 0 || x >= GX || y < 0 || y >= GY) continue;
                const auto& r = points[q + dx + dy * GX];
                const auto& s = points[x + GX * y];
                if (!r || !s) continue;
                for (int e = 0; e < 3; ++e) sum[e] += 2 * (*r)[e] - (*s)[e];
                ++count;
            }
            if (!count) continue;
            for (double& v : sum) v /= count;
            next[q] = sum;
            changed = true;
        }
        if (!changed) break;
        points.swap(next);
    }
}

// A straight chord misses folded surface length. Carry the extra length in
// a perpendicular coordinate above the lid and smooth it across columns.
std::array<float, area> lidFold(const Sample& yer, const Grid& points, double u0,
                                double v0, int middle) {
    std::array<float, area> extra{};
    for (int i = 0; i < GX; ++i) {
        double total = 0;
        const double u = u0 + ((i + 0.5) / GX) * width;
        for (int j = middle; j < GY; ++j) {
            const auto& a = points[(j - 1) * GX + i];
            const auto& b = points[j * GX + i];
            double length = 0;
            auto last = yer(u, v0 + ((j - 0.5) / GY) * height);
            for (int k = 1; k <= 4; ++k) {
                const auto p = yer(u, v0 + ((j - 0.5 + k / 4.0) / GY) * height);
                const double d = distance(p, last);
                length += d > 4 ? 0 : d;
                last = p;
            }
            const double chord = (a && b) ? distance(*b, *a) : 1e9;
            if (length > 1.25 * chord) total += std::sqrt(length * length - chord * chord);
            extra[j * GX + i] = float(total);
        }
    }
    for (int pass = 0; pass < 2; ++pass) {
        const auto prev = extra;
        for (int q = 0; q < area; ++q) {
            const int i = q % GX;
            extra[q] = float((prev[i ? q - 1 : q] + 2.0 * prev[q] + prev[i < GX - 1 ? q + 1 : q]) / 4);
        }
    }
    return extra;
}

std::vector<float> cevreIzgara(const Sample& yer) {
    std::vector<float> result(2 * area * 3);
    for (int g = 0; g < 2; ++g) {
        const auto& [u0, v0] = origins[g];
        Grid points(area);
        int rowSum = 0, count = 0;
        for (int j = 0; j < GY; ++j) for (int i = 0; i < GX; ++i) {
            auto& point = points[j * GX + i];
            point = sampleCell(yer, u0, v0, i, j);
            if (!point && i > 0.3 * GX && i < 0.7 * GX && j > 0.35 * GY && j < 0.8 * GY) {
                rowSum += j;
                ++count;
            }
        }
        const int middle = int(std::round(count > 6 ? double(rowSum) / count : 0.6 * GY));
        extendGrid(points);
        const auto extra = lidFold(yer, points, u0, v0, middle);
        for (int q = 0; q < area; ++q) {
            const auto& p = points[q];
            const int k = 3 * (g * area + q);
            result[k] = float(p ? (*p)[0] : (q % GX + 0.5) * 1.5);
            result[k + 1] = float(p ? (*p)[1] : (q / GX + 0.5) * 1.5);
            result[k + 2] = float(p ? (*p)[2] + extra[q] : 0);
        }
    }
    return result;
}

// Each stroke uses a five-character (30 bit) record. The characters also
// encode cell counts, so the tables must be read as individual six-bit codes.
int digit(char c) {
    constexpr std::string_view alphabet = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    const auto i = alphabet.find(c);
    if (i == std::string_view::npos) throw std::runtime_error("Invalid cevre digit");
    return int(i);
}

constexpr double boxes[2][4] = {{1272, 2482, 729, 492}, {2083, 2462, 729, 491}};
constexpr double amplitudes[2][3] = {{0.4531, 1.2156, 0.1745}, {0.446, 1.353, 0.1746}};
constexpr double sizes[2][16][2] = {
    {{0.1, 0.5}, {0.1, 1.1}, {0.1, 2.2}, {0.16, 0.8}, {0.16, 1.7}, {0.16, 3.4},
     {0.26, 0.9}, {0.26, 2}, {0.26, 4.2}, {0.42, 1.4}, {0.42, 3}, {0.42, 6.5},
     {0.7, 2}, {0.7, 5}, {1.15, 3}, {1.15, 7}},
    {{0.55, 1.5}, {0.55, 3.5}, {0.55, 6}, {0.8, 2.1}, {0.8, 4.5}, {2.4, 6.2},
     {1, 2.6}, {1, 5.5}, {1, 9}, {1.8, 4.7}, {1.8, 9}, {1.8, 15}, {3, 7.8},
     {3, 14}, {5, 13}, {5, 22}}
};

std::vector<float> strokes(int type) {
    std::vector<float> result;
    for (int g = 0; g < 2; ++g) {
        const auto& [x0, y0, w, h] = boxes[g];
        const auto t = tables::goz_cevre_tablo_CEVRE[3 * g + type];
        size_t index = cells;
        for (int cell = 0; cell < cells; ++cell) {
            for (int n = digit(t.at(cell)); n > 0; --n) {
                int v = 0;
                for (int i = 0; i < 5; ++i) v = v * 64 + digit(t.at(index++));
                auto read = [&](int bits) {
                    const int r = v & ((1 << bits) - 1);
                    v >>= bits;
                    return r;
                };
                auto amplitude = [&] {
                    const int q = read(5) - 15;
                    return (q < 0 ? -1.0 : 1.0) * std::pow(std::abs(q) / 15.0, 1.6) * amplitudes[g][type];
                };
                const double b2 = amplitude(), b1 = amplitude();
                const auto& [sigma, halfLength] = sizes[type][read(4)];
                const double angle = (read(6) / 64.0) * pi;
                const int y = read(5), x = read(5);
                result.insert(result.end(), {
                    float((x0 + ((cell % 16 + (x + 0.5) / 32) * w) / 16) * 400 / 4096),
                    float((y0 + ((cell / 16 + (y + 0.5) / 32) * h) / 12) * 400 / 4096),
                    float(std::cos(angle)), float(std::sin(angle)), float(sigma), float(halfLength),
                    float(b1), float(b2)
                });
            }
        }
        if (index != t.size()) throw std::runtime_error("Inconsistent cevre stroke table");
    }
    if (result.empty()) result.resize(8);
    return result;
}
} // namespace

Cevre cevre(const Sample& yer) {
    const auto grid = cevreIzgara(yer);
    // vec4 offsets match CI in src/goz/cevre.wgsl.
    constexpr int boxesStart = 2 * cells, gridStart = boxesStart + 2;
    constexpr int scratches = gridStart + 2 * area, lids = scratches + 2 * cells;
    std::vector<float> data(4 * (lids + 2 * area));
    for (int g = 0; g < 2; ++g) {
        const auto t = tables::goz_cevre_tablo_CEVRE[3 * g + 2];
        const auto lid = tables::goz_cevre_kapak_tablo_CEVRE_KAPAK[g];
        const int stride = int(t.size() / cells);
        std::array<double, cells> size{};
        for (int i = 0; i < cells; ++i) {
            auto read = [&](int r) { return r < stride ? digit(t.at(stride * i + r)) : 32; };
            const double angle = (read(1) / 16.0) * pi, stretch = 1 + read(2) / 40.0;
            size[i] = 0.35 + (read(4) / 63.0) * 0.85;
            const int k = 4 * (cells * g + i);
            data[k] = float((read(0) / 63.0) * amplitudes[g][2]);
            data[k + 1] = float(stretch * std::cos(angle));
            data[k + 2] = float(stretch * std::sin(angle));
            data[k + 3] = float(read(3) / 63.0);
            data[4 * scratches + k] = float(read(5) / 42.0);
            data[4 * scratches + k + 1] = float((read(6) - 32) / 50.0);
            data[4 * scratches + k + 2] = float((read(7) - 32) / 50.0);
        }
        for (int i = 0; i < 4; ++i) data[4 * (boxesStart + g) + i] = float(boxes[g][i] / 4096);
        for (int j = 0; j < GY; ++j) for (int i = 0; i < GX; ++i) {
            const double x = std::clamp((i + 0.5) / GX * 16 - 0.5, 0.0, 14.99);
            const double y = std::clamp((j + 0.5) / GY * 12 - 0.5, 0.0, 10.99);
            const double f = x - int(x), h = y - int(y);
            const int k = 16 * int(y) + int(x), o = g * area + j * GX + i;
            const double s = (size[k] * (1 - f) + size[k + 1] * f) * (1 - h)
                           + (size[k + 16] * (1 - f) + size[k + 17] * f) * h;
            for (int e = 0; e < 3; ++e) data[4 * (gridStart + o) + e] = grid[3 * o + e];
            data[4 * (gridStart + o) + 3] = float(s);
            data[4 * (lids + o)] = float((digit(lid.at(j * GX + i)) % 32) / 31.0);
        }
    }
    return {strokes(0), strokes(1), std::move(data)};
}

std::vector<uint8_t> cevreYas(double age) {
    const auto w = head::agirlik(age);
    const double weights[] = {w[0], w[1], w[3]};
    std::vector<uint8_t> result(4 * 2 * cells);
    for (int g = 0; g < 2; ++g) for (int i = 0; i < cells; ++i) {
        const int k = 4 * (cells * g + i);
        V3 v{};
        for (int y = 0; y < 3; ++y) {
            if (weights[y] == 0) continue;
            const auto t = tables::goz_cevre_yas_tablo_CEVRE_YAS[2 * y + g];
            for (int c = 0; c < 3; ++c) {
                double q = (digit(t.at(cells * c + i)) - 31) / 31.0;
                if (y < 2 && c < 2 && i / 16 >= 7 && i / 16 <= 9) {
                    const double gain = i / 16 == 7 ? 0.6 : 1;
                    q += gain * std::clamp((5.8 - std::abs(i % 16 - 8)) / 2, 0.0, 1.0) * (c ? -0.08 : -0.06);
                }
                v[c] += weights[y] * q;
            }
        }
        for (int c = 0; c < 3; ++c) result[k + c] = uint8_t(std::clamp(std::round(128 + 127 * v[c]), 0.0, 255.0));
        result[k + 3] = 255;
    }
    return result;
}

std::vector<uint8_t> cevreKivrim(double age) {
    const auto w = head::agirlik(age);
    const double weights[] = {w[0], w[1], w[3]};
    std::vector<uint8_t> result(4 * 2 * GX);
    for (int g = 0; g < 2; ++g) for (int i = 0; i < GX; ++i) {
        double v = 0, sum = 0, strength = 0;
        for (int y = 0; y < 3; ++y) {
            const auto t = tables::goz_cevre_kivrim_tablo_CEVRE_KIVRIM[2 * y + g];
            auto q = [&](int r) { return digit(t.at(3 * i + r)); };
            v += (weights[y] + 1e-6) * (q(0) * 64 + q(1));
            sum += weights[y] + 1e-6;
            strength += (weights[y] * q(2)) / 63;
        }
        const int e = int(std::round((v / sum / 4095) * 65535)), k = 4 * (GX * g + i);
        result[k] = uint8_t(e >> 8);
        result[k + 1] = uint8_t(e & 255);
        result[k + 2] = uint8_t(std::round(255 * std::min(1.0, strength)));
        result[k + 3] = 255;
    }
    return result;
}
} // namespace nobody::skin::extra
