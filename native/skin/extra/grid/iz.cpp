// src/doku/izler.ts — measured pores, lines and highlights for iz.wgsl.
#include "tables.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <numbers>
#include <string_view>
#include <vector>

namespace nobody::skin::extra {
namespace {
constexpr int GX = 224, GY = 208;
constexpr double X0 = 100, Y0 = 150;
constexpr auto alphabet = [] {
    constexpr std::string_view chars =
        "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    std::array<uint32_t, 256> a{};
    for (uint32_t i = 0; i < chars.size(); ++i)
        a[static_cast<unsigned char>(chars[i])] = i;
    return a;
}();

struct Mark {
    double x, y;
    uint32_t angle, aspect, width, strength, sign;
};

// Each group of four letters encodes a 24-bit record. The low byte
// advances the pen along a row or escapes to a skip/new row.
template<class Emit>
void readMarks(std::string_view text, Emit emit) {
    double x = 0;
    int row = 0;
    auto k = [&](size_t i) { return alphabet[static_cast<unsigned char>(text[i])]; };
    for (size_t i = 0; i + 4 <= text.size(); i += 4) {
        const uint32_t v = k(i) << 18 | k(i + 1) << 12 | k(i + 2) << 6 | k(i + 3);
        const uint32_t dx = v & 255, hi = v >> 8;
        if (dx == 255) {
            if (hi) { x = 0; ++row; }
            else x += 25.5;
            continue;
        }
        x += 0.1 * dx;
        const uint32_t b = hi >> 4, shape = b / 13, axis = shape >> 3;
        emit(Mark{X0 + x, Y0 + 2 * row + 0.125 * (hi & 15) + 0.0625,
                  axis ? (axis - 1) % 12 : 0, axis ? 2 + 2 * ((axis - 1) / 12) : 0,
                  2 * ((shape >> 1) & 3), b % 13, shape & 1});
    }
}

void appendAge(std::vector<uint32_t>& data, std::string_view front, std::string_view side) {
    struct Cell {
        uint32_t count{};
        std::array<uint32_t, 31> marks{};
    };
    std::vector<Cell> cells(GX * GY);
    const auto place = [&](const Mark& m) {
        const double x = m.x - X0, y = m.y - Y0;
        const double a = (m.angle * std::numbers::pi) / 12;
        const double w = 0.1 * std::pow(2.0, 0.36 * m.width);
        const double l = w * std::pow(2.0, 0.36 * m.aspect);
        const double w2 = w * w + 0.04, l2 = l * l + 0.04;
        const double c = std::cos(a), s = std::sin(a), r = 2.1 * std::sqrt(l2) + 0.71;
        const int x0 = std::max(0, int(std::floor(x - r)));
        const int x1 = std::min(GX - 1, int(std::floor(x + r)));
        const int y0 = std::max(0, int(std::floor(y - r)));
        const int y1 = std::min(GY - 1, int(std::floor(y + r)));
        const uint32_t fields = m.angle << 16 | m.aspect << 21 | m.width << 24 |
                                m.strength << 27 | m.sign << 31;
        // JavaScript rounds -0.5 up to zero, including samples on this edge.
        const auto offset = [](double d) {
            const double v = ((d + 2.5) / 6) * 255;
            return v == -0.5 ? 0 : int(std::round(v));
        };
        for (int q = y0; q <= y1; ++q) {
            for (int p = x0; p <= x1; ++p) {
                Cell& cell = cells[q * GX + p];
                if (cell.count == cell.marks.size()) continue;
                const double X = p + 0.5 - x, Y = q + 0.5 - y;
                const double e = std::max(0.0, std::abs(X * c + Y * s) - 0.6);
                const double f = std::max(0.0, std::abs(Y * c - X * s) - 0.6);
                if (e * e / l2 + f * f / w2 >= 4.4) continue;
                const int px = offset(x - p), py = offset(y - q);
                if (px < 0 || py < 0 || px > 255 || py > 255) continue;
                cell.marks[cell.count++] = fields | uint32_t(px) | uint32_t(py) << 8;
            }
        }
    };
    // The order determines which marks survive the 31-entry limit.
    readMarks(front, place);
    readMarks(side, [&](Mark m) {
        place(m);
        m.x = 406 - m.x;
        m.angle = (12 - m.angle) % 12;
        place(m);
    });
    const auto base = data.size();
    data.resize(base + cells.size());
    uint32_t first = 0;
    for (size_t i = 0; i < cells.size(); ++i) {
        const auto& cell = cells[i];
        data[base + i] = first << 8 | cell.count;
        data.insert(data.end(), cell.marks.begin(), cell.marks.begin() + cell.count);
        first += cell.count;
    }
}
} // namespace

void appendIz(std::vector<uint32_t>& data) {
    // Offsets are measured in words relative to the two-age directory.
    const auto base = data.size();
    data.resize(base + 2);
    data[base] = 2;
    appendAge(data, tables::doku_izler_IZ24, tables::doku_izler_IY24);
    data[base + 1] = static_cast<uint32_t>(data.size() - base);
    appendAge(data, tables::doku_izler_IZ08, tables::doku_izler_IY08);
}
} // namespace nobody::skin::extra
