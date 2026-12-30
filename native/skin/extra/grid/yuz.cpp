#include "tables.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <string_view>
#include <vector>

namespace nobody::skin::extra {
namespace {
// See src/doku/yuzcizgi90.ts and src/doku/yuz90.wgsl. The cell coordinates
// are millimetres in the 400 mm UV square, measured on the age-90 portrait.
constexpr int x0 = 100, y0 = 150, gx = 224, gy = 208;
constexpr double thinScale = 0.45, tipRadius = 0.09, reach = 1.2;
constexpr double shortLimit = 5, longLimit = 10, endpointRange = 1.6;

struct Point { double x, y, strength; };
struct Curve {
    std::vector<Point> points;
    double width, length;
};
struct Segment {
    Point a, b;
    double wa, wb;
    uint32_t crease;
};

std::vector<Curve> readCurves(std::string_view text) {
    constexpr std::string_view alphabet =
        "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    std::array<int, 256> values{};
    for (int j = 0; j < 64; ++j) values[static_cast<unsigned char>(alphabet[j])] = j;
    const auto k = [&](size_t i) { return values[static_cast<unsigned char>(text.at(i))]; };
    const auto strength = [](int h) { return h ? 0.004 * std::pow(64., h / 63.) : 0.; };

    std::vector<Curve> curves;
    for (size_t i = 0; i + 7 <= text.size();) {
        double x = x0 + gx * (k(i) * 64 + k(i + 1) + 0.5) / 4096;
        double y = y0 + gy * (k(i + 2) * 64 + k(i + 3) + 0.5) / 4096;
        const int n = k(i + 4);
        const double scale = k(i + 5) / 63.;
        auto& curve = curves.emplace_back();
        curve.width = 0.05 + 1.6 * (scale * scale);
        curve.length = 0;
        auto& q = curve.points;
        q.reserve(n + 1);
        q.push_back({x, y, strength(k(i + 6))});
        i += 7;
        int e = 0;
        for (int j = 0; j < n; ++j) {
            x += 0.08 * (k(i++) - 31);
            y += 0.08 * (k(i++) - 31);
            curve.length += std::hypot(x - q[j].x, y - q[j].y);
            q.push_back({x, y, 0});
            if (j % 2 || j == n - 1) {
                const double b = strength(k(i++)), a = q[e].strength;
                for (int m = e + 1; m <= j + 1; ++m)
                    q[m].strength = a + (b - a) * (m - e) / (j + 1 - e);
                e = j + 1;
            }
        }
    }
    return curves;
}

std::vector<Segment> makeSegments(std::vector<Curve> curves) {
    std::vector<Point> longPoints;
    for (const auto& c : curves)
        if (c.length >= longLimit)
            longPoints.insert(longPoints.end(), c.points.begin(), c.points.end());
    const auto connected = [&](Point r) {
        return std::any_of(longPoints.begin(), longPoints.end(), [&](Point u) {
            return std::hypot(u.x - r.x, u.y - r.y) < endpointRange;
        });
    };

    std::vector<Segment> segments;
    for (auto& [q, width, length] : curves) {
        const size_t n = q.size() - 1;
        const auto& o = q[n / 2];
        // Fade isolated short lines on the forehead, temples and below the lips.
        if (length < longLimit && (o.y > 286 || (o.y < 186 && std::abs(o.x - 200) < 45))
            && !connected(q.front()) && !connected(q.back())) {
            const double t = (length - shortLimit) / (longLimit - shortLimit);
            if (t <= 0) continue;
            for (auto& r : q) r.strength *= t;
        }
        double peak = 1e-4;
        for (const auto& r : q) peak = std::max(peak, r.strength);
        const double t = std::clamp((width - 0.38) / 0.17, 0., 1.);
        const double blend = t * t * (3 - 2 * t);
        const double base = width * (thinScale + (1 - thinScale) * blend);
        const auto radius = [&](Point p) { return std::max(tipRadius, base * (0.5 + 0.5 * p.strength / peak)); };
        const auto add = [&](Point a, Point b) {
            segments.push_back({a, b, radius(a), radius(b), uint32_t(blend > 0.5)});
        };
        for (size_t j = 0; j < n; ++j) {
            const auto a = q[j], b = q[j + 1];
            if (std::hypot(b.x - a.x, b.y - a.y) < 0.7) {
                add(a, b);
                continue;
            }
            const auto c = q[j ? j - 1 : 0], d = q[std::min(n, j + 2)];
            const Point mid{(9 * (a.x + b.x) - c.x - d.x) / 16,
                            (9 * (a.y + b.y) - c.y - d.y) / 16,
                            0.5 * (a.strength + b.strength)};
            add(a, mid);
            add(mid, b);
        }
    }
    return segments;
}

template<class Visit>
void visitCells(const std::vector<Segment>& segments, Visit visit) {
    for (uint32_t i = 0; i < segments.size(); ++i) {
        const auto& s = segments[i];
        const double ax = s.a.x - x0, ay = s.a.y - y0, bx = s.b.x - x0, by = s.b.y - y0;
        const double dx = bx - ax, dy = by - ay;
        const double l2 = dx * dx + dy * dy;
        const double radius = std::max(reach, 2.2 * std::max(s.wa, s.wb));
        const int loY = std::max(0, int(std::floor(std::min(ay, by) - radius)));
        const int hiY = std::min(gy - 1, int(std::floor(std::max(ay, by) + radius)));
        const int loX = std::max(0, int(std::floor(std::min(ax, bx) - radius)));
        const int hiX = std::min(gx - 1, int(std::floor(std::max(ax, bx) + radius)));
        for (int y = loY; y <= hiY; ++y) for (int x = loX; x <= hiX; ++x) {
            const double u = x + 0.5 - ax, v = y + 0.5 - ay;
            const double t = std::clamp((u * dx + v * dy) / (l2 ? l2 : 1e-9), 0., 1.);
            if (std::hypot(u - t * dx, v - t * dy) < radius + 0.6) visit(y * gx + x, i);
        }
    }
}
} // namespace

void appendYuz(std::vector<uint32_t>& data) {
    const auto segments = makeSegments(readCurves(tables::doku_yuzcizgi90_CIZGI_YUZ));
    if (segments.size() > 65536) throw std::length_error("Age-90 line index exceeds 16 bits");
    std::vector<uint32_t> count(gx * gy), first(gx * gy), written(gx * gy);
    visitCells(segments, [&](int cell, uint32_t) { ++count[cell]; });
    uint32_t total = 0;
    for (int cell = 0; cell < gx * gy; ++cell) {
        count[cell] = std::min(255u, count[cell]);
        first[cell] = total;
        total += count[cell];
    }
    // Relative word offsets, cell headers, packed index pairs, three words per segment.
    const size_t base = data.size(), headers = base + 2, ids = headers + gx * gy;
    const size_t records = ids + ((total + 1) >> 1);
    data.resize(records + 3 * segments.size());
    data[base] = uint32_t(records - base);
    data[base + 1] = uint32_t(data.size() - base);
    for (int cell = 0; cell < gx * gy; ++cell) data[headers + cell] = (first[cell] << 8) | count[cell];
    visitCells(segments, [&](int cell, uint32_t i) {
        if (written[cell] >= count[cell]) return;
        const uint32_t j = first[cell] + written[cell]++;
        data[ids + (j >> 1)] |= i << (16 * (j & 1));
    });
    const auto u16 = [](double x) { return uint32_t(std::round(std::clamp(x, 0., 400.) / 400 * 65535)); };
    const auto u8 = [](double x) { return uint32_t(std::round(std::clamp(x, 0., 1.) * 255)); };
    for (size_t i = 0; i < segments.size(); ++i) {
        const auto& s = segments[i];
        const size_t q = records + 3 * i;
        data[q] = u16(s.a.x) | (u16(s.a.y) << 16);
        data[q + 1] = u16(s.b.x) | (u16(s.b.y) << 16);
        data[q + 2] = u8(s.a.strength / 0.5) | (u8(s.b.strength / 0.5) << 8)
            | (uint32_t(std::round(std::min(1., s.wa / 1.6) * 127)) << 16)
            | (s.crease << 23) | (u8(s.wb / 1.6) << 24);
    }
}
} // namespace nobody::skin::extra
