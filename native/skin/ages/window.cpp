#include "skin/ages/window.hpp"
#include "head/head.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

namespace nobody::skin::ages {
namespace {
struct Window {
    double scale, x0, y0;
    int width, height;
};
constexpr Window face{400, 104, 146, 200, 216};
constexpr Window dome{256, 0.625, 0.625, 256, 256};

// Sample each triangle on the UV grid in draw order. As in pencere(), later
// triangles own shared boundary texels. Arithmetic is double up to each store.
std::vector<float> pencere(const Kafa& mesh, const std::vector<float>& position, Window p) {
    const int W = p.width, H = p.height;
    std::vector<float> out(3 * W * H);
    std::vector<uint8_t> filled(W * H);
    const auto& uv = mesh.uv;
    for (size_t t = 0; t < mesh.ucgen.size(); t += 3) {
        const auto i = mesh.ucgen[t], j = mesh.ucgen[t + 1], k = mesh.ucgen[t + 2];
        const double ax = uv[2*i] * p.scale - p.x0, ay = uv[2*i + 1] * p.scale - p.y0;
        const double bx = uv[2*j] * p.scale - p.x0, by = uv[2*j + 1] * p.scale - p.y0;
        const double cx = uv[2*k] * p.scale - p.x0, cy = uv[2*k + 1] * p.scale - p.y0;
        const int x0 = std::max(0, int(std::ceil(std::min({ax, bx, cx}))));
        const int x1 = std::min(W - 1, int(std::floor(std::max({ax, bx, cx}))));
        const int y0 = std::max(0, int(std::ceil(std::min({ay, by, cy}))));
        const int y1 = std::min(H - 1, int(std::floor(std::max({ay, by, cy}))));
        if (x0 > x1 || y0 > y1) continue;
        const double area = (bx - ax) * (cy - ay) - (cx - ax) * (by - ay);
        if (std::abs(area) < 1e-9) continue;
        for (int y = y0; y <= y1; ++y) for (int x = x0; x <= x1; ++x) {
            const double u = ((x - ax) * (cy - ay) - (cx - ax) * (y - ay)) / area;
            const double v = ((bx - ax) * (y - ay) - (x - ax) * (by - ay)) / area;
            const double w = 1 - u - v;
            if (u < -1e-6 || v < -1e-6 || w < -1e-6) continue;
            const int q = y * W + x;
            for (int c = 0; c < 3; ++c)
                out[3*q + c] = float(1000 * (w * position[3*i + c] + u * position[3*j + c]
                                             + v * position[3*k + c]));
            filled[q] = 1;
        }
    }

    // Expand one ring per pass. Delaying the flags prevents new texels being
    // used as neighbours within the same pass, including along narrow seams.
    std::vector<int> pending, ready;
    for (int q = 0; q < W*H; ++q) if (!filled[q]) pending.push_back(q);
    for (int pass = 0; pass < 12 && !pending.empty(); ++pass) {
        ready.clear();
        size_t remaining = 0;
        for (int q : pending) {
            const int x = q % W, y = q / W;
            std::array<double, 3> sum{};
            int count = 0;
            for (int r : {x + 1 < W ? q + 1 : -1, x ? q - 1 : -1,
                          y + 1 < H ? q + W : -1, y ? q - W : -1}) {
                if (r < 0 || !filled[r]) continue;
                ++count;
                for (int c = 0; c < 3; ++c) sum[c] += out[3*r + c];
            }
            if (count) {
                for (int c = 0; c < 3; ++c) out[3*q + c] = float(sum[c] / count);
                ready.push_back(q);
            } else {
                pending[remaining++] = q;
            }
        }
        pending.resize(remaining);
        for (int q : ready) filled[q] = 1;
    }
    return out;
}
} // namespace

std::vector<uint32_t> yasYuzeyleri(const Kafa& base58) {
    const auto offsets = head::yasAlan();
    const auto n = base58.konum.size();
    if (n == 0 || n * 3 != offsets.size() || base58.uv.size() * 3 != n * 2 ||
        base58.ucgen.size() % 3 != 0)
        throw std::invalid_argument("Age surface windows require the original drawing mesh");

    const auto T = pencere(base58, base58.konum, dome);
    constexpr int M = dome.width, W = face.width, H = face.height;
    std::vector<uint32_t> packed(2 * W * H);
    std::vector<float> position(n);
    for (int age = 0; age < 2; ++age) {
        for (size_t i = 0; i < n; ++i)
            position[i] = float(double(base58.konum[i]) + offsets[n * age + i]);
        const auto O = pencere(base58, position, face);
        for (int y = 0; y < H; ++y) for (int x = 0; x < W; ++x) {
            const double gx = std::min(M - 1.001, ((face.x0 + x) / face.scale) * M - dome.x0);
            const double gy = std::min(M - 1.001, ((face.y0 + y) / face.scale) * M - dome.y0);
            const int a = int(std::floor(gx)), b = int(std::floor(gy));
            const double fx = gx - a, fy = gy - b;
            const int q = 3 * (b*M + a), r = y*W + x;
            uint32_t word = 0;
            for (int c = 0; c < 3; ++c) {
                const double t =
                    (T[q+c] * (1-fx) + T[q+3+c] * fx) * (1-fy) +
                    (T[q+3*M+c] * (1-fx) + T[q+3*M+3+c] * fx) * fy;
                // Math.round resolves negative ties toward positive infinity.
                const double d = std::floor((O[3*r+c] - t) / 0.05 + 0.5);
                word |= uint32_t(std::clamp(d, -512.0, 511.0) + 512) << (10*c);
            }
            packed[age*W*H + r] = word;
        }
    }
    return packed;
}
} // namespace nobody::skin::ages
