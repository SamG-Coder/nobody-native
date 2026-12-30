#include "hair.hpp"
#include "yon.hpp"
#include <stdexcept>

namespace nobody::hair {
namespace {
// src/kil/tutam.ts. The density profiles give hairs/cm² versus distance in mm
// behind the hairline. The first is the original distribution before thinning.
constexpr double measured[] = {-12,25, -4,55, 4,95, 12,140, 22,170, 40,240};
constexpr double target[] = {-14,5, -4,26, 4,52, 12,82, 24,120, 40,190, 60,260};
constexpr double frontLength = 3.7, crownLength = 4.8, patchFraction = 0.35;
constexpr double sideSpacing = 1.6;

double smooth(double a, double b, double v) {
    const double t = kis((v - a) / (b - a), 0, 1);
    return t * t * (3 - 2 * t);
}

// Math.round ties toward +infinity, including for negative rotation angles.
int jsRound(double v) {
    const double lower = std::floor(v);
    return int(lower) + (v - lower >= 0.5);
}

// Bit 15 clear selects the front/crown record. A zero length code hides the
// strand while maintaining its place in the seeded root and strand buffers.
uint32_t onKod(double turn, double length, double front, double weight) {
    const int w = jsRound(7 * weight);
    if (w <= 0) return 0;
    const int size = length <= 0 ? 0 : std::clamp(jsRound((length - 1.2) / 0.3), 1, 15);
    const int angle = jsRound(turn / (2 * std::numbers::pi) * 64) & 63;
    return uint32_t((w << 12) | (jsRound(3 * front) << 10) | (size << 6) | angle);
}

V3 unitByReciprocal(V3 v) {
    const double len = boyu(v);
    return (1 / (len ? len : 1.0)) * v;
}
} // namespace

// Compute the clump code once at rest. The closest jittered lattice centre is
// chosen at 65% of the projected strand length using an anisotropic metric.
uint32_t tutamKod(V3 p, V3 h, V3 n, double Lt, double D, double pay) {
    const int w = jsRound(7 * pay);
    if (w <= 0) return 0;
    p = p + (0.65 * Lt) * h;
    const V3 lateral = capraz(n, h);
    const int a0 = int(std::floor(p[0] / D - 0.5));
    const int b0 = int(std::floor(p[1] / D - 0.5));
    const int c0 = int(std::floor(p[2] / D - 0.5));
    constexpr double s = 0.7 / 1023;
    double nearest = 1e9, second = 1e9, offset = 0;
    uint32_t seed = 0;
    for (int k = 0; k < 8; ++k) {
        const int a = a0 + (k & 1), b = b0 + ((k >> 1) & 1), c = c0 + (k >> 2);
        uint32_t z = (uint32_t(a + 512) * 73856093u) ^ (uint32_t(b + 512) * 19349663u)
                   ^ (uint32_t(c + 512) * 83492791u);
        z = (z ^ (z >> 13)) * 1274126177u;
        z ^= z >> 16;
        const V3 delta{
            (a + 0.15 + s * (z & 1023)) * D - p[0],
            (b + 0.15 + s * ((z >> 10) & 1023)) * D - p[1],
            (c + 0.15 + s * ((z >> 20) & 1023)) * D - p[2]
        };
        const double along = ic(delta, h);
        const double distance = ic(delta, delta) - 0.5 * along * along;
        if (distance < nearest) {
            second = nearest;
            nearest = distance;
            offset = ic(delta, lateral);
            seed = (((z >> 5) * 40503u) >> 8) & 15;
        } else if (distance < second) {
            second = distance;
        }
    }
    const int edge = jsRound(15 * std::sqrt(std::max(nearest, 0.) / std::max(second, 1e-6)));
    const int transverse = jsRound(7.5 + 7.5 * kis(offset / 1.6, -1, 1));
    return 0x8000u | (uint32_t(w) << 12) | (uint32_t(edge) << 8)
                   | (uint32_t(transverse) << 4) | seed;
}

// src/kil/kok.ts sacTutam. The upper 16 bits of word 10 are relative to the
// tangent frame encoded in the strand, so the clump moves with the scalp.
uint32_t Batch::sacTutam(int i, double b1, double b2, uint32_t yon, double teta, double L, int zr) const {
    const int a = int(U[3*i]), b = int(U[3*i+1]), c = int(U[3*i+2]);
    const double b0 = 1 - b1 - b2;
    const V3 pa = kose(a), pb = kose(b), pc = kose(c);
    const V3 pos = 1000. * (b0 * pa + b1 * pb + b2 * pc);
    const auto [x, y, z] = pos;
    const double s = sacOnu(x, y) - z;
    const double pay = yanlik(x) * yanSac(x, y) * kis((s - 2) / 8, 0, 1)
                     * kis((y + 14) / 14, 0, 1) * (x > 0 ? 1 : 1 - smooth(78, 108, y));
    const double onp = kis((y - 78) / 12, 0, 1) * kis((z + 80) / 20, 0, 1)
                     * (1 - std::min(1., 1.3 * pay));
    if (pay < 0.07 && onp < 0.07) return 0;

    V3 n{};
    for (int j = 0; j < 3; ++j)
        n[j] = b0 * nor[3*a+j] + b1 * nor[3*b+j] + b2 * nor[3*c+j];
    n = unitByReciprocal(n);
    const double p = int16_t(yon & 65535u) / 32767., q = int16_t(yon >> 16) / 32767.;
    V3 h = p * (pb - pa) + q * (pc - pa);
    h = unitByReciprocal(h - ic(h, n) * n);
    if (onp <= pay) return tutamKod(pos, h, n, L * std::cos(teta), sideSpacing, pay);

    const auto zf = [zr](int k) {
        const double v = std::sin(zr * 0.61803 + k * 37.719) * 43758.5453;
        return v - std::floor(v);
    };
    const double f = 1 - smooth(2, 22, s), sag = smooth(22, 34, x);
    V3 g{-0.6 - 0.25 * f, 0.8 - 0.35 * f, -0.12};
    g = g - ic(g, n) * n;
    const double angle = std::atan2(ic(g, capraz(n, h)), ic(g, h));
    const double scatter = (0.55 + 0.7 * f * smooth(-14, -26, x)) * (zf(1) + zf(2) - 1)
                         + 0.9 * (gurultu(x/7, y/7, z/7, 141) - 0.5);
    if (zf(5) < sag * smooth(18, 8, s) * (1 - patchFraction)) return 0;

    const double boundary = smooth(-3, 17, s + 14 * (gurultu(x/5, y/5, z/5, 142) - 0.5));
    const double density = egri(measured, s) * (1 + 0.75 * smooth(2, 22, x) * smooth(34, 14, s));
    const double retain = (1 - smooth(-14, -26, x) * (1 - (0.12 + 0.88 * boundary)))
                        * std::min(1., egri(target, s) / density);
    const double temple = smooth(-34, -46, x) * smooth(3, 10, s);
    const double turn = (1 - sag) * angle * (1 - smooth(-32, -46, x) * (1 - smooth(94, 118, y)))
                      + scatter * (1 - 0.6 * sag);
    const double length = zf(3) > retain + (1 - retain) * temple ? 0 :
        (crownLength + (frontLength - crownLength) * f + 1.2 * temple) * (0.72 + 0.56 * zf(4));
    return onKod(turn, length, std::max(f, sag * smooth(18, 8, s)), onp);
}

// src/kil/tutam.ts onDeri. Only the rectangular strip beneath the forelock
// changes with age. Preserve the root map's alpha channel byte for byte.
HairPatch onDeri(std::span<const uint8_t> kok, int n, double w) {
    if (n <= 0 || kok.size() != size_t(n) * n * 4)
        throw std::invalid_argument("Expected a square RGBA8 root map");
    const double k = n / 400.;
    const int x = int(std::floor((-88 + 200) * k)), y = int(std::floor(316 * k));
    const int en = int(std::ceil((88 + 200) * k)) - x, boy = int(std::ceil(380 * k)) - y;
    HairPatch result{x, y, en, boy, std::vector<uint8_t>(size_t(4) * en * boy)};
    for (int j = 0; j < boy; ++j) {
        for (int i = 0; i < en; ++i) {
            const size_t o = 4 * (size_t(j) * en + i), s = 4 * (size_t(y+j) * n + x + i);
            const double m = w * (1 - 0.25) * (1 - smooth(62, 86, std::abs((x+i+0.5) / k - 200)))
                           * (1 - smooth(362, 380, (y+j+0.5) / k));
            for (int c = 0; c < 3; ++c)
                result.veri[o+c] = uint8_t(jsRound(255 - (255 - kok[s+c]) * (1 - m)));
            result.veri[o+3] = kok[s+3];
        }
    }
    return result;
}
} // namespace nobody::hair
