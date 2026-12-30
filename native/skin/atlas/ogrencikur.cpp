// CPU preparation of measured skin data, matching src/doku/ogrencikur.ts.
#include "ogrencikur.hpp"
#include "ogrenci-tables.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <utility>

namespace nobody::skin {
namespace {
using namespace measurements;

// Each character here encodes one six-bit sample, not a stream of bytes.
constexpr auto KOD = [] {
    constexpr std::string_view alphabet =
        "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    std::array<int, 256> table{};
    for (int i = 0; i < 64; ++i) table[alphabet[i]] = i;
    return table;
}();
int code(char c) { return KOD[static_cast<unsigned char>(c)]; }

std::vector<float> coefficients(const Grid& z) {
    std::vector<float> v(z.g * z.g);
    int s = 0;
    for (size_t i = 0; i < v.size(); ++i) {
        s = (s + code(z.t[i])) & 63;
        v[i] = static_cast<float>(z.a + (s / 63.0) * (z.b - z.a));
    }
    return v;
}

std::array<double, 4> basis(double f) {
    const double p = std::pow(f, 3.0);
    return {std::pow(1 - f, 3.0) / 6,
            (3 * p - 6 * f * f + 4) / 6,
            (-3 * p + 3 * f * f + 3 * f + 1) / 6,
            p / 6};
}

double bilinear(const std::vector<float>& a, int g, int j, int i0, int i1,
                double f, double h) {
    return (a[j*g+i0] * (1-f) + a[j*g+i1] * f) * (1-h) +
           (a[(j+1)*g+i0] * (1-f) + a[(j+1)*g+i1] * f) * h;
}

// Box-filtered maps have equal resolution in all channels. Values outside
// the measured rectangle are absent, distinct from a measured value of zero.
template<size_t N>
auto kutuAc(std::array<double,4> box, const std::array<Grid,N>& fields) {
    using Values = std::array<double,N>;
    std::array<std::vector<float>,N> layers;
    for (size_t i = 0; i < N; ++i) layers[i] = coefficients(fields[i]);
    return [box, g = fields[0].g, layers = std::move(layers)]
           (double u, double v) -> std::optional<Values> {
        const double p = (u - box[0]) / box[2], q = (v - box[1]) / box[3];
        if (p < 0 || p > 1 || q < 0 || q > 1) return std::nullopt;
        const double x = std::clamp(p*g - 0.5, 0.0, g - 1.001);
        const double y = std::clamp(q*g - 0.5, 0.0, g - 1.001);
        const int i = static_cast<int>(x), j = static_cast<int>(y);
        Values result;
        for (size_t k = 0; k < N; ++k)
            result[k] = bilinear(layers[k], g, j, i, i+1, x-i, y-j);
        return result;
    };
}

using Columns = std::array<std::string_view,8>;

// Oriented height atoms and Gaussian pigment spots have the same eight-float
// GPU layout but different transfer functions for widths and amplitudes.
template<size_t N>
std::vector<float> atoms(const Columns& columns, bool colour,
                         const std::array<double,N>& details) {
    const auto& [yh, xh, yl, xl, t, s, p, q] = columns;
    const auto& en = OGRENCI_en;
    constexpr double pi = std::numbers::pi;
    constexpr std::array<double,4> strength{0.45, 0.7, 1.35, 1.5};
    std::vector<float> out(8 * yh.size() + N);
    for (size_t i = 0; i < yh.size(); ++i) {
        const double a = code(t[i]) / 64.0 * pi;
        const int iv = code(s[i]) >> 2, ib = code(s[i]) & 3;
        const int c1 = code(p[i]), c2 = code(q[i]);
        double sigma, length, amp1, amp2;
        if (colour) {
            sigma = en[8 + iv];
            length = sigma * en[12 + ib];
            const double ra = (c1 - 31) / 31.0 * OGRENCI_renkO[0];
            const double rb = (c2 - 31) / 31.0 * OGRENCI_renkO[0];
            const double w = std::clamp((std::abs(8.4*ra + 8*rb) - 2.5) / 4, 0.0, 1.0);
            const double sr = w + (1-w) * strength[iv] * (ib > 0 && iv < 2 ? 0.7 : 1.0);
            amp1 = ra * sr;
            amp2 = rb * sr;
        } else {
            sigma = en[iv];
            length = en[4 + ib];
            const auto [e0, e1] = OGRENCI_kabO;
            const double m = std::exp(e0 + c1 / 27.0 * (e1 - e0));
            const double f = c2 / 24.0 * 2 * pi;
            amp1 = m * std::cos(f);
            amp2 = m * std::sin(f);
        }
        const std::array<double,8> record{
            (code(xh[i])*64 + code(xl[i]) + 0.5) / 4096 * 400,
            (code(yh[i])*64 + code(yl[i]) + 0.5) / 4096 * 400,
            std::cos(a), std::sin(a), sigma, length, amp1, amp2};
        for (size_t k = 0; k < record.size(); ++k)
            out[i*8+k] = static_cast<float>(record[k]);
    }
    for (size_t i = 0; i < details.size(); ++i)
        out[8*yh.size()+i] = static_cast<float>(details[i]);
    return out;
}

using Ear = std::vector<std::array<float,6>>;
Ear decodeEar(const std::array<double,12>& limits,
              const std::array<std::string_view,6>& cols) {
    Ear samples(cols[0].size());
    for (size_t k = 0; k < 6; ++k) {
        const double a = limits[k*2], b = limits[k*2+1];
        for (size_t i = 0; i < samples.size(); ++i)
            samples[i][k] = static_cast<float>(a + code(cols[k][i]) / 63.0 * (b-a));
    }
    return samples;
}
} // namespace

std::function<V3(const V3&)> kulakAc() {
    // Interpolate in head space because the UV scale varies across the ear.
    return [left = decodeEar(KULAK_ADAM_L_kutu, KULAK_ADAM_L),
            right = decodeEar(KULAK_ADAM_R_kutu, KULAK_ADAM_R)](const V3& p) {
        V3 s{};
        double W = 0;
        for (const auto& v : (p[0] > 0 ? left : right)) {
            const double dx = p[0]-v[0], dy = p[1]-v[1], dz = p[2]-v[2];
            const double e = dx*dx + dy*dy + dz*dz;
            const double w = (e < 60 ? std::exp(-e / (2*KULAK_EN*KULAK_EN)) : 0)
                             + 1e-3 / (1+e*e);
            W += w;
            for (int k = 0; k < 3; ++k) s[k] += w * v[3+k];
        }
        for (double& z : s) z /= W;
        return s;
    };
}

std::function<std::optional<V3>(double,double)> ortaAc() {
    return kutuAc(ORTA_KUTU, std::array{ORTA_ADAM_mel, ORTA_ADAM_kan, ORTA_ADAM_ok});
}

std::function<std::array<double,4>(double,double)> yanAc() {
    return [sample = kutuAc(YAN_KUTU, std::array{
        YAN_ADAM_mel, YAN_ADAM_kan, YAN_ADAM_ok, YAN_ADAM_pay})](double u, double v) {
        return sample(u,v).value(); // YAN_KUTU spans the full UV square.
    };
}

std::function<std::array<double,2>(const V3&)> boyunAc() {
    std::array<std::vector<float>,2> channels;
    const std::array maps{BOYUN_YON_c, BOYUN_YON_s};
    for (int k = 0; k < 2; ++k)
        for (char c : maps[k]) channels[k].push_back(static_cast<float>((code(c)-32) / 31.0));
    return [channels = std::move(channels)](const V3& p) {
        const auto [a,b,c,d] = BOYUN_YON_kutu;
        const int gx = static_cast<int>(BOYUN_YON_boy[0]);
        const int gy = static_cast<int>(BOYUN_YON_boy[1]);
        const double x = (BOYUN_YON_r * std::atan2(p[0], p[2]-BOYUN_YON_z0) - a) /
                         (b-a) * gx - 0.5;
        const double y = std::clamp((p[1]-c) / (d-c) * gy - 0.5, 0.0, gy-1.001);
        const int i = static_cast<int>(std::floor(x)), j = static_cast<int>(y);
        const int i0 = (i+gx)%gx, i1 = (i+1)%gx;
        return std::array{
            bilinear(channels[0], gx, j, i0, i1, x-i, y-j),
            bilinear(channels[1], gx, j, i0, i1, x-i, y-j)};
    };
}

double Ogrenci::oku(std::string_view ad, double u, double v) const {
    const auto& [g,samples] = channels.at(ad);
    const double X = u*g - 0.5, Y = v*g - 0.5;
    const int x = static_cast<int>(std::floor(X)), y = static_cast<int>(std::floor(Y));
    const auto bx = basis(X-x), by = basis(Y-y);
    double t = 0;
    for (int j = 0; j < 4; ++j) {
        const int row = std::clamp(y-1+j, 0, g-1) * g;
        for (int i = 0; i < 4; ++i)
            t += bx[i] * by[j] * samples[row + std::clamp(x-1+i, 0, g-1)];
    }
    return t;
}

Ogrenci ogrenciAc() {
    Ogrenci o;
    const std::pair<std::string_view,Grid> fields[] = {
        {"ph",OGRENCI_ph}, {"pr",OGRENCI_pr}, {"hlo",OGRENCI_hlo},
        {"hin",OGRENCI_hin}, {"mel",OGRENCI_mel}, {"kan",OGRENCI_kan},
        {"ok",OGRENCI_ok}, {"gm",OGRENCI_gm}, {"gk",OGRENCI_gk},
        {"hor",OGRENCI_hor}, {"parla",OGRENCI_parla}, {"puruz",OGRENCI_puruz},
        {"goz",OGRENCI_goz}, {"aGuc",DOKU_ADAM_aGuc}, {"aOlcek",DOKU_ADAM_aOlcek}};
    for (const auto& [name, z] : fields)
        o.channels.emplace(name, Ogrenci::Channel{z.g, coefficients(z)});

    constexpr int G = IZGARA, layerSize = G*G*4;
    auto& grid = o.izgara;
    grid.resize(4 * layerSize);
    const auto alt = [&](std::string_view name, int x, int y) -> double {
        const auto& [size, data] = o.channels.at(name);
        return size == G ? data[y*G+x] : o.oku(name, (x+0.5)/G, (y+0.5)/G);
    };
    constexpr std::array<std::string_view,9> names{
        "mel", "kan", "pr", "hlo", "ph", "hin", "gm", "gk", "hor"};
    for (int k = 0; k < 9; ++k) {
        const double factor = names[k] == "hlo" ? 0.001 : 1;
        for (int y = 0; y < G; ++y) for (int x = 0; x < G; ++x)
            grid[(k/4)*layerSize + (y*G+x)*4 + k%4] =
                static_cast<float>(alt(names[k],x,y) * factor);
    }
    for (int i = 0; i < G*G; ++i) {
        const double gm = grid[layerSize + i*4 + 2];
        const double visibility = std::max(grid[i*4 + 2], grid[layerSize + i*4]);
        const double v = (i/G + 0.5)/G;
        grid[2*layerSize+i*4+1] = static_cast<float>(
            std::clamp((0.115-gm) / 0.05, 0.0, 1.0) * std::clamp(visibility, 0.0, 1.0));
        grid[2*layerSize+i*4+2] =
            static_cast<float>(1 + 1.2*std::clamp((0.37-v)/0.05, 0.0, 1.0));
        grid[3*layerSize+i*4] =
            static_cast<float>(std::max(0.0, alt("aGuc",i%G,i/G)) * 0.001);
        grid[3*layerSize+i*4+1] = static_cast<float>(alt("aOlcek",i%G,i/G));
    }
    o.kab = atoms(OGRENCI_kab, false, AYRINTI_KAB);
    o.renk = atoms(OGRENCI_renk, true, AYRINTI_RENK);
    return o;
}
} // namespace nobody::skin
