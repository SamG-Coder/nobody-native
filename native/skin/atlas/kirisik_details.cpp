// src/doku/kirisik.ts, basEgrileri: measured ADAM details in UV millimetres.
#include "kirisik_internal.hpp"
#include <algorithm>
#include <cmath>
#include <numbers>
#include <utility>

namespace nobody::skin::wrinkles {
namespace {
using Line = std::vector<N2>;
constexpr double fifths[] = {0, 0.2, 0.4, 0.6, 0.8, 1};

double nonzero(double d) { return d == 0 ? 1 : d; }

bool connected(const Line& line, double step) {
    for (size_t i = 1; i < line.size(); ++i)
        if (!(uz(line[i], line[i - 1]) < step)) return false;
    return true;
}

N2 average(const Line& line) {
    N2 a{};
    const double n = static_cast<double>(line.size());
    for (const auto& b : line) {
        a[0] += b[0] / n;
        a[1] += b[1] / n;
    }
    return a;
}

void eyeLines(const BasYuz& y, Random& r, Curves& o, int yan,
              const std::string& side, const V3& ex) {
    const auto uv = [&](double x, double z) -> N2 {
        const auto [u, v] = y.uv(x, z);
        return {u * y.mm, v * y.mm};
    };
    const auto c0 = y.uv3(ex);
    const auto a1 = uv(ex[0] + yan * 6, ex[1]);
    const auto a2 = uv(ex[0] + yan * 6, ex[1] + 6);
    const double dl = nonzero(uz(a1, a2));
    const N2 dik{(a2[0] - a1[0]) / dl, (a2[1] - a1[1]) / dl};
    const double sg = (a1[0] - c0[0]) * dik[1] - (a1[1] - c0[1]) * dik[0] > 0 ? 1 : -1;
    const N2 yat{sg * dik[1], -sg * dik[0]};
    const auto P = [&](double a, double b) -> N2 {
        return {c0[0] + yat[0] * a + dik[0] * b, c0[1] + yat[1] * a + dik[1] * b};
    };

    // Preserve the left-to-right draw order, including the two depth samples.
    for (int i = 0; i < 8; ++i) {
        const double a = -0.95 + 1.75 * r();
        const double b = 4 + 17 * r();
        const double l = 1.5 * (3.5 + 8 * r());
        const double h = a + (r() - 0.5) * 0.7;
        const double q0 = b * std::cos(a), q1 = b * std::sin(a);
        const double width = 0.32 + 0.5 * r();
        const double scale = 0.2 * r();
        const double depth = 0.04 + scale * r();
        o.add({P(q0, q1), P(q0 + (l / 2) * std::cos(h), q1 + (l / 2) * std::sin(h)),
               P(q0 + l * std::cos(h - 0.12), q1 + l * std::sin(h - 0.12))},
              width, depth, 0.3, 1.3, 1, {.uc = 4});
    }

    const auto kp = y.egri("kapak_alt_on_" + side);
    if (kp.size() <= 10) return;
    const auto ort = average(kp);
    const auto uo = average(y.egri("kapak_ust_on_" + side));
    const double ul = nonzero(uz(ort, uo));
    const N2 as{(ort[0] - uo[0]) / ul, (ort[1] - uo[1]) / ul};
    const auto nk = [&](double t, double h) -> N2 {
        const auto index = static_cast<size_t>(
            std::round(std::clamp(t, 0.0, 1.0) * static_cast<double>(kp.size() - 1)));
        const auto& s = kp[index];
        return {s[0] + as[0] * h, s[1] + as[1] * h};
    };
    const bool dis = (yan > 0) != (kp.front()[0] > kp.back()[0]);
    // The first three folds track the lower lid. The next five curve into the cheek.
    for (int i = 0; i < 3; ++i) {
        const double d = 2.4 + 12 * std::pow((i + 0.9 * r()) / 3, 1.15);
        const double t0 = 0.03 + 0.42 * r();
        const double t1 = std::min(0.97, t0 + 0.22 + 0.5 * r());
        const double eg = 5 * (r() - 0.5);
        const double f = r() * 6.28;
        Line q;
        for (double j : fifths)
            q.push_back(nk(t0 + (t1 - t0) * j, d + 0.12 * d * std::sin(std::numbers::pi * j)
                           + eg * (j - 0.5) + 0.25 * std::sin(5 * j + f)));
        const double width = 0.42 + 0.45 * r();
        const double depth = 0.03 + 0.08 * std::pow(r(), 2.2);
        o.add(std::move(q), width, depth, 0.45, 2, 1.5,
              {.uc = 6, .gez = 1, .dal = 3, .surek = true, .ag = true});
    }
    for (int i = 0; i < 5; ++i) {
        const double d = 14 + 2.1 * i + r();
        const double t0 = 0.02 + 0.45 * r();
        const double t1 = std::min(0.99, t0 + 0.35 + 0.3 * r());
        const double eg = (dis ? -1 : 1) * (4 + 5 * r());
        const double f = r() * 6.28;
        Line q;
        for (double j : {0., 0.25, 0.5, 0.75, 1.})
            q.push_back(nk(t0 + (t1 - t0) * j, d + eg * (j - 0.5) + 0.4 * std::sin(4 * j + f)));
        const double width = 0.45 + 0.3 * r();
        const double depth = 0.02 + 0.045 * r();
        o.add(std::move(q), width, depth, 0.3, 2, 1.4,
              {.uc = 6, .gez = 0.8, .dal = 1.5, .surek = true, .ag = true});
    }
}

void earLines(const BasYuz& y, Curves& o, int yan, const std::string& side) {
    const auto kt = y.nokta("k_t_" + side);
    const auto ks = y.nokta("k_sba_" + side);
    const auto km = y.nokta("k_meme_arka_" + side);
    const auto ko = y.nokta("k_meme_orta_" + side);
    if (!kt || !ks || !km || !ko) return;
    constexpr double fan[][5] = {
        {3.2, 17, 0.2, -5, 2.5}, {5.2, 26, 0.24, -7, 4}, {7.4, 23, 0.17, -9, 5},
        {9.6, 27, 0.14, -8, 6}, {12.4, 18, 0.09, -11, 6.5}
    };
    for (const auto& [d, l, D, a, e] : fan) {
        Line q;
        for (double t : {0.5, 0.25, 0., -0.25, -0.5})
            q.push_back(y.uv3({(*kt)[0] - yan * d * 0.35, (*kt)[1] + a + l * t,
                              (*kt)[2] + d + 1.5 * std::cos(3 * t) + e * std::pow(0.5 - t, 1.6) - 1.5}));
        // kulakonu.wgsl supplies these folds. Keep the silent curves for RNG alignment.
        if (connected(q, 14))
            o.add(std::move(q), 0.75, D, D * 1.6, 2, 1.3,
                  {.uc = 7, .gez = 0.5, .dal = 0, .surek = true, .bos = true});
    }
    Line mem;
    for (double t : {0.12, 0.42, 0.72, 1.}) {
        V3 p;
        for (size_t i = 0; i < 3; ++i) p[i] = (*ks)[i] + ((*ko)[i] - (*ks)[i]) * t;
        mem.push_back(y.uv3(p));
    }
    if (connected(mem, 9)) o.add(std::move(mem), 0.8, 0.26, 0.3, 1, 1.2, {.uc = 5, .surek = true});
}

void neckLines(const BasYuz& y, Random& r, Curves& o) {
    for (int yan : {1, -1}) for (int i = 0; i < 10; ++i) {
        const V3 b{66 + 2 * r(), -56 - 6.4 * i + 4 * (r() - 0.5), -14 - 2.2 * i + 4 * (r() - 0.5)};
        const double l = 22 + 26 * r();
        Line q;
        for (double t : fifths)
            q.push_back(y.uv3({yan * (b[0] - 9 * t), b[1] - 0.78 * l * t - 2 * std::sin(3 * t),
                              b[2] + 0.6 * l * t}));
        if (!connected(q, 17)) continue;
        const double width = 0.8 + 0.4 * r();
        const double depth = 0.05 + 0.09 * r();
        o.add(std::move(q), width, depth, 0.4, 5, 1.5, {.uc = 12, .gez = 0.8, .surek = true});
    }
}

N2 at(const Line& c, double t) {
    const double x = std::clamp(t, 0.0, 0.9999) * static_cast<double>(c.size() - 1);
    const size_t i = static_cast<size_t>(x);
    const double f = x - static_cast<double>(i);
    return {c[i][0] + (c[i + 1][0] - c[i][0]) * f, c[i][1] + (c[i + 1][1] - c[i][1]) * f};
}

void lipGrooves(const Line& s, const Line& c, Random& r, Curves& o) {
    if (s.size() <= 9 || c.size() <= 9) return;
    for (double t = 0.05; t < 0.95; t += 0.016 + 0.022 * r()) {
        const auto a = at(s, t);
        const auto b = at(c, t + (r() - 0.5) * 0.02);
        const double startScale = 0.3 * r();
        const double b0 = 0.02 + startScale * r();
        const double b1 = 0.65 + 0.35 * r();
        const double dx = b[0] - a[0], dy = b[1] - a[1], l = nonzero(length2(dx, dy));
        const auto e = [&](double f, double h) -> N2 {
            return {a[0] + dx * f - (dy / l) * h, a[1] + dy * f + (dx / l) * h};
        };
        const double depthScale = 0.15 * r();
        const double D = 0.07 + depthScale * (0.4 + r());
        Line q{e(b0, 0), e((b0 + b1) / 2, (r() - 0.5) * 0.7), e(b1, (r() - 0.5) * 0.6)};
        if (uz(q[0], q[2]) < 1.2) continue;
        o.push(std::move(q), 0.38 + 0.5 * r(), -D, -D, 0.5, 1.35, {.uc = 1.6});
        if (r() < 0.8) {
            const double sign = r() < 0.5 ? -1 : 1;
            const double h = sign * (0.5 + 0.8 * r());
            const double f = b0 + (b1 - b0) * r();
            o.push({e(f, 0), e(f + 0.08, h * 0.6), e(f + 0.2 * r(), h)},
                   0.32, -D * 0.6, -D * 0.6, 0.5, 1.35, {.uc = 0.8});
        }
    }
}

void lipLines(const BasYuz& y, Random& r, Curves& o) {
    const auto us = y.egri("dudak_ust_sinir"), ui = y.egri("dudak_ust_ic");
    const auto as = y.egri("dudak_alt_sinir"), ai = y.egri("dudak_alt_ic");
    if (us.size() > 9 && ui.size() > 9) for (int i = 0; i < 17; ++i) {
        const double t = 0.1 + 0.8 * ((i + r()) / 17);
        const auto s = at(us, t), c = at(ui, t);
        const double d = nonzero(uz(s, c));
        const double l = 3 + 6 * r();
        const double b = (r() - 0.5) * 0.25;
        const double dx = (s[0] - c[0]) / d, dy = (s[1] - c[1]) / d;
        const double width = 0.4 + 0.25 * r();
        const double depth = 0.04 + 0.08 * r();
        o.add({{s[0] - dx * 0.8, s[1] - dy * 0.8},
               {s[0] + (dx - dy * b) * l * 0.5, s[1] + (dy + dx * b) * l * 0.5},
               {s[0] + (dx - dy * b * 1.6) * l, s[1] + (dy + dx * b * 1.6) * l}},
              width, depth, 0.4, 1.8, 1.3, {.uc = 3});
    }
    lipGrooves(us, ui, r, o);
    lipGrooves(as, ai, r, o);
}
} // namespace

void details(const BasYuz& y, Random& r, Curves& o) {
    for (int yan : {1, -1}) {
        const std::string side = yan > 0 ? "L" : "R";
        const auto ex = y.nokta("ex_" + side);
        if (!ex) continue;
        eyeLines(y, r, o, yan, side, *ex);
        earLines(y, o, yan, side);
    }
    neckLines(y, r, o);
    lipLines(y, r, o);
}
} // namespace nobody::skin::wrinkles
