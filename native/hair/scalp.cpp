#include "hair.hpp"
#include "yon.hpp"

#include <limits>
#include <stdexcept>

namespace nobody::hair {
namespace {

using Plane = std::vector<float>;
struct Kutu { int x0, x1, y0, y1; };

// Two horizontal/vertical box passes form the triangular filter from
// src/kil/deri.ts. JavaScript uses a double horizontal accumulator but
// writes the vertical running sum back to Float32Array after each operation.
void yay(Plane& v, int n, int r, Kutu k) {
    const auto [x0, x1, y0, y1] = k;
    const int w = x1 - x0, h = y1 - y0;
    if (w <= 0 || h <= 0) return;
    const double scale = 1.0 / (2*r + 1);
    Plane row(w), sums(w), result(w*h);
    for (int pass = 0; pass < 2; ++pass) {
        for (int j = y0; j < y1; ++j) {
            const int o = j*n + x0;
            double s = 0;
            for (int i = -r; i <= r; ++i)
                s += v[o + std::clamp(i, 0, w-1)];
            for (int i = 0; i < w; ++i) {
                row[i] = float(s * scale);
                s += double(v[o + std::min(w-1, i+r+1)]) - v[o + std::max(0, i-r)];
            }
            std::copy(row.begin(), row.end(), v.begin()+o);
        }
        std::fill(sums.begin(), sums.end(), 0.f);
        for (int i = -r; i <= r; ++i) {
            const int o = (y0 + std::clamp(i, 0, h-1))*n + x0;
            for (int x = 0; x < w; ++x) sums[x] += v[o+x];
        }
        for (int j = 0; j < h; ++j) {
            const int a = (y0 + std::min(h-1, j+r+1))*n + x0;
            const int b = (y0 + std::max(0, j-r))*n + x0;
            for (int x = 0; x < w; ++x) {
                result[j*w+x] = float(sums[x] * scale);
                sums[x] = float(sums[x] + (double(v[a+x]) - v[b+x]));
            }
        }
        for (int j = 0; j < h; ++j)
            std::copy_n(result.begin()+j*w, w, v.begin()+(y0+j)*n+x0);
    }
}

double clamp01(double x) { return kis(x, 0, 1); }
uint8_t b8(double x) { return uint8_t(std::round(255 * clamp01(x))); }
double tepesi(double y) { return clamp01((y-0.102) / 0.018); }
double tepeOnu(double x, double y, double z) {
    return 1 - 0.85 * clamp01((y-90)/10) * clamp01((z-8)/20) * (1-yanlik(x));
}
int texel(double u, double v, int n) {
    // A few seam weights extrapolate u to just below zero. The source indexes
    // a flat array at y*n-1, so these samples land on the previous row.
    return std::min(int(std::floor(v*n)), n-1)*n + std::min(int(std::floor(u*n)), n-1);
}
V3 position(const Kafa& kafa, size_t i) {
    return {kafa.konum[3*i], kafa.konum[3*i+1], kafa.konum[3*i+2]};
}
void add(float& dst, double x) { dst = float(dst + x); }

// Skin tone beneath the scalp. The source projects all head vertices, then
// filters the accumulations and their weights separately before dividing.
void scalpTone(const Kafa& kafa, int n, Plane& sd, Plane& sg, Plane& lk) {
    const auto mask = sacMaske(kafa);
    Plane count(n*n);
    for (size_t i = 0; i < mask.size(); ++i) {
        const auto p = position(kafa, i);
        const auto [x, y, z] = 1e3 * p;
        const int q = texel(kafa.uv[2*i], kafa.uv[2*i+1], n);
        if (q < 0) continue;
        const double ew = enseMi(y, z);
        const double s = mask[i] * olgun(x,y,z) *
            (ew > 0 ? 1 - ew * (1 - std::pow(egri(ENSE.yog, y), 1.6)) : 1);
        count[q]++;
        if (p[1] < 0.06 && p[2] > -0.1) {
            for (const auto& l : FAVORI.leke) {
                const V3 d{x-l[0], y-l[1], z-l[2]};
                const double e = ic(d,d) / (l[3]*l[3]);
                if (e < 9) add(lk[q], (l[0] < 0 ? -1 : 1) * l[4] * std::exp(-0.5*e));
            }
        }
        if (s > 0) {
            const double r = std::max(clamp01((-x-6)/24) * clamp01((y-58)/26),
                                      0.25 * clamp01((y-88)/16));
            const double front = tepeOnu(x, y, z);
            add(sd[q], s * (0.3 + 0.7*front) * (0.85 - 0.1*tepesi(p[1])*(1-r)) *
                       (p[2] > 0.004 ? 0.15 + 0.85*clamp01((y-34)/26) : 1));
            add(sg[q], 0.85 * s * std::max(r, 2.6*(1-front)));
        }
    }
    const Kutu all{0,n,0,n};
    yay(sd,n,3,all);
    yay(sg,n,3,all);
    yay(lk,n,3,all);
    yay(count,n,3,all);
    for (int i = 0; i < n*n; ++i) {
        const double w = count[i] > 1e-4 ? 1.0/count[i] : 0;
        sd[i] = float(sd[i] * w);
        sg[i] = float(sg[i] * w);
        lk[i] = float(lk[i] * w);
    }
}
} // namespace

DeriHarita deriHaritasi(const Kafa& kafa, const Teller& T, DeriPay pay, int boy) {
    if (boy <= 0 || (boy & 1) || boy > std::numeric_limits<int>::max()/4/boy)
        throw std::invalid_argument("Invalid hair map size");
    const auto& kok = T.kok;
    const auto& U = kafa.ucgen;
    const auto& uv = kafa.uv;
    const int N = boy*boy, B2 = boy/2, N2 = B2*B2;
    const bool withTau = pay != DeriPay::kok, withKok = pay != DeriPay::tau;
    Plane tau(N2), alb(N2), p2(N2), p(N), kiz(N), kp(N);
    double a0 = 1, a1 = 0, b0 = 1, b1 = 0;
    const auto kutu = [&](int n) -> Kutu {
        return {std::max(0, int(std::floor(a0*n))-8), std::min(n, int(std::ceil(a1*n))+8),
                std::max(0, int(std::floor(b0*n))-8), std::min(n, int(std::ceil(b1*n))+8)};
    };
    const size_t stride = kok.sayi ? T.tel.size()/kok.sayi : KELIME;
    for (int i = 0; i < kok.sayi; ++i) {
        const double X = kok.uv[2*i], Y = kok.uv[2*i+1];
        a0 = std::min(a0,X);
        a1 = std::max(a1,X);
        b0 = std::min(b0,Y);
        b1 = std::max(b1,Y);
        const int q = texel(X,Y,boy), q2 = texel(X,Y,B2);
        const size_t t = 3*kok.ucgen[i], a = U[t], b = U[t+1], c = U[t+2];
        const double uA = std::abs((double(uv[2*b])-uv[2*a])*(double(uv[2*c+1])-uv[2*a+1]) -
                                   (double(uv[2*c])-uv[2*a])*(double(uv[2*b+1])-uv[2*a+1])) * N;
        const auto pa = position(kafa,a);
        const auto [x,y,z] = 1e3 * pa;
        const auto e = position(kafa,b) - pa, g = position(kafa,c) - pa;
        const double tx = std::max(boyu(capraz(e,g))*1e6 / std::max(uA,1e-9),0.01); // mm² / texel

        // Length and *radius* share a binary16 pair. The rounded uint8 root
        // diameter is intended for pores and loses precision in this map.
        const uint32_t pair = T.tel[i*stride+4];
        const double L = unpackHalf(uint16_t(pair)), r = unpackHalf(uint16_t(pair >> 16))*1e-3;
        const auto tur = kok.tur[i];
        if (tur == TUR.sac && withTau && q2 >= 0) {
            const double w = (0.45 + (0.95 - 0.1*tepesi(pa[1])) * olgun(x,y,z)) *
                (1 + 0.2*yanSac(x,y)) * (1 - 0.45*clamp01(-50*pa[0]-1)) *
                (1 - 0.35*yanlik(x)*clamp01((y-80)/12)) * (1 - 0.6*enseMi(y,z)) *
                (1 - 0.22*solYan(x,y)) * tepeOnu(x,y,z) * L * 2 * r / (4*tx);
            add(tau[q2], w);
            add(alb[q2], w * (kok.ak[i] ? 0.42 : 0.1));
        }
        if (!withKok || q < 0) continue;
        if (tur == TUR.kirpikUst) {
            add(kp[q], 1.1/tx);
            if (q2 >= 0) add(p2[q2], 0.02/tx);
        }
        if (tur == TUR.sakal && kok.ak[i]) add(p[q], std::numbers::pi*r*r*7/tx);
        if ((tur == TUR.sakal || tur == TUR.kas) && !kok.ak[i]) {
            const double w = std::numbers::pi*r*r*8/tx;
            add(p[q], tur == TUR.sakal ? 1.3*w : 0.5*w);
            if (q2 >= 0) add(p2[q2], tur == TUR.kas ? w/24 : (w/4)*DIPYAY(x,y,z));
        }
        if (tur == TUR.sakal && (i*7919LL)%100 < 15) add(kiz[q], 0.35/tx);
    }

    DeriHarita out{boy, {}, {}};
    auto K = kutu(boy);
    const auto K2 = kutu(B2);
    if (withTau) {
        yay(tau,B2,2,K2);
        yay(alb,B2,2,K2);
        out.tau.resize(4*N2);
        for (int i = 0; i < N2; ++i) {
            const double t = tau[i];
            out.tau[4*i] = t > 0 ? b8(t/1.5) : 0;
            out.tau[4*i+1] = t > 1e-5 ? b8(alb[i]/t) : 153;
            out.tau[4*i+2] = out.tau[4*i+3] = 128;
        }
    }
    if (withKok) {
        Plane sd(N2), sg(N2), lk(N2);
        if (!kafa.maske.empty() && !kafa.bolge.empty()) {
            scalpTone(kafa,B2,sd,sg,lk);
            K = {0,boy,0,boy};
        }
        yay(p2,B2,2,K2);
        yay(p,boy,1,K);
        yay(kiz,boy,1,K);
        yay(kp,boy,2,K);
        out.kok.resize(4*N, 255);
        for (int i = 0; i < N; ++i) out.kok[4*i+3] = 0;
        for (int y = K.y0; y < K.y1; ++y) {
            for (int x = K.x0; x < K.x1; ++x) {
                const int i = y*boy+x, j = (y/2)*B2 + x/2;
                const double s = 0.55*std::min(1., 0.45*p[i] + 4.*p2[j]);
                const double w = 0.24*std::min(1., 0.4*kp[i]);
                const double h = sd[j], g = sg[j], k = std::abs(lk[j]);
                const auto& lr = FAVORI.lekeRenk[lk[j] < 0 ? 1 : 0];
                out.kok[4*i]   = b8((1-0.9*s)*(1-0.8*w)*(1-0.28*h-0.16*g)*(1-k*(1-lr[0])));
                out.kok[4*i+1] = b8((1-s)*(1-w)*(1-0.23*h+0.02*g)*(1-k*(1-lr[1])));
                out.kok[4*i+2] = b8((1-0.94*s)*(1-1.05*w)*(1-0.34*h+0.1*g)*(1-k*(1-lr[2])));
                out.kok[4*i+3] = b8(kiz[i]);
            }
        }
    }
    return out;
}

} // namespace nobody::hair
