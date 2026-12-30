#include "yuzey.hpp"
#include "kalip.hpp"
#include "head/head.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace nobody::body {
namespace {
using Offsets = std::vector<std::array<float, 2>>;
constexpr int no(int i, int j) { return (i+A)%A + j*A; }

// src/giysi/yuzey.ts, uzamaKay. Project down onto the two local pattern
// axes, then solve for offsets that keep yarn spacing on the draped shirt.
// Keep the original Gauss-Seidel order and round every update to Float32.
Offsets uzamaKay(const Kalip& L, const std::vector<float>& P,
                 const std::vector<double>& displacement) {
    std::vector<V2> down(N);
    for (int j = YK; j < R; ++j) for (int i = 0; i < A; ++i) {
        const bool front = i < NF;
        const int j0 = std::max(YK, j-1), j1 = std::min(R-1, j+1);
        const auto a = L.yer(i,j,front), s = L.yer(i+1,j,front);
        const auto t0 = L.yer(i,j0,front), t1 = L.yer(i,j1,front);
        const V2 u{s[0]-a[0], s[1]-a[1]}, v{t1[0]-t0[0], t1[1]-t0[1]};
        const double q = 1/(u[0]*v[1] - u[1]*v[0]);
        V3 X, Y;
        for (int c = 0; c < 3; ++c) {
            const double U = double(P[3*no(i+1,j)+c]) - P[3*no(i,j)+c];
            const double V = double(P[3*no(i,j1)+c]) - P[3*no(i,j0)+c];
            X[c] = (U*v[1] - V*u[1])*q;
            Y[c] = (V*u[0] - U*v[0])*q;
        }
        down[no(i,j)] = {-X[1]/head::hypot3(X[0],X[1],X[2]),
                         -Y[1]/head::hypot3(Y[0],Y[1],Y[2])};
    }

    struct Stencil {
        int vertex, count;
        std::array<int,4> neighbors;
        std::array<V2,4> change;
    };
    std::vector<Stencil> active;
    for (int v = YK*A; v < N; ++v) {
        if (displacement[v] <= 0) continue;
        const int i = v%A, j = v/A;
        Stencil cell{v,2,{no(i+1,j),no(i-1,j)},{}};
        if (j > YK) cell.neighbors[cell.count++] = v-A;
        if (j < R-1) cell.neighbors[cell.count++] = v+A;
        for (int k = 0; k < cell.count; ++k) {
            const int w = cell.neighbors[k];
            for (int e = 0; e < 2; ++e)
                cell.change[k][e] = (displacement[v]-displacement[w])*.5*(down[v][e]+down[w][e]);
        }
        active.push_back(cell);
    }
    Offsets offsets(N);
    for (int t = 0; t < 160; ++t) for (const auto& cell : active) {
        for (int e = 0; e < 2; ++e) {
            double sum = 0;
            for (int k = 0; k < cell.count; ++k)
                sum += offsets[cell.neighbors[k]][e] + cell.change[k][e];
            auto& o = offsets[cell.vertex][e];
            o = float(o + 1.7*(sum/cell.count-o));
        }
    }
    return offsets;
}

Offsets hemOffsets(const Kalip& L, const std::vector<float>& P) {
    std::vector<double> D(N);
    for (int v = 0; v < N; ++v) {
        const double k = std::max(0., -.24 - P[3*v+1]/1000.)/.234;
        D[v] = 2000*k*k/(k+.15);
    }
    return uzamaKay(L, P, D);
}

// kolKay works in mm, matching the shoulder bend in yuzey.wgsl.
Offsets kolKay(const Kalip& L, const std::vector<float>& P) {
    auto Q = P;
    std::vector<double> D(N);
    constexpr double x0 = 195, w = 55;
    for (int v = 0; v < N; ++v) {
        const double e = std::abs(P[3*v]) - x0;
        if (e <= 0) continue;
        const double d = w*(1-std::exp(-e/w));
        D[v] = 2.3*(e-d);
        Q[3*v] = float(std::copysign(x0+d,P[3*v]));
        Q[3*v+1] = float(P[3*v+1]-D[v]);
    }
    return uzamaKay(L, Q, D);
}

// src/giysi/cocuk.ts, cocukFark().K. Child panels have a separate cut.
Offsets childOffsets(const Kalip& L) {
    const Kalip child(COCUK, uzakC);
    constexpr double scale = (.73+.8+.77)/3;
    Offsets delta(N);
    for (int j = YK; j < R; ++j) for (int i = 0; i < A; ++i) {
        const auto a = L.yer(i,j,i<NF), b = child.yer(i,j,i<NF);
        for (int e = 0; e < 2; ++e) delta[no(i,j)][e] = float(b[e]-scale*a[e]);
    }
    return delta;
}

double ara(double x, double y, double t) { return x+(y-x)*t; }

// duzYer uses separate pattern coordinates at the two shoulder seams.
std::array<float,4> duzYer(const Kalip& L, bool front, double u, double v) {
    const int row = int(std::floor(v)), j = std::clamp(row,YK,R-2);
    const int i = std::min(int(std::floor(u)), front ? NF-1 : A-1);
    const double a = u-i, b = std::max(0.,v-j);
    const auto p = L.yer(i,j,front), q = L.yer(i+1,j,front);
    const auto k = L.yer(i,j+1,front), l = L.yer(i+1,j+1,front);
    std::array<float,4> d;
    for (int e = 0; e < 2; ++e) d[e] = float(ara(ara(p[e],q[e],a),ara(k[e],l[e],a),b));
    d[2] = float(ara(L.yol[i],L.yol[i+1],a));
    d[3] = float(v < YK ? v/YK*TISORT.yaka.bant :
                 TISORT.yaka.bant + ara(uzak(row),uzak(std::min(R-1,row+1)),v-row));
    return d;
}

// giysi.wgsl uzaE and uzaO sample the periodic simulation grid. Follow
// the shader's float32 mix operations, including the wrapped final column.
float mix(float x, float y, float t) { return x*(1.f-t)+y*t; }
std::array<float,2> uzaO(float u, float v, const Offsets& hem, const Offsets& child,
                         const Offsets& sleeve, float stretch, float cw, float kw) {
    const int i = int(std::floor(u)), j = std::min(int(std::floor(v)), R-2);
    const float a = u-float(i), b = v-float(j);
    std::array<float,2> offset{};
    for (int e = 0; e < 2; ++e) {
        auto sample = [&](const Offsets& field) {
            auto row = [&](int r) { return mix(field[no(i,r)][e],field[no(i+1,r)][e],a); };
            return mix(row(j),row(j+1),b);
        };
        if (stretch != 0) offset[e] = stretch*sample(hem);
        if (cw != 0) offset[e] = mix(offset[e],sample(child),cw);
        if (kw != 0) offset[e] += kw*sample(sleeve);
    }
    return offset;
}
} // namespace

UVField shirtUV(const std::vector<float>& P58, const std::vector<Row>& rows,
                float stretch, float cw, float kw) {
    if (P58.size() != 3*N) throw std::invalid_argument("Unexpected shirt grid size");
    const Kalip L(TISORT);
    const auto hem = stretch != 0 ? hemOffsets(L,P58) : Offsets{};
    const auto child = cw != 0 ? childOffsets(L) : Offsets{};
    const auto sleeve = kw != 0 ? kolKay(L,P58) : Offsets{};
    UVField result;
    result.duz.reserve(FS*rows.size());
    result.offset.reserve(FS*rows.size());
    for (const auto& row : rows) {
        const double v = row[0];
        if (!(v >= 0 && v <= R-1)) throw std::invalid_argument("Invalid shirt row");
        for (int c = 0; c < FS; ++c) {
            const bool front = c <= 4*NF;
            const double u = (front ? c : c-1)/4.;
            result.duz.push_back(duzYer(L,front,u,v));
            result.offset.push_back(uzaO(float(u),float(v),hem,child,sleeve,stretch,cw,kw));
        }
    }
    return result;
}
} // namespace nobody::body
