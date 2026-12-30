// src/hucre/kubbe.ts. Build the metric skin grid shared with kubbe.wgsl.
#include "extra.hpp"
#include <algorithm>
#include <bit>
#include <cmath>
#include <optional>

namespace nobody::skin {
namespace {
struct Region {
    std::array<double,8> dome; // KUBBE
    N2 crease;               // BURUS
    std::array<double,7> age; // YASGOZ
    double pore = 1;         // GOZ
};

// ADLAR order from src/doku/bolge.ts. Missing coefficients default to zero.
constexpr Region regions[] = {
    {{.03,.35,1.4,.45,0,.08,.3,.1},     {1,1},       {.2,.28,0,.024,.1,.163,0}},       // alin
    {{.03,.35,1.4,.45,0,.08,.3,.1},     {.5,.8},     {.1,.21,0,.03,0,.163,0}},         // kasarasi
    {{.035,.95,1.4,.55,0,.1,.4,.25},    {.8,.9},     {.18,.46,0,.12,0,.125,0},.8},     // sakak
    {{.035,.45,1.4,.5,0,.08,.4,.35},    {.6,.5},     {0,.12,0,.05,0,.05,0}},           // gozalti
    {{.035,.6,1.4,.45,0,.1,.4,.25},     {.95,1.1},   {.1,.35,0,.08,0,.125,0}},         // kazayagi
    {{.026,.75,1.8,.5,.35,.12,.8,.6},   {0,.3},      {0,.189,0,.05,0,.1,0},.5},        // burunsirti
    {{.011,.6,1.3,.5,1,.2,.85,.65},     {},          {0,.189,0,.04,0,.1,0},.45},       // burunucu
    {{.01,.55,1.2,.55,.25,.2,.7,.65},   {},          {0,.189,0,.04,0,.1,0},.5},        // burunkanadi
    {{.042,.5,1.5,.7,0,.1,.45,.45},     {.5,.65},    {.4,.26,0,.1,0,.125,0},.65},      // elmacik
    {{.036,.8,1.45,.9,0,.1,.4,.45},     {.62,.75},   {.44,.2,0,.11,0,.113,0},.7},      // yanak
    {{.03,.35,1.3,.6,0,.1,.4,.3},       {.8,.7},     {.1,.245,0,.12,0,.125,0},.8},     // oluk
    {{.02,.5,1.3,.4,0,.06,.2,.1},       {1.35,.5},   {0,.175,0,.1,0,.1,0}},            // ustdudak
    {{},                               {},          {}},                               // dudak
    {{.022,.9,1.3,.5,0,.08,.2,.1},      {1.15,.5},   {.05,.105,0,.1,0,.15,0}},         // cene
    {{},                               {.7,.5},     {0,.07,.3,.1,0,.125,0}},           // cenealti
    {{},                               {.5,.6},     {0,.105,1,.1,0,.05,0}},            // boyun
    {{},                               {.5,.3},     {}},                               // kulak
    {{},                               {.5,.9},     {}},                               // kapak
    {{},                               {.9,0},      {}},                               // kafa
};
static_assert(std::size(regions) == std::tuple_size_v<Weights>);

double modulation(const V3& p) {
    constexpr double wave[][4] = {
        {.71,.52,.33,.4}, {-.44,.83,.21,2.1}, {.9,-.37,.48,4.4},
        {.28,.61,-.72,1.3}, {-.95,-.41,.36,5.2}, {.35,-1.12,-.2,3.3}
    };
    double sum = 0;
    for (const auto& [x,y,z,f] : wave)
        sum += std::sin(p[0]*x + p[1]*y + p[2]*z + f);
    return std::clamp(.95 + .34*sum,.3,1.45);
}

uint32_t unorm(double value) {
    return static_cast<uint32_t>(std::round(255*std::clamp(value,0.,1.)));
}

void pack(uint32_t* out, const V3& p, const Weights& w) {
    constexpr double limits[] = {.12,1,3,1,1,.5,1,1};
    double dome[8]{}, crease[2]{}, age[7]{}, total=1e-6;
    for (size_t k=0; k<w.size(); ++k) {
        const auto& r = regions[k];
        if (r.dome[0] != 0 && w[k] >= .01) {
            total += w[k];
            for (int e=0; e<8; ++e) dome[e] += w[k]*r.dome[e];
        }
        for (int e=0; e<2; ++e) crease[e] += w[k]*r.crease[e];
        for (int e=0; e<7; ++e) age[e] += w[k]*r.age[e];
    }
    for (int e=0; e<8; ++e) {
        double value = e==0 ? dome[e]*modulation(p) : e==4 ? dome[e] : dome[e]/total;
        out[3+e/4] |= unorm(value/limits[e]) << (8*(e%4));
    }
    for (int e=0; e<2; ++e) out[5] |= unorm(crease[e]/2) << (8*e);
    for (int e=0; e<7; ++e) out[6+e/4] |= unorm(age[e]) << (8*(e%4));
}
}

N2 kubPay(const Weights& weights) {
    double dome = 0, pore = 0;
    for (size_t k=0; k<weights.size(); ++k) {
        if (regions[k].dome[0] != 0) dome += weights[k];
        pore += weights[k]*regions[k].pore;
    }
    return {std::min(1.,dome),std::min(1.,pore)};
}

std::vector<uint32_t> extra::kubbeTablo(const BasYuz& face) {
    constexpr int n=256, stride=8;
    constexpr double h=1./1024;
    std::vector<uint32_t> out(n*n*stride);
    std::vector<std::optional<V3>> points(n*n);
    for (int j=0; j<n; ++j) for (int i=0; i<n; ++i) {
        const int q = j*n+i;
        const double u=(4*i+2.5)*h, v=(4*j+2.5)*h;
        const V3 p = face.yer(u,v);
        if (p[2] == 0) continue;
        auto distinct = [&](const V3& r) {
            return std::abs(p[0]-r[0])+std::abs(p[1]-r[1])+std::abs(p[2]-r[2]) > .02;
        };
        if (distinct(face.yer(u+h,v)) && distinct(face.yer(u,v+h)) &&
            distinct(face.yer(u-h,v)) && distinct(face.yer(u,v-h))) points[q] = p;
        pack(&out[q*stride],p,face.agirlik(u,v));
    }
    // Extend UV islands by three cells, extrapolating from the previous pass only.
    for (int pass=0; pass<3; ++pass) {
        auto previous = points;
        for (int j=0; j<n; ++j) for (int i=0; i<n; ++i) {
            const int q=j*n+i;
            if (previous[q]) continue;
            V3 z{};
            int count=0;
            constexpr int steps[][2] = {{1,0},{-1,0},{0,1},{0,-1}};
            for (const auto& [a,b] : steps) {
                if (i+2*a<0 || i+2*a>=n || j+2*b<0 || j+2*b>=n) continue;
                const auto& r = previous[q+a+b*n];
                const auto& s = previous[q+2*a+2*b*n];
                if (!r || !s) continue;
                for (int e=0; e<3; ++e) z[e] += 2*(*r)[e]-(*s)[e];
                ++count;
            }
            if (count) {
                for (double& v : z) v /= count;
                points[q] = z;
            }
        }
    }
    // The terminal sample stores a reference point for the rings on the nose.
    if (auto tip = face.nokta("prn")) {
        const double sx=face.yer(.36,.66)[0];
        const double x=(*tip)[0]+6*((sx>0)-(sx<0)), y=(*tip)[1]+2;
        double best=1e9;
        auto ref=tip;
        for (const auto& p : points) {
            if (!p || (*p)[2]<(*tip)[2]-15) continue;
            const double dx=(*p)[0]-x, dy=(*p)[1]-y, distance=dx*dx+dy*dy;
            if (distance < best) { best=distance; ref=p; }
        }
        points.back() = ref;
    }
    for (size_t i=0; i<points.size(); ++i) if (points[i]) {
        for (int e=0; e<3; ++e)
            out[stride*i+e] = std::bit_cast<uint32_t>(static_cast<float>((*points[i])[e]));
    }
    return out;
}
}
