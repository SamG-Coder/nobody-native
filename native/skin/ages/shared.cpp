#include "shared.hpp"
#include "head/head.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace nobody::skin::ages {
#include "age-data.inc"

double genisKat(int y,double v) {
    constexpr double levels[][2]={{.65,-.2},{.5,0},{.5,.3}};
    const auto t=std::clamp((v-.69)/.06,0.,1.);
    return levels[y][0]+(levels[y][1]-levels[y][0])*t*t*(3-2*t);
}

std::array<double,4> yasAgirlik(double age) {
    return head::agirlik(age);
}

// src/doku/yasogrenci.ts. Each decoded byte adds to the previous one,
// modulo 64. Round only at the points where the source writes Float32Array.
std::vector<float> katsayi(const YasKanal& z) {
    std::vector<float> out(z.g*z.g);
    if (out.size()!=z.t.size()) throw std::invalid_argument("Incorrect age grid length");
    int s=0;
    for (size_t i=0; i<out.size(); ++i) {
        s=(s+KOD64.at(static_cast<unsigned char>(z.t[i])))&63;
        out[i]=float(z.a+(s/63.)*(z.b-z.a));
    }
    return out;
}

namespace {
struct Tap { int x; std::array<double,4> w; };
std::vector<Tap> axis(int g,int n,double offset,double scale) {
    std::vector<Tap> taps(n);
    for(int i=0;i<n;++i) {
        const double p=(offset+((i+.5)/n)*scale)*g-.5;
        const int x=int(std::floor(p));
        const double f=p-x;
        taps[i]={x,{std::pow(1-f,3)/6,(3*std::pow(f,3)-6*f*f+4)/6,
                    (-3*std::pow(f,3)+3*f*f+3*f+1)/6,std::pow(f,3)/6}};
    }
    return taps;
}
} // namespace

std::vector<float> ornekle(const std::vector<float>& v,int g,int X,int Y,
                           std::array<double,4> bounds) {
    if(g<=0||v.size()!=size_t(g*g)||X<=0||Y<=0)
        throw std::invalid_argument("Invalid age grid size");
    const auto xAxis=axis(g,X,bounds[0],bounds[2]);
    const auto yAxis=axis(g,Y,bounds[1],bounds[3]);
    std::vector<float> out(X*Y);
    for(int y=0;y<Y;++y) for(int x=0;x<X;++x) {
        double value=0;
        const auto& p=xAxis[x];
        const auto& r=yAxis[y];
        for(int j=0;j<4;++j) for(int i=0;i<4;++i) {
            const auto index=std::clamp(r.x-1+j,0,g-1)*g+std::clamp(p.x-1+i,0,g-1);
            value+=p.w[i]*r.w[j]*v[index];
        }
        out[y*X+x]=float(value);
    }
    return out;
}
} // namespace nobody::skin::ages
