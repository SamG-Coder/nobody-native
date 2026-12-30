#include "extra.hpp"
#include "tables.hpp"
#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace nobody::skin::extra {
namespace {
constexpr std::string_view alphabet =
    "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
int symbol(std::string_view text, size_t offset) {
    auto code = alphabet.find(text.at(offset));
    if (code == std::string_view::npos) throw std::runtime_error("Invalid skin stroke symbol");
    return static_cast<int>(code);
}
constexpr double pi = std::numbers::pi;
}

// src/doku/sozluk.ts. Place half-step Catmull-Rom samples along each of the
// measured paths. Only free ends fade out, leaving a groove at joined ends.
std::vector<float> sozlukAc(std::string_view text, double mm, double gain, double width) {
    constexpr double strength[] = {.3,.6,.9,1.25};
    const auto h = [&](size_t i) { return symbol(text,i); };
    const double scale = mm/400;
    std::vector<float> out;
    for (size_t i=0; i+7<text.size();) {
        double x=(h(i)*64+h(i+1)+.5)/4096*400;
        double y=(h(i+2)*64+h(i+3)+.5)/4096*400;
        double angle=h(i+4)/32.*pi;
        const int n=h(i+5), k=h(i+6);
        const double depth=gain*.006*std::pow(16.,(k>>2)/15.);
        i += 7;
        std::array<V3,64> points;
        for (int j=0; j<=n; ++j) {
            const int code=h(i++);
            if (j) {
                x += 1.5*std::cos(angle);
                y += 1.5*std::sin(angle);
            }
            if (j && j<n) angle += ((code>>2)-7.5)*4*pi/180;
            points[j]={x,y,strength[code&3]};
        }
        if (!n) continue;
        const auto sample = [&](double s, int component) {
            const int j=std::min(n-1,static_cast<int>(std::floor(s)));
            const double f=s-j;
            auto p = [&](int e) {
                if (e<0) return 2*points[0][component]-points[1][component];
                if (e>n) return 2*points[n][component]-points[n-1][component];
                return points[e][component];
            };
            const double a=p(j-1), b=p(j), c=p(j+1), d=p(j+2);
            return .5*(2*b+(c-a)*f+(2*a-5*b+4*c-d)*f*f+(3*b-a-3*c+d)*f*f*f);
        };
        const double w=width*(1+std::min(1.,depth/.08));
        V3 last{};
        for (int j=0; j<=2*n; ++j) {
            const double s=double(j)/(2*n);
            const double u=std::min({(k&2)?1.:s/.4,(k&1)?1.:(1-s)/.4,1.});
            const V3 next{sample(j*.5,0)*scale,sample(j*.5,1)*scale,
                          depth*std::max(.15,sample(j*.5,2))*u*u*(3-2*u)};
            if (j) {
                for (double value : {last[0],last[1],next[0],next[1],last[2],next[2],w,0.})
                    out.push_back(static_cast<float>(value));
            }
            last=next;
        }
    }
    return out;
}

// src/doku/kulakiz.ts. Directional L* and a* adjustments for each ear tile.
std::vector<uint8_t> kulakIzKaro(int keyAge) {
    constexpr int ages[] = {8,24,58,90};
    auto age = std::find(std::begin(ages),std::end(ages),keyAge);
    if (age==std::end(ages)) throw std::invalid_argument("Expected ear atlas key age");
    const auto text=tables::doku_kulakiz_VERI[age-ages];
    auto q = [&](size_t i) { return symbol(text,i); };
    constexpr N2 dimensions[] = {
        {.22,1},{.22,2.2},{.22,4},{.4,1},{.4,2.2},{.4,4},{.75,1},{.75,2.2},{1.3,1.4}
    };
    constexpr int n=244;
    struct Tap { int u,v; float weight; };
    std::array<std::vector<Tap>,16*std::size(dimensions)> kernels;
    std::vector<float> light(n*n),red(n*n);
    for (size_t i=0; i+5<text.size(); i+=6) {
        const int x=(q(i)<<2)|(q(i+1)>>4), y=((q(i+1)&15)<<4)|(q(i+2)>>2);
        const int shape=((q(i+2)&3)<<2)|(q(i+3)>>4), angle=q(i+3)&15;
        const double l=.5*(q(i+4)-32), a=.4*(q(i+5)-32);
        auto& kernel=kernels.at(shape*16+angle);
        if (kernel.empty()) {
            const auto [sigma,aspect]=dimensions[shape];
            const int r=static_cast<int>(std::ceil(2.6*sigma*aspect*4));
            const double co=std::cos(pi*angle/12), si=std::sin(pi*angle/12);
            for (int v=-r; v<=r; ++v) for (int u=-r; u<=r; ++u) {
                double xx=(co*u+si*v)/4/(sigma*aspect), yy=(-si*u+co*v)/4/sigma;
                const double weight=std::exp(-.5*(xx*xx+yy*yy));
                if (weight>.03) kernel.push_back({u,v,static_cast<float>(weight)});
            }
        }
        for (auto [dx,dy,w] : kernel) {
            int u=x+dx, v=y+dy;
            if (u<0 || v<0 || u>=n || v>=n) continue;
            const int j=v*n+u;
            light[j]=static_cast<float>(light[j]+l*w);
            red[j]=static_cast<float>(red[j]+a*w);
        }
    }
    auto channel = [](double x) {
        return static_cast<uint8_t>(std::clamp(std::round(128+x),1.,255.));
    };
    std::vector<uint8_t> out(4*n*n,128);
    for (int j=0; j<n*n; ++j) {
        out[4*j]=channel((127./12)*light[j]);
        out[4*j+1]=channel((127./8)*red[j]);
    }
    return out;
}
}
