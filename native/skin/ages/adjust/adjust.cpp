#include "adjust.hpp"
#include <algorithm>
#include <cmath>
#include <utility>

namespace nobody::skin::ages {
namespace {
double yum(double a, double b, double x) {
    const double q = std::clamp((x-a)/(b-a), 0., 1.);
    return q*q*(3-2*q);
}
double sq(double x) { return x*x; }
double gozAlti(double x, double y) {
    return std::exp(-sq(sq((std::abs(x-200)-43)/24)) - sq(sq((y-264)/13)));
}
using Colour = std::array<double,3>;
constexpr Colour GOZ_ALTI{-.10,-.03,.07};
constexpr Colour CEP[]{{-3.33,-3.42,.46}, {-3.45,-3.06,.69}};
constexpr Colour CEP_ISIK[]{{.05,.5,.03}, {.25,.9,.05}};
double coord(int i, int n, double low, double width) {
    return (low + ((i+.5)/n)*width)*400;
}

// The temple was covered by hair in the source measurements. Both colour
// and gloss are blended towards the local forehead values using the same mask.
void temple(const Colour& target, std::vector<float>& o, int n, int m,
            const AdjustBox& kutu, AdjustRanges ar) {
    for (int j=0; j<m; ++j) for (int i=0; i<n; ++i) {
        const double x=coord(i,n,kutu[0],kutu[2]), y=coord(j,m,kutu[1],kutu[3]);
        const double w=cepPay(x,y);
        if (w<=.004) continue;
        for (int c=0; c<3; ++c) {
            const auto [l,u]=ar[c];
            float& v=o[4*(j*n+i)+c];
            v=float(v+w*(((target[c]-l)/(u-l))*255-v));
        }
    }
}
}

// src/doku/yasgenc.ts
double alinPay(double x, double y) {
    const double d=std::abs(x-200);
    return std::max(yum(308,318,y),yum(284,296,y)*std::max(yum(14,9,d),yum(74,82,d)));
}
double gencAtom(double x, double y, double a, int renk, int ib, double koyu) {
    const double al=alinPay(x,y), ga=gozAlti(x,y), yat=1-yum(.35,.65,std::abs(std::sin(a)));
    const double d=std::abs(x-200);
    const double ya=yum(20,32,d)*yum(100,88,d)*yum(186,200,y)*yum(268,254,y)*(1-al);
    if (!renk) return (.96+(.94-.96)*al-.12*ya)*(1-.7*al*yat)*(1-.6*ga);
    const double k=koyu>0 ? (ib ? .75+(.45-.75)*al : .92+(.85-.92)*al-.17*ya) : 1-.15*al;
    return k*(ib ? 1-.8*al*yat : 1)*(1-.6*ga);
}
double gencTane(double x, double y) { return 1-.5*alinPay(x,y); }
double gencAlaca(double x, double y) { return .55-.2*alinPay(x,y); }
double cepPay(double x, double y) {
    return std::max(1-yum(.72,1.12,std::hypot((x-121)/42,(y-332)/33)),
                    .75*(1-yum(.6,1.2,std::hypot((x-103)/20,(y-308)/20))));
}

void gencYay(int yas, std::vector<float>& o, int n, int m, const AdjustBox& kutu, AdjustRanges ar) {
    const auto X=[&](int i){ return coord(i,n,kutu[0],kutu[2]); };
    const auto Y=[&](int j){ return coord(j,m,kutu[1],kutu[3]); };
    if (yas==1) {
        std::vector<float> w(n*m);
        for (int j=0; j<m; ++j) for (int i=0; i<n; ++i) {
            const double x=X(i), y=Y(j), d=std::abs(x-200);
            w[j*n+i]=float(std::max(alinPay(x,y)*yum(366,358,y)*yum(104,94,d),
                                    .6*yum(204,214,y)*yum(262,252,y)*yum(34,42,d)*yum(98,88,d)));
        }
        // Gaussian of weighted pigment divided by the Gaussian of the mask.
        // Quantize at the same intermediate Float32Array writes as TypeScript.
        constexpr int R=16;
        double g[2*R+1];
        for (int q=-R; q<=R; ++q) g[q+R]=std::exp(-.5*sq(q/7.));
        for (int c=0; c<3; ++c) {
            std::vector<float> a(n*m), b=w;
            for (int i=0; i<n*m; ++i) a[i]=float(double(w[i])*o[4*i+c]);
            for (int dx : {1,0}) {
                const int dy=1-dx;
                std::vector<float> A(n*m), B(n*m);
                for (int j=0; j<m; ++j) for (int i=0; i<n; ++i) {
                    double p=0, r=0;
                    for (int q=-R; q<=R; ++q) {
                        const int x=i+q*dx, y=j+q*dy;
                        if (x<0 || y<0 || x>=n || y>=m) continue;
                        p+=g[q+R]*a[y*n+x];
                        r+=g[q+R]*b[y*n+x];
                    }
                    A[j*n+i]=float(p);
                    B[j*n+i]=float(r);
                }
                a.swap(A);
                b.swap(B);
            }
            for (int i=0; i<n*m; ++i) if (w[i]>.004 && b[i]>1e-4) {
                float& v=o[4*i+c];
                v=float(v+.82*w[i]*(double(a[i])/b[i]-v));
            }
        }
        for (int j=0; j<m; ++j) for (int i=0; i<n; ++i) {
            const double k=gozAlti(X(i),Y(j));
            if (k>.004) for (int c=0; c<3; ++c) {
                float& v=o[4*(j*n+i)+c];
                v=float(v+(k*GOZ_ALTI[c]*255)/(ar[c][1]-ar[c][0]));
            }
        }
    }
    temple(CEP[yas],o,n,m,kutu,ar);
}
void cepIsik(int yas, std::vector<float>& o, int n, int m, const AdjustBox& kutu, AdjustRanges ar) {
    temple(CEP_ISIK[yas],o,n,m,kutu,ar);
}

AtomAdjust cepDoku(std::vector<float>& izgara, int G) {
    const auto ham=izgara;
    std::vector<float> W(G*G);
    for (int j=0; j<G; ++j) for (int i=0; i<G; ++i) {
        const double x=((i+.5)/G)*400, y=((j+.5)/G)*400;
        const int k=j*G+i;
        const double w=x<160 ? cepPay(x,y)*(1-std::clamp(double(ham[(2*G*G+k)*4]),0.,1.)) : 0;
        W[k]=float(w);
        if (w<.01) continue;
        const int e=j*G+std::clamp(int(std::floor(((320-x)/400)*G)),0,G-1);
        for (int kat=0; kat<3; ++kat) for (int c=kat?0:1; c<(kat==2?3:4); ++c) {
            float& v=izgara[(kat*G*G+k)*4+c];
            v=float(v+w*(double(ham[(kat*G*G+e)*4+c])-v));
        }
    }
    return [W=std::move(W),G](std::vector<float> o) {
        // Mirror only original atoms. Newly appended entries must not be visited.
        const size_t n=o.size();
        for (size_t i=0; i<n; i+=8) {
            const double x=320.-o[i], y=o[i+1];
            if (x<104 || x>=160 || y<292 || y>368) continue;
            const double w=W[int(std::floor((y/400)*G))*G+int(std::floor((x/400)*G))];
            if (w>.02) o.insert(o.end(), {float(x),float(y),-o[i+2],o[i+3],o[i+4],o[i+5],
                                         float(w*o[i+6]),float(w*o[i+7])});
        }
        return o;
    };
}

// src/doku/yasdoksan.ts
bool doksanAtom(double x, double y, int renk) {
    return renk>0 || sq((x-201)/24)+sq((y-243)/15)>1;
}
double alinYatay(double x, double y, double a) {
    return y>298 && y<364 && std::abs(x-203)<78 && std::abs(std::sin(a))<.42 ? .45 : 1.;
}
double morPay(double x, double y) {
    return yum(1.35,.8,std::hypot((x-136)/17,(y-328)/16));
}
void sakakYay(std::vector<float>& o, int n, int m, const AdjustBox& kutu) {
    const double hx=(kutu[2]*400)/n, hy=(kutu[3]*400)/m;
    const int i0=int(std::floor(76/hx)), i1=int(std::ceil(190/hx));
    const int j0=int(std::floor((300-kutu[1]*400)/hy)), W=i1-i0, H=m-j0;
    std::vector<float> a(3*W*H);
    for (int j=0; j<H; ++j) for (int i=0; i<W; ++i) for (int c=0; c<3; ++c)
        a[3*(j*W+i)+c]=o[4*((j+j0)*n+i+i0)+c];
    for (int dx : {1,0}) {
        const int dy=1-dx;
        const double s=dx ? 14/hx : 8/hy;
        const int R=int(std::ceil(2*s));
        std::vector<float> b(a.size());
        for (int j=0; j<H; ++j) for (int i=0; i<W; ++i) {
            double w=0;
            Colour t{};
            for (int q=-R; q<=R; ++q) {
                const int x=i+q*dx, y=j+q*dy;
                if (x<0 || y<0 || x>=W || y>=H) continue;
                const double g=std::exp(-.5*sq(q/s));
                w+=g;
                for (int c=0; c<3; ++c) t[c]+=g*a[3*(y*W+x)+c];
            }
            for (int c=0; c<3; ++c) b[3*(j*W+i)+c]=float(t[c]/w);
        }
        a.swap(b);
    }
    for (int j=0; j<H; ++j) for (int i=0; i<W; ++i) {
        const double x=kutu[0]*400+(i+i0+.5)*hx, y=kutu[1]*400+(j+j0+.5)*hy;
        const double p=.92*std::max(morPay(x,y),yum(92,106,x)*yum(172,156,x)*yum(326,342,y));
        if (p>0) for (int c=0; c<3; ++c) {
            float& v=o[4*((j+j0)*n+i+i0)+c];
            v=float(v+p*(double(a[3*(j*W+i)+c])-v));
        }
    }
}
void dudakUstu(std::vector<float>& o, int n, int m, const AdjustBox& kutu, AdjustRanges ar) {
    for (int j=0; j<m; ++j) for (int i=0; i<n; ++i) {
        const double d=std::abs(coord(i,n,kutu[0],kutu[2])-200), y=coord(j,m,kutu[1],kutu[3]);
        const double w=yum(171,179,y)*yum(217,207,y)*yum(56,46,d);
        if (w>0) {
            const int q=4*(j*n+i);
            o[q]=float(o[q]-(255/(ar[0][1]-ar[0][0]))*.16*w);
            o[q+1]=float(o[q+1]+(255/(ar[1][1]-ar[1][0]))*.5*w);
        }
    }
}

std::vector<float> lekeEk(std::vector<float> o) {
    // UV mm, sigma, aspect ratio, angle, log melanin.
    static constexpr double LEKE[][6]{
        {131.5,336.5,.95,.7,.4,.34}, {137.2,331,.55,.8,1.2,.42},
        {133.4,325.8,1.15,.65,2.3,.30}, {141.6,326.6,.7,.8,.1,.36},
        {128.3,330.4,.45,.9,.7,.44}, {125.6,322.7,1.3,.6,1.9,.30},
        {146.1,333.8,.5,.75,2.8,.40}, {139,318.9,.85,.7,.9,.36},
        {121.9,335.2,.65,.85,1.5,.34}, {143.8,340.6,.9,.6,.2,.28},
        {130.2,316.4,.5,.8,2.1,.42}, {118.8,327.9,.8,.7,.5,.32},
        {135.6,343,.6,.8,2.6,.34}, {126,311.2,.95,.65,1.1,.30}
    };
    o.reserve(o.size()+16*std::size(LEKE));
    for (const auto& [x,y,s,k,a,g] : LEKE) for (int n : {0,1}) {
        const double d=n?.75:0, b=n?.6:1, q=n?.55:.78, t=a+1.1*n;
        o.insert(o.end(), {float(x+d*s*std::cos(a+.6)),float(y+d*s*std::sin(a+.6)),
                           float(std::cos(t)),float(std::sin(t)),float(s*k*b),float(2.65*s*b),
                           float(q*g),float(.12*q*g)});
    }
    return o;
}
}
