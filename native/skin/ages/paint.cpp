// src/doku/yasboya.ts. Preserve JS number intermediates and round on writes
// into Float32Array and Uint8ClampedArray equivalents, including halfway ties.
#include "paint.hpp"
#include "shared.hpp"
#include "adjust/adjust.hpp"
#include "burun.hpp"
#include "relief.hpp"
#include "spots.hpp"
#include "skin/atlas/kirisik.hpp"

#include <algorithm>
#include <cmath>
#include <span>
#include <stdexcept>

namespace nobody::skin::ages {
namespace {
using Plane = std::vector<float>;
using Patch = std::array<double, 6>;
constexpr int GX = 176, GY = 124, LX = 88, LY = 62;
constexpr int keyAge[] = {8, 24, 90};

// UV millimetres, radius and three channel corrections. Fill the optional
// grazing-incidence channel with the specular correction as in yasboya.ts.
constexpr Patch PARILTI_YER_8[] = {
    {200.4, 235.5, 6, 0.2, -0.55, 0.2},
    {210.7, 243, 5, 0.3, -0.3, 0.3},
    {200.8, 266, 10, -0.25, 0.05, -0.25},
    {199.3, 280, 8, -0.3, 0.1, -0.3},
    {156, 242, 15, -0.9, 0.3, -0.9},
    {225, 344, 9, 0.9, 0, 0},
    {266, 326, 10, 0.8, 0, 0},
    {264, 318, 13, -0.8, 0.1, -0.8},
    {271, 333, 14, -1.3, 0.1, -1.3},
    {312, 186, 8, -0.4, 0.1, -0.4},
    {305, 172, 8, -0.4, 0.1, -0.4},
    {88, 186, 8, -0.4, 0.1, -0.4},
    {95, 172, 8, -0.4, 0.1, -0.4},
    {240, 280, 8, -0.35, 0.05, -0.35},
    {160, 280, 8, -0.35, 0.05, -0.35},
};
constexpr Patch PARILTI_YER_24[] = {
    {222, 340, 9, 0.8, 0, 0},
    {219, 322, 10, 0.85, 0, 0},
    {274, 347, 7, -0.4, 0.05, -0.4},
    {262, 352, 8, -0.3, 0.05, -0.3},
    {195.7, 237.1, 7, -0.1, -0.6, -0.1},
    {207, 242.5, 7, 0.7, -0.55, 0.7},
    {198.3, 262, 9, -0.1, -0.1, -0.1},
    {160, 243, 14, -0.2, 0.05, -0.2},
    {257, 313, 12, -0.3, 0.1, -0.3},
    {252, 336, 14, -0.35, 0.1, -0.35},
    {275, 336, 7, -0.7, 0.1, -0.7},
    {246, 243, 6, -0.5, 0.2, -0.5},
    {255, 243.5, 6, -0.5, 0.2, -0.5},
    {263, 246.5, 6, -0.5, 0.2, -0.5},
    {306, 220, 9, 0.45, -0.3, 0.45},
    {324, 198, 13, -0.95, 0.2, -0.95},
    {327, 179, 12, -0.85, 0.2, -0.85},
    {336, 161, 12, -1.05, 0.2, -1.05},
    {330, 145, 9, -0.65, 0.15, -0.65},
};
constexpr Patch TEN_YER_8[] = {
    {190.5, 296, 7, 0.36, -0.2, 0},
    {206, 304, 9, -0.12, -0.35, 0},
    {327, 206, 5, -0.3, 0, 0},
    {321, 194, 5, -0.18, 0, 0},
    {317, 186, 6, -0.18, 0, 0},
    {204, 264, 9, 0.35, 0.15, 0},
    {231.5, 273.5, 4.5, 0.35, -0.45, 0},
    {228.3, 265, 4, 0.28, -0.6, 0},
    {226, 240, 9, 0.7, 0.47, 0},
    {242, 254, 8, -0.12, -0.1, 0},
    {223, 259, 7, -0.1, -0.18, 0},
    {246, 299, 8, -0.26, -0.22, 0},
    {214, 316, 10, -0.2, -0.06, 0},
    {227, 292, 7, 0.2, 0.15, 0},
    {202, 280, 7, -0.18, -0.18, 0},
    {279, 267, 7, 0.3, 0.2, 0},
    {291, 270, 12, 0.16, 0.1, 0},
};
constexpr Patch TEN_YER_24[] = {
    {118, 300, 16, 0.22, 0.11, 0},
    {106, 276, 12, 0.29, 0.14, 0},
    {134, 316, 12, 0.22, 0.11, 0},
    {102, 316, 12, 0.21, 0.1, 0},
    {138, 288, 12, 0.12, 0.06, 0},
    {98, 296, 8, 0.2, 0.1, 0},
    {118, 316, 8, 0.1, 0.05, 0},
    {122, 284, 8, 0.08, 0.04, 0},
    {138, 300, 8, 0.08, 0.04, 0},
};

double square(double x) { return x * x; }

void fillFixed(YasBoya& paint, const DeriData& data, int n) {
    auto& S = paint.sabit;
    auto& S2 = paint.sabit2;
    S.resize(4*n*n);
    S2.resize(4*n*n);
    const auto& bel = data.bel;
    const int m = int(std::round(std::sqrt(bel.size()/2.0)));
    if (m < 2 || size_t(2*m*m) != bel.size()) throw std::invalid_argument("Invalid skin onset grid");
    const double k = n/400.0;

    // Rasterize wrinkle onset age, measurement coverage and paper-like relief.
    for (int j = 0; j < n; ++j) for (int i = 0; i < n; ++i) {
        const double u = (i+.5)/n, v = (j+.5)/n;
        const double X = u*(m-1), Y = v*(m-1);
        const int x = std::min(m-2,int(X)), y = std::min(m-2,int(Y));
        const double f = X-x, h = Y-y;
        const int o = 2*(y*m+x), q = 4*(j*n+i);
        auto sample = [&](int z) {
            return (bel[o+z]*(1-f)+bel[o+2+z]*f)*(1-h)
                 + (bel[o+2*m+z]*(1-f)+bel[o+2*m+2+z]*f)*h;
        };
        S[q] = uint8_t(std::round(2.55*sample(0)));
        S2[q+2] = uint8_t(std::min(255.0,std::round((255/1.6)*sample(1))));
        const double kx = (u-YAS_BENEK[0])/YAS_BENEK[2], ky = (v-YAS_BENEK[1])/YAS_BENEK[3];
        if (kx > 0 && ky > 0 && kx < 1 && ky < 1)
            S2[q] = uint8_t(std::round(255*kaplama(kx,ky)));
    }
    auto disc = [n](double x, double y, double radius, auto write) {
        const double r = std::ceil(radius);
        const int top = std::max(0,int(std::floor(y-r))), bottom = std::min(n-1,int(std::ceil(y+r)));
        const int left = std::max(0,int(std::floor(x-r))), right = std::min(n-1,int(std::ceil(x+r)));
        for (int j=top; j<=bottom; ++j) for (int i=left; i<=right; ++i) {
            const double d = std::hypot(i+.5-x,j+.5-y)/radius;
            if (d<1) write(4*(j*n+i),uint8_t(std::round(255*std::min(1.0,2-2*d))));
        }
    };

    int c=0;
    for (const auto& xy : wrinkles::paintCurves()) {
        const size_t p = xy.size()/4*2;
        const int o = 4*(std::min(n-1,int(xy[p+1]*k))*n+std::min(n-1,int(xy[p]*k)));
        const double seed = std::sin(c*127.1+311.7)*43758.5453;
        const auto onset = uint8_t(std::round(2.55*std::max(16.0,S[o]/2.55-8+16*(seed-std::floor(seed)))));
        for (size_t i=0; i+3<xy.size(); i+=2) {
            const double dx=xy[i+2]-xy[i], dy=xy[i+3]-xy[i+1];
            const int length = std::max(1,int(std::ceil(std::hypot(dx,dy)*k/1.5)));
            for (int q=0; q<length; ++q)
                disc((xy[i]+dx*q/length)*k,(xy[i+1]+dy*q/length)*k,3*k,[&](int z,uint8_t w) {
                    S[z]=onset;
                    S[z+1]=std::max(S[z+1],w);
                });
        }
        ++c;
    }
    // P's pore density channel locates the lips. Two separable box filters
    // grow the influence to cover the four-millimetre band around them.
    Plane T(n*n);
    for (int i=0; i<n*n; ++i) T[i]=float(std::max(0.0,1-data.Y[4*(n*n+i)+2]/68.0));
    const int R=int(std::round(2*k));
    for (int pass=0; pass<4; ++pass) {
        const int a=pass%2?n:1, b=pass%2?1:n;
        Plane out(n*n);
        for (int s=0; s<n; ++s) {
            double t=0;
            for (int i=-R; i<n; ++i) {
                if (i+R<n) t+=T[s*b+(i+R)*a];
                if (i-R-1>=0) t-=T[s*b+(i-R-1)*a];
                if (i>=0) out[s*b+i*a]=float(t/(2*R+1));
            }
        }
        T.swap(out);
    }
    for (int i=0; i<n*n; ++i) S[4*i+3]=uint8_t(std::round(255*std::min(1.0,2.5*T[i])));
    for (auto [x,y,radius] : KIMLIK_BEN)
        disc(x*k,y*k,(2.4*radius+.8)*k,[&](int o,uint8_t w) { S[o+2]=std::max(S[o+2],w); });
}

// Decode 6-bit or 12-bit deltas. These ranges differ from the portrait-grid
// coefficients in yasogrenci.ts, which only have six-bit deltas.
Plane yasAc(const YasKanal& grid) {
    const auto& [g,a,b,t] = grid;
    Plane v(g*g);
    const size_t h=t.size()/v.size();
    if ((h!=1 && h!=2) || h*v.size()!=t.size()) throw std::invalid_argument("Invalid age channel");
    const int M = 1 << (6*h);
    int s=0;
    size_t p=0;
    for (float& value : v) {
        int q=0;
        for (size_t k=0; k<h; ++k) q=q*64+KOD64[static_cast<unsigned char>(t[p++])];
        s=(s+q)%M;
        value=float(a+(s/double(M-1))*(b-a));
    }
    return v;
}

struct Spline {
    std::array<int,4> indices;
    std::array<float,4> weights;
};
template<int G>
std::array<Spline,G> karma(int g, double a0, double a1) {
    std::array<Spline,G> samples;
    for (int i=0; i<G; ++i) {
        const double x = (a0+((i+.5)/G)*a1)*g-.5;
        const int X = int(std::floor(x));
        const double t = x-X, u = 1-t, cube = t*t*t;
        samples[i].weights={float(u*u*u/6),float((3*cube-6*t*t+4)/6),
                            float((-3*cube+3*t*t+3*t+1)/6),float(cube/6)};
        for (int q=0;q<4;++q) samples[i].indices[q]=std::clamp(X+q-1,0,g-1);
    }
    return samples;
}

void paintGrid(Plane& o, int channel, const YasKanal& grid, bool middle) {
    const auto [l,u] = YAS_AR[channel];
    const double scale = 255/(u-l);
    const double X0 = middle ? (YAS_KUTU[0]-YAS_ORTA[0])/YAS_ORTA[2] : 0;
    const double Y0 = middle ? (YAS_KUTU[1]-YAS_ORTA[1])/YAS_ORTA[3] : 0;
    const double XB = middle ? YAS_KUTU[2]/YAS_ORTA[2] : 1;
    const double YB = middle ? YAS_KUTU[3]/YAS_ORTA[3] : 1;
    const auto v=yasAc(grid);
    const auto xs=karma<GX>(grid.g,X0,XB);
    const auto ys=karma<GY>(grid.g,Y0,YB);
    std::array<int,4> cached{-1,-1,-1,-1};
    std::array<std::array<float,GX>,4> rows{};
    for (int j=0;j<GY;++j) {
        std::array<float,GX> line{};
        for (int q=0;q<4;++q) {
            const int y=ys[j].indices[q], slot=y&3;
            auto& row=rows[slot];
            if (cached[slot]!=y) {
                cached[slot]=y;
                for (int i=0;i<GX;++i) {
                    double sum=0;
                    for (int k=0;k<4;++k)
                        sum+=double(xs[i].weights[k])*v[y*grid.g+xs[i].indices[k]];
                    row[i]=float(sum);
                }
            }
            for (int i=0;i<GX;++i) line[i]=float(line[i]+double(ys[j].weights[q])*row[i]);
        }
        const double qy=Y0+((j+.5)/GY)*YB;
        for (int i=0;i<GX;++i) {
            const int e=4*(j*GX+i)+channel;
            if (!middle) o[e]=float((line[i]-l)*scale);
            else {
                const double p=X0+((i+.5)/GX)*XB;
                const double k=std::clamp(25*std::min({p,1-p,qy,1-qy}),0.0,1.0);
                if (k>0) o[e]=float(o[e]+scale*k*line[i]);
            }
        }
    }
}

double coord(int i, int count, int axis) {
    return (YAS_KUTU[axis]+((i+.5)/count)*YAS_KUTU[axis+2])*400;
}

void broadColour(Plane& o, int y, int c, double pay) {
    Plane original(GX*GY);
    for (int i=0;i<GX*GY;++i) original[i]=o[4*i+c];
    Plane a=original;
    for (int axis=0;axis<2;++axis) {
        Plane b(GX*GY);
        for (int j=0;j<GY;++j) for (int i=0;i<GX;++i) {
            double s=0,w=0;
            for (int q=-8;q<=8;++q) {
                const int x=i+(axis?0:q), z=j+(axis?q:0);
                if (x<0 || z<0 || x>=GX || z>=GY) continue;
                const double g=std::exp(-.5*square(q/3.6));
                s+=g*a[z*GX+x];
                w+=g;
            }
            b[j*GX+i]=float(s/w);
        }
        a.swap(b);
    }
    for (int i=0;i<GX*GY;++i) {
        const double v=YAS_KUTU[1]+((i/GX+.5)/GY)*YAS_KUTU[3];
        o[4*i+c]=float(o[4*i+c]+pay*genisKat(y,v)*(double(original[i])-a[i]));
    }
}

void applyPatches(Plane& out, std::span<const Patch> patches, bool shininess) {
    const int w = shininess?LX:GX, h=shininess?LY:GY;
    for (auto [u,v,r,a,b,c] : patches) {
        const std::array<double,3> delta = shininess?std::array{a,c,b}:std::array{a,b,c};
        for (int j=0; j<h; ++j) for (int i=0; i<w; ++i) {
            const double x=coord(i,w,0), y=coord(j,h,1);
            const double influence=std::exp(-(square(x-u)+square(y-v))/(r*r));
            if (!shininess && influence<=.004) continue;
            for (int k=0;k<3;++k) {
                const auto [lo,hi]=shininess ? YAS_LR[k]:YAS_AR[k];
                auto& value=out[4*(j*w+i)+k];
                value=float(value+(255/(hi-lo))*delta[k]*influence);
            }
        }
    }
}

Plane colourMap(int y) {
    Plane o(GX*GY*4,255);
    for (int c=0;c<3;++c) {
        paintGrid(o,c,YAS_BOYA[y].taban[c],false);
        paintGrid(o,c,YAS_BOYA[y].orta[c],true);
    }
    broadColour(o,y,1,1);
    broadColour(o,y,0,GENIS_MEL);

    if (y==2) {
        sakakYay(o,GX,GY,YAS_KUTU);
        dudakUstu(o,GX,GY,YAS_KUTU,YAS_AR);
    } else {
        const auto f=burunGenis(y);
        for (int i=0;i<GX*GY;++i) {
            const auto correction=f(coord(i%GX,GX,0),coord(i/GX,GY,1));
            for (int c=0;c<2;++c) {
                const auto [lo,hi]=YAS_AR[c];
                o[4*i+c]=float(o[4*i+c]+(255/(hi-lo))*correction[c]);
            }
        }
        const auto& grid=YAS_OGRENCI[y].grid;
        for (int c=0;c<2;++c) {
            const auto& channel=grid.at(c?"kan":"mel");
            const auto v=ornekle(kabaRenk(channel,c?1:GENIS_MEL,y,genisKat),IZGARA,GX,GY,YAS_KUTU);
            const auto [lo,hi]=YAS_AR[c];
            for (int i=0;i<GX*GY;++i) {
                const double weight=olukPay(coord(i%GX,GX,0),coord(i/GX,GY,1));
                o[4*i+c]=float(o[4*i+c]+(255/(hi-lo))*v[i]*weight);
            }
        }
        applyPatches(o,y?std::span<const Patch>(TEN_YER_24):std::span<const Patch>(TEN_YER_8),false);
        gencYay(y,o,GX,GY,YAS_KUTU,YAS_AR);
        solYaz(y,o,GX,GY,YAS_KUTU,YAS_AR);
    }
    return o;
}

Plane lightMap(int ageIndex) {
    Plane o(LX*LY*4);
    for (int c=0;c<4;++c) {
        const auto& channel=YAS_PARLAK[ageIndex][c];
        const int g=channel.g;
        const auto a=yasAc(channel);
        const auto [l,u]=YAS_LR[c];
        const double scale=255/(u-l);
        for (int j=0;j<LY;++j) for (int i=0;i<LX;++i) {
            const double x=std::max(0.0,((i+.5)/LX)*g-.5), y=std::max(0.0,((j+.5)/LY)*g-.5);
            const int X=std::min(g-2,int(x)), Y=std::min(g-2,int(y)), k=Y*g+X;
            const double f=std::min(1.0,x-X), h=std::min(1.0,y-Y);
            const double value=(a[k]*(1-f)+a[k+1]*f)*(1-h)+(a[k+g]*(1-f)+a[k+g+1]*f)*h;
            o[4*(j*LX+i)+c]=float(scale*(value-l));
        }
    }
    const auto& grid=YAS_OGRENCI[ageIndex].grid;
    for (int rough=0;rough<2;++rough) {
        const auto& t=grid.at(rough?"puruz":"parla");
        const auto m=ornekle(katsayi(t),t.g,LX,LY,YAS_KUTU);
        for (int c=rough?2:0;c<(rough?3:2);++c) {
            const auto [l,u]=YAS_LR[c];
            for (size_t i=0;i<m.size();++i)
                o[4*i+c]=float(o[4*i+c]+(255/(u-l))*std::log(std::max(.2,double(m[i]))));
        }
    }
    if (ageIndex<2) {
        applyPatches(o,ageIndex?std::span<const Patch>(PARILTI_YER_24):std::span<const Patch>(PARILTI_YER_8),true);
        cepIsik(ageIndex,o,LX,LY,YAS_KUTU,YAS_LR);
    }
    for (float& value:o) value=std::clamp(value,0.f,255.f);
    return o;
}

std::vector<uint8_t> karis2(const std::array<Plane,3>& tiles, const std::array<double,4>& weights) {
    // Age 58 is already in the primary skin texture and is blended on the GPU.
    const double sum=weights[0]+weights[1]+weights[3];
    const int a=weights[0]>0?0:(weights[1]>0?1:(weights[3]>0?2:1));
    const auto& A=tiles[a];
    std::vector<uint8_t> bytes(A.size());
    const bool mix=weights[0]>0 && weights[1]>0;
    const double p=mix?weights[0]/sum:1, q=mix?weights[1]/sum:0;
    for (size_t i=0;i<A.size();++i) {
        const double value=mix?p*A[i]+q*tiles[1][i]:double(A[i]);
        bytes[i]=uint8_t(std::nearbyint(std::clamp(value,0.0,255.0)));
    }
    return bytes;
}
} // namespace

YasBoya yasBoyaKur(const DeriData& data, double age) {
    const int n=int(std::round(std::sqrt(data.Y.size()/32.0))), nB=2*n;
    if (n<1 || size_t(32*n*n)!=data.Y.size()) throw std::invalid_argument("Invalid skin region tiles");
    YasBoya result;
    fillFixed(result,data,n);
    const std::vector<uint8_t> metric(data.Y.begin()+16*n*n,data.Y.begin()+20*n*n);
    std::array<Plane,3> colour,light;
    for (int index=0;index<3;++index) {
        const auto& source=YAS_BOYA[index];
        result.benek[index]=spotMap(keyAge[index],source.leke,source.damar,n,nB,metric);
        if (index==2) writeRelief(result.benek[index],nB,nB/(400*YAS_BENEK[2]));
        colour[index]=colourMap(index);
        light[index]=lightMap(index);
    }
    const auto w=yasAgirlik(age);
    result.karo=karis2(colour,w);
    result.isik=karis2(light,w);
    const double tint=w[0]*YAS_BOYA[0].renk+w[1]*YAS_BOYA[1].renk+w[2]+w[3]*YAS_BOYA[2].renk;
    const double relief=w[0]*.55+w[1]*.85+w[2]+w[3]*1.25;
    result.sayi={age==58?0.0:1.0,std::clamp(age,8.0,90.0)/100,tint,relief,w[0],w[1],w[2],w[3]};
    return result;
}
} // namespace nobody::skin::ages
