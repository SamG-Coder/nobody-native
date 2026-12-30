// Age-specific scalp, brow and beard pigmentation, src/kil/yas.ts:414-445.
#include "hair.hpp"
#include "yon.hpp"
#include "age/young.hpp"
#include "head/head.hpp"

#include <limits>
#include <stdexcept>

namespace nobody::hair {
namespace {
using head::yum;

// Coordinate hash used by both the density mask and the hair shader.
double rastJ(uint32_t x) {
    uint32_t h = x * 747796405u + 2891336453u;
    h = ((h >> ((h >> 28) + 4)) ^ h) * 277803737u;
    return ((h >> 22) ^ h) / 4294967296.;
}
double gurultuJ(V3 p, double b, double k) {
    V3 w;
    uint32_t cell[3];
    for (int i = 0; i < 3; ++i) {
        const double q = p[i]/b + k, f = q - std::floor(q);
        cell[i] = uint32_t(int(std::floor(q))+512);
        w[i] = f*f*(3-2*f);
    }
    double t = 0.;
    for (int j = 0; j < 8; ++j) {
        const uint32_t x = cell[0] + (j & 1), y = cell[1] + ((j>>1) & 1), z = cell[2] + (j>>2);
        t += (j&1 ? w[0] : 1-w[0]) * (j&2 ? w[1] : 1-w[1]) * (j&4 ? w[2] : 1-w[2])
            * rastJ((x*73856093u) ^ (y*19349663u) ^ (z*83492791u));
    }
    return 2*t-1;
}
double kus8(double x, double y, double z) {
    if (x > -28 || y < 22 || y > 106 || z < 5) return 0;
    const double h = (y-62)/16;
    return yum(28,40,-x)*yum(22,36,y)*yum(106,96,y) *
        yum(-10,26,z-25-4*std::exp(-h*h)-6*gurultuJ({x,y,z},12,87)-4*gurultuJ({x,y,z},4.5,13));
}
double acik24(double x, double y, double z) {
    const double w = yum(38,50,std::abs(x))*yum(8,18,y)*yum(-22,-8,z);
    return w ? w*(1-std::pow(yum(2,22,age::sakakIcJ(x,y,z)),1.5)) : 0;
}

using Plane = std::vector<float>;
void accum(float& dst, double term) { dst = float(dst+term); }
void blurEdge(Plane& a, int n) {
    for (auto& v : a) v = float(std::min(1., v/90.));
    Plane b(n*n);
    for (int axis = 0; axis < 2; ++axis) {
        for (int j = 0; j < n; ++j) for (int i = 0; i < n; ++i) {
            double s = 0, w = 0;
            for (int q = -9; q <= 9; ++q) {
                const int x = i + (axis ? 0:q), z = j + (axis ? q:0);
                if (x < 0 || z < 0 || x >= n || z >= n) continue;
                const double d = q/1.7, g = std::exp(-0.5*d*d);
                s += g * a[z*n + x];
                w += g;
            }
            b[j*n+i] = float(s/w);
        }
        a.swap(b);
    }
}

struct MaskBuffers {
    int n;
    std::vector<uint8_t> m;
    Plane D, D8, S24, F8, W, Ds, Dk, Dy;
    explicit MaskBuffers(int size) : n(size), m(8*n*n), D(n*n), D8(n*n), S24(n*n),
        F8(n*n), W(n*n), Ds(n*n), Dk(n*n), Dy(n*n) {}

    // Densities are Float32Array accumulations. W is shared by the age-8 and
    // age-24 passes, whose weights and accumulation order are identical.
    template<class F>
    void each(int x, int y, int r, F f) {
        for (int b = -r; b <= r; ++b) for (int a = -r; a <= r; ++a) {
            if (x+a < 0 || x+a >= n || y+b < 0 || y+b >= n) continue;
            f((y+b)*n+x+a, a*a+b*b);
        }
    }
    void project(int u, int v, double w24, double w8, double edge, double kf8, double a24) {
        each(u,v,2,[&](int i, int d) {
            const double e = std::exp(-d/3.);
            accum(D[i], w24*e);
            accum(Dk[i], e*edge);
            accum(D8[i], w8*e);
            accum(F8[i], kf8*e);
            accum(S24[i], a24*e);
            accum(W[i], e);
        });
    }
    void young(const Teller& genc, const Kafa& k) {
        const int scalp = gencSac(genc);
        for (int i = 0; i < genc.kok.sayi; ++i) {
            const auto* row = genc.tel.data() + i*KELIME;
            if (i >= scalp && ((row[7] & 255) != unsigned(TUR.sakal) || row[11] < 2)) continue;
            const auto* tri = k.ucgen.data() + 3*row[0];
            const double b1 = (row[1] & 65535)/65535., b2 = (row[1]>>16)/65535., b0 = 1-b1-b2;
            const auto interpolate = [&](const Plane& p, int width, int channel) {
                return b0*p[width*tri[0]+channel] + b1*p[width*tri[1]+channel] + b2*p[width*tri[2]+channel];
            };
            const int u = int(std::floor(n*interpolate(k.uv,2,0))), v = int(std::floor(n*interpolate(k.uv,2,1)));
            if (i >= scalp) {
                each(u,v,2,[&](int j,int d) { accum(Ds[j], std::exp(-d/2.)); });
                continue;
            }
            const double c8 = unpackHalf(uint16_t(row[11])), c24 = unpackHalf(uint16_t(row[11]>>16));
            const double ys = yum(40,54,std::abs(1000.*k.konum[3*tri[0]]));
            const double yk = 1-0.88*ys*(1-yum(70,92,1000.*k.konum[3*tri[0]+1]));
            V3 p;
            for (int j = 0; j < 3; ++j) p[j] = 1000*interpolate(k.konum,3,j);
            const auto [x,y,z] = p;
            const double kn = c24 < 30 && z > 0 && ys < 1 ? 1-ys : 0;
            const double g8 = kn ? kn*(1.6+5.5*gurultuJ(p,11,5)+3.5*gurultuJ(p,4.5,19)) : 0;
            const double g24 = kn ? kn*(2.8*gurultuJ(p,13,17)+1.4*gurultuJ(p,4.5,19)) : 0;
            const double ge = yum(34,46,std::abs(x))*6*yum(68,86,y)*yum(110,96,y);
            const double y24 = yum(66,78,y), gk = ge/10;
            const double k8 = (1-0.5*(1-yk))*std::pow(yum(8-4*ys+2*gk,31-5*ys+6*gk,c8+g8-ge-2*(1-ys)),1+1.2*ys);
            const double k24 = (1-0.6*(1-yk))*((1-y24)*yum(5+ys,21.5+7*ys,c24)+y24*yum(9+0.1*ys,38-10*ys,c24+g24));
            const double edge = yum(66,76,y)*yum(-4,10,z)*yum(3,12,c24);
            project(u,v,k24,k8,edge,kus8(x,y,z),acik24(x,y,z));
        }
    }
    void original(const Kokler& roots, const Kafa& k) {
        for (int i = 0; i < roots.sayi; ++i) {
            const int u = int(std::floor(double(roots.uv[2*i])*n));
            const int v = int(std::floor(double(roots.uv[2*i+1])*n));
            const auto kind = roots.tur[i];
            const int channel = kind == TUR.sakal ? 0 : kind == TUR.kas ? 1 : kind == TUR.sac ? 2 : 3;
            if (channel == 3) continue;
            each(u,v,1,[&](int j,int){ m[4*j+channel] = 255; });
            if (kind != TUR.sac) continue;
            const int index = 3*k.ucgen[3*roots.ucgen[i]];
            const double x = 1000.*k.konum[index], y = 1000.*k.konum[index+1], z = 1000.*k.konum[index+2];
            const double X = std::abs(x);
            if (roots.cap[i] > 30) {
                const double ic0 = age::gencOnu(x,y)+3-z;
                const double w58 = (z > 0 && y < 88 ? 1-yum(34,52,X)*(1-yum(0,20,ic0)) : 1)
                    * (z < -20 ? yum(-72,-10,y) : 1);
                const double ge = 6*yum(68,86,y)*yum(110,96,y);
                const double t = yum(0,24,ic0-0.6*ge);
                const double w8 = w58*(1-yum(30,44,X)*yum(46,60,y)*yum(114,100,y)*yum(-60,-30,z)*(1-t*t));
                const double w24 = w58*(1-yum(22,34,X)*yum(74,86,y)*yum(114,100,y)*yum(8,22,z)
                    * (1-yum(4,18,age::ic24(x,y,z))));
                const double edge = w24 > 0.4 ? yum(66,76,y)*yum(-4,10,z) : 0;
                project(u,v,w24,w8,edge,kus8(x,y,z),acik24(x,y,z));
            }
            // Age 90 keeps the sides, nape and just a trace of grey at the crown.
            const double on = yum(-15,42,z);
            const double w = (1-yum(80,108,y+14*on)*(1-(1-0.6*on)*yum(28,46,X))*yum(-78,-44,z))
                * (1-0.6*on)
                * (1-yum(34,52,X)*yum(8,22,y)*yum(104,88,y)*(1-yum(2,27,sacOnu(x,y)-z)))
                * (1-0.7*yum(4,-26,z)*yum(66,30,y))
                * (1-yum(24,34,x)*yum(66,80,y)*(1-yum(0,14,39-6*yum(84,70,y)-z)));
            const double wt = std::max(w,0.55*yum(84,113,y));
            if (wt >= 0.05) each(u,v,2,[&](int j,int d) { accum(Dy[j],wt*std::exp(-d/3.)); });
        }
    }
    void finish() {
        blurEdge(Dk,n);
        for (int i = 0; i < n*n; ++i) {
            const double u = std::abs(((i%n+0.5)/n)*400-200), v = ((i/n+0.5)/n)*400;
            const int j = 4*(n*n+i);
            const double count = std::max(double(W[i]),1e-6);
            // Uint8Array truncates these masks. This differs from the
            // rounded unorm conversion used by the actual texture writes.
            m[4*i+3] = uint8_t(std::min(255.,0.8*D[i])*(1-S24[i]/count));
            m[j] = uint8_t(255*0.85*(1-std::exp((-1.6*Ds[i])/255)));
            m[j+1] = uint8_t(std::min(255.,0.9*Dy[i]));
            m[j+2] = uint8_t(255*std::min(1.,2.*Dk[i])*yum(322,344,v)*(0.12+0.16*yum(26,50,u)));
            m[j+3] = uint8_t(std::min(255.,0.8*D8[i])*(1-F8[i]/count));
        }
    }
};
} // namespace

std::vector<uint8_t> yasMaske(const Teller& T, const Teller& genc, const Kafa& kafa, int n) {
    if (n < 1 || n > std::numeric_limits<int>::max()/8/n)
        throw std::invalid_argument("Invalid hair age mask dimensions");
    MaskBuffers masks(n);
    masks.young(genc,kafa);
    masks.original(T.kok,kafa);
    masks.finish();
    return std::move(masks.m);
}

std::array<double,12> deriPay(double age) {
    const auto w = head::agirlik(age);
    const double g1 = age > 24 && age < 58 ? std::min(w[1],std::pow(kis((55-age)/28,0,1),2.2)) : w[1];
    auto t = [&](double a,double b,double c,double d) { return a*w[0]+b*w[1]+c*w[2]+d*w[3]; };
    auto ts = [&](double a,double b,double c,double d) { return a*w[0]+b*g1+c*(w[2]+w[1]-g1)+d*w[3]; };
    return {t(0,0.1,1,0.06)*yum(16,23.5,age), t(0.9,0.85,1,0.06), ts(2.2,2.6,1,0),
            t(0,0,0,0.75), ts(2.3,2,1,0), ts(0.92,0.95,0,0), w[0]/std::max(1e-6,w[0]+w[1]),
            0.055*w[1]*yum(16,23.5,age)+0.16*w[3], 0.42*w[3], 0,0,0};
}
namespace {
// Texture reads mirror the two clamp-to-edge, bilinear samplers of
// YASDERI_WGSL. Both textures are RGBA8 and use texel-centred UVs.
using Pixel = std::array<float,4>;
float mix(float a, float b, float t) { return (1-t)*a+t*b; }
float smooth(float a, float b, float x) {
    const float t = std::clamp((x-a)/(b-a),0.f,1.f);
    return t*t*(3-2*t);
}
uint8_t unorm(float x) {
    return uint8_t(std::nearbyint(std::clamp(x,0.f,1.f)*255.f));
}
struct Sampler {
    int a,b,c,d;
    float u,v;
    Sampler(int x,int y,int size,int n) {
        const float sx = ((float(x)+0.5f)/float(size))*float(n)-0.5f;
        const float sy = ((float(y)+0.5f)/float(size))*float(n)-0.5f;
        const int ix = int(std::floor(sx)), iy = int(std::floor(sy));
        u = sx-float(ix);
        v = sy-float(iy);
        const int x0 = std::max(ix,0), x1 = std::min(ix+1,n-1);
        const int y0 = std::max(iy,0), y1 = std::min(iy+1,n-1);
        a = 4*(y0*n+x0);
        b = 4*(y0*n+x1);
        c = 4*(y1*n+x0);
        d = 4*(y1*n+x1);
    }
    Pixel operator()(const uint8_t* p) const {
        Pixel out;
        for (int i=0; i<4; ++i)
            out[i] = mix(mix(p[a+i],p[b+i],u),mix(p[c+i],p[d+i],u),v)/255.f;
        return out;
    }
};

struct Pay {
    float sakal, kas, tau, ak, sac, gdip, c8, sakal24, yan90;
    explicit Pay(std::array<double,12> w)
        : sakal(float(w[0])), kas(float(w[1])), tau(float(w[2])), ak(float(w[3])), sac(float(w[4])),
          gdip(float(w[5])), c8(float(w[6])), sakal24(float(w[7])), yan90(float(w[8])) {}
    float gencPay(float k, float s) const {
        return mix(k, mix(0.35f*(1-c8),k,s), std::min(gdip,1.f));
    }
    void apply(std::vector<uint8_t>& pixels,int width,bool isKok,std::span<const uint8_t> m,int n) const {
        if (pixels.empty()) return;
        if (width < 1 || pixels.size() != 4ull*width*width)
            throw std::invalid_argument("Unexpected hair texture dimensions");
        for (int y=0; y<width; ++y) for (int x=0; x<width; ++x) {
            auto* p = pixels.data()+4*(size_t(y)*width+x);
            const Sampler sample(x,y,width,n);
            const auto mask = sample(m.data()), mask8 = sample(m.data()+4*n*n);
            const float dip = mix(mask[3],mask8[3],c8);
            const float edge = mask8[2]*std::min(gdip,1.f)*(1-c8)*(1-smooth(0.15f,0.75f,mask[3]));
            const float density = smooth(0.15f,0.9f,dip);
            if (!isKok) {
                p[0] = unorm((p[0]/255.f)*gencPay(tau,density)
                    + 1.5f*smooth(0.04f,0.95f,dip)*std::min(gdip,1.f)+0.12f*edge);
                p[1] = unorm(mix(mix(p[1]/255.f,0.93f,ak),0.02f,
                    std::max(c8,smooth(0.08f,0.45f,dip))*std::min(gdip,1.f)));
                continue;
            }
            const float t[]{1-p[0]/255.f,1-p[1]/255.f,1-p[2]/255.f};
            const float luminance = t[0]*0.33f+t[1]*0.33f+t[2]*0.33f;
            const float other = 1-std::max(mask[0],mask[1]);
            const float tint = std::min(1.f,1.25f*gdip)*mask[2]*other;
            const float sg = std::min(sakal24*mask8[0],0.6f);
            const float coverage = 1+mask[0]*(sakal-1)+mask[1]*(kas-1)
                +other*std::max(sac<1 ? 1.f:mask[2], c8*std::min(gdip,1.f))*(gencPay(sac,density)-1);
            const float shadow = smooth(0.05f,mix(1.15f,0.95f,c8),dip)*gdip;
            constexpr float brown[]{1.02f,1.03f,1.03f}, dark[]{0.16f,0.108f,0.074f};
            constexpr float blue[]{1.1f,1.f,0.86f}, grey[]{0.92f,1.f,1.06f};
            constexpr float side[]{0.75f,0.82f,0.95f}, temple[]{0.6f,0.65f,0.62f};
            for (int c=0;c<3;++c) {
                const float kahve = mix(t[c],luminance*brown[c],tint);
                p[c] = unorm((1-kahve*coverage) * mix(1.f,dark[c],shadow)
                    * (1-sg*(yan90>0 ? grey[c]:blue[c])) * (1-yan90*mask8[1]*side[c])
                    * mix(1.f,temple[c],edge));
            }
        }
    }
};
} // namespace

// Call on the original maps after onDeriYaz. Empty planes are skipped, so a
// renderer handling occlusion through physical strands can supply kok alone.
void deriYas(DeriHarita& map, std::span<const uint8_t> masks, double age) {
    if (age == 58) return;
    const int n = int(std::sqrt(double(masks.size()/8)));
    if (n < 1 || n > std::numeric_limits<int>::max()/8/n || masks.size() != 8ull*n*n)
        throw std::invalid_argument("Expected two square RGBA8 hair age masks");
    const Pay weights(deriPay(age));
    weights.apply(map.kok,map.boy,true,masks,n);
    weights.apply(map.tau,map.boy/2,false,masks,n);
}
} // namespace nobody::hair
