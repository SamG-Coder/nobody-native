#include "cikis.hpp"
#include "denetim.hpp"
#include "kivrim.hpp"
#include "smile.hpp"
#include "surface.hpp"

namespace nobody::tissue {
namespace {
using surface::cross;
using surface::dot;
using surface::unit;

// Match typed array writes from src/fizik/kur.ts tegetler. Keep separate
// frames along UV seams as the signs of the two charts may be different.
static V3 load(const F32& p, size_t i) { return {p[i],p[i+1],p[i+2]}; }
static V3 difference(const F32& p, size_t a, size_t b) {
    V3 v;
    for (int j=0;j<3;++j) v[j]=double(p[3*a+j])-p[3*b+j];
    return v;
}
static void normalizeAt(F32& p, size_t i) {
    const auto v=unit(load(p,i));
    for (int j=0;j<3;++j) p[i+j]=float(v[j]);
}
static std::pair<F32,F32> tegetler(const Kafa& k) {
    const auto n=k.konum.size();
    const auto& uv=k.uv;
    F32 U(n), V(n), N(n);
    for (size_t t=0;t<k.ucgen.size();t+=3) {
        const auto a=k.ucgen[t], b=k.ucgen[t+1], c=k.ucgen[t+2];
        const auto e=difference(k.konum,b,a), f=difference(k.konum,c,a), normal=cross(e,f);
        const double u1=double(uv[2*b])-uv[2*a], v1=double(uv[2*b+1])-uv[2*a+1];
        const double u2=double(uv[2*c])-uv[2*a], v2=double(uv[2*c+1])-uv[2*a+1];
        const double det=u1*v2-v1*u2;
        const double sign=(det>0)-(det<0);
        for (auto v:{a,b,c}) for (int j=0;j<3;++j) {
            const auto i=3*v+j;
            U[i]=float(U[i]+sign*(e[j]*v2-f[j]*v1));
            V[i]=float(V[i]+sign*(f[j]*u1-e[j]*u2));
            N[i]=float(N[i]+normal[j]);
        }
    }
    for (size_t i=0;i<n;i+=3) {
        const V3 m=unit(load(N,i));
        const double d=dot(load(U,i),m);
        for (int j=0;j<3;++j) U[i+j]=float(U[i+j]-d*m[j]);
        normalizeAt(U,i);
        const double d2=dot(load(V,i),m), d3=dot(load(V,i),load(U,i));
        for (int j=0;j<3;++j) V[i+j]=float(V[i+j]-(d2*m[j]+d3*U[i+j]));
        normalizeAt(V,i);
    }
    return {std::move(U),std::move(V)};
}

// kivrimPay and the A.kiv uniform's four unorm8 channels. At age 58
// kaz, kivrim, kazEk and torba are all one, and gozKat58 is zero.
static std::array<double,4> creaseWeights(const F32& frame) {
    const auto p=[&](std::string_view name,int side) {
        return alanPay(frame[KARE.kas+2*kasNo(name,side)]);
    };
    const double jaw=std::max(0.,std::atan2(double(frame[KARE.cene+9]),
                                            frame[KARE.cene+10]?double(frame[KARE.cene+10]):1.));
    auto encoded=[](double x) {
        const double w=1-std::exp(-1.1*x-0.6*x*x);
        return std::clamp(std::floor(255*w+0.5),0.,255.)/255;
    };
    std::array<double,4> weights;
    for (int y=0;y<2;++y) {
        const double cheek=p("elmacik_buyuk",y);
        weights[y]=encoded(1.35*cheek+0.7*p("kanat_kaldiran",y)+0.35*p("dudak_kaldiran",y)+0.9*jaw);
        weights[y+2]=encoded(1.3*p("goz_dis",y)+0.5*p("goz_kapak",y)+0.4*cheek);
    }
    return weights;
}

static V3 transform(const surface::Gradient& g, const V3& v) {
    V3 out;
    for (int j=0;j<3;++j) out[j]=g[3*j]*v[0]+g[3*j+1]*v[1]+g[3*j+2]*v[2];
    return out;
}
}

void cikis(Kafa& k, const Alt& alt, const YuzAg& ag, const Basvuru& b, const Denetim& d) {
    std::array<double,12> jaw;
    std::copy_n(d.kare.begin()+KARE.cene,12,jaw.begin());
    auto U=surface::kabaU(k,ag,b.u,jaw);
    adjustSmile(k,d,U);
    const auto w=creaseWeights(d.kare);
    const bool folds=std::any_of(w.begin(),w.end(),[](double x){return x>0;});
    auto out=surface::reconstruct(k,alt,U,folds);
    if (folds) {
        const auto heights=kivrimKur(k);
        const auto [tu,tv]=tegetler(k);
        for (size_t i=0;i<alt.satir.size();++i) {
            if (heights[2*i]==0 && heights[2*i+1]==0) continue;
            const auto& g=out.gradient[alt.satir[i]];
            const V3 a=load(tu,3*i), c=load(tv,3*i), x=load(k.konum,3*i);
            const double orientation=dot(cross(a,c),{x[0],0,x[2]})<0 ? -1. : 1.;
            const int side=x[0]>0?0:1;
            const V3 normal=unit(cross(transform(g,a),transform(g,c)));
            // Nasolabial folds project toward the cheek. Projecting opposing
            // sides along their own normals would invert the narrow triangles.
            V3 toward{side?-0.4:0.4,-0.1,0.911};
            for (int j=0;j<3;++j) toward[j]=0.4*normal[j]+0.6*orientation*toward[j];
            toward=unit(toward);
            for (int j=0;j<3;++j) {
                const double delta=normal[j]*w[side+2]*heights[2*i+1]+toward[j]*w[side]*heights[2*i];
                out.konum[3*i+j]=float(out.konum[3*i+j]+orientation*delta);
            }
        }
    }
    k.konum=std::move(out.konum);
}
}
