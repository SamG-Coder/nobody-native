#include "surface.hpp"
#include "cikis.hpp"

namespace nobody::tissue::surface {
// Displacements on the once-subdivided physics skin. Where the tetrahedra
// stop (back of the throat, nape), retain the source's weighted jaw motion.
F64 kabaU(const Kafa& k, const YuzAg& ag, const F64& u, const std::array<double,12>& jaw) {
    const auto& q=k.fizik.kose;
    const auto& p=k.konum;
    F64 U(3*q.size());
    for (size_t i=0;i<q.size();++i) {
        const int v=ag.deri[i];
        if (v>=0) {
            for (int a=0;a<3;++a) U[3*i+a]=u[3*v+a];
        } else if (const double w=k.cene[q[i]]; w>0) {
            const auto j=3*q[i];
            for (int a=0;a<3;++a)
                U[3*i+a]=w*(jaw[4*a]*p[j]+jaw[4*a+1]*p[j+1]+jaw[4*a+2]*p[j+2]+jaw[4*a+3]-p[j+a]);
        }
    }
    return U;
}

// Area-weighted local deformation. Include the transformed normal as the
// third column so that a pore or ridge rotates when the face bends.
static std::vector<Gradient> kabaF(const Kafa& k, const F64& U) {
    const auto& q=k.fizik.kose;
    const auto& indices=k.fizik.ucgen;
    const auto& p=k.konum;
    std::vector<Gradient> F(q.size());
    F64 W(q.size());
    for (size_t t=0;t<indices.size();t+=3) {
        const auto a=indices[t], b=indices[t+1], c=indices[t+2];
        V3 e, f, E, G;
        for (int j=0;j<3;++j) {
            e[j]=double(p[3*q[b]+j])-p[3*q[a]+j];
            f[j]=double(p[3*q[c]+j])-p[3*q[a]+j];
            E[j]=e[j]+U[3*b+j]-U[3*a+j];
            G[j]=f[j]+U[3*c+j]-U[3*a+j];
        }
        const V3 N=cross(e,f), n=cross(E,G);
        const double L=length(N), l=length(n);
        if (!(L>0 && l>0)) continue;
        const V3 Nh=unit(N), nh=unit(n), r0=cross(f,Nh), r1=cross(Nh,e);
        const double d=dot(e,r0);
        for (int i=0;i<3;++i) for (int j=0;j<3;++j) {
            const double x=(E[i]*r0[j]+G[i]*r1[j])/d+nh[i]*Nh[j];
            for (auto v:{a,b,c}) F[v][3*i+j]+=L*x;
        }
        for (auto v:{a,b,c}) W[v]+=L;
    }
    for (size_t v=0;v<q.size();++v) for (int j=0;j<9;++j)
        F[v][j]=W[v]>0 ? F[v][j]/W[v] : double(j%4==0);
    return F;
}

// Residual relief X - MXcoarse, stored once per unduplicated draw vertex.
static F32 kabartiAl(const Kafa& k, const Alt& alt) {
    const auto& M=alt.M;
    const auto& q=k.fizik.kose;
    const auto& p=k.konum;
    F32 K(3*M.n);
    for (size_t i=0;i<alt.satir.size();++i) for (int a=0;a<3;++a)
        K[3*alt.satir[i]+a]=p[3*i+a];
    for (int i=0;i<M.n;++i) for (int a=0;a<3;++a) {
        double s=0;
        for (auto j=M.bas[i];j<M.bas[i+1];++j) s+=M.deg[j]*p[3*q[M.kol[j]]+a];
        K[3*i+a]=float(K[3*i+a]-s);
    }
    return K;
}

static F32 kirisikPay(const Kafa& k, const Alt& alt) {
    // KIR_YER in src/sozlesme/kafa.ts region order, remaining regions zero.
    static constexpr double region[23]={1,1,0.5,0.6,1,0.4,0,0,0.4,0.4,0.7,0,0,0.4,0.6,0.5};
    const auto& M=alt.M;
    const auto& q=k.fizik.kose;
    const auto& u=k.fizik.ucgen;
    F64 w(q.size());
    for (size_t i=0;i<q.size();++i) w[i]=region[k.bolge[q[i]]];
    for (int pass=0;pass<2;++pass) {
        F64 s=w, n(q.size(),1);
        for (size_t i=0;i<u.size();++i) {
            const auto a=u[i], b=u[i-i%3+(i+1)%3];
            s[a]+=w[b]; s[b]+=w[a];
            ++n[a]; ++n[b];
        }
        for (size_t i=0;i<w.size();++i) w[i]=s[i]/n[i];
    }
    F32 K(M.n);
    for (int i=0;i<M.n;++i) {
        double s=0;
        for (auto j=M.bas[i];j<M.bas[i+1];++j) s+=M.deg[j]*w[M.kol[j]];
        K[i]=float(std::max(0.,s));
    }
    return K;
}

Result reconstruct(const Kafa& k, const Alt& alt, const F64& U, bool keepGradient) {
    const auto& M=alt.M;
    const auto F=kabaF(k,U);
    const auto K=kabartiAl(k,alt), KP=kirisikPay(k,alt);
    F64 S(3*M.n);
    Result result;
    if (keepGradient) result.gradient.resize(M.n);
    for (int i=0;i<M.n;++i) {
        V3 h{K[3*i],K[3*i+1],K[3*i+2]};
        V3 d{-h[0],-h[1],-h[2]};
        if (keepGradient || KP[i]>0) {
            Gradient g{};
            for (auto j=M.bas[i];j<M.bas[i+1];++j)
                for (int a=0;a<9;++a) g[a]+=M.deg[j]*F[M.kol[j]][a];
            if (keepGradient) result.gradient[i]=g;
            const double A=g[0]*(g[4]*g[8]-g[5]*g[7])-g[1]*(g[3]*g[8]-g[5]*g[6])+g[2]*(g[3]*g[7]-g[4]*g[6]);
            const double c=1+KP[i]*(7*std::clamp(0.97-A,0.,0.3)-1.6*std::clamp(A-1.03,0.,0.35));
            for (auto& x:h) x*=c;
        }
        for (auto j=M.bas[i];j<M.bas[i+1];++j) {
            const auto v=M.kol[j];
            const auto& f=F[v];
            for (int a=0;a<3;++a)
                d[a]+=M.deg[j]*(U[3*v+a]+f[3*a]*h[0]+f[3*a+1]*h[1]+f[3*a+2]*h[2]);
        }
        for (int a=0;a<3;++a) S[3*i+a]=d[a];
    }
    result.konum.resize(k.konum.size());
    for (size_t i=0;i<alt.satir.size();++i) for (int a=0;a<3;++a)
        result.konum[3*i+a]=float(k.konum[3*i+a]+S[3*alt.satir[i]+a]);
    return result;
}
}

namespace nobody::tissue {
F32 yuzeyGeom(const Kafa& k, const Alt& alt, const YuzAg& ag, const F64& u,
              const std::array<double,12>& jaw) {
    return surface::reconstruct(k,alt,surface::kabaU(k,ag,u,jaw),false).konum;
}
}
