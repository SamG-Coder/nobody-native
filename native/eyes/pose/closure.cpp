#include "internal.hpp"

namespace nobody::eyes::pose {
// kapak.wgsl cek: move each edge column along the angular components
// of the cheek or brow displacement, measured at the original anchors.
Pull tissuePull(const Kurgu& k,const std::vector<float>& posed,const std::vector<float>& rest) {
    Pull pull;
    for (int a=0;a<2;++a) for (int j=0;j<SUTUN;++j) {
        const auto v=3*k.capa[a][j];
        V3 u;
        for (int c=0;c<3;++c) u[c]=1000*(double(posed[v+c])-rest[v+c])*(c?1:k.yon);
        u=kat(u,std::min(1.,9/std::max(1e-3,boy(u))));
        const int index=tb(0,a,j);
        const double l=k.tablo[index],b=k.tablo[index+1];
        const double sx=std::sin(l),sy=std::sin(b),cx=std::cos(l),cy=std::cos(b);
        pull[a][j]={nok(u,{cx,0,-sx})/std::max(cy,0.4)/13.2,
                    nok(u,{-sy*sx,cy,-sy*cx})/13.2};
    }
    return pull;
}

// halBul and hal58. The AU5 controller exposes a normalized amount but
// leaves its millimetre mapping to the caller. Use the fractions in au.ts
// with 9.3 and 1.5 mm of upper and lower travel, fading out on closure.
KapakHal expressionHal(V3 centre,bool left,double squint,double closed,double raised) {
    auto h=portreHal(centre,left);
    const double open=1-closed,kp=1-open;
    const double y=std::atan2(PORTRE_BAKIS[1]-centre[1],
        std::hypot(PORTRE_BAKIS[0]-centre[0],PORTRE_BAKIS[2]-centre[2]))*180/std::numbers::pi;
    h.ust=h.ust+kp*(KAPALI-h.ust)+2.4*squint*open;
    h.alt=y*0.209*(y<0?0.45:0.12)+(-0.3+(left?-0.40:-0.30))*open+1.5*kp+2.4*squint*open;
    h.altYan=2.4*kp+squint*open;
    h.kisma=squint;
    h.kirp=kp;
    h.kas-=1.2*kp;
    h.ust-=raised*(0.3*KAPALI)*open;
    h.alt-=raised*(0.1*1.5)*open;
    h.altGul=1;
    if (h.ust/KAPALI>0.62 || kp>0.62) {
        auto end=[](double f,double max) {
            return std::max(f,std::min(max,f+0.17*yum(0.62,0.9,f)));
        };
        h.ust=KAPALI*end(h.ust/KAPALI,1.06);
        h.kirp=end(kp,1);
        const double w=yum(0.62,1,h.kirp);
        h.alt=ara(h.alt,1.5,w);
        h.altYan=ara(h.altYan,2.4,w);
    }
    return h;
}

// src/goz/kapak_oynat.ts kapali58. Solve in the mirrored socket frame,
// using unrounded muscle fields for the post-contact membrane correction.
void kapali58(const Zemin& z,Kurgu& k,const std::vector<std::array<double,4>>& muscle) {
    const auto n=z.s.size();
    const auto& T=z.T;
    const auto& P=z.P;
    KapakHal h0{};
    h0.ust=KAPALI*1.06;
    h0.alt=1.5;
    h0.altYan=2.4;
    h0.kirp=1;
    h0.kas=-1.2;
    h0.don=gozDon(0,0);
    const std::vector<float> zero(3*k.kal.size());
    const auto D=tekKayma(k,h0,&zero);
    auto X=P;
    for (size_t r=0;r<k.kal.size();++r) {
        const auto v=3*k.kal[r];
        for (int c=0;c<3;++c) X[v+c]+=1e3*D[3*r+c]*(c?1:k.yon);
    }
    const auto X0=X;
    const auto kd=3*z.uo.back();
    const double x0=X[3*z.uo.front()],x1=X[kd];
    std::vector<uint8_t> ser(n),sat(n);
    for (const auto i:k.kal) {
        const double x=(X[3*i]-x0)/(x1-x0);
        const float span=float(0.9+14.6*std::max(
            yum(4,13,z.u[i])*(1-0.4*yum(48,SUTUN-1,z.u[i])),
            yum(0.2,0.42,x)*(1-0.4*yum(0.7,1.05,x))));
        if (z.ust[i] && !z.icte[i] && !z.kenar[i] && z.s[i]<span) ser[i]=1;
    }
    for (size_t i=0;i<n;++i) if (ser[i]) {
        sat[i]=1;
        for (auto q=T.bas[i];q<T.bas[i+1];++q) {
            const auto j=T.kom[q];
            if (!ser[j] && !z.kenar[j] && !z.icte[j] && z.s[j]>0.8) sat[j]=1;
        }
    }
    std::vector<double> cv(3*n),V(3*n);
    std::vector<uint32_t> ozgur;
    for (size_t r=0;r<k.kal.size();++r) {
        const auto i=k.kal[r];
        for (int c=0;c<3;++c) {
            const auto j=3*i+c;
            cv[j]=KIRP_CEVRE*muscle[r][1+c]+(c==1?h0.kas*muscle[r][0]:0);
            V[j]=X0[j]-P[j]-cv[j];
        }
        if (!z.icte[i] && !z.kenar[i] && z.s[i]<20) ozgur.push_back(i);
    }
    spread(X,z,ozgur,cv,V,ser,sat,58);
    std::array<std::array<double,2>,SUTUN> E;
    for (int j=0;j<SUTUN;++j) E[j]={X[3*z.uo[j]],X[3*z.uo[j]+1]};
    closedFold(X,z,k,ozgur,E,58);
    for (size_t r=0;r<k.kal.size();++r) {
        const auto i=k.kal[r],v=3*i;
        const auto o=r*KAYIT+24;
        if (z.icte[i] || z.kenar[i]) {
            k.on[o+2]=float((X[v+2]-X0[v+2])/KIRP_CEVRE);
            k.on[o+3]=-1;
        } else {
            if (z.s[i]<20) {
                for (int c=0;c<3;++c)
                    k.on[o+c]=float((X[v+c]-X0[v+c])*(ser[i]?1:1-yum(15,20,z.s[i]))/KIRP_CEVRE);
            }
            const double brow=z.ust[i]?(1-yum(9,24,z.s[i]))*yum(0,10,z.u[i])*
                                          (1-yum(60,SUTUN-1,z.u[i])):0;
            const double distance=boy({X[v]-X[kd],X[v+1]-X[kd+1],X[v+2]-X[kd+2]});
            k.on[o+3]=float(-1-std::max(brow,1-yum(4,11,distance)));
        }
    }
}
}
