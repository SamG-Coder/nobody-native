#pragma once
#include "common.hpp"
#include <algorithm>
#include <cmath>
#include <numbers>
#include <optional>

// src/goz/olcu.ts, src/goz/portre.ts, src/goz/bakis.ts. All measurements
// local to the eyeball are in millimetres. Socket centres are in metres.
namespace nobody::eyes {
using Don = std::array<V3, 3>; // columns, optical frame -> socket
struct Measurements {
    double R=11.6, Rk=7.8, Q=-0.2, tepe=12.6, iris=5.9, dikey=11.3/11.8;
    double k=0.25, z0=3.10, z1=3.35, n=1.336;
};
inline constexpr Measurements OLCU{};
inline constexpr V3 PORTRE_BAKIS{0.1117, 0.0157, 1.571};
inline constexpr std::array<double, 2> KAPPA{5.5, -1.5};
inline constexpr double SAHNE_F = 6e4;

inline V3 top(V3 a, V3 b) {return {a[0]+b[0],a[1]+b[1],a[2]+b[2]};}
inline V3 cik(V3 a, V3 b) {return {a[0]-b[0],a[1]-b[1],a[2]-b[2]};}
inline V3 kat(V3 a, double k) {return {a[0]*k,a[1]*k,a[2]*k};}
inline double nok(V3 a,V3 b) {return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
inline V3 vek(V3 a,V3 b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
inline double boy(V3 a) {
    // Math.hypot uses a scaled, compensated sum.
    const double m=std::max({std::abs(a[0]),std::abs(a[1]),std::abs(a[2])});
    if (m==0.0) return 0.0;
    double sum=0.0, correction=0.0;
    for (const double value : a) {
        const double scaled=value/m, y=scaled*scaled-correction;
        const double next=sum+y;
        correction=(next-sum)-y;
        sum=next;
    }
    return std::sqrt(sum)*m;
}
inline V3 bir(V3 a) {const double l=boy(a); return kat(a,l?1.0/l:1.0);}
inline double ara(double a,double b,double t) {return a+(b-a)*t;}
inline double kis(double x,double a=0,double b=1) {return x<a?a:x>b?b:x;}
inline double yum(double a,double b,double x) {const double t=kis((x-a)/(b-a));return t*t*(3-2*t);}
inline V3 toSocket(const Don& d, V3 p) {
    return top(top(kat(d[0],p[0]),kat(d[1],p[1])),kat(d[2],p[2]));
}

struct Surface {double f; V3 g;};
inline Surface yuzey(V3 p) {
    const double b=boy(p), fa=b-OLCU.R, s=OLCU.tepe-p[2], r2=p[0]*p[0]+p[1]*p[1];
    const double fk=(r2+(1+OLCU.Q)*s*s-2*OLCU.Rk*s)/(2*OLCU.Rk);
    const double h=kis(0.5+0.5*(fa-fk)/OLCU.k);
    const V3 ga=kat(p,b?1/b:1);
    const V3 gk{p[0]/OLCU.Rk,p[1]/OLCU.Rk,(OLCU.Rk-(1+OLCU.Q)*s)/OLCU.Rk};
    return {ara(fa,fk,h)-OLCU.k*h*(1-h),
            {ara(ga[0],gk[0],h),ara(ga[1],gk[1],h),ara(ga[2],gk[2],h)}};
}
inline double yaricap(V3 y) {
    const V3 u=bir(y);
    double r=OLCU.tepe;
    for(int i=0;i<8;++i) {
        const auto q=yuzey(kat(u,r));
        r-=q.f/std::max(0.3,nok(q.g,u));
    }
    return r;
}
inline const auto YUZEY_TABLO=[](){
    std::array<float,513> table{};
    for (int i=0;i<=512;++i) {
        const double c=i/512.0;
        table[i]=static_cast<float>(yaricap({std::sqrt(1-c*c),0,c}));
    }
    return table;
}();
inline double yuzeyR(double c) {
    if (c<=0) return OLCU.R;
    const double u=std::min(1.0,c)*512;
    const int i=std::min(511,int(std::floor(u)));
    return ara(YUZEY_TABLO[i],YUZEY_TABLO[i+1],u-i);
}
inline double carp(V3 o,V3 d) {
    const double b=nok(o,d), c=nok(o,o)-OLCU.R*OLCU.R, D=b*b-c;
    double t=D>=0?-b-std::sqrt(D):1e9;
    const double s0=OLCU.tepe-o[2], A=d[0]*d[0]+d[1]*d[1]+(1+OLCU.Q)*d[2]*d[2];
    const double B=o[0]*d[0]+o[1]*d[1]-(1+OLCU.Q)*s0*d[2]+OLCU.Rk*d[2];
    const double C=o[0]*o[0]+o[1]*o[1]+(1+OLCU.Q)*s0*s0-2*OLCU.Rk*s0;
    const double E=B*B-A*C;
    if(E>=0) t=std::min(t,(-B-std::sqrt(E))/A);
    if (t>1e8) return -1;
    for(int i=0;i<4;++i) {
        const auto q=yuzey(top(o,kat(d,t)));
        t-=q.f/std::min(-0.15,nok(q.g,d));
    }
    return t;
}
inline std::optional<V3> kir(V3 d,V3 n,double eta) {
    const double c=-nok(d,n),k=1-eta*eta*(1-c*c);
    if (k<0) return {};
    return top(kat(d,eta),kat(n,eta*c-std::sqrt(k)));
}
inline double fresnel(double c,double n=OLCU.n) {
    const double g=std::sqrt(n*n-1+c*c), a=(g-c)/(g+c), b=(c*(g+c)-1)/(c*(g-c)+1);
    return 0.5*a*a*(1+b*b);
}
inline double irisZ(double r,double rp) {
    return OLCU.tepe-(OLCU.z0+(OLCU.z1-OLCU.z0)*(r-rp)/(OLCU.iris-rp));
}
inline Don gozDon(double x,double y) {
    const double a=x*std::numbers::pi/180, b=y*std::numbers::pi/180;
    const V3 z{std::sin(a)*std::cos(b),std::sin(b),std::cos(a)*std::cos(b)};
    const double s=std::hypot(z[0],z[1]);
    if(s<1e-6) return {{{1,0,0},{0,1,0},{0,0,1}}};
    const V3 u{-z[1]/s,z[0]/s,0};
    auto d=[&](V3 p){return top(top(kat(p,z[2]),kat(vek(u,p),s)),kat(u,nok(u,p)*(1-z[2])));};
    return {d({1,0,0}),d({0,1,0}),d({0,0,1})};
}
inline Don portraitGaze(V3 centre,bool left) {
    const V3 p=cik(PORTRE_BAKIS,centre);
    const double x=std::atan2(p[0],p[2])*180/std::numbers::pi;
    const double y=std::atan2(p[1],std::hypot(p[0],p[2]))*180/std::numbers::pi;
    return gozDon(x+(left?1:-1)*KAPPA[0],y+KAPPA[1]);
}
inline double gozBebegi(double F,double age=58) {
    const double p=std::pow(F/846,0.41),D0=7.75-5.75*(p/(p+2));
    return D0+(age-28.58)*(0.02132-0.009562*D0)+0.0025*std::max(0.0,age-58)-0.0068*kis(58-age,0,40);
}
}
