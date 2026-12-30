// src/agiz/kisi.ts, src/agiz/dis.ts — millimetres, in the ear-centred rest frame.
#include "oral.hpp"

namespace nobody::mouth {

double Zar::operator()() {
    a += 0x6d2b79f5u;
    uint32_t t=(a^(a>>15))*(1u|a);
    t=(t+(t^(t>>7))*(61u|t))^t;
    return (t^(t>>14))/4294967296.;
}

double Zar::n() {
    double s=operator()();
    s+=operator()();
    s+=operator()();
    s+=operator()();
    return (s-2)*1.2;
}

AgizKisi agizKisi(double yas) {
    constexpr uint32_t seed=581967; // src/sozlesme/kisi.ts ADAM
    const double y=std::clamp((yas-25)/50,0.,1.);
    auto r=zar(seed^0xA617u);
    return {seed,1,
        kar(0.1,1.5,std::pow(y,1.2)),kar(0.1,0.8,y),
        kar(0.05,1.7,std::pow(y,1.3)),kar(0.2,1.3,std::pow(y,1.2)),
        (0.35+y)*kar(0.85,1.15,r()),kar(2.5,6.5,y),0.02+0.03*yum(0.4,0.75,y),
        std::min(1.,kar(0.12,0.95,std::pow(y,0.9))),kar(0.02,0.21,y),
        std::round(kar(0,11,y)),0.95*yum(0.35,0.8,y),kar(0.3,0.6,y),kar(0.15,0.5,y),
        -54.3-kar(3.,-1.265,std::pow(y,1.1)), -54.3+kar(-1.,3.295,std::pow(y,0.6))
    };
}

namespace {
constexpr double ds=0.1;
constexpr int nSamples=720;
}

// Resample the superellipse at 0.1 mm along the arch. Keeping the 6000 original
// intervals matters because tooth contact is solved against this curve.
Yay::Yay(bool upper,const AgizKisi& k) : ust(upper),y0(upper?k.ustKenar:k.altKenar),ustKenar(k.ustKenar) {
    const double A=(upper?24.6:22.4)*k.olcek,B0=upper?43.2:40.1;
    const double B=B0*(0.5+0.5*k.olcek),Z=(upper?45.53:44.97)+B0-B;
    zF=Z+B;
    double x0=0,z0=zF,l=0,last=0;
    P.reserve(nSamples);
    P.push_back({0,z0});
    for(int i=1;i<=6000;++i) {
        double t=i/6000.*pi/2,x=A*std::pow(std::sin(t),2/2.35);
        double z=i==6000?Z:Z+B*std::pow(std::cos(t),2/2.35);
        double d=std::hypot(x-x0,z-z0);
        while(last+ds<=l+d) {
            last+=ds;
            double u=(last-l)/d;
            P.push_back({kar(x0,x,u),kar(z0,z,u)});
        }
        l+=d;
        x0=x; z0=z;
    }
    while(P.size()<nSamples) P.push_back({P.back()[0]-0.006,P.back()[1]-ds});
}

V2 Yay::ham(double s) const {
    double a=std::min(nSamples-1.001,std::abs(s)/ds);
    int i=int(a);
    double u=a-i;
    return {std::copysign(kar(P[i][0],P[i+1][0],u),s),kar(P[i][1],P[i+1][1],u)};
}
V6 Yay::yer(double s) const {
    auto p=ham(s),a=ham(s-0.9),b=ham(s+0.9);
    double tx=b[0]-a[0],tz=b[1]-a[1],l=std::hypot(tx,tz);
    if(l==0) l=1;
    return {p[0],p[1],tx/l,tz/l,-tz/l,tx/l};
}
V2 Yay::iz(double x,double z,double s) const {
    for(int i=0;i<6;++i) {
        auto p=yer(s);
        double d=(x-p[0])*p[2]+(z-p[1])*p[3];
        s+=d;
        if(std::abs(d)<1.e-3) break;
    }
    auto p=yer(s);
    return {s,(x-p[0])*p[4]+(z-p[1])*p[5]};
}
double Yay::occ(double z) const {
    double q=std::clamp((zF-z)/45,0.,1.1),u=6.3*q-1.2*4*q*(1-q);
    return (ust?y0:kar(y0,ustKenar-1.7,yum(0.10,0.23,q)))+u;
}

// Matches Yigin.izgara, including its reduced-detail index stream. Position
// rounding precedes the cross product, which itself accumulates in doubles.
void Yigin::izgara(int rows,int cols,bool closed,const std::function<Sample(int,int)>& f,Type type,bool flip) {
    const int b=n,K=rows*cols,J=closed?cols:cols-1;
    v.resize(16*(b+K));
    std::vector<V3> normals(K);
    for(int i=0;i<rows;++i) for(int j=0;j<cols;++j) {
        auto q=f(i,j);
        int o=16*(b+i*cols+j);
        for(int a=0;a<3;++a) v[o+a]=float(q.p[a]);
        v[o+3]=float(q.w); v[o+7]=float(type);
        for(int a=0;a<4;++a) {
            v[o+8+a]=float(q.e[a]); v[o+12+a]=float(q.f[a]);
        }
    }
    auto tri=[&](int x,int y,int z){
        int A=16*(b+x),B=16*(b+y),C=16*(b+z);
        V3 p,q;
        for(int a=0;a<3;++a) {
            p[a]=double(v[B+a])-v[A+a]; q[a]=double(v[C+a])-v[A+a];
        }
        V3 r={p[1]*q[2]-p[2]*q[1],p[2]*q[0]-p[0]*q[2],p[0]*q[1]-p[1]*q[0]};
        if(r[0]*r[0]+r[1]*r[1]+r[2]*r[2]<1.e-16) return;
        for(int a:{x,y,z}) {
            for(int j=0;j<3;++j) normals[a][j]+=r[j];
            u.push_back(b+a);
        }
    };
    for(int i=0;i+1<rows;++i) for(int j=0;j<J;++j) {
        int a=i*cols+j,c=i*cols+(j+1)%cols,d=a+cols,e=c+cols;
        if(flip) { tri(a,c,d); tri(c,e,d); }
        else { tri(a,d,c); tri(c,d,e); }
    }
    for(int i=0;i+1<rows;i+=2) for(int j=0;j<J;j+=2) {
        const int a=b+i*cols+j,c=b+i*cols+std::min(j+2,J)%cols;
        const int step=std::min(2,rows-1-i)*cols,d=a+step,e=c+step;
        if(flip) for(int x:{a,c,d,c,e,d}) u2.push_back(x);
        else for(int x:{a,d,c,c,d,e}) u2.push_back(x);
    }
    for(int i=0;i<K;++i) {
        auto& p=normals[i];
        double l=std::hypot(p[0],p[1],p[2]);
        if(l==0) l=1;
        for(int j=0;j<3;++j) v[16*(b+i)+4+j]=float(p[j]/l);
    }
    n+=K;
}
}
