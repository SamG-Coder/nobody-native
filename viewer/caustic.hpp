#pragma once

#include "eyes/optics.hpp"

namespace nobody::viewer {

namespace caustic {
// src/goz/kostik.ts. All positions, including the two returned entry
// coordinates, are in the local millimetre frame of the eye.
struct Ray {
    V3 iris, entry;
    double incidentCosine;
};

inline std::optional<Ray> trace(V3 origin,V3 direction,double pupil=1.65) {
    using namespace eyes;
    const double t=carp(origin,direction);
    if(t<0.) return {};
    const V3 g=top(origin,kat(direction,t));
    if(g[2]<0.) return {};
    const V3 normal=bir(yuzey(g).g);
    const double c=-nok(direction,normal);
    if(c<=0.) return {};
    const auto e=kir(direction,normal,1./OLCU.n);
    if(!e || (*e)[2]>=0.) return {};
    double u=0.;
    for(int i=0;i<4;++i) {
        const auto q=top(g,kat(*e,u));
        u+=(irisZ(std::max(pupil,std::hypot(q[0],q[1])),pupil)-q[2])/(*e)[2];
    }
    return Ray{top(g,kat(*e,u)),g,c};
}
} // namespace caustic

// One 64 x 64 slice per incident direction. The rotationally symmetric
// cornea lets all azimuths share this volume. R is irradiance relative to
// the collimated incident beam, GB are its flux-weighted entry point.
inline std::vector<float> causticTable() {
    using namespace eyes;
    constexpr int n=64, angles=16, rays=300;
    constexpr double extent=6.4, maxAngle=88., aperture=8.2;
    constexpr double pitch=2.*extent/n, delta=2.*aperture/rays, area=delta*delta;
    std::vector<float> out(angles*n*n*4);
    for(int a=0;a<angles;++a) {
        const double theta=(maxAngle*a/(angles-1))*std::numbers::pi/180.;
        const double s=std::sin(theta), c=std::cos(theta);
        const V3 d{-s,0.,-c};
        std::vector<V3> bins(n*n);
        // A regular bundle normal to the emitter direction. Each ray
        // contributes its own optical throughput and footprint in area.
        for(int j=0;j<rays;++j) for(int i=0;i<rays;++i) {
            const double x=((i+.5)/rays*2.-1.)*aperture, y=((j+.5)/rays*2.-1.)*aperture;
            const auto hit=caustic::trace({c*x+s*40.,y,-s*x+c*40.+9.},d);
            if(!hit) continue;
            const auto& g=hit->entry;
            const double rg=std::hypot(g[0],g[1]/OLCU.dikey);
            const double flux=(1.-fresnel(hit->incidentCosine))*(1.-yum(5.5,6.3,rg))*area;
            if(flux<=0.) continue;
            const double u=(hit->iris[0]+extent)/pitch-.5, v=(hit->iris[1]+extent)/pitch-.5;
            const int iu=int(std::floor(u)), iv=int(std::floor(v));
            for(int b=0;b<2;++b) for(int e=0;e<2;++e) {
                const int col=iu+e, row=iv+b;
                if(col<0 || col>=n || row<0 || row>=n) continue;
                const double w=flux*(e?u-iu:1.-u+iu)*(b?v-iv:1.-v+iv);
                auto& sum=bins[row*n+col];
                sum[0]+=w;
                sum[1]+=w*g[0];
                sum[2]+=w*g[1];
            }
        }
        // Separable triangular footprint, renormalised at the table edges.
        for(int j=0;j<n;++j) for(int i=0;i<n;++i) {
            V3 sum{};
            double weight=0.;
            for(int dy=-1;dy<=1;++dy) for(int dx=-1;dx<=1;++dx) {
                const int col=i+dx, row=j+dy;
                if(col<0 || col>=n || row<0 || row>=n) continue;
                const double w=(2-std::abs(dx))*(2-std::abs(dy));
                sum=top(sum,kat(bins[row*n+col],w));
                weight+=w;
            }
            const int o=((a*n+j)*n+i)*4;
            const double x=(i+.5)*pitch-extent, y=(j+.5)*pitch-extent;
            out[o]=float(sum[0]/weight/(pitch*pitch));
            out[o+1]=float(sum[0]>1e-6 ? sum[1]/sum[0] : std::min(5.9,x+2.6*s));
            out[o+2]=float(sum[0]>1e-6 ? sum[2]/sum[0] : y);
            out[o+3]=1.f;
        }
    }
    return out;
}
} // namespace nobody::viewer
