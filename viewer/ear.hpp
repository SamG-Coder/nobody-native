#pragma once
#include "common.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace nobody {
namespace transmission {
using Edge = std::array<uint32_t,2>;
using Cell = std::array<int,3>;

inline V3 between(const Mesh& mesh,uint32_t a,uint32_t b) {
    const auto& p=mesh.vertices[a].position;
    const auto& q=mesh.vertices[b].position;
    return {double(q[0])-p[0],double(q[1])-p[1],double(q[2])-p[2]};
}
inline double dot(const V3& a,const V3& b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}
}

// src/cizici/kulak.ts kulakInceAdim. Measure the actual opposite ear
// wall, including changes of shape with age. The topology comes from the
// original head and the positions from the currently loaded subject.
inline std::vector<float> earThin(const Kafa& k,const Mesh& mesh) {
    using namespace transmission;
    const size_t n=k.bolge.size();
    if (n!=mesh.vertices.size()) throw std::runtime_error("Ear chart and mesh have different vertex counts");
    constexpr double R=.012,H=.004;
    std::vector<V3> N(n);
    std::vector<float> T(n),W(n);
    std::vector<Edge> edges;
    std::vector<uint32_t> active;
    for (size_t i=0;i<k.ucgen.size();i+=3) {
        const auto a=k.asil[k.ucgen[i]], b=k.asil[k.ucgen[i+1]], c=k.asil[k.ucgen[i+2]];
        if (k.bolge[a]!=16) continue;
        edges.insert(edges.end(),{{a,b},{b,c},{c,a}});
        const V3 u=between(mesh,a,b),v=between(mesh,a,c);
        const V3 m={u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]};
        for(auto p:{a,b,c}) for(int j=0;j<3;++j) N[p][j]=float(N[p][j]+m[j]);
    }
    struct Step { int x,y,z; double distance2; };
    std::vector<Step> steps;
    auto axis=[](int i){ return std::max(0,std::abs(i)-1); };
    for(int x=-4;x<=4;++x) for(int y=-4;y<=4;++y) for(int z=-4;z<=4;++z) {
        const double e=H*std::hypot(axis(x),axis(y),axis(z));
        if(e<R) steps.push_back({x,y,z,float(e*e)});
    }
    std::stable_sort(steps.begin(),steps.end(),[](Step a,Step b){return a.distance2<b.distance2;});
    for(int sign:{-1,1}) {
        V3 lo{9.,9.,9.};
        std::vector<uint32_t> side;
        for(uint32_t v=0;v<n;++v) {
            const auto& p=mesh.vertices[v].position;
            const double len=std::hypot(N[v][0],N[v][1],N[v][2]);
            if(k.asil[v]!=v || len==0. || p[0]*sign<=0) continue;
            side.push_back(v);
            for(int j=0;j<3;++j) {
                N[v][j]=float(N[v][j]/len);
                lo[j]=std::min(lo[j],double(p[j]));
            }
        }
        active.insert(active.end(),side.begin(),side.end());
        auto cell=[&](uint32_t v) {
            const auto& p=mesh.vertices[v].position;
            return Cell{int((p[0]-lo[0])/H),int((p[1]-lo[1])/H),int((p[2]-lo[2])/H)};
        };
        std::map<Cell,std::vector<uint32_t>> grid;
        for(auto v:side) grid[cell(v)].push_back(v);
        // One sample in three. Accept only a point behind the tangent plane
        // with roughly opposing normals and at least 0.3 mm of separation.
        for(size_t q=0;q<side.size();q+=3) {
            const uint32_t v=side[q];
            const auto [x,y,z]=cell(v);
            double best=R*R;
            for(const auto& s:steps) {
                if(s.distance2>=best) break;
                if(s.x*N[v][0]+s.y*N[v][1]+s.z*N[v][2]>1.8) continue;
                auto it=grid.find(Cell{x+s.x,y+s.y,z+s.z});
                if(it==grid.end()) continue;
                for(auto j:it->second) {
                    const V3 d=between(mesh,v,j);
                    const double l=dot(d,d);
                    if(l>=best || l<9e-8) continue;
                    const double t=dot(d,N[v]);
                    if(t<0 && t*t>.56*l && dot(N[v],N[j])<-.35) best=l;
                }
            }
            T[v]=float(1.-std::sqrt(best)/R);
            W[v]=1;
        }
    }
    std::vector<float> t(n),w(n);
    for(int sweep=0;sweep<8;++sweep) {
        for(auto i:active) { t[i]=4*T[i]; w[i]=4*W[i]; }
        for(auto [a,b]:edges) {
            t[a]+=T[b]; w[a]+=W[b];
            t[b]+=T[a]; w[b]+=W[a];
        }
        for(auto i:active) { T[i]=t[i]/16; W[i]=w[i]/16; }
    }
    for(auto i:active) T[i]=W[i]>1e-6 ? T[i]/W[i] : 0;
    for(size_t i=0;i<n;++i) if(k.asil[i]!=i) T[i]=T[k.asil[i]];
    return T;
}

// The fourth component of tenKur/yay in src/sayfa/yumusat.ts and
// src/cizici/cizici.ts. A negative original weight specifies a region
// that can transmit light. The viewer transports its absolute magnitude.
inline std::vector<float> skinTransmission(const Kafa& k,const Mesh& mesh) {
    using namespace transmission;
    const auto ear=earThin(k,mesh);
    const auto& chin=k.maske.at("cenesakal");
    const auto& moustache=k.maske.at("biyik");
    const auto& cheek=k.maske.at("yanaksakal");
    const auto& neck=k.maske.at("boyunsakal");
    const auto& side=k.maske.at("favori");
    const size_t n=ear.size();
    std::vector<float> D(n),sum(n);
    std::vector<uint32_t> count(n);
    for(size_t i=0;i<n;++i) {
        switch(k.bolge[i]) {
            case 7: D[i]=-.75f; break;
            // SIZAR is a substring test, including "ustdudakderisi".
            case 11: case 12: case 16: case 20: case 21: D[i]=-1.f; break;
            default: D[i]=float(.6*std::max({double(chin[i]),double(moustache[i]),
                double(cheek[i]),.7*neck[i],double(side[i])}));
        }
    }
    std::vector<Edge> edges;
    edges.reserve(k.ucgen.size()/2);
    double length2=0.;
    for(size_t i=0;i<k.ucgen.size();i+=3) for(int j=0;j<3;++j) {
        const auto a=k.asil[k.ucgen[i+j]], b=k.asil[k.ucgen[i+(j+1)%3]];
        if(a>=b) continue;
        edges.push_back({a,b});
        ++count[a]; ++count[b];
        const V3 r=between(mesh,a,b);
        length2+=dot(r,r);
    }
    constexpr double sigma=.003;
    const int iterations=length2>0. ? int(std::min(60.,std::ceil(4*sigma*sigma/(length2/edges.size())))) : 0;
    for(int j=0;j<iterations;++j) {
        std::fill(sum.begin(),sum.end(),0.f);
        for(auto [a,b]:edges) { sum[a]+=D[b]; sum[b]+=D[a]; }
        for(size_t i=0;i<n;++i) if(count[i]) D[i]=float(.5*D[i]+.5*sum[i]/count[i]);
    }
    for(size_t i=0;i<n;++i) D[i]=D[k.asil[i]];
    for(size_t i=0;i<n;++i) D[i]=std::max(0.f,-D[i])+(D[i]<-.8f ? ear[i] : 0.f);
    return D;
}
}
