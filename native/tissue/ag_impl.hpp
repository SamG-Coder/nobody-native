#pragma once
#include "tissue.hpp"
#include <algorithm>
#include <cmath>
#include <numeric>
#include <unordered_map>
#include <utility>

// src/fizik/ag.ts. The order in which neighbours and tetrahedra are visited
// affects the relaxation steps, graph colours and eventually the solved pose.
namespace nobody::tissue::mesh {
// Region indices follow BOLGELER in src/sozlesme/kafa.ts.
namespace region {
enum : uint8_t {
    alin, kasarasi, sakak, gozalti, kazayagi, burunsirti, burunucu, burunkanadi,
    elmacik, yanak, oluk, ustdudakderisi, dudak, cene, cenealti, boyun, kulak,
    kafaderisi, kapak, kapakici, agizici, burunici, govde
};
}
struct Region { double depth, spring; std::string_view material; };
inline constexpr Region BOL[]{
    {6.5,110,"alin"}, {6.5,100,"alin"}, {9,90,"alin"}, {9,45,"yag"},
    {9,55,"yag"}, {6.5,90,"burun"}, {5,110,"burun"}, {5,90,"kanat"},
    {16,90,"yag"}, {22,60,"yag"}, {16,65,"yag"}, {12,80,"dudak"},
    {12,45,"dudak"}, {12,100,"cene"}, {13,85,"yag"}, {13,80,"boyun"},
    {6,40,"kulak"}, {6.5,120,"alin"}, {6,26,"kapak"}, {1.6,20,"kapak"},
    {10,30,"dudak"}, {2,30,"kanat"}, {10,80,"boyun"}
};
inline bool AGIZDA(int b) {
    return b==region::ustdudakderisi || b==region::dudak || b==region::cene || b==region::agizici;
}
inline bool HASSAS(int b) {
    return b==region::ustdudakderisi || b==region::dudak || b==region::kapak ||
           b==region::kapakici || b==region::agizici;
}
template<class T> inline V3 P(const T& X,int i) {
    return {X[3*i],X[3*i+1],X[3*i+2]};
}
inline V3 cap(V3 a,V3 b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
inline double ic(V3 a,V3 b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
inline V3 cik(V3 a,V3 b) { return {a[0]-b[0],a[1]-b[1],a[2]-b[2]}; }
// Scaled Math.hypot, including the compensation on the third summand.
inline double hypot3(V3 q) {
    const double m=std::max({std::abs(q[0]),std::abs(q[1]),std::abs(q[2])});
    if (m==0) return 0;
    const double x=q[0]/m,y=q[1]/m,z=q[2]/m;
    const double sum=x*x+y*y;
    return std::sqrt(sum+(z*z-(sum-x*x-y*y)))*m;
}
inline double hypot2(double x,double y) {
    const double m=std::max(std::abs(x),std::abs(y));
    if (m==0) return 0;
    x/=m; y/=m;
    return std::sqrt(x*x+y*y)*m;
}
inline double tetKur(const F64& X,const U32& t,int offset,F64* G=nullptr,int g=0) {
    const auto a=P(X,t[offset]),u=cik(P(X,t[offset+1]),a),
        v=cik(P(X,t[offset+2]),a),w=cik(P(X,t[offset+3]),a),c=cap(v,w);
    const double d=ic(u,c);
    if (G) {
        const auto q=cap(w,u),r=cap(u,v);
        for (int j=0;j<3;j++) {
            (*G)[g+j]=c[j]/d; (*G)[g+3+j]=q[j]/d; (*G)[g+6+j]=r[j]/d;
        }
    }
    return d/6;
}
inline constexpr double HB=.01;
inline int hk(double x,double y,double z) {
    return (int(std::floor(x/HB))+64)*16384 + (int(std::floor(y/HB))+64)*128
        + int(std::floor(z/HB))+64;
}
inline int morton(V3 p) {
    auto cell=[](double x){return std::clamp(int(std::floor((x+.256)/.002)),0,255);};
    int a=cell(p[0]),b=cell(p[1]),c=cell(p[2]),k=0;
    for (int i=7;i>=0;i--) k=k*8+((a>>i)&1)*4+((b>>i)&1)*2+((c>>i)&1);
    return k;
}

struct Build {
    const Kafa& kafa;
    const U32& ucgen;
    const U32& kose;
    int ns,n=0,m=0;
    F64 S,S0,N,RS,X,alan,boy,C;
    I32 ilk,kok;
    U32 tet;
    U8 kat,etkin,katman,tip,bol;
    std::vector<I32> kom,uc;
    F64 G,V_,mal,kutle,kn,kt,yon,cene,esB,esK,kl,kk;
    U32 ke,esU;
    U8 kulakta;
    int bagsiz=0,kucuk=0;
    explicit Build(const Kafa& kafa);
    uint8_t B(int i) const { return bol[i]; }
    V3 faceNormal(int t) const;
    void gevset(const I32& keys,double enCok=.0025);
    void surface();
    void columns();
    void yerles();
    void tetrahedra();
    void optimise();
    void material();
    YuzAg finish();
};
} // namespace nobody::tissue::mesh
