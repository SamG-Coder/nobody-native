#pragma once
#include "oral.hpp"

namespace nobody::mouth {
using F2 = std::array<float,2>;
using F3 = std::array<float,3>;
using F4 = std::array<float,4>;
struct LipColour {
    using F4 = std::array<float,4>;
    F4 alt,ust,dis,k0,ciz,sin,ten,ust2,yakin,kos,ic;
    std::vector<F4> gains;
};
LipColour dudakBoya(double age);

// Normalized lateral position x, vertical displacement y (m), vertical
// normal component ny, texel footprint fp (mm). k,o,t correspond to Ara.a.
struct LipPoint { float x,y,ny,fp,k,o,t,alt,facing=1.f; };
struct LipFrame {
    float halfWidth,gap;
    std::array<F2,32> cuts;
    float lightX=-1.f;
    F3 center,xAxis,yAxis,zAxis;
    F2 kes3(float x) const;
};
LipFrame lipFrame(const Kafa& head);
bool ridge(const Kafa& base,uint32_t i);
void paintMembrane(SkinMap& skin,const Kafa& head,const Kafa& base,const LipFrame& frame,double age);
F3 temas(const LipPoint& v,const LipFrame& frame,const LipColour& dbA);
F3 lipAge(const LipPoint& v,const LipFrame& frame,const LipColour& dbA);
std::vector<F3> lipVulkan(const std::vector<LipPoint>& points,const LipFrame& frame,
                          const LipColour& colour,double age);
float cizgi(float u0,float o,float alt,float sik,float uzun,float fp,const LipColour& dbA);
float catlak(float u0,float o,float alt,float sik,float H,float fp,const LipColour& dbA);
F3 yuzey(float u0,float o,float t,float alt,float fp,const LipColour& dbA);
float ince(float u,float o,float t,float alt,float fp,const LipColour& dbA);
}
