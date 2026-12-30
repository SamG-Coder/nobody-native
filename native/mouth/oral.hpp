#pragma once
#include "common.hpp"
#include <algorithm>
#include <cmath>
#include <functional>
#include <numbers>
#include <span>

namespace nobody::mouth {
using V2 = std::array<double,2>;
using V4 = std::array<double,4>;
using V6 = std::array<double,6>;
constexpr double pi = std::numbers::pi;
inline double kar(double a,double b,double t) { return a+(b-a)*t; }
inline double yum(double a,double b,double x) {
    double t = std::clamp((x-a)/(b-a),0.,1.);
    return t*t*(3-2*t);
}
struct Zar {
    uint32_t a;
    double operator()();
    double n();
};
inline Zar zar(uint32_t seed) { return {seed}; }
struct AgizKisi {
    uint32_t tohum;
    double olcek,asinma,duz,cekilme,ucgen,capras,donme,aralik,sari,tas,catlak,dentin,
        pas,kizar,ustKenar,altKenar;
};
AgizKisi agizKisi(double yas);
struct Tur {
    double W,L;
    V6 oB,oL;
    double Wc;
    V2 hc,r,n;
    double tork,yat,sivri = 0,egim = 0;
    std::vector<V3> tepe{};
};
struct Dis {
    int no;
    bool ust;
    int yan,sira;
    Tur tur;
    double olc,asin,gorunen,tac,s,kay,yuk,kose;
    V3 X,O,H,p;
    double tohum,egik,lob;
    V3 kirik{};
};
inline double degme(const Dis& d) { return !d.tur.tepe.empty()?0.28:(d.ust?0.34:0.17); }
struct Yay {
    bool ust;
    double zF,y0,ustKenar;
    std::vector<V2> P;
    Yay(bool ust, const AgizKisi& k);
    V2 ham(double s) const;
    V6 yer(double s) const;
    V2 iz(double x,double z,double s) const;
    double occ(double z) const;
};
enum Type { dis, et, damak, dil, taban, bogaz, membrane };
struct Sample { V3 p; double w; V4 e,f; };
struct Yigin {
    std::vector<float> v;
    std::vector<uint32_t> u,u2;
    int n = 0;
    void izgara(int m,int n,bool kapali,const std::function<Sample(int,int)>& f,Type tur,bool ters=false);
};
struct DilHal { double uzat=0,kaldir=0,yana=0,yut=0,cek=0; };
Yigin dilAg(const DilHal& h,const AgizKisi& k);
void addSoft(Yigin& Y,const std::vector<Dis>& teeth,const Yay& upper,const Yay& lower,const AgizKisi& k);
void setMaterial(Vertex& v,std::span<const float,16> raw,const AgizKisi& k,double age);
std::vector<Dis> disler(const AgizKisi& k,const Yay& upper,const Yay& lower);
void disAg(Yigin& Y,const Dis& d,const AgizKisi& k);
V4 ageWeights(double age);
double ustSinir(double age, const Kafa& atAge, const Kafa& base);
void dudakIc(Kafa& atAge,const Kafa& base,double age);
std::array<float,264> agizYas(const std::vector<Dis>& teeth,double age);
void place(Yigin& raw,const std::array<float,264>& Y,double age,const Kafa& atAge,const Kafa& base,
           const std::array<double,12>* jaw=nullptr);
struct Dudak {
    std::vector<float> T,BK;
    std::vector<uint32_t> K,BU;
    int n = 0, BU58 = 0;
};
Dudak dudakKur(const Kafa& base);
void placeLips(Kafa& atAge, const Kafa& base, double age, double ustSinir);
}
