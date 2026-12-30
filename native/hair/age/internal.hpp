#pragma once
#include "young.hpp"
#include "brow.hpp"
#include "../yon.hpp"
#include <cassert>
#include <map>
#include <utility>
#include <span>
#include <string_view>

namespace nobody::hair::age {
struct Row {
    int m;
    std::array<uint32_t,KELIME> k;
};
inline uint32_t yari(double a,double b) {
    return uint32_t(packHalf(a)) | (uint32_t(packHalf(b))<<16);
}
inline double yum(double a,double b,double x) {
    const double t=kis((x-a)/(b-a),0,1);
    return t*t*(3-2*t);
}
struct Young {
    const Kafa& kafa;
    const Kisi& kisi;
    const Teller& T;
    const std::vector<uint32_t>& U;
    std::vector<double> P,nor;
    Random R;
    std::vector<Row> S;
    std::vector<BrowRoot> browRoots;
    Young(const Kafa& k,const Kisi& person,const Teller& t)
        :kafa(k),kisi(person),T(t),U(k.ucgen),P(k.konum.begin(),k.konum.end()),
         nor(normaller(k)),R(rast(person.tohum+240)) {}
    double gs() {
        const double r=R(), t=R();
        return std::sqrt(-2*std::log(1-r*.999999))*std::cos(6.283185*t);
    }
    double gs2() {
        const double a=R(),b=R(),c=R();
        return a+b+c-1.5;
    }
    uint32_t zar() {return uint32_t(R()*65536)<<16;}
    template<class F>
    void serp(int i,double sik,F&& kur) {
        const int a=3*U[3*i], b=3*U[3*i+1], c=3*U[3*i+2];
        const V3 e{P[b]-P[a],P[b+1]-P[a+1],P[b+2]-P[a+2]};
        const V3 f{P[c]-P[a],P[c+1]-P[a+1],P[c+2]-P[a+2]};
        const double ee=ic(e,e),ef=ic(e,f),ff=ic(f,f);
        const double area=std::sqrt(std::max(ee*ff-ef*ef,0.));
        for(double n=.5e4*area*sik+R();n>=1;--n) {
            double u=R(),v=R();
            if(u+v>1) {u=1-u;v=1-v;}
            V3 N{};
            for(int j=0;j<3;++j) N[j]=(1-u-v)*nor[a+j]+u*nor[b+j]+v*nor[c+j];
            const double l=std::hypot(N[0],N[1],N[2]);
            for(auto& y:N) y/=l;
            auto yon=[&](V3 h) {
                const V3 q=h-ic(h,N)*N;
                const double g=ic(q,e),r=ic(q,f),x=ff*g-ef*r,y=ee*r-ef*g;
                const double m=std::max(std::abs(x),std::abs(y));
                return m?sn(x/m,y/m):0u;
            };
            kur(un(u,v),N,yon,std::sqrt(area)*1000);
        }
    }
    uint32_t kaydir(int i,uint32_t b,double x,double y) const;
    std::array<double,2> cizgi(double x,double y,double z,double on=5) const;
    void scalp();
    void gencKas();
    void kasAk(bool extras);
    std::vector<Row> gencKirpik() const;
    void beard();
    void extraBeard();
    void vellus();
    void senior();
    void close(Teller& out);
    Teller generate(bool isScalp);
};
}
