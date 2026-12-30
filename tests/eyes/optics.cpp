#include "eyes/optics.hpp"
#include <iomanip>
#include <iostream>

int main() {
    using namespace nobody;
    using namespace nobody::eyes;
    std::cout<<std::setprecision(17);
    for(const auto v : YUZEY_TABLO) std::cout<<v<<'\n';
    for(double age : {8.,24.,39.,58.,75.,90.}) std::cout<<gozBebegi(SAHNE_F,age)<<'\n';
    V3 centre;
    for (bool left : {true,false}) {
        for(auto& x:centre) std::cin>>x;
        for(const auto& column:portraitGaze(centre,left))
            for(double c:column) std::cout<<c<<'\n';
    }
    V3 o,d;
    while(std::cin>>o[0]>>o[1]>>o[2]>>d[0]>>d[1]>>d[2]) {
        const double t=carp(o,d);
        std::cout<<t<<'\n';
        if(t<0) continue;
        const auto p=top(o,kat(d,t)), n=bir(yuzey(p).g);
        for(double x:p) std::cout<<x<<'\n';
        for(double x:n) std::cout<<x<<'\n';
        const auto transmitted=kir(d,n,1/OLCU.n).value();
        for(double x:transmitted) std::cout<<x<<'\n';
        std::cout<<fresnel(-nok(d,n))<<'\n';
    }
    return 0;
}
