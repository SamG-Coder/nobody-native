#include "tissue/basvuru.hpp"

#include <iomanip>
#include <iostream>

using namespace nobody::tissue;

template<class T>
void read(std::vector<T>& data) {
    size_t n;
    std::cin>>n;
    data.resize(n);
    for (auto& value:data) std::cin>>value;
}

int main() {
    std::cin.exceptions(std::ios::failbit|std::ios::badbit);
    std::cout<<std::setprecision(17);
    YuzAg ag;
    std::cin>>ag.n>>ag.m;
    read(ag.X); read(ag.kutle); read(ag.tet); read(ag.G); read(ag.V); read(ag.mal);
    read(ag.kasNo); read(ag.kasA); read(ag.kasK); read(ag.kenar); read(ag.L0);
    read(ag.K); read(ag.kn); read(ag.kt); read(ag.yon);
    read(ag.es); read(ag.esB); read(ag.esK); read(ag.adim); read(ag.asiri);
    Basvuru z(ag);
    read(z.e); read(z.c); read(z.bagU); read(z.hedef); read(z.tutH);
    read(z.duzlem); read(z.kuvvet); read(z.kay); read(z.v);
    z.sonum=.35;

    auto dump=[&] {
        for (const auto* field:{&z.u,&z.v,&z.y,&z.ut,&z.F,&z.Ft})
            for (double value:*field) std::cout<<value<<' ';
        const auto d=z.durum();
        std::cout<<d.J<<' '<<d.ters<<' '<<d.uzama<<' '<<d.u<<' '<<d.hiz<<'\n';
    };
    for (int i=0;i<12;++i) {
        if (i==4) z.etkin({1,0,1,1,0});
        if (i==7) z.etkin({});
        z.adim();
        dump();
    }
    z.dur(32);
    dump();
}
