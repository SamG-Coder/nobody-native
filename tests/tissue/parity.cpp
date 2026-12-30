#include "tissue/tissue.hpp"
#include "tissue/kas.hpp"
#include "tissue/cikis.hpp"
#include "tissue/denetim.hpp"
#include <fstream>
#include <iostream>
#include <chrono>

using namespace nobody;
using namespace nobody::tissue;

int main(int argc,char** argv) {
    if (argc!=2) return 2;
    Kafa k=kafaKur(58);
    if (std::string_view(argv[1])=="--smile") {
        auto before=k.konum;
        auto t=std::chrono::steady_clock::now();
        auto p=pose(k,{{12,.31},{6,.08},{4,.2}},.35);
        auto dt=std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count();
        std::cout<<"Simulated 168 steps in "<<dt<<" s with squint "<<p.squint<<"\n";
        if (!(p.squint>0 && p.squint<1) || k.konum.size()!=before.size()) return 1;
        for(float x:k.konum) if(!std::isfinite(x)) return 1;
        for(const char* name:{"ch_L","ch_R","ls","li"}) {
            auto v=k.nokta.at(name);
            std::cout<<name<<" displacement in mm";
            for(int i=0;i<3;++i) std::cout<<" "<<1000*(k.konum[3*v+i]-before[3*v+i]);
            std::cout<<"\n";
            // In the source smile the two corners move upward and apart.
            if (name[0]=='c') {
                if(k.konum[3*v+1]<=before[3*v+1]) return 1;
                if(std::abs(k.konum[3*v])<=std::abs(before[3*v])) return 1;
            }
        }
        return 0;
    }
    auto ag=agKur(k);
    kasKur(ag,k);
    auto alt=altKur(k);
    Denetim d(ag,k);
    Basvuru b(ag);
    std::ofstream stream(argv[1],std::ios::binary);
    stream.exceptions(std::ios::badbit|std::ios::failbit);
    auto write=[&](std::string_view name,const auto& values) {
        stream<<name<<" "<<values.size()*sizeof(*values.data())<<"\n";
        stream.write(reinterpret_cast<const char*>(values.data()),values.size()*sizeof(*values.data()));
    };
#define FIELD(name) write(#name,name)
    FIELD(ag.X); FIELD(ag.kutle); FIELD(ag.tet); FIELD(ag.G); FIELD(ag.V); FIELD(ag.mal);
    FIELD(ag.kasNo); FIELD(ag.kasA); FIELD(ag.kasK);
    FIELD(ag.kenar); FIELD(ag.L0); FIELD(ag.K); FIELD(ag.kn); FIELD(ag.kt); FIELD(ag.yon); FIELD(ag.cene);
    FIELD(ag.es); FIELD(ag.esB); FIELD(ag.esK); FIELD(ag.renk); FIELD(ag.hassas); FIELD(ag.adim); FIELD(ag.asiri);
    FIELD(ag.deri); FIELD(ag.deriNo); FIELD(ag.kok); FIELD(ag.kat); FIELD(ag.XR); FIELD(ag.bolge); FIELD(ag.alan); FIELD(ag.normal);
    FIELD(alt.M.bas); FIELD(alt.M.kol); FIELD(alt.M.deg); FIELD(alt.satir); FIELD(alt.dortgen);
    const auto& y=d.veri;
    FIELD(y.kapak); FIELD(y.bayrak); FIELD(y.pay); FIELD(y.dudakB); FIELD(y.dudakL); FIELD(y.dudakPay); FIELD(y.dudakYon);
    for(size_t j=0;j<KASLAR.size();++j) write("cek"+std::to_string(j),cekKur(ag,KASLAR[j]));
    for(int angle:CENE_ALAN) write("jaw"+std::to_string(angle),agizCek(ag,ceneMat(angle),angle));
    // CPU reference solve, before the WebGPU-only equilibrium fields are attached.
    d.set({{6,.28},{12,.57},{26,.32},{10,.65},{9,.2}});
    for(int step=0;step<8;++step) {
        d.step(b,b.a.h); b.adim();
    }
    FIELD(d.kare); FIELD(b.e); FIELD(b.c); FIELD(b.bagU); FIELD(b.bagN); FIELD(b.hedef);
    FIELD(b.duzlem); FIELD(b.kuvvet); FIELD(b.u); FIELD(b.v);
    std::array<double,12> jaw;
    std::copy_n(d.kare.begin()+KARE.cene,12,jaw.begin());
    write("positions",yuzeyGeom(k,alt,ag,b.u,jaw));
#undef FIELD
}
