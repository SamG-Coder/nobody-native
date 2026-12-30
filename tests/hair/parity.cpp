#include "oracle.hpp"
#include <iostream>

namespace {
using namespace nobody;
using namespace nobody::hair;
int differences=0;
template<class T>
void check(const std::string& name,const std::vector<T>& a,const std::vector<T>& b) {
    if(a.size()!=b.size()) {
        std::cerr<<name<<" length "<<a.size()<<" vs "<<b.size()<<'\n';
        ++differences;
    }
    size_t mismatches=0;
    for(size_t i=0;i<std::min(a.size(),b.size());++i) {
        if(a[i]==b[i]) continue;
        if(mismatches<3) std::cerr<<name<<"["<<i<<"] "<<+a[i]<<" vs "<<+b[i]<<'\n';
        ++mismatches;
    }
    if(mismatches) {
        std::cerr<<name<<" "<<mismatches<<" differences\n";
        ++differences;
    }
}
void compare(std::string name,const Teller& a) {
    const auto b=oracle::strands(name);
    std::cout<<name<<": "<<a.kok.sayi<<" roots, "<<a.nokta.size()<<" knots, "<<a.parca.size()<<" segments\n";
    check(name+".uv",a.kok.uv,b.kok.uv);
    check(name+".tur",a.kok.tur,b.kok.tur);
    check(name+".cap",a.kok.cap,b.kok.cap);
    check(name+".ak",a.kok.ak,b.kok.ak);
    check(name+".ucgen",a.kok.ucgen,b.kok.ucgen);
    check(name+".agirlik",a.kok.agirlik,b.kok.agirlik);
    check(name+".tel",a.tel,b.tel);
    check(name+".nokta",a.nokta,b.nokta);
    check(name+".parca",a.parca,b.parca);
    check(name+".yakin",a.yakin,b.yakin);
}
}
int main(int argc,char** argv) {
    if(argc>1) oracle::dir=argv[1];
    const Kafa raw=oracle::head(), posed=oracle::head(true);
    auto a=kilYari(raw,{},true);
    compare("scalp",a);
    const auto b=kilYari(posed,{},false);
    compare("face",b);
    check("ayva",ayvaTablo(posed),oracle::read<uint32_t>("ayva"));
    check("tau",deriHaritasi(raw,a,DeriPay::tau).tau,oracle::read<uint8_t>("tau"));
    check("kok",deriHaritasi(posed,b,DeriPay::kok).kok,oracle::read<uint8_t>("kok"));
    compare("all",birlestir(std::move(a),b));
    return differences?1:0;
}
