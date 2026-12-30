#include "age.hpp"
#include "tests/hair/oracle.hpp"
#include <iostream>
#include <stdexcept>

namespace {
using namespace nobody;
using namespace nobody::hair;

void verifyArcs() {
    if(!arcSinCos({}).empty()) throw std::runtime_error("Empty angle buffer yielded results");
    std::vector<float> angles{0.f,1e-8f,-1e-6f,1e-4f};
    for(int i=-2048;i<=2048;++i) angles.push_back(i*(3.14159265f/2048));
    const auto pairs=arcSinCos(angles);
    if(pairs.size()!=angles.size()) throw std::runtime_error("Arc sample count changed");
    float error=0.f;
    for(size_t i=0;i<angles.size();++i) {
        const auto [s,c]=pairs[i];
        if(!std::isfinite(s)||!std::isfinite(c)) throw std::runtime_error("Nonfinite arc sample");
        error=std::max({error,std::abs(s-std::sin(angles[i])),std::abs(c-std::cos(angles[i]))});
    }
    if(error>0.0005f) throw std::runtime_error("Arc sample error out of range");
    std::cout<<"Vulkan arc samples "<<angles.size()<<", maximum error vs host "<<error<<"\n";
}

void verify(const Kafa& head,const Teller& source,int baseCount,int age) {
    const auto result=yasTeller(head,source,baseCount,age);
    if(result.size()!=source.tel.size()) throw std::runtime_error("Strand count changed during age pass");
    if(age==58 && result!=source.tel) throw std::runtime_error("Default age changed original strand words");
    size_t changed=0,active=0,extra=0;
    for(size_t i=0;i<result.size();i+=KELIME) {
        // The same triangles, root barycentrics and slot offsets must be valid
        // at every age, even when a hair is hidden by setting its radius to zero.
        for(int j:{0,1,8}) if(result[i+j]!=source.tel[i+j])
            throw std::runtime_error("Strand root or slot moved at row "+std::to_string(i/KELIME));
        for(int j:{3,4,5,6}) {
            const auto word=result[i+j];
            if((word&0x7c00u)==0x7c00u || (word&0x7c000000u)==0x7c000000u)
                throw std::runtime_error("Nonfinite strand field "+std::to_string(j)+" at row "+
                                         std::to_string(i/KELIME));
        }
        changed+=result[i+4]!=source.tel[i+4];
        active+=(result[i+4]>>16)>0u;
        if(i>=size_t(baseCount)*KELIME && (result[i+4]>>16)>0u) ++extra;
    }
    if(!active || (age!=58 && !changed)) throw std::runtime_error("Age pass produced no change or no visible strands");
    if(age!=58 && !extra) throw std::runtime_error("All supplemental strands missing");
    std::cout<<"age "<<age<<", "<<active<<" active rows including "<<extra
             <<" supplemental rows, "<<changed<<" size changes\n";
}
}

int main(int argc,char** argv) try {
    if(argc>1) oracle::dir=argv[1];
    verifyArcs();
    const auto head=oracle::head();
    auto strands=oracle::strands();
    const int old=strands.kok.sayi;
    verify(head,strands,old,58);
    // ardina appends a tail of optional close-up records, which are read by
    // the strand renderer but never dispatched through the age kernel.
    const size_t extra=oracle::read<uint32_t>("young-fitted.tel").size()/KELIME;
    strands.kok.sayi+=int(extra);
    strands.tel=oracle::read<uint32_t>("young-all.tel");
    if(strands.tel.size()<size_t(strands.kok.sayi)*KELIME)
        throw std::runtime_error("Incomplete combined hair fixture");
    strands.tel.resize(size_t(strands.kok.sayi)*KELIME);
    for(int age:{8,24,43,90}) verify(head,strands,old,age);
} catch(const std::exception& e) {
    std::cerr<<e.what()<<"\n";
    return 1;
}
