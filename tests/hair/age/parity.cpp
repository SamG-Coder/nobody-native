#include "../oracle.hpp"
#include "hair/age/young.hpp"
#include <iostream>

namespace {
using namespace nobody;
using namespace nobody::hair;
size_t failures=0;

template<class T>
void check(const std::string& name,const std::vector<T>& words) {
    const auto expected=oracle::read<T>("young-"+name);
    size_t differences=0;
    if(words.size()!=expected.size()) {
        std::cerr<<name<<" length "<<words.size()<<" vs "<<expected.size()<<'\n';
        ++failures;
    }
    for(size_t i=0;i<std::min(words.size(),expected.size());++i) {
        if(words[i]==expected[i]) continue;
        if(differences<4) std::cerr<<name<<"["<<i<<"] "<<+words[i]<<" vs "<<+expected[i]<<'\n';
        ++differences;
    }
    if(differences) {
        std::cerr<<name<<" differences "<<differences<<'\n';
        ++failures;
    }
}
void compare(const std::string& name,const Teller& t) {
    std::cout<<name<<" "<<t.kok.sayi<<" rows, "<<t.parca.size()<<" segments, "
             <<t.yakin.size()/KELIME<<" near rows\n";
    if(name=="all") check(name+".tel",kuyruk(t.tel,{t.yakin},YAS58));
    else {
        check(name+".tel",t.tel);
        if(name!="scalp") check(name+".yakin",t.yakin);
    }
    check(name+".nokta",t.nokta);
    check(name+".parca",t.parca);
}
}

int main(int argc,char** argv) {
    if(argc>1) oracle::dir=argv[1];
    const auto planted=oracle::head(true);
    auto a=gencTeller(planted,{},oracle::strands("scalp"),true);
    const auto b=gencTeller(planted,{},oracle::strands("face"),false);
    compare("scalp",a);
    compare("face",b);
    auto both=birlestir(std::move(a),b);
    compare("trimmed",sigdir(both,int(both.parca.size())-40000));
    const auto base=oracle::strands();
    const auto fitted=sigdir(std::move(both),PARCA_SON-48000-int(base.parca.size()));
    compare("fitted",fitted);
    compare("all",ardina(base,&fitted));
    const auto mask=yasMaske(base,fitted,oracle::head());
    check("mask",mask);
    std::vector<float> weights,nearWeights;
    for(double age=8;age<=90;age+=0.25) {
        for(double w:deriPay(age)) weights.push_back(float(w));
        for(double w:yakinPay(age)) nearWeights.push_back(float(w));
    }
    check("weights",weights);
    check("near",nearWeights);
    std::cout<<mask.size()<<" mask bytes, "<<weights.size()<<" skin blend weights and "
             <<nearWeights.size()<<" near-detail blend values\n";

    // Both planes can be used together or as separate passes. The pigment
    // pass leaves the redness channel untouched, including in the age blends.
    const DeriHarita source{1024,oracle::read<uint8_t>("tau"),oracle::read<uint8_t>("kok")};
    for(const int age:{8,24,42,58,90}) {
        DeriHarita full=source, pigment{1024,{},source.kok}, coverage{1024,source.tau,{}};
        deriYas(full,mask,age);
        deriYas(pigment,mask,age);
        deriYas(coverage,mask,age);
        if(full.kok!=pigment.kok || full.tau!=coverage.tau ||
            !pigment.tau.empty() || !coverage.kok.empty() ||
            (age==58 && (full.kok!=source.kok || full.tau!=source.tau))) {
            std::cerr<<"Inconsistent age map passes at "<<age<<'\n';
            ++failures;
        }
        for(size_t i=3;i<source.kok.size();i+=4) {
            if(full.kok[i]==source.kok[i]) continue;
            std::cerr<<"Age "<<age<<" changed redness at texel "<<i/4<<'\n';
            ++failures;
            break;
        }
    }
    return failures?1:0;
}
