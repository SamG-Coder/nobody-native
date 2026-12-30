#include "../oracle.hpp"
#include "skin/gpu.hpp"
#include "skin_shaders.hpp"
#include <iostream>

// Compare every RGBA8 value with the original WGSL on the active Vulkan
// device. The original samples two UNORM textures with a filtering sampler.
// Bilinear interpolation by the sampler may differ from FP32 CPU arithmetic
// by a code point after final round-to-nearest conversion.
bool compareAgeMaps() {
    using namespace nobody;
    using hair::oracle::read;
    const auto raw=hair::oracle::head();
    const auto weights=read<float>("young-weights");
    const auto mask=read<uint8_t>("young-mask");
    const auto tau=read<uint8_t>("tau");
    if(weights.size()!=329*12 || mask.size()!=2*128*128*4 || tau.size()!=512*512*4)
        throw std::runtime_error("Incomplete hair age map fixture");
    skin::Gpu gpu;
    std::cout<<gpu.deviceName()<<" age-dependent hair maps\n";
    const auto m=gpu.texture(skin::Format::rgba8,128,128);
    const auto m8=gpu.texture(skin::Format::rgba8,128,128);
    const auto sampler=gpu.sampler();
    gpu.upload(m,std::span(mask).first(mask.size()/2));
    gpu.upload(m8,std::span(mask).last(mask.size()/2));
    bool ok=true;
    for(int age:{8,24,42,52,90}) {
        const auto params=gpu.uniform(std::span(weights).subspan((age-8)*4*12,12));
        const auto source=skin::words("kok"+std::to_string(age)+".bin");
        if(source.size()!=1024*1024) throw std::runtime_error("Invalid hair map size");
        const auto kok=hair::kokHaritasi(raw,age);
        hair::DeriHarita coverage{1024,tau,{}};
        hair::deriYas(coverage,mask,age);
        for(bool pigment:{true,false}) {
            const uint32_t n=pigment?1024:512;
            const auto entry=pigment?"kokYas":"tauYas";
            const auto input=gpu.texture(skin::Format::rgba8,n,n);
            const auto output=gpu.texture(skin::Format::rgba8,n,n);
            if(pigment) gpu.upload(input,source);
            else gpu.upload(input,tau);
            gpu.compute(entry,{{0,params},{1,sampler},{2,m},{3,input},{4,output},{5,m8}},n/8,n/8);
            const auto expected=gpu.read(output);
            const auto& actual=pigment?kok:coverage.tau;
            if(actual.size()!=expected.size()) throw std::runtime_error("Wrong hair map size");
            size_t sum=0;
            int maximum=0;
            for(size_t i=0;i<actual.size();++i) {
                const int err=std::abs(int(actual[i])-expected[i]);
                sum+=err;
                maximum=std::max(maximum,err);
            }
            const double mean=double(sum)/actual.size();
            std::cout<<age<<' '<<entry<<": "<<actual.size()<<" channels, max "<<maximum
                     <<", mean absolute error "<<mean<<" on 0-255 scale\n";
            ok &= maximum<=1 && mean<=.02;
        }
    }
    return ok;
}
