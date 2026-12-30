// Exercise the extra Vulkan passes with isolated reference worker buffers
// (tests/skin/passes/oracle.mjs) or with fully native inputs.
#include "../passes/inputs.hpp"
#include "skin/ages/age.hpp"
#include "skin/ages/window.hpp"
#include "skin/extract.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>

using namespace nobody::skin;
int main(int argc, char** argv) try {
    if(argc<2) throw std::invalid_argument("Expected a skin reference directory or --native");
    const std::filesystem::path dir=argv[1];
    const bool native=dir=="--native";
    DeriData data;
    const auto base=nobody::kafaKur(58);
    std::vector<float> uv;
    std::vector<uint8_t> roots;
    if (!native) {
        data=tests::inputs(dir);
        uv=tests::read<float>(dir/"headUV.bin");
        roots=tests::read<uint8_t>(dir/"kok.bin");
        data.yuzey=ages::yasYuzeyleri(base);
    }
    std::vector<uint8_t> previous;
    for(double age:{8.,15.25,24.,45.,90.}) {
        std::clog<<"Age "<<age<<'\n';
        nobody::SkinMap map;
        if (native) {
            map=nobody::makeSkin(nobody::kafaKur(age),age);
        } else {
            Gpu gpu;
            std::clog<<"Validation device "<<gpu.deviceName()<<'\n';
            auto p=deriKart(gpu,data,age);
            applyAge(gpu,data,p,age);
            map=extract(gpu,p,roots,uv);
        }
        if(map.width!=4096 || map.height!=4096 || map.specular.size()!=base.uv.size()/2 ||
           map.albedo.size()!=4*4096*4096 || map.normal.size()!=map.albedo.size())
            throw std::runtime_error("Unexpected output dimensions");
        const auto [lo,hi]=std::minmax_element(map.specular.begin(),map.specular.end());
        if(!(*lo>=0 && *hi>*lo) || previous==map.albedo)
            throw std::runtime_error("Invalid or unchanged skin material");
        double sum=0;
        for(size_t i=0;i<map.normal.size();i+=4) {
            // Three UNORM8 channels give a unit vector within sqrt(3)/255.
            double lengthSquared=0;
            for (size_t c=0;c<3;++c) {
                const double value=map.normal[i+c]/127.5-1;
                lengthSquared+=value*value;
            }
            if (map.normal[i+2]<128 || std::abs(std::sqrt(lengthSquared)-1)>std::sqrt(3.)/255.)
                throw std::runtime_error("Invalid tangent normal at texel "+std::to_string(i/4));
            sum+=map.albedo[i];
        }
        std::clog<<"F0 "<<*lo<<" to "<<*hi<<", mean red "<<sum/(4096*4096)<<"\n";
        if(argc>2) {
            const std::filesystem::path out=argv[2];
            std::filesystem::create_directories(out);
            const auto file=out/("albedo"+std::to_string(int(age))+".rgba");
            std::ofstream f(file,std::ios::binary);
            f.exceptions(std::ios::badbit|std::ios::failbit);
            f.write(reinterpret_cast<const char*>(map.albedo.data()), map.albedo.size());
            std::ofstream nf(out/("normal"+std::to_string(int(age))+".rgba"),std::ios::binary);
            nf.exceptions(std::ios::badbit|std::ios::failbit);
            nf.write(reinterpret_cast<const char*>(map.normal.data()),map.normal.size());
        }
        if(sum==0) throw std::runtime_error("Empty skin material");
        previous=std::move(map.albedo);
    }
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
