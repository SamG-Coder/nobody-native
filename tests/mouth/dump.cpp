#include "mouth/lip_shader.hpp"
#include <cstdio>
#include <iostream>
#if defined(_WIN32)
#include <fcntl.h>
#include <io.h>
#endif

using namespace nobody::mouth;
static void emit(const auto& data) {
    const uint32_t size=uint32_t(data.size());
    static_assert(sizeof(*data.data())==4);
    std::cout.write(reinterpret_cast<const char*>(&size),4);
    std::cout.write(reinterpret_cast<const char*>(data.data()),4*size);
}
static void emit(const Yigin& m) { emit(m.v); emit(m.u); emit(m.u2); }

int main(int argc,char* argv[]) {
#if defined(_WIN32)
    _setmode(_fileno(stdout),_O_BINARY);
#endif
    if(argc!=2) return 2;
    const double age=std::stod(argv[1]);
    auto k=agizKisi(age);
    Yay upper(true,k),lower(false,k);
    auto teeth=disler(k,upper,lower);
    Yigin raw;
    for(auto& d:teeth) disAg(raw,d,k);
    addSoft(raw,teeth,upper,lower,k);
    emit(raw);
    constexpr DilHal poses[]{{},{0.5,0.25,0.3,0,0},{1,0,0,0,0},{0,-0.7,-0.4,0,0.1},
        {0,0,0,1,0},{0,0,0,0,1}};
    for(auto pose:poses) emit(dilAg(pose,k));
    if(age==58) for(double a:{8.,16.,24.,37.5,58.,70.,90.}) emit(agizYas(teeth,a));
    if(age==58) for(double a=8;a<=90;a+=.5) {
        const auto p=dudakBoya(a);
        std::vector<float> uniforms, gains;
        for(auto v:{p.alt,p.ust,p.dis,p.k0,p.ciz,p.sin,p.ten,p.ust2,p.yakin,p.kos,p.ic})
            uniforms.insert(uniforms.end(),v.begin(),v.end());
        for(auto& v:p.gains) gains.insert(gains.end(),v.begin(),v.end());
        emit(uniforms); emit(gains);
    }
    return !std::cout;
}
