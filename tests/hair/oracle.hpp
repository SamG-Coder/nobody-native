#pragma once
#include "hair/hair.hpp"
#include <fstream>
#include <filesystem>
#include <stdexcept>
namespace nobody::hair::oracle {
inline std::filesystem::path dir = "build/hair/reference";
template<class T> std::vector<T> read(const std::string& name) {
    std::ifstream f(dir/(name+".bin"),std::ios::binary|std::ios::ate);
    if(!f || f.tellg()%sizeof(T)) throw std::runtime_error("Missing or corrupt oracle "+name);
    std::vector<T> a(size_t(f.tellg())/sizeof(T));
    f.seekg(0);
    f.read(reinterpret_cast<char*>(a.data()),a.size()*sizeof(T));
    if(!f) throw std::runtime_error("Could not read "+name);
    return a;
}
template<class T> void dictionary(const std::string& name,std::map<std::string,std::vector<T>>& out) {
    std::ifstream f(dir/(name+".bin"),std::ios::binary);
    if(!f) throw std::runtime_error("Missing dictionary "+name);
    for(int n=f.get();n>=0;n=f.get()) {
        std::string key(n,' ');
        f.read(key.data(),n);
        uint32_t count=0;
        f.read(reinterpret_cast<char*>(&count),4);
        if(!f||count>1000000) throw std::runtime_error("Invalid dictionary "+name);
        auto& data=out[key];
        data.resize(count);
        f.read(reinterpret_cast<char*>(data.data()),count*sizeof(T));
        if(!f) throw std::runtime_error("Invalid dictionary member "+key);
    }
}
inline Kafa head(bool planted=false) {
    Kafa h;
    h.konum=read<float>(planted?"planted":"konum");
    h.ucgen=read<uint32_t>("ucgen"); h.asil=read<uint32_t>("asil");
    h.bolge=read<uint8_t>("bolge"); h.uv=read<float>("uv");
    dictionary("egri",h.egri); dictionary("maske",h.maske);
    for(auto key: {"L","R"}) {
        auto e=read<double>(key);
        h.goz[key]={{e[0],e[1],e[2]},e[3]};
    }
    return h;
}
inline Teller strands(std::string prefix="all") {
    Teller t;
    t.kok.uv=read<float>(prefix+".uv"); t.kok.agirlik=read<float>(prefix+".agirlik");
    t.kok.tur=read<uint8_t>(prefix+".tur"); t.kok.cap=read<uint8_t>(prefix+".cap");
    t.kok.ak=read<uint8_t>(prefix+".ak"); t.kok.ucgen=read<uint32_t>(prefix+".ucgen");
    t.kok.sayi=int(t.kok.tur.size());
    t.tel=read<uint32_t>(prefix+".tel"); t.nokta=read<uint32_t>(prefix+".nokta");
    t.parca=read<uint32_t>(prefix+".parca");
    if(prefix!="scalp") t.yakin=read<uint32_t>(prefix+".yakin");
    return t;
}
}
