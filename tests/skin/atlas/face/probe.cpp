#include "skin/atlas/basta.hpp"

#include <algorithm>
#include <cstdio>
#include <iostream>
#include <stdexcept>
#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif

// Test-only input is the original head's typed arrays. Passing the same
// positions to each side isolates this comparison from the mesh generator.
namespace {
uint32_t word() {
    uint32_t v;
    std::cin.read(reinterpret_cast<char*>(&v),sizeof(v));
    return v;
}
template<class T>
void read(T& array) {
    array.resize(word());
    std::cin.read(reinterpret_cast<char*>(array.data()),array.size()*sizeof(array[0]));
}
template<class T>
void append(std::vector<double>& values,const T& a) {
    values.insert(values.end(),a.begin(),a.end());
}
}

int main() try {
    using namespace nobody;
    using namespace nobody::skin;
#ifdef _WIN32
    _setmode(_fileno(stdin), _O_BINARY);
    _setmode(_fileno(stdout), _O_BINARY);
#endif
    std::cin.exceptions(std::ios::failbit|std::ios::badbit);
    Kafa k;
    read(k.konum); read(k.uv); read(k.ucgen); read(k.asil); read(k.bolge);
    for (auto& name: {"cenesakal","biyik","yanaksakal","boyunsakal","favori"})
        read(k.maske[name]);
    for (auto n=word(); n; --n) {
        std::string name;
        read(name); read(k.egri[name]);
    }
    for (auto n=word(); n; --n) {
        std::string name;
        read(name); k.nokta[name]=word();
    }
    const auto face=yuzKur(k);
    std::vector<double> result;
    result.reserve(2600000);
    result.push_back(double(face.vadi.size()));
    for (const auto& curve: face.vadi) {
        result.push_back(double(std::find(BOLGELER.begin(),BOLGELER.end(),curve.bolge)-BOLGELER.begin()));
        result.push_back(double(curve.n.size()));
        for (const auto& p: curve.n) append(result,p);
        append(result,curve.k);
    }
    for (const auto& [name,_]: k.nokta) {
        const auto p=face.nokta(name).value();
        append(result,p);
        append(result,face.uv3(p));
    }
    for (const auto& [name,_]: k.egri)
        for (const auto& p: face.egri(name)) append(result,p);
    for (int j=0; j<=256; ++j) for (int i=0; i<=256; ++i) {
        const double u=i/256.,v=j/256.;
        append(result,face.konum(u,v)); append(result,face.agirlik(u,v));
        append(result,face.olcek(u,v)); append(result,face.yonu(u,v));
        result.push_back(face.sakal(u,v)); result.push_back(face.dudak(u,v));
        result.push_back(face.islak(u,v)); result.push_back(face.ic(u,v));
        result.push_back(face.oncelik(u,v)); append(result,face.yer(u,v));
    }
    for (int j=0; j<360; ++j) for (int i=0; i<240; ++i)
        append(result,face.uv(i-120+.25,j-215+.75));
    std::cout.write(reinterpret_cast<const char*>(result.data()),result.size()*sizeof(double));
    return 0;
} catch (const std::exception& ex) {
    std::cerr << ex.what() << '\n';
    return 1;
}
