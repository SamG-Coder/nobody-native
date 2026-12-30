#include "ear.hpp"
#include <fstream>
#include <iostream>

namespace {
template<class T> void read(std::ifstream& input, std::vector<T>& data, size_t count) {
    data.resize(count);
    input.read(reinterpret_cast<char*>(data.data()),std::streamsize(count*sizeof(T)));
}
void check(const char* label, const std::vector<float>& reference, const std::vector<float>& result) {
    if(reference.size()!=result.size()) throw std::runtime_error("Unexpected output length");
    size_t changed=0;
    double error=0;
    for(size_t i=0;i<result.size();++i) {
        if(!std::isfinite(result[i])) throw std::runtime_error("Nonfinite output");
        if(reference[i]==result[i]) continue;
        ++changed;
        error=std::max(error,std::abs(double(reference[i])-result[i]));
    }
    std::cout<<label<<" "<<changed<<" of "<<result.size()<<" differ, maximum absolute error "<<error<<'\n';
    if(changed) throw std::runtime_error("TypeScript parity failed");
}
}

int main(int argc,char** argv) try {
    if(argc!=2) throw std::runtime_error("Expected parity.mjs fixture path");
    std::ifstream input(argv[1],std::ios::binary);
    input.exceptions(std::ios::failbit|std::ios::badbit);
    nobody::Kafa k;
    uint32_t sizes[2];
    input.read(reinterpret_cast<char*>(sizes),sizeof(sizes));
    const auto [n,m]=sizes;
    if(!n || !m || m%3) throw std::runtime_error("Invalid mesh size");
    read(input,k.konum,3*n);
    read(input,k.ucgen,m);
    read(input,k.asil,n);
    read(input,k.bolge,n);
    for(auto part:{"cenesakal","biyik","yanaksakal","boyunsakal","favori"}) read(input,k.maske[part],n);
    std::vector<float> ear,transmission;
    read(input,ear,n);
    read(input,transmission,n);
    nobody::Mesh mesh{nobody::MappedSkin,{},{}};
    mesh.vertices.resize(n);
    for(size_t i=0;i<n;++i) std::copy_n(&k.konum[3*i],3,mesh.vertices[i].position.begin());
    check("Ear inverse thickness",ear,nobody::earThin(k,mesh));
    check("Transmission",transmission,nobody::skinTransmission(k,mesh));
    return 0;
} catch(const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
