#include "body/yuzey.hpp"
#include "interchange.hpp"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>

using namespace nobody;
using namespace nobody::body;
namespace fs = std::filesystem;

template<typename T>
static std::vector<T> read(const fs::path& file, size_t count) {
    if (fs::file_size(file)!=count*sizeof(T))
        throw std::runtime_error("Unexpected byte length in "+file.string());
    std::vector<T> data(count);
    std::ifstream input(file,std::ios::binary);
    input.exceptions(std::ios::failbit|std::ios::badbit);
    input.read(reinterpret_cast<char*>(data.data()),std::streamsize(count*sizeof(T)));
    return data;
}

int main(int argc, char** argv) try {
    if (argc!=2) throw std::invalid_argument("Expected shirt oracle directory");
    const fs::path dir(argv[1]);
    Dikilmis fit;
    fit.P=read<float>(dir/"P",3*N);
    fit.beden.h=read<float>(dir/"h",4*NP*NT);
    constexpr int count=(SHIRT_ROWS+LINER_ROWS)*FS;
    constexpr int indexCount=(SHIRT_ROWS+LINER_ROWS-2)*(FS-2)*6;
    const auto indices=read<uint32_t>(dir/"indices",indexCount);
    const auto duz=read<std::array<float,4>>(dir/"duz",count);
    const auto coords=shirtUV(fit.P,shirtRows(),0,0,1);
    double uvError=0;
    for (int i=0;i<count;++i) for(int k=0;k<4;++k) {
        const double e=std::abs(double(duz[i][k])-coords.duz.at(i)[k]);
        if (!std::isfinite(e)) throw std::runtime_error("Nonfinite shirt UV");
        uvError=std::max(uvError,e);
    }
    std::cout<<"Flat pattern maximum error "<<uvError<<" mm\n";
    if (uvError>1e-5) throw std::runtime_error("Flat garment pattern differs");
    for (int age : {8,24,58,90}) {
        Scene scene;
        shirtSurface(scene,fit,age);
        validateScene(scene,{});
        const auto& mesh=scene.at(0);
        if (mesh.material!=Cloth || mesh.indices!=indices || mesh.vertices.size()!=count)
            throw std::runtime_error("Shirt geometry count, material or connectivity differs");
        const auto expected=read<std::array<float,8>>(dir/("gpu"+std::to_string(age)),count);
        double sum=0, worst=0;
        for (int i=0;i<count;++i) {
            double squared=0;
            for (int k=0;k<3;++k) {
                const double d=double(mesh.vertices[i].position[k])-expected[i][k];
                squared+=d*d;
            }
            sum+=squared;
            worst=std::max(worst,squared);
        }
        const double maxUM=1e6*std::sqrt(worst), rmsUM=1e6*std::sqrt(sum/count);
        std::cout<<"Age "<<age<<", "<<count<<" vertices, "<<indices.size()/3
                 <<" triangles, Vulkan position errors in micrometres. Max "<<maxUM
                 <<", RMS "<<rmsUM<<"\n";
        if (!(maxUM<=5 && rmsUM<=.25)) throw std::runtime_error("WGSL/C++ shirt position mismatch");
    }
    return 0;
} catch(const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
