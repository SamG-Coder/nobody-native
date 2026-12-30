#include "interchange.hpp"
#include <cstring>
#include <iostream>
#include <stdexcept>
#include <fstream>
using namespace nobody;

int main(int argc, char** argv) try {
    if(argc!=2) throw std::runtime_error("Expected output path");
    const auto head=kafaKur(58);
    Scene scene;
    scene.push_back(headMesh(head,{}));
    saveScene(argv[1],scene,{});
    SkinMap skin;
    auto check=loadScene(argv[1],skin);
    const auto& a=scene.front();
    if(check.size()!=1 || check[0].indices!=head.ucgen || check[0].material!=Skin ||
       check[0].vertices.size()!=a.vertices.size() ||
       std::memcmp(a.vertices.data(), check[0].vertices.data(),a.vertices.size()*sizeof(Vertex)))
        throw std::runtime_error("Geometry changed on disk");
    std::cout<<a.vertices.size()<<" vertices, "<<a.indices.size()/3<<" triangles, round trip passed\n";
    auto reject=[](auto action) {
        try { action(); } catch(const std::runtime_error&) { return; }
        throw std::runtime_error("Invalid scene accepted");
    };
    const auto first=scene[0].indices[0];
    scene[0].indices[0]=uint32_t(a.vertices.size());
    reject([&]{ validateScene(scene,{}); });
    scene[0].indices[0]=first;
    SkinMap planes{1,1,{123,87,66,117},{128,129,255,17}};
    scene.front().material=MappedSkin;
    saveScene(argv[1],scene,planes);
    planes.normal.back()=63;
    saveScene(argv[1],scene,planes);
    check=loadScene(argv[1],skin);
    if (check[0].material!=MappedSkin || planes.albedo!=skin.albedo || planes.normal!=skin.normal)
        throw std::runtime_error("Mapped material changed on disk");
    auto corrupt=planes;
    corrupt.normal.clear();
    reject([&]{ saveScene(argv[1],scene,corrupt); });
    check=loadScene(argv[1],skin);
    if (planes.normal!=skin.normal) throw std::runtime_error("Failed write lost data");
    auto sidecar=std::filesystem::path(argv[1]).replace_extension(".skin");
    std::filesystem::resize_file(sidecar,20);
    reject([&]{loadScene(argv[1],skin);});
    saveScene(argv[1],scene,planes);
    std::cout<<"Mapped round trip, replacement and truncated data checks passed\n";
    return 0;
} catch(const std::exception& e) { std::cerr<<e.what()<<'\n'; return 1; }
