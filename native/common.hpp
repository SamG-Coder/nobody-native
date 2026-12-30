#pragma once
#include <array>
#include <cstdint>
#include <map>
#include <string>
#include <string_view>
#include <vector>

namespace nobody {
std::vector<uint8_t> decode(std::string_view base64);
using V3 = std::array<double,3>;
struct Coarse { std::vector<uint32_t> kose, ucgen; };
struct Eye { V3 merkez; double yaricap; };
// Matches src/sozlesme/kafa.ts. Metres, +Y up, +Z forward. Left is the subject's left.
struct Kafa {
    std::vector<float> konum, uv;
    std::vector<uint32_t> ucgen, asil;
    std::vector<uint8_t> bolge;
    std::map<std::string,std::vector<float>> maske;
    std::vector<float> kalinlik, cene;
    Coarse vekil, fizik;
    std::map<std::string,uint32_t> nokta;
    std::map<std::string,std::vector<uint32_t>> egri;
    std::map<std::string,Eye> goz;
    std::vector<double> S;
};
Kafa kafaKur(double age);

enum Material : uint32_t { Plain, Skin, Eyes, Hair, Cloth, Cornea, Mouth, Leather, MappedSkin };
struct SkinMap {
    uint32_t width{}, height{};
    std::vector<uint8_t> albedo, normal; // RGBA8. Albedo A = roughness. Normal A = film:4 | oil:4.
    std::vector<float> specular; // per-vertex F0
};
SkinMap makeSkin(const Kafa&, double age);
struct Vertex {
    std::array<float,3> position{}, normal{};
    std::array<float,2> uv{};
    std::array<float,3> colour{}; // diffuse reflectance, linear RGB
    float roughness = 0.5f, specular = 0.028f; // perceptual roughness, F0
};
struct Mesh {
    Material material;
    std::vector<Vertex> vertices;
    std::vector<uint32_t> indices;
};
using Scene = std::vector<Mesh>;
void recalculateNormals(Mesh& mesh);
void addBody(Scene&, const Kafa&, double age);
void addEyes(Scene&, const Kafa&, double age);
void addMouth(Scene&, const Kafa&, double age);
void addHair(Scene&, const Kafa&, double age);
}
