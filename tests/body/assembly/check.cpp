#include "body/yuzey.hpp"
#include "intersections.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
using namespace nobody;
using namespace assembly;

constexpr std::array names{
    "head", "shirt", "left arm", "right arm", "trousers", "right boot", "left boot"
};
constexpr std::array materials{Skin, Cloth, Skin, Skin, Cloth, Leather, Leather};

void validate(const Mesh& mesh, size_t index) {
    const std::string name=names[index];
    if (mesh.material!=materials[index] || mesh.indices.empty() || mesh.indices.size()%3)
        throw std::runtime_error(name+" has an unexpected material or index count");
    for (const auto& v : mesh.vertices) {
        const auto& n=v.normal;
        const double length=std::hypot(n[0],n[1],n[2]);
        if (!std::isfinite(length) || std::abs(length-1.)>1e-4)
            throw std::runtime_error(name+" has an invalid normal");
        for (float x : v.position)
            if (!std::isfinite(x)) throw std::runtime_error(name+" has a non-finite position");
    }
    auto point=[&](size_t i) -> V3 {
        const auto& p=mesh.vertices.at(mesh.indices[i]).position;
        return {p[0],p[1],p[2]};
    };
    for (size_t i=0; i<mesh.indices.size(); i+=3) {
        const auto a=point(i), b=point(i+1), c=point(i+2);
        const auto n=cross(difference(b,a),difference(c,a));
        if (dot(n,n)<1e-28)
            throw std::runtime_error(name+" has a degenerate triangle at "+std::to_string(i/3));
    }
}

bool check(double age) {
    const auto head=kafaKur(age);
    Mesh face{Skin,{},head.ucgen};
    face.vertices.resize(head.konum.size()/3);
    for (size_t i=0; i<head.konum.size(); ++i)
        face.vertices[i/3].position[i%3]=head.konum[i];
    recalculateNormals(face);
    Scene scene;
    scene.push_back(std::move(face));
    addBody(scene,head,age);
    if (scene.size()!=names.size()) throw std::runtime_error("Incomplete body");
    if (scene.front().indices.size()>=head.ucgen.size())
        throw std::runtime_error("Shoulders were not trimmed under the T-shirt");
    for (size_t i=0; i<scene.size(); ++i) validate(scene[i],i);
    // EnglandRPG derives its simulation grid from the render panels. A
    // topology change requires updating the importer and this contract.
    if (scene[1].vertices.size()!=143568 || scene[1].indices.size()!=3*283904 ||
        scene[4].vertices.size()!=87359 || scene[4].indices.size()!=3*174080)
        throw std::runtime_error("Garment layout differs from the cloth attachment map");
    auto restShirt=scene[1];
    recalculateNormals(restShirt);
    for (size_t i=0; i<restShirt.vertices.size(); ++i) {
        const auto& v=scene[1].vertices[i];
        if (v.colour!=scene[1].vertices.front().colour || v.normal!=restShirt.vertices[i].normal)
            throw std::runtime_error("Expected neutral shirt with geometric normals");
    }

    // The source deliberately embeds the inner collar lining into the yoke
    // and neck. Exclude only the separate lining strip from the garment BVH.
    // Count the six body meshes independently of the original portrait head.
    constexpr size_t rowIndices=6*(body::FS-2);
    constexpr size_t linerStart=(body::SHIRT_ROWS-1)*rowIndices;
    constexpr size_t linerEnd=linerStart+(body::LINER_ROWS-1)*rowIndices;
    std::vector<Tree> trees;
    trees.emplace_back(scene[1],linerStart,linerEnd);
    for (size_t i=2; i<scene.size(); ++i) trees.emplace_back(scene[i]);
    size_t pairs=0, total=0;
    for (size_t i=0; i<trees.size(); ++i) {
        // Boots contain overlapping sole, stitching, laces and eyelets.
        // Still test each boot against every other mesh.
        const bool self=trees[i].mesh.material!=Leather;
        for (size_t j=0; j<i+size_t(self); ++j) {
            Crossings hits{trees[j],trees[i],{}};
            hits.visit();
            ++pairs;
            if (!hits.count) continue;
            const auto lo=hits.where.lo, hi=hits.where.hi;
            std::cerr << names[j+1] << " / " << names[i+1] << " crossed at "
                      << hits.count << " triangle pairs in mm ["
                      << lo[0] << ", " << lo[1] << ", " << lo[2] << "] to ["
                      << hi[0] << ", " << hi[1] << ", " << hi[2] << "]\n";
            total+=hits.count;
        }
    }
    std::cout << "Age " << age << ", " << pairs << " body mesh pairs tested, "
              << total << " strict triangle crossings\n";
    return total==0;
}
}

int main(int argc, char** argv) try {
    bool ok=true;
    if (argc==1) ok=check(58);
    for (int i=1; i<argc; ++i) ok=check(std::stod(argv[i])) && ok;
    return ok ? 0 : 1;
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
