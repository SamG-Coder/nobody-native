#include "eyes/lids.hpp"
#include <cstdio>
#include <iostream>
#if defined(_WIN32)
#include <fcntl.h>
#include <io.h>
#endif

// Deliberately feed identical source landmarks to both implementations so
// changes in the head and resting-pose code cannot hide a grid regression.
int main() {
    using namespace nobody;
    using namespace nobody::eyes;
    using namespace nobody::eyes::lids;
#if defined(_WIN32)
    _setmode(_fileno(stdin),_O_BINARY);
    _setmode(_fileno(stdout),_O_BINARY);
#endif
    auto emit = [](float value) { std::fwrite(&value,sizeof(value),1,stdout); };
    for (bool left : {true,false}) {
        Kafa k;
        const std::string side = left?"L":"R";
        auto& centre = k.goz[side].merkez;
        if (std::fread(centre.data(),sizeof(double),3,stdin)!=3) return 1;
        for (std::string part : {"ust_on","ust_arka","alt_on","alt_arka","ust_dis","alt_dis"}) {
            auto& path = k.egri["kapak_"+part+"_"+side];
            for (int i=0;i<73;++i) {
                const size_t offset = k.konum.size();
                path.push_back(uint32_t(offset/3));
                k.konum.resize(offset+3);
                if (std::fread(&k.konum[offset],sizeof(float),3,stdin)!=3) return 1;
            }
        }
        const Curves e = agEgri(k,left);
        const Don don = portraitGaze(centre,left);
        for (const auto& grid : {pinarAg(e,don),rafAg(e,don),siviAg(e,don,0.30)}) {
            for (const auto& v : grid.vertices) for (double x : v.p) emit(float(x));
            for (const auto& v : grid.vertices) for (double x : v.n) emit(float(x));
            for (const auto& v : grid.vertices) for (double x : v.ek) emit(float(x));
            std::fwrite(grid.indices.data(),sizeof(uint32_t),grid.indices.size(),stdout);
        }
        // Validate the clipped surfaces separately. The original decides
        // coverage in the fragment shader and the exported mesh bakes it.
        for (double age : {8.,24.,58.,90.}) {
            Scene scene;
            addLids(scene,k,age,left,don,Sclera(left,age));
            if (scene.size()!=3) return 2;
            for (const auto& mesh : scene) {
                if (mesh.indices.empty() || mesh.indices.size()%3) return 3;
                for (auto index : mesh.indices) if (index>=mesh.vertices.size()) return 4;
                for (const auto& v : mesh.vertices) {
                    double len2 = 0;
                    for (int c = 0; c < 3; ++c) {
                        if (!(v.colour[c]>=0 && v.colour[c]<=1)) return 5;
                        if (!(std::abs(v.position[c]-centre[c]) < .04)) return 6;
                        len2 += v.normal[c]*v.normal[c];
                    }
                    if (!(std::abs(len2-1)<1e-5)) return 7;
                    if (!(v.roughness>=0 && v.roughness<=1 && v.specular>=0 && v.specular<=1)) return 8;
                }
            }
        }
    }
    return std::ferror(stdout)?1:0;
}
