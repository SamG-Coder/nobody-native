#include "giysi.hpp"
#include "kalip.hpp"
#include "yuzey.hpp"
#include "head/head.hpp"

namespace nobody::body {
void completeShirt(Mesh& shirt, const BodyFrame& frame);

// Extensions are drafted in the same 58-year body space as the shirt solver.
// Apply the source's anisotropic growth to every piece, including the hands,
// cuff openings and shoes. Normals transform by the inverse transpose.
static void applyFrame(Mesh& m, const BodyFrame& frame) {
    for (auto& v:m.vertices) {
        V3 n;
        for (int a=0;a<3;++a) {
            v.position[a]=float(v.position[a]*frame.scale[a]+frame.shift[a]);
            n[a]=v.normal[a]/frame.scale[a];
        }
        const double l = head::hypot3(n[0],n[1],n[2]);
        if (l>0) for (int a=0;a<3;++a) v.normal[a]=float(n[a]/l);
    }
}
}

namespace nobody {
void addBody(Scene& scene, const Kafa& k, double age) {
    // Keep full head connectivity in Kafa for hair roots and simulation.
    // The renderer alone uses the list of skin triangles above the shirt.
    const Kafa base = age==58 ? Kafa{} : kafaKur(58);
    const Kafa& k58 = age==58 ? k : base;
    // Keep the original visibility list independent of the engine rest pose.
    if (!scene.empty() && scene.front().indices==k.ucgen)
        scene.front().indices=body::gorunenDeri(k58,body::dik(k58).P);
    auto pattern=body::TISORT;
    pattern.burus=0;
    pattern.esne={0,0,0};
    const auto D=body::dik(pattern,k58);
    const auto frame=body::bodyFrame(age);
    const auto garment = scene.size();
    body::shirtSurface(scene,D,age,false);
    body::completeShirt(scene.at(garment),frame);
    const size_t start = scene.size();
    body::addArms(scene);
    body::addLegs(scene);
    if (age!=58)
        for (size_t i=start; i<scene.size(); ++i) body::applyFrame(scene[i],frame);
}
}
