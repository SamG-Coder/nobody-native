#include "eyes/eyeball.hpp"
#include "eyes/lids.hpp"
#include "head/head.hpp"
#include <utility>

namespace nobody {
void addEyes(Scene& scene,const Kafa& kafa,double age) {
    Scene lining;
    // The blink solver retracts the globe along socket Z. The optical axis
    // was determined before retraction (goz/ek.ts and goz/hazir.wgsl).
    const auto resting=head::yasGozler(age);
    for (const bool left : {true,false}) {
        const V3 centre=kafa.goz.at(left?"L":"R").merkez;
        const auto rotation=eyes::portraitGaze(resting[left?0:1],left);
        const eyes::Sclera white(left,age);
        auto eye=eyes::makeGlobe(centre,rotation,left,age,eyes::irisKur(left),white);
        scene.push_back(std::move(eye.substrate));
        scene.push_back(std::move(eye.shell));
        eyes::addLids(lining,kafa,age,left,rotation,white);
    }
    for (auto& mesh : lining) scene.push_back(std::move(mesh));
}
}
