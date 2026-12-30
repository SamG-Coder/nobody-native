#pragma once
#include "eyes/optics.hpp"
#include "eyes/iris.hpp"
#include "eyes/sclera.hpp"

namespace nobody::eyes {
// The opaque substrate and clear anterior surface share an outer rim.
// This pair is consumed together by EnglandRPG's eye.glsl.
struct Globe {
    Mesh substrate{Eyes,{},{}}, shell{Cornea,{},{}};
};
Globe makeGlobe(V3 centre, const Don& rotation, bool left, double age,
                const Iris& iris, const Sclera& white);
}
