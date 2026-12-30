#pragma once
#include "common.hpp"

namespace nobody::eyes::pose {
// Input is an unposed head. Adjust the face in place and expose the outer
// eyelid curves. Planting uses the distinct camera pose used for hair roots.
void poseLids(Kafa& kafa, double age, bool planting = false);
// Age 58 physics overlay. 'posed' starts at the tissue solver's output.
// Pass Denetim.kisma, kapakIstek.kapali and kapakIstek.kalkik.
void poseLids(Kafa& posed, const Kafa& rest, double squint,
              std::array<double,2> closed={}, double raised=0);
}
