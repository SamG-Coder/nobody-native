#pragma once
#include "common.hpp"

namespace nobody {
// Alters only the draw copy, leaving the original physical cage intact.
void adaptLips(Kafa& atAge,double age);
void paintLips(SkinMap& skin,const Kafa& atAge,const Mesh& mappedHead,double age);
// Posed head at 58. Jaw is a row-major 3x4 transform in metres.
void addMouth(Scene& scene,const Kafa& posedHead,double age,const std::array<double,12>& jaw);
void removeMouthRidge(Mesh& mappedHead,const Kafa& rest58);
}
