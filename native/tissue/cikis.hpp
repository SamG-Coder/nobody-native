#pragma once
#include "tissue.hpp"

namespace nobody::tissue {
class Basvuru;
class Denetim;

// The CPU reference position buffer (no grip, unmodified age 58). Inputs
// follow src/fizik/cikis.ts: nodal displacements and a row-major 3x4 jaw.
F32 yuzeyGeom(const Kafa&, const Alt&, const YuzAg&, const F64& u,
              const std::array<double,12>& jaw);

// Draw pose also includes the lateral nose, lip and fine expression folds
// that the original applies only in its final compute pass.
void cikis(Kafa&, const Alt&, const YuzAg&, const Basvuru&, const Denetim&);
}
