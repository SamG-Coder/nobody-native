#pragma once
#include "tissue.hpp"

namespace nobody::tissue {
// src/fizik/kur.ts alanKur. Each requested muscle produces a left/right pair.
// Indices immediately after the muscles select the three jaw rotation fields.
// Output is expanded to the [field][node][7] layout used by Denetim.
F32 alanKur(const YuzAg& ag, const Kafa& kafa, const std::vector<int>& indices);
}
