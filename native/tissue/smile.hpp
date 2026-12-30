#pragma once
#include "tissue.hpp"

namespace nobody::tissue {
class Denetim;
// Apply age-58 kabaU smile adjustments before coarse-to-fine transfer.
void adjustSmile(const Kafa&, const Denetim&, F64& U);
}
