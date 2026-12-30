#pragma once
#include "tissue.hpp"

namespace nobody::tissue {
// Full-resolution displacement heights, in metres, written in draw order.
// All three builders take the same unposed, 58-year-old reference head.
std::array<F32,2> olukKur(const Kafa&); // mature and young nasolabial folds
F32 kivrimKur(const Kafa&); // interleaved mature fold and crow's feet
F32 gencKaz(const Kafa&); // young crow's feet
}
