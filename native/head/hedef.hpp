#pragma once

#include "head.hpp"
#include "kod.hpp"

namespace nobody::head {

// src/kafes/hedef_tablo.ts: left and right eye centres in millimetres.
inline constexpr std::array<V3, 2> GOZLER{{
    {32.403, 16.502, 74.472}, {-31.392, 15.216, 74.696}
}};

std::vector<int32_t> katman(int n, const std::vector<uint32_t>& q,
                            int channels, int layer, KodReader& read);

} // namespace nobody::head
