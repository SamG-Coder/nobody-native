#pragma once
#include "../hair.hpp"

namespace nobody::hair {
// Base and supplemental strands in source order. The separate near-detail
// table remains unmodified. Positions here are from the rest head at age 58.
std::vector<uint32_t> yasTeller(const Kafa& raw58, const Teller& combined,
                                int oldCount, double age);
// Paired Vulkan shader intrinsics for all sampled angular displacements of a groom.
std::vector<std::array<float,2>> arcSinCos(std::span<const float> angles);
}
