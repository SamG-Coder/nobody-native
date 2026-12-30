#pragma once
#include "common.hpp"

namespace nobody::skin::ages {

// src/hucre/yuzey824.ts. Two windows in 8, 24 order, three 10-bit channels per
// texel. The base must be the undeformed 58-year-old drawing mesh in metres.
std::vector<uint32_t> yasYuzeyleri(const Kafa& base58);

}
