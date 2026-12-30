#pragma once
#include "passes.hpp"

namespace nobody::skin {
SkinMap extract(Gpu& gpu, const Passes& passes, const std::vector<uint8_t>& kok,
                const std::vector<float>& uv);
}
