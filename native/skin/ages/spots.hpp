#pragma once

#include <cstdint>
#include <string_view>
#include <vector>

namespace nobody::skin::ages {
// src/doku/yasboya.ts. R/G hold log melanin and blood deltas around byte 128.
// Alpha remains neutral until the separate age-90 height pass.
std::vector<uint8_t> spotMap(int ad, std::string_view leke, std::string_view damar,
                             int n, int nB, const std::vector<uint8_t>& olcu);
}
