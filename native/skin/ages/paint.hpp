#pragma once

#include "skin/data.hpp"

namespace nobody::skin::ages {

// Packed regions of the skin's second and third RGBA8 layers (yasboya.ts).
struct YasBoya {
    std::vector<uint8_t> sabit, sabit2, karo, isik;
    std::array<std::vector<uint8_t>,3> benek;
    std::array<double,8> sayi;
};

YasBoya yasBoyaKur(const DeriData& data, double age);

} // namespace nobody::skin::ages
