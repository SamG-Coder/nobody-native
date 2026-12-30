#pragma once
#include "skin/atlas/basta.hpp"
#include "skin/data.hpp"

namespace nobody::skin {
N2 kubPay(const Weights& weights);
void fillExtra(DeriData& out, const BasYuz& face);

namespace extra {
std::vector<uint32_t> kubbeTablo(const BasYuz& face);
std::vector<float> sozlukAc(std::string_view text, double mm, double gain, double width = 0.35);
std::vector<uint8_t> kulakIzKaro(int keyAge);
}
}
