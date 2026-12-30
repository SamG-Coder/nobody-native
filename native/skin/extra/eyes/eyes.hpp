#pragma once

#include "common.hpp"
#include <functional>

namespace nobody::skin::extra {
// Periocular relief, pigment strokes and the vec4 array at binding 21.
// The sample callback returns a point on the skin in millimetres.
struct Cevre {
    std::vector<float> kab, renk, ince;
};

Cevre cevre(const std::function<V3(double, double)>& yer);
std::vector<uint8_t> cevreYas(double age);
std::vector<uint8_t> cevreKivrim(double age);
} // namespace nobody::skin::extra
