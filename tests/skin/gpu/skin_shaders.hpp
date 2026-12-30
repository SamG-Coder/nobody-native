#pragma once

#include <cstdint>
#include <span>
#include <stdexcept>
#include <string_view>

namespace nobody::skin {
#include "probe.inc"
#include "cover.inc"
#include "paint.inc"
#include "fetch.inc"

inline std::span<const uint32_t> shader(std::string_view name) {
    if (name == "probe") return spv_probe;
    if (name == "cover") return spv_cover;
    if (name == "paint") return spv_paint;
    if (name == "fetch") return spv_fetch;
    throw std::invalid_argument("Unknown smoke-test shader");
}
} // namespace nobody::skin
