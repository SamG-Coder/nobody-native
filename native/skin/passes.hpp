#pragma once

#include "data.hpp"
#include "gpu.hpp"

namespace nobody::skin {

// Handles owned by the caller's Gpu. deriKod binds Au, orn, A, B, D, H at 0..5.
struct Passes {
    Resource A, B, D, H, orn, Au, TP;
    std::array<uint32_t,16> counters;
};

// Uniform words for harita.wgsl::U and deri.wgsl::DeriAyar.
std::array<uint32_t,24> ayarVeri(std::array<double,4> kay = {});
std::array<uint32_t,36> ayar(double age,
                            std::array<double,8> boya = {0, .58, 1, 1, 0, 0, 1, 0},
                            std::array<double,4> hazir = {});

Passes deriKart(Gpu& gpu, const DeriData& data, double age);

} // namespace nobody::skin
