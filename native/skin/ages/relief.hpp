#pragma once

#include <cstdint>
#include <vector>

namespace nobody::skin::ages {

// src/doku/yaskab.ts. Coverage in local coordinates of the YAS_BENEK tile.
double kaplama(double x, double y);

// Decode the age-90 height field and resample into the tile's fourth channel.
void writeRelief(std::vector<uint8_t>& tile, int side, double texelsPerMm);

} // namespace nobody::skin::ages
