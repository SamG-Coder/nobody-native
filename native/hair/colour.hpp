#pragma once
#include <array>
#include <cstdint>

namespace nobody::hair {
// The same material used along the length of a strand in kil.wgsl.
// Input is in head space (metres), except lengthMm which is the packed BR.x.
// Output is linear reflectance for EnglandRPG's fibreResponse, before lighting.
std::array<float,3> hairReflectance(float pigmentX, float pigmentY, uint32_t type,
    uint32_t seed, uint32_t triangle, float t, float age, std::array<float,3> root,
    float density=0, float lengthMm=0, uint32_t groupCode=0, uint32_t segments=1,
    uint32_t kume=0, float area=0, bool nearForm=false, float nearWeight=0,
    float heightMm=0, float positionX=0, float normalY=1);
}
