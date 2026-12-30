#include "extract.hpp"
#include "spectrum.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstring>
#include <stdexcept>

namespace nobody::skin {
namespace {
// Four 2048x2048 wrinkle tiles cover a UV square with overlap. Keep the
// full texel density of these and the near-detail procedural functions.
constexpr unsigned size = 4096;
constexpr unsigned rows = 128;
constexpr unsigned rootsSize = 1024;

float sample(const std::vector<float>& data, float u, float v) {
    if (!std::isfinite(u) || !std::isfinite(v))
        throw std::runtime_error("Non-finite UV in skin geometry");
    const float x = std::clamp(u * size - 0.5f, 0.f, float(size - 1));
    const float y = std::clamp(v * size - 0.5f, 0.f, float(size - 1));
    const unsigned x0 = unsigned(x), y0 = unsigned(y);
    const unsigned x1 = std::min(size - 1, x0 + 1), y1 = std::min(size - 1, y0 + 1);
    const auto row = [&](unsigned j) {
        return std::lerp(data[j*size + x0], data[j*size + x1], x - x0);
    };
    return std::lerp(row(y0), row(y1), y - y0);
}
}

SkinMap extract(Gpu& gpu, const Passes& p, const std::vector<uint8_t>& kok,
                const std::vector<float>& uv) {
    static_assert(std::endian::native == std::endian::little);
    if (uv.empty() || uv.size() % 2 || kok.size() != rootsSize * rootsSize * 4)
        throw std::runtime_error("Missing or malformed UVs or hair-root pigment map");
    auto roots = gpu.texture(Format::rgba8, rootsSize, rootsSize);
    gpu.upload(roots, kok);
    auto lut = gpu.texture3D(Format::rgba16, pigmentSamples, pigmentSamples, oxygenSamples);
    gpu.upload(lut, renkLut(), 0, 0, 0, pigmentSamples, pigmentSamples, oxygenSamples);

    // Bound both device allocation and dispatch duration, even on hardware
    // exposing only Vulkan's minimum maxStorageBufferRange.
    std::array<uint32_t,4> band{size, 0, rows, 0};
    auto params = gpu.uniform(band);
    auto output = gpu.buffer(size * rows * 16);
    const Bindings bindings{{0,p.Au}, {1,p.orn}, {2,p.A}, {3,p.B}, {4,p.D},
                            {5,p.H}, {6,lut}, {7,roots}, {8,params}, {9,output}};
    SkinMap result;
    result.width = result.height = size;
    result.albedo.resize(size*size*4);
    result.normal.resize(size*size*4);
    std::vector<float> reflectance(size*size);
    for (unsigned y = 0; y < size; y += rows) {
        band[1] = y;
        gpu.write(params, 0, band);
        gpu.compute("extract", bindings, size/8, rows/8);
        auto data = gpu.read<uint32_t>(output);
        for (unsigned j = 0; j < size*rows; ++j) {
            const unsigned q = size*y + j;
            std::memcpy(result.albedo.data()+4*q, &data[4*j], 4);
            std::memcpy(result.normal.data()+4*q, &data[4*j+1], 4);
            reflectance[q] = std::bit_cast<float>(data[4*j+2]);
        }
    }
    result.specular.resize(uv.size()/2);
    for (size_t i=0; i<result.specular.size(); ++i) {
        const float f0 = sample(reflectance, uv[2*i], uv[2*i+1]);
        if (!std::isfinite(f0))
            throw std::runtime_error("Non-finite skin F0 from material shader");
        result.specular[i] = std::clamp(f0, 0.f, 1.f);
    }
    return result;
}
} // namespace nobody::skin
