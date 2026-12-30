#include "skin/gpu.hpp"
#include "skin/half.hpp"

#include <array>
#include <cmath>
#include <iostream>
#include <string>

namespace {
using namespace nobody::skin;
using Words = std::array<uint32_t,4>;
using Colour = std::array<float,4>;

template<class T>
void check(std::string_view name, const std::vector<T>& actual,
           const std::vector<T>& expected, int tolerance = 0) {
    if (actual.size() != expected.size())
        throw std::runtime_error(std::string(name) + " readback size mismatch");
    for (size_t i = 0; i < actual.size(); ++i) {
        if (std::abs(int64_t(actual[i]) - int64_t(expected[i])) > tolerance)
            throw std::runtime_error(std::string(name) + "[" + std::to_string(i) +
                "] got " + std::to_string(actual[i]) + ", expected " + std::to_string(expected[i]));
    }
}

void dispatch(Gpu& gpu) {
    const auto volume = gpu.texture3D(Format::rgba8, 2, 2, 2);
    constexpr uint32_t low = 0xff004080u, high = 0xff808000u, middle = 0xff406040u;
    gpu.upload(volume, std::array<uint32_t,8>{low, low, low, low, high, high, high, high},
               0, 0, 0, 2, 2, 2);
    const auto settings = gpu.uniform(Words{1, 1, 0, 0});
    const auto out = gpu.buffer(7 * sizeof(uint32_t));
    const Bindings bindings{{0, settings}, {1, volume}, {2, gpu.sampler()}, {6, out}};
    gpu.compute("probe", bindings, 3);
    // Both dispatches are recorded before readback. The first must see the
    // original values even though its uniform buffer is reused by the second.
    constexpr uint32_t mask = 0x12345678u;
    gpu.write(settings, 0, Words{4, 2, mask, 0});
    gpu.compute("probe", bindings, 2);
    check("3D sample", gpu.read<uint32_t>(out),
          {0, low, middle, high, middle ^ mask, high ^ mask, 0});
    const auto storage = gpu.storage(Words{3, 4, 5, 6});
    gpu.write(storage, 8, std::array<uint32_t,1>{77});
    gpu.finish();
    check("offset write", gpu.read<uint32_t>(storage), {3, 4, 77, 6});

    // Cross two descriptor-pool resets without any explicit intermediate wait.
    // The large initial upload exercises the staging buffer transfer path.
    std::vector<uint32_t> expected(19000, 0xdeadbeefu);
    const auto large = gpu.storage(expected);
    const Bindings many{{0, settings}, {1, volume}, {2, gpu.sampler()}, {6, large}};
    for (uint32_t n = 0; n < 257; ++n) {
        gpu.write(settings, 0, Words{17000+n, 1, n, 0});
        gpu.compute("probe", many, 1);
        expected[17000+n] = low ^ n;
    }
    check("dispatch batches", gpu.read<uint32_t>(large), expected);
}

void mipAndScissor(Gpu& gpu) {
    const auto atlas = gpu.texture(Format::rgba8, 4, 4, 2, 3);
    constexpr uint32_t base = 0xff525150u, patch = 0xff636261u, green = 0xff00ff00u;
    gpu.upload(atlas, std::vector<uint32_t>(16, base), 0, 0, 1);
    gpu.upload(atlas, std::array<uint32_t,4>{patch, patch, patch, patch}, 2, 0, 1, 2, 2);
    const auto level0 = gpu.view(atlas, 0, 1);
    const auto level1 = gpu.view(atlas, 1, 1);
    const auto level2 = gpu.view(atlas, 2, 1);
    gpu.draw("cover", "paint", level0, {{0, gpu.uniform(Colour{0,1,0,1})}},
             Blend::none, 0, false, 0, 2, 2, 2);
    gpu.draw("cover", "fetch", level1, {{12, level0}});
    gpu.draw("cover", "fetch", level2, {{12, level1}});
    check("mip1", gpu.read<uint32_t>(level1), {base, patch, green, base});
    check("mip2", gpu.read<uint32_t>(level2), {base});
    check("untouched layer", gpu.read<uint32_t>(gpu.view(atlas, 0, 0)),
          std::vector<uint32_t>(16));
    const auto copy = gpu.texture(Format::rgba8, 2, 2, 2);
    gpu.copyLayer(level1, copy, 1);
    check("copy mip to array layer", gpu.read<uint32_t>(copy), {0,0,0,0,base,patch,green,base});
}

void blending(Gpu& gpu) {
    const auto a = gpu.uniform(Colour{.125f,.5f,.375f,.25f});
    const auto b = gpu.uniform(Colour{.75f,.25f,.5f,.75f});
    const auto pixel = gpu.texture(Format::rgba16, 1, 1);
    auto test = [&](std::string_view name, Blend mode, Colour expected, int instances = 0) {
        gpu.draw("cover", "paint", pixel, {{0, a}}, Blend::none, 0, true);
        gpu.draw("cover", "paint", pixel, {{0, b}}, mode, instances);
        std::vector<uint16_t> bits;
        for (float value : expected) bits.push_back(half(value));
        check(name, gpu.read<uint16_t>(pixel), bits);
    };
    test("replace", Blend::none, {.75f,.25f,.5f,.75f});
    test("add", Blend::add, {.875f,.75f,.875f,1});
    test("min", Blend::min, {.125f,.25f,.375f,1});
    test("max", Blend::max, {.75f,.5f,.5f,1});
    test("kat", Blend::kat, {.1875f,.25f,.375f,.25f});
    test("carp", Blend::carp, {.1875f,.25f,.375f,.375f});
    test("instanced add", Blend::add, {1.625f,1,1.375f,1.75f}, 2);

    const auto height = gpu.texture(Format::r16, 1, 1);
    gpu.draw("cover", "paint", height, {{0,a}});
    gpu.draw("cover", "paint", height, {{0,b}}, Blend::pay);
    check("pay height", gpu.read<uint16_t>(height), {half(.59375f)});
    const auto paint = gpu.texture(Format::rgba8, 1, 1);
    gpu.draw("cover", "paint", paint, {{0,a}});
    gpu.draw("cover", "paint", paint, {{0,b}}, Blend::pay);
    // RG use source alpha, B is preserved and A approaches constant 0.5.
    check("pay colour", gpu.read<uint8_t>(paint), {151, 80, 96, 112}, 1);
}
} // namespace

int main() try {
    nobody::skin::Gpu gpu;
    std::cout << "Vulkan skin GPU tests on " << gpu.deviceName() << std::endl;
    dispatch(gpu);
    mipAndScissor(gpu);
    blending(gpu);
    std::cout << "Compute, 3D lookup, mips, uploads, scissoring and blending passed.\n";
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
