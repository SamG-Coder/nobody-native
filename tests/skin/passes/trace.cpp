// Record the native commands without a GPU to compare them with the original
// WebGPU command recorder. No rendering code or mock symbols enter production.
#include "inputs.hpp"
#include "skin/passes.hpp"

#include <algorithm>
#include <deque>
#include <iomanip>
#include <iostream>
#include <sstream>

namespace nobody::skin {
namespace {
std::string fnv(std::span<const std::byte> data) {
    uint32_t hash = 2166136261u;
    for (auto byte : data) hash = (hash ^ uint32_t(byte)) * 16777619u;
    std::ostringstream out;
    out << std::hex << std::setfill('0') << std::setw(8) << hash;
    return out.str();
}
}

struct GpuResource {
    std::string label;
    uint32_t width = 0, height = 0, layer = 0, mip = 0;
    size_t bytes = 0;
};
struct Gpu::Impl {
    std::deque<GpuResource> objects;

    Resource create(GpuResource r) { return &objects.emplace_back(std::move(r)); }
    static void append(const Bindings& b) {
        for (auto [index, r] : b) std::cout << ' ' << index << '=' << r->label;
        std::cout << '\n';
    }
};
Gpu::Gpu() : impl(std::make_unique<Impl>()) {}
Gpu::~Gpu() = default;
Resource Gpu::buffer(size_t n) {
    return impl->create({"b00000000", 0, 0, 0, 0, n});
}
Resource Gpu::initial(std::span<const std::byte> data, bool uniform) {
    return impl->create({(uniform ? "u" : "b") + fnv(data), 0, 0, 0, 0, data.size()});
}
Resource Gpu::texture(Format fmt, uint32_t w, uint32_t h, uint32_t, uint32_t) {
    constexpr const char* names[]{"r16", "rg16", "rgba16", "rgba8", "rg32", "rgba32"};
    return impl->create({names[int(fmt)], w, h});
}
Resource Gpu::view(Resource r, uint32_t mip, uint32_t layer) {
    return impl->create({r->label, std::max(1u, r->width >> mip), std::max(1u, r->height >> mip),
                         layer, mip});
}
Resource Gpu::sampler() { return impl->create({"s"}); }
void Gpu::writeBytes(Resource, size_t offset, std::span<const std::byte> data) {
    std::cout << "W " << offset << ' ' << data.size() << ' ' << fnv(data) << '\n';
}
void Gpu::uploadBytes(Resource r, std::span<const std::byte> data, uint32_t x, uint32_t y,
                      uint32_t layer, uint32_t w, uint32_t h, uint32_t count) {
    std::cout << "T " << r->label << ' ' << x << ' ' << y << ' ' << layer << ' '
              << (w ? w : r->width) << ' ' << (h ? h : r->height) << ' ' << count << ' ' << fnv(data) << '\n';
}
size_t Gpu::byteSize(Resource r) const { return r->bytes; }
void Gpu::readBytes(Resource, void* result, size_t n) {
    if (n != 64) throw std::runtime_error("Expected skin counter buffer");
    static_cast<uint32_t*>(result)[2] = 10000; // Same mock GPU pore count as in oracle.mjs.
}
void Gpu::compute(std::string_view entry, const Bindings& b, uint32_t x, uint32_t y, uint32_t z) {
    std::cout << "C " << entry << ' ' << x << ' ' << y << ' ' << z;
    impl->append(b);
}
void Gpu::draw(std::string_view vs, std::string_view fs, Resource r, const Bindings& b, Blend blend,
               int instances, bool, uint32_t x, uint32_t y, uint32_t w, uint32_t h, uint32_t) {
    constexpr const char* names[]{"none", "add", "min", "max", "pay", "kat", "carp"};
    std::cout << "R " << vs << ' ' << fs << ' ' << r->label << ' ' << r->layer << ' ' << r->mip << ' '
              << names[int(blend)] << ' ' << instances << ' ' << x << ' ' << y << ' '
              << (w ? w : r->width) << ' ' << (h ? h : r->height);
    impl->append(b);
}
void Gpu::finish() {}
} // namespace nobody::skin

int main(int argc, char** argv) try {
    using namespace nobody::skin;
    Gpu g;
    const auto in = tests::inputs(argc > 1 ? argv[1] : "build/skin-passes");
    const auto p = deriKart(g, in, 58);
    std::cout << "U " << p.Au->label.substr(1) << '\n';
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
