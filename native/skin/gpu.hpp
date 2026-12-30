#pragma once

#include <cstddef>
#include <cstdint>
#include <map>
#include <memory>
#include <span>
#include <stdexcept>
#include <string_view>
#include <vector>

namespace nobody::skin {

enum class Format { r16, rg16, rgba16, rgba8, rg32, rgba32 };
// Blend names match deriBasla in src/doku/deri.ts.
enum class Blend { none, add, min, max, pay, kat, carp };

struct GpuResource;
using Resource = const GpuResource*;
using Bindings = std::map<uint32_t, Resource>;

// One headless Vulkan command queue for the skin atlas. Handles remain valid
// for the lifetime of this object, including across finish() and read().
class Gpu {
public:
    Gpu();
    ~Gpu();
    Gpu(const Gpu&) = delete;
    Gpu& operator=(const Gpu&) = delete;

    std::string_view deviceName() const;
    Resource buffer(size_t bytes);
    Resource texture(Format format, uint32_t width, uint32_t height,
                     uint32_t layers = 1, uint32_t mips = 1);
    Resource texture3D(Format format, uint32_t width, uint32_t height, uint32_t depth);
    Resource view(Resource texture, uint32_t mip, uint32_t layer);
    Resource sampler();
    void copyLayer(Resource src, Resource dst, uint32_t dstLayer);
    template<class R> Resource storage(const R& data) {
        return initial(std::as_bytes(std::span(data)), false);
    }
    template<class R> Resource uniform(const R& data) {
        return initial(std::as_bytes(std::span(data)), true);
    }
    template<class R> void write(Resource buffer, size_t offset, const R& data) {
        writeBytes(buffer, offset, std::as_bytes(std::span(data)));
    }
    // Contiguous pixels, X fastest. Width and height of zero mean the full image.
    template<class R> void upload(Resource texture, const R& data,
             uint32_t x = 0, uint32_t y = 0, uint32_t layer = 0,
             uint32_t width = 0, uint32_t height = 0, uint32_t layers = 1) {
        uploadBytes(texture, std::as_bytes(std::span(data)), x, y, layer,
                    width, height, layers);
    }
    template<class T = uint8_t> std::vector<T> read(Resource src) {
        const size_t bytes = byteSize(src);
        if (bytes % sizeof(T)) throw std::invalid_argument("Skin readback type size mismatch");
        std::vector<T> out(bytes / sizeof(T));
        readBytes(src, out.data(), bytes);
        return out;
    }

    void compute(std::string_view entry, const Bindings& bindings,
                 uint32_t x, uint32_t y = 1, uint32_t z = 1);
    // Positive instances draw six vertices per quad. Otherwise full-screen triangle.
    void draw(std::string_view vertex, std::string_view fragment, Resource target,
              const Bindings& bindings, Blend blend = Blend::none,
              int instances = 0, bool clear = false, uint32_t x = 0,
              uint32_t y = 0, uint32_t width = 0, uint32_t height = 0,
              uint32_t firstInstance = 0);
    void finish();
private:
    struct Impl;
    std::unique_ptr<Impl> impl;
    Resource initial(std::span<const std::byte>, bool uniform);
    void writeBytes(Resource, size_t, std::span<const std::byte>);
    void uploadBytes(Resource, std::span<const std::byte>, uint32_t, uint32_t,
                     uint32_t, uint32_t, uint32_t, uint32_t);
    size_t byteSize(Resource) const;
    void readBytes(Resource, void*, size_t);
};

} // namespace nobody::skin
