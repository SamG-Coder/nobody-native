// Runs the original worker's buffers through the native Vulkan passes in
// isolation. The reference data never enters the production generator.
#include "passes/inputs.hpp"
#include "skin/extract.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>

namespace fs = std::filesystem;
using namespace nobody::skin;
nobody::SkinMap fromOracle(const fs::path& dir) {
    auto data = tests::inputs(dir);
    Gpu gpu;
    std::clog << "Validation device " << gpu.deviceName() << '\n';
    auto p = deriKart(gpu, data, 58);
    std::clog << "Deri counters";
    for (auto count : p.counters) std::clog << " " << count;
    std::clog << '\n';
    if (!p.counters[0] || !p.counters[2]) throw std::runtime_error("Empty pore field");
    return extract(gpu, p, tests::read<uint8_t>(dir/"kok.bin"), tests::read<float>(dir/"headUV.bin"));
}
int main(int argc, char** argv) try {
    if (argc < 2) throw std::invalid_argument("Expected a reference directory from passes/oracle.mjs or --native");
    auto map = std::string_view(argv[1]) == "--native"
        ? nobody::makeSkin(nobody::kafaKur(58), 58) : fromOracle(argv[1]);
    const auto [lo,hi] = std::minmax_element(map.specular.begin(), map.specular.end());
    if (map.specular.empty() || *hi <= *lo) throw std::runtime_error("Constant skin reflectance");
    std::clog << map.width << "x" << map.height << " F0 " << *lo << " to " << *hi << '\n';
    if (argc > 2) {
        const fs::path out = argv[2];
        fs::create_directories(out);
        auto write = [&](const char* name, const auto& a) {
            std::ofstream f(out/name, std::ios::binary);
            f.exceptions(std::ios::badbit | std::ios::failbit);
            f.write(reinterpret_cast<const char*>(a.data()), a.size() * sizeof(a[0]));
        };
        write("albedo.rgba", map.albedo);
        write("normal.rgba", map.normal);
        write("f0.bin", map.specular);
    }
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
