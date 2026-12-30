// Standalone test implementation of the shader lookup used by skin/gpu.cpp.
#pragma once
#include <cstdint>
#include <fstream>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace nobody::skin {
template <class T> std::vector<T> load(const std::string& file) {
    std::ifstream f(file, std::ios::binary | std::ios::ate);
    const auto size = static_cast<std::streamoff>(f.tellg());
    if (size <= 0 || size % sizeof(T))
        throw std::runtime_error("Missing or invalid " + file);
    std::vector<T> result(static_cast<size_t>(size) / sizeof(T));
    f.seekg(0);
    if (!f.read(reinterpret_cast<char*>(result.data()), size))
        throw std::runtime_error("Truncated " + file);
    return result;
}

inline std::span<const uint32_t> shader(std::string_view entry) {
    if (entry == "oracle") {
        static const auto data = load<uint32_t>("oracle.spv");
        return data;
    }
    if (entry == "lips") {
        static const auto data = load<uint32_t>("lips.spv");
        return data;
    }
    throw std::invalid_argument("Unknown oracle entry");
}
} // namespace nobody::skin
