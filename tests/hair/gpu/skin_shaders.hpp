#pragma once
// Test-only shader provider for native/skin/gpu.cpp, isolated from the
// generated header used in the renderer.
#include <filesystem>
#include <fstream>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

namespace nobody::skin {
inline std::filesystem::path probeDir;
inline std::vector<uint32_t> words(const std::string& filename) {
    std::ifstream in(probeDir / filename,std::ios::binary|std::ios::ate);
    if (!in || in.tellg()<=0 || in.tellg()%4) throw std::runtime_error("Invalid "+filename);
    std::vector<uint32_t> data(size_t(in.tellg())/4);
    in.seekg(0);
    in.read(reinterpret_cast<char*>(data.data()),data.size()*4);
    if (!in) throw std::runtime_error("Incomplete "+filename);
    return data;
}
inline std::span<const uint32_t> shader(std::string_view name) {
    if (name=="donustur") { static const auto data=words("donustur.spv"); return data; }
    if (name=="ayvaUret") { static const auto data=words("ayvaUret.spv"); return data; }
    if (name=="kokYas") { static const auto data=words("kokYas.spv"); return data; }
    if (name=="tauYas") { static const auto data=words("tauYas.spv"); return data; }
    throw std::invalid_argument("Unknown hair probe");
}
}
