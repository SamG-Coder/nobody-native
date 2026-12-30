#pragma once

#include "renderer.hpp"
#include <filesystem>

namespace nobody::viewer {
enum class View { Portrait, Front, Profile, Body };

struct Framing {
    std::array<float,3> centre{};
    float height{}, diameter{};
    explicit Framing(const Scene&);
    Camera camera(View, float aspect) const;
};

void writePng(const std::filesystem::path&, uint32_t width, uint32_t height,
              std::span<const uint8_t> rgba);
void showWindow(Renderer&, const Framing&, Camera, uint32_t width, uint32_t height,
                uint32_t samples);
} // namespace nobody::viewer
