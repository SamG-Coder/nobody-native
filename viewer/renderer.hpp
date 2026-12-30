#pragma once

#include "common.hpp"
#include <memory>
#include <span>

namespace nobody::viewer {
struct Camera {
    float yaw = 16, pitch = 3; // degrees
    std::array<float,3> target{-0.004f,-0.018f,0.03f};
    float height = 0.385f; // visible height in metres on target plane
    float distance = 1.5f;
    float focus = 1.445f; // along forward, metres
    float aperture = 0.0085f; // lens radius, metres
    float exposure = 1.85f; // linear multiplier
    float floorY = -100.0f; // only the full-body extension uses a studio floor
    bool operator==(const Camera&) const = default;
};
class Renderer {
    struct State;
    std::unique_ptr<State> state;
public:
    Renderer(Scene&&, SkinMap&&);
    ~Renderer();
    // Consecutive samples start at zero. RGBA8 top-down, valid until next render.
    // A zero start index resets accumulation and may also resize the output.
    std::span<const uint8_t> render(const Camera&, uint32_t width, uint32_t height,
                                    uint32_t firstSample, uint32_t count);
};
} // namespace nobody::viewer
