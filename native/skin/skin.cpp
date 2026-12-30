#include "extract.hpp"
#include "hair/hair.hpp"
#include "ages/age.hpp"
#include "ages/window.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace nobody {
SkinMap makeSkin(const Kafa& head, double age) {
    if (!std::isfinite(age) || age < 8 || age > 90)
        throw std::invalid_argument("Skin age must be in the range 8 to 90");
    // The original workers always use the unposed 58-year-old mesh to
    // construct the UV-space fields, even when starting at another age.
    const auto base = age == 58 ? Kafa{} : kafaKur(58);
    const auto& rest = age == 58 ? head : base;
    if (rest.uv != head.uv)
        throw std::runtime_error("The skin and the head do not share the same UVs");
    skin::DeriData data;
    skin::fillAtlas(data, rest);
    if (age < 58) data.yuzey = skin::ages::yasYuzeyleri(rest);
    {
        auto roots = hair::kokler(rest);
        data.uv = std::move(roots.uv);
        data.cap = std::move(roots.cap);
    }
    const auto pigment = hair::kokHaritasi(rest, age);
    skin::Gpu gpu;
    std::clog << "Skin Vulkan device " << gpu.deviceName() << '\n';
    auto passes = skin::deriKart(gpu, data, age);
    if (age != 58) skin::applyAge(gpu, data, passes, age);
    std::clog << "Skin nodes " << passes.counters[0] << ", pores " << passes.counters[2]
              << ", wrinkle segments " << data.parca.size() << ", marks " << data.iz.size()
              << ", roots " << data.cap.size() << '\n';
    return skin::extract(gpu, passes, pigment, head.uv);
}
} // namespace nobody
