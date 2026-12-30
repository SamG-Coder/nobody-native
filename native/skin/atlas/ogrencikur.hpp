#pragma once

#include "common.hpp"
#include <functional>
#include <optional>

namespace nobody::skin {
inline constexpr int IZGARA = 96;

// The original source stores cubic B-spline coefficients on grids of
// different widths. Keep them separate from the 4-layer texture that the
// renderer consumes, as the atlas edits that texture after construction.
struct Ogrenci {
    std::vector<float> kab, renk, izgara;
    double oku(std::string_view ad, double u, double v) const;

private:
    struct Channel {
        int size;
        std::vector<float> samples;
    };
    std::map<std::string_view, Channel> channels;
    friend Ogrenci ogrenciAc();
};

Ogrenci ogrenciAc();
std::function<V3(const V3&)> kulakAc();
std::function<std::optional<V3>(double, double)> ortaAc();
std::function<std::array<double,4>(double, double)> yanAc();
std::function<std::array<double,2>(const V3&)> boyunAc();
} // namespace nobody::skin
