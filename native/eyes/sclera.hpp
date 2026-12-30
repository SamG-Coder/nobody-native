#pragma once
#include "common.hpp"

namespace nobody::eyes {

// goz.wgsl and kisilik.ts use the same age curve in the iris and sclera.
double gzGur(double x, double y);
std::array<double,4> weights(double age);
std::array<double,20> yasSayi(double age);

class Sclera {
public:
    using Mips = std::vector<std::vector<uint8_t>>;
    Sclera(bool left, double age);

    // Eye-local millimetres, +Z at corneal apex. Albedo is unlit linear RGB.
    V3 albedo(V3 p, double footprintMm = 0) const;
    double coverage(V3 p) const;
    double arcus(V3 p) const;
    V3 normal(V3 p, V3 n) const;
    double roughness(V3 p) const;

    const Mips& sharp() const { return sharp_; }
    const Mips& soft() const { return soft_; }
private:
    double side_;
    std::array<double,4> w_;
    std::array<double,20> params_;
    Mips sharp_, soft_;
};
}
