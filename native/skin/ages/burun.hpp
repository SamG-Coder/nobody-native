#pragma once

#include "skin/ages/shared.hpp"
#include <functional>

namespace nobody::skin::ages {
bool burunAtom(double x, double y, int renk, int iv, int ib, double koyu);
bool yanAtom(double x, double y, int ib);
std::vector<float> burunEk(int yas, std::vector<float> o);
std::vector<float> kabaRenk(const YasKanal& z, double pay, int yas, double (*kat)(int, double));
double olukPay(double x, double y);
std::function<std::array<double, 2>(double, double)> burunGenis(int yas);
double burunEnBoy(int yas, double x, double y);
} // namespace nobody::skin::ages
