#pragma once

#include <array>
#include <functional>
#include <span>
#include <vector>

namespace nobody::skin::ages {
using AdjustRanges = std::span<const std::array<double,2>>;
using AdjustBox = std::array<double,4>;
using AtomAdjust = std::function<std::vector<float>(std::vector<float>)>;

// 8 and 24 year keyframes, indexed by 0 and 1. Coordinates in UV millimetres.
bool cilYeri(double x, double y);
bool cilAtom(double x, double y, int iv, int ib, double koyu);
double yuvarla(double x, double y, int ib);
double alaca8(double x, double y);
inline constexpr double CIL_ALACA = 0.5;
std::vector<float> cilEk(int yas, std::vector<float> o);
double yakaPay(double x, double y);
double solPay(double x, double y);
double solAtom(double x, double y);
void solYaz(int yas, std::vector<float>& o, int n, int m, const AdjustBox& kutu, AdjustRanges ar);

double alinPay(double x, double y);
double gencAtom(double x, double y, double a, int renk, int ib, double koyu);
double gencTane(double x, double y);
double gencAlaca(double x, double y);
double cepPay(double x, double y);
void gencYay(int yas, std::vector<float>& o, int n, int m, const AdjustBox& kutu, AdjustRanges ar);
void cepIsik(int yas, std::vector<float>& o, int n, int m, const AdjustBox& kutu, AdjustRanges ar);
AtomAdjust cepDoku(std::vector<float>& izgara, int G);

// Local corrections to the 90-year measurements, plus age-8 forehead strokes.
bool doksanAtom(double x, double y, int renk);
double alinYatay(double x, double y, double a);
double morPay(double x, double y);
void sakakYay(std::vector<float>& o, int n, int m, const AdjustBox& kutu);
void dudakUstu(std::vector<float>& o, int n, int m, const AdjustBox& kutu, AdjustRanges ar);
std::vector<float> lekeEk(std::vector<float> o);
}
