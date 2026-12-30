#pragma once
#include "common.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <memory>
#include <stdexcept>
#include <unordered_map>
#include <utility>

// Internal types keep the names and array precisions of src/kafes/*.ts.
namespace nobody::head {
using U8 = std::vector<uint8_t>;
using U16 = std::vector<uint16_t>;
using U32 = std::vector<uint32_t>;
using I32 = std::vector<int32_t>;
using F32 = std::vector<float>;
using F64 = std::vector<double>;
using V3 = nobody::V3;

inline double yum(double a, double b, double x) {
    double t = std::clamp((x-a)/(b-a), 0.0, 1.0);
    return t*t*(3-2*t);
}
// Scaled, compensated norm as in Math.hypot for finite coordinates.
inline double hypot3(double x, double y, double z) {
    const double m = std::max({std::abs(x), std::abs(y), std::abs(z)});
    if (m == 0) return 0;
    x /= m; y /= m; z /= m;
    const double sum = x*x + y*y;
    const double correction = sum - x*x - y*y;
    return std::sqrt(sum + (z*z - correction)) * m;
}

struct Ag4 {
    int n = 0;
    U32 q;
    std::unordered_map<uint64_t, double> sert;
};
struct Kafes : Ag4 {
    std::unordered_map<std::string, int> ad;
    std::vector<std::string> adlar, parca;
};
struct Stencil;
struct Bolum : Ag4 {
    int n0 = 0;
    U32 a, b;
    std::shared_ptr<const Stencil> stencil;
    int kenar(int a, int b) const;
    F64 tasi(const F64&, int d = 3) const;
    F32 tasi(const F32&, int d = 3) const;
};
Kafes kafesKur();
Bolum bolum(const Ag4&);
F64 normaller(int n, const U32& q, const F64& x);
F64 normaller(int n, const U32& q, const F32& x);
Ag4 kesikAg(const Kafes&);
F64 tabloKonum(const Kafes&);
F64 tabloUv();
U8 kosegen(int F);

double alan(double x, double y, double z);
void kipKur(int k);
struct Es { U32 v, f; };
struct ParcaAdlari { std::vector<std::string> adlar; U16 yuz; };
ParcaAdlari parcaAdlari(const Kafes&);
U16 parcalar(const Kafes&, const U32& q, int duzey, int n);
U8 yarikKur(const Kafes&);
U8 yarikBol(const U8& y, const Bolum& b);
F32 paylar(const Kafes&, const U16& P, const F64& x, const U8& yarik);
Es esKafes(const Kafes&);
Es esBol(const Es&, const Bolum&);
U8 susBul(const F32& kay, const U32& q, const U32& qi, int n, double esik);
F32 izdus(F64& x, const Ag4& c, const F32& w, const Es& es, const U8& sus);

std::pair<F32,F32> hedefKay(const Kafes&, const std::vector<Bolum>&,
    const std::vector<F64>&, const std::function<bool(int)>& acik);
using Agirlik = std::array<double,4>;
Agirlik agirlik(double yas);
std::array<V3,2> gozKay(const Agirlik&);
std::array<F32,3> yasFark(const Kafes&, const std::vector<Bolum>&, const F64&, const F64&);
F64 yasKat(const F64&, const std::array<F32,3>&, double yas);
int yasDuzle(int yas, F64& Y, const U32& q, const std::function<int(int)>& dis,
             const std::function<bool(int)>& gozDeri);

extern const std::map<std::string,V3> ORTA, YAN;
uint8_t bolgeBul(std::string_view, const V3& p);
std::array<double,9> maskeBul(std::string_view, const V3& p);
double kalinlikBul(std::string_view, const V3& p);
double ceneBul(std::string_view, const V3& p, double alt);
void landmarks(Kafa& out, const Kafes& k, const std::vector<Bolum>& d, const U32& kopya,
               const F64& S, const U16& son, const std::vector<std::string>& adlar, const U32& esS);

// Age-varying buffers in draw order, as in kafa.ts. Each age field in
// yasAlan() is expressed relative to 58, in metres, ordered 8, 24, 90.
F32 yasKonum(double yas);
std::array<V3,2> yasGozler(double yas);
F32 yasAlan();
} // namespace nobody::head
