#pragma once
#include "tissue.hpp"
#include "contact.hpp"
#include "kas.hpp"
#include "basvuru.hpp"

#include <deque>

namespace nobody::tissue {
inline constexpr int CENE_ALAN[]{10,20,30};
inline constexpr int ALAN_N=2*int(KASLAR.size())+3, ALAN_B=7;
inline constexpr int padded(int n) { return (n+3)&~3; }
// Offsets in Float32 elements. Preserve the complete WebGPU control record
// so the CPU solver and expression surface can consume the very same data.
inline constexpr struct FrameOffsets {
    int cene=4, kapak=16, bakis=20, ivme=28, tut=32, bas=64, kas=80;
    int alan=kas+4*int(KASLAR.size()), yuk=alan+padded(ALAN_N);
    int hava=yuk+padded(ALAN_N), itme=hava+36, boy=itme+16;
} KARE{};
std::array<double,12> ceneMat(double der,double yana=0);
inline double alanPay(double e) {
    const double s=kasSertlik(e);
    return 2*e*s/(s+1);
}

class Denetim {
public:
    struct LidRequest { std::array<double,2> kapali; double kalkik; };
    Denetim(const YuzAg& ag,const Kafa& kafa);
    void set(const std::map<int,double>& actionUnits);
    double kisma() const;
    LidRequest kapakIstek() const;
    void prepareFields(const Kafa& kafa);
    void step(Basvuru& z,double h);
    const F32& adim(double h);
    void hazirla(Basvuru& z,const F32& frame) const;
    const YuzAg& ag;
    YuzVeri veri;
    F32 kare, alan;
    std::map<int,double> kasEk;
private:
    struct Code {
        std::array<double,2> x{},v{},a{};
    };
    using Muscles=std::array<double,KASLAR.size()>;
    std::deque<Muscles> gecik;
    std::map<int,Code> kod;
    std::array<double,ALAN_N> pay{};
};
}
