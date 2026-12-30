#pragma once
#include "common.hpp"
#include <algorithm>
#include <cmath>
#include <memory>
#include <numbers>
#include <optional>
#include <span>

namespace nobody::hair {
constexpr int KELIME = 12, KULAK = 16, A = 8;
constexpr double KOK_ALTI = 0.3, SAKALCM2 = 2.75, RAD = std::numbers::pi / 180;
constexpr double ADAY[]{2,1.13,1.5,0,0,1}, ARALIK[]{0.55,0.3,0.5};
inline constexpr struct Types { int sac=0, sakal=1, kas=2, kirpikUst=3, kirpikAlt=4, kulak=5; } TUR;
struct Kisi { uint32_t tohum=581967; double yas=58, erkek=1; };
struct Kokler {
    int sayi{};
    std::vector<float> uv, agirlik;
    std::vector<uint8_t> tur, cap, ak;
    std::vector<uint32_t> ucgen;
};
struct Teller {
    Kokler kok;
    std::vector<uint32_t> tel, nokta, parca, yakin;
};
Teller kilKur(const Kafa&, Kisi kisi = {});
Teller kilYari(const Kafa&, Kisi kisi, bool scalp);
Teller birlestir(Teller a, const Teller& b);
Kokler kokler(const Kafa& kafa);
enum class DeriPay { tau,kok,hep };
struct DeriHarita { int boy; std::vector<uint8_t> tau,kok; };
DeriHarita deriHaritasi(const Kafa&, const Teller&, DeriPay pay=DeriPay::hep, int boy=1024);
std::vector<uint8_t> yasMaske(const Teller& T, const Teller& genc, const Kafa& kafa, int n=128);
std::array<double,12> deriPay(double age);
void deriYas(DeriHarita& map, std::span<const uint8_t> masks, double age);
std::vector<uint8_t> kokHaritasi(const Kafa& raw58,double age=58);
struct HairPatch { int x,y,en,boy; std::vector<uint8_t> veri; };
HairPatch onDeri(std::span<const uint8_t> kok, int n, double w);
uint32_t tutamKod(V3 p,V3 h,V3 n,double Lt,double D,double pay);
void makeTubes(Scene&, const Kafa&, const Teller&, double age, std::span<const uint32_t> ayva={},
               float frameHeightMm=350.f);

// Mirrors Float16Array sharing a Uint32Array buffer. Every store rounds to binary16.
uint16_t packHalf(double);
double unpackHalf(uint16_t);
struct HalfView {
    std::vector<uint32_t>& data;
    struct HalfRef {
        uint32_t& word;
        int shift;
        operator double() const { return unpackHalf(uint16_t(word >> shift)); }
        HalfRef& operator=(double x) {
            word = (word & ~(0xffffu << shift)) | (uint32_t(packHalf(x)) << shift);
            return *this;
        }
        HalfRef& operator=(const HalfRef& x) { return *this=double(x); }
        HalfRef& operator*=(double x) { return *this=double(*this)*x; }
        HalfRef& operator+=(double x) { return *this=double(*this)+x; }
        HalfRef& operator-=(double x) { return *this=double(*this)-x; }
    };
    HalfRef operator[](size_t i) { return {data[i/2], int(i%2)*16}; }
    double operator[](size_t i) const { return unpackHalf(uint16_t(data[i/2] >> ((i%2)*16))); }
};
struct BeardData {
    const std::vector<double>& P;
    const std::vector<uint32_t>& U;
    const std::vector<double>& nor;
    std::vector<uint32_t>& V;
    HalfView Vh;
    const std::vector<float>& kB;
    std::vector<uint8_t>& kS;
    uint32_t tohum;
};
struct Bicim { int yuva,m; std::array<uint32_t,KELIME> k; };
void boyun58(BeardData&, int);
void arka58(BeardData&, int);
void sekil58(BeardData&, int);
std::vector<uint32_t> yuvala(std::vector<uint32_t>&, const std::vector<int>&, const std::vector<Bicim>&, int tur, int once=0);
std::array<double,6> yakinPay(double yas);
std::vector<uint32_t> kuyruk(const std::vector<uint32_t>& tel, const std::vector<std::vector<uint32_t>>& satir, double yas);

struct Random {
    uint32_t t;
    double operator()() {
        t += 0x6d2b79f5u;
        uint32_t x = (t ^ (t >> 15)) * (1u | t);
        x = (x + (x ^ (x >> 7)) * (61u | x)) ^ x;
        return (x ^ (x >> 14)) / 4294967296.;
    }
};
inline Random rast(uint32_t t) { return {t}; }
double gurultu(double x,double y,double z,uint32_t t);
V3 tutamOrta(double x,double y,double z);
inline double kis(double x,double a,double b) { return std::min(b,std::max(a,x)); }
inline V3 operator+(V3 a,V3 b) { return {a[0]+b[0],a[1]+b[1],a[2]+b[2]}; }
inline V3 operator-(V3 a,V3 b) { return {a[0]-b[0],a[1]-b[1],a[2]-b[2]}; }
inline V3 operator*(double t,V3 a) { return {t*a[0],t*a[1],t*a[2]}; }
inline V3 kar(V3 a,V3 b,double t) { return a+t*(b-a); }
inline double ic(V3 a,V3 b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
inline double boyu(V3 a) { return std::sqrt(ic(a,a)); }
inline V3 birim(V3 a) { double l=boyu(a); return l?V3{a[0]/l,a[1]/l,a[2]/l}:a; }
inline V3 capraz(V3 a,V3 b) { return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]}; }
inline V3 teget(V3 h,V3 N) { return birim(h-ic(h,N)*N); }
uint32_t sn(double x,double y);
uint32_t un(double x,double y);
double dipAci(double x,double Nx,double Ny,double Nz,double yx,double yy,double yz);
std::vector<double> normaller(const Kafa&);
std::vector<float> sacMaske(const Kafa&,bool sakal=false);
std::vector<uint32_t> ayvaTablo(const Kafa&);
struct Grid {
    const std::vector<std::vector<double>>& o;
    std::vector<int> yer;
    std::vector<std::vector<float>> hucre;
    explicit Grid(const std::vector<std::vector<double>>& o);
    void operator()(double x,double y,double z,std::vector<float>& c,int k);
};
struct Hit { int i; double b1,b2; };
struct Root { V3 p, N; };
using Palette = std::array<double,4>;

// Independent scalp and face streams. Names track src/kil/kok.ts so every draw
// of the seed can be compared with the reference implementation.
struct Batch {
    const Kafa& kafa;
    Kisi kisi;
    bool SAC_;
    const std::vector<uint32_t>& U;
    std::vector<double> P, nor;
    int nU, nV, nT=0;
    Random Z0;
    double yedek=0,ton;
    bool varmi=false;
    Grid sacK,sakK;
    struct { std::vector<float> sac; } M;
    std::vector<float> sakalM,sacA,sakA,tonV,alanK;
    struct { std::vector<int> u,t; std::vector<float> b; } ad;
    std::vector<int> sira,bas,son;
    std::vector<float> kp;
    std::vector<uint32_t> V;
    HalfView Vh{V};
    std::vector<float> kB;
    std::vector<uint8_t> kS;
    double araPay=1,koyuluk=1,koyulukN=1,gri=0,onde=0,sy_=0;
    Batch(const Kafa&, Kisi, bool scalp);
    double R() { return Z0(); }
    double gauss();
    void zarKur(int n,double y);
    V3 kose(int i) const { return {P[3*i],P[3*i+1],P[3*i+2]}; }
    Root bol(int i,double b1,double b2) const;
    double karis(const std::vector<float>&,int i,double b1,double b2,int e) const;
    double mas(const std::vector<float>&,int i,double b1,double b2) const;
    std::vector<int> kutu(const std::vector<int>&, const std::vector<V3>&, V3 G) const;
    std::optional<Hit> enYakin(const std::vector<int>&, V3 p) const;
    bool sigar(double x,double y,double z,double r);
    void telS(int i,double b1,double b2,double Nx,double Ny,double Nz,double yx,double yy,double yz,
              double teta,double kaldir,double L,double d,double kn,double ks,int ak,int tur,int nokta,
              double nd,std::optional<Palette> koyu=std::nullopt);
    void tel(int i,double b1,double b2,V3 N,V3 y,double teta,double kaldir,double L,double d,double kn,
             double ks,int ak,int tur,int nokta,double nd,std::optional<Palette> koyu=std::nullopt) {
        telS(i,b1,b2,N[0],N[1],N[2],y[0],y[1],y[2],teta,kaldir,L,d,kn,ks,ak,tur,nokta,nd,koyu);
    }
    void fields();
    void seed();
    void grow();
    void moustache();
    void brow();
    void lashes();
    void extras();
    uint32_t sacTutam(int i,double b1,double b2,uint32_t yon,double teta,double L,int zr) const;
    Teller finish(int s0,int s1);
};
}
