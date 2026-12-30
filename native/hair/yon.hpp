#pragma once

#include "common.hpp"

#include <initializer_list>
#include <span>

// Measured controls and interpolation from src/kil/yon.ts. Positions in this
// module are millimetres in head coordinates, angles are degrees, diameters µm.
namespace nobody::hair {

inline constexpr int OK = 11;
using YonRows = std::vector<std::vector<double>>;
extern const YonRows TON, SAC, SAKAL, AYVA;

struct Duz {
    double sigma;
    std::vector<std::array<double,5>> rows;
    double range = 9;
};
extern const Duz DUZ[3], DUZ2;

void alan(const YonRows&, double x, double y, double z, std::vector<float>& c, int k = 0);
void asim(double x, double y, std::vector<float>& c, int k);
void girdap(double x, double y, double z, const V3& N, std::vector<float>& c, int k);
void duzelt(const Duz&, double x, double y, double z, const V3& N, std::vector<float>& c, int k);
double tonu(double x, double y, double z);
double solYan(double x, double y);
double yanlik(double x);
double yanSac(double x, double y);
double sacOnu(double x, double y, bool sakal = false);
double egri(std::span<const double> d, double x);
double enseMi(double y, double z);
double alinKose(double x, double y);
double favDip(double y, double z);
double yanakUst(double z);
double parca(double s, std::span<const double> d);
inline double parca(double s, std::initializer_list<double> d) {
    return parca(s, std::span<const double>(d.begin(), d.size()));
}
double biyikAc(double x);
double ceneAc(double x);
double dipYon(double x);
double serpPay(double X, double Y, double Z);
double DIPYAY(double x, double y, double z);
double kutuda(const std::array<double,4>& k, double en, double y, double z);
double olgun(double x, double y, double z);

// Pigments specify base and range for eumelanin and neutral absorption.
inline constexpr struct ScalpSettings {
    double akS = 0.7;
    std::array<double,2> akCe{0.11, 0.045}, tepe{0.34, 0.7}, tepeN{0.34, 1.4}, koyu{0.5, 0.6}, notr{0.5, 0.7};
    double ara = 0.4;
    std::array<double,2> araCe{0.165, 0.05}, araN{0.14, 0.2};
    double boyY = 1;
} SACAYAR{};
inline constexpr struct LeftSide {
    double ak = -0.2, sari = 0, koyu = -0.18, ara = -0.4, pay = 0;
} SOLYAN{};
inline constexpr struct HairColours {
    std::array<double,4> sakak{0.8, 0.7, 0.35, 0.5}, biyik{0.65, 0.95, 0, 0.06},
        tuy{0.3, 0.45, 0.1, 0.2}, sakal{0.75, 1.5, 0, 0.2},
        sakalInce{0.3, 0.5, 0.15, 0.3}, sakalAra{0.18, 0.2, 0.05, 0.15}, alin{0.8, 0.9, 0.2, 0.3};
    std::array<double,2> akSac{0.04, 0.08}, akSakal{0, 0.02};
} BOYA{};
inline constexpr std::array<double,4> KIRPIKBOYA{0.7, 0.55, 0.03, 0.08}, KULAKBOYA{0.3, 0.15, 0.1, 0.05};

inline constexpr struct BeardSettings {
    double cap = 0.74, boy = 1.02, sagAk = 0.8, ak = 1.05, ara = 0.46, kivrim = 170;
    struct WhiteStrand {
        double cap = 0.75, sap = 0.27, tavan = 1.05, obek = 0.2, boySap = 0.42;
        double don(double y) const { return parca(-y, {30, 4, 52, 4, 72, 6, 84, -4, 100, 8}); }
        double boyun = 1.12, yanak = 1.1;
        std::array<double,2> kalk{0.65, 0.9};
        double kenar = 0.82, dag = 0.38, boy = 1.95, kivrim = 0.35, tek = 0.5;
    } akTel{};
    double koyuBoy = 1.9;
    std::array<double,2> koyuSil{0.34, 0.74};
    std::array<double,3> sagBoy{0.6, 1.12, 0.8};
    std::array<double,2> altta{0.4, 0.75};
} SAKALAYAR{};
inline constexpr struct ChinSettings {
    double kose(double x, double Y) const;
    double yer(double x, double Y) const;
    double firca(double x, double Y) const;
    double ak = 0.6, seyrek = 0.18, cap = 1;
} CENETOPU{};
inline constexpr struct SideSettings {
    double sik = 1.55, cap = 0.75, boy = 0.8, yatik = 0.72;
    std::array<double,3> sol{0.8, 1.22, 0.92};
    double tutam = 0.45;
    std::array<double,2> on{-0.95, 0.3};
} YANSAC{};

// Piecewise linear profiles. Each pair is (height y, value).
inline constexpr struct NapeSettings {
    std::array<double,14> on{-92, -52, -60, -47, -40, -43, -20, -39, 0, -38, 14, -35, 28, -18};
    double gec = 13;
    std::array<double,18> yog{-94, 0, -84, 0.12, -72, 0.3, -58, 0.44, -44, 0.52, -28, 0.59, -14, 0.69, -2, 0.76, 16, 0.92};
    std::array<double,10> boy{-80, 3.2, -55, 4.8, -25, 6, 0, 5.6, 16, 4.6}, cap{-85, 30, -62, 39, -35, 43, -10, 45, 16, 49},
        acik{-88, 0.75, -70, 0.42, -52, 0.2, -34, 0.08, -12, 0}, aci{-80, 46, -55, 38, -30, 33, -5, 20, 16, 4};
    double dalga = 16;
    std::array<double,2> bas{10, 28};
} ENSE{};
inline constexpr struct NeckSettings {
    std::array<double,12> yog{-140, 0, -120, 0.8, -90, 1, -60, 1, -40, 0.4, -20, 0};
    double sik = 12;
    std::array<double,2> boy{1.6, 2.6}, cap{30, 17};
    double ak = 0.85;
} BOYUNTUY{};
inline constexpr struct SideburnSettings {
    std::array<std::array<double,5>,0> leke{};
    std::array<V3,2> lekeRenk{{{0.95, 0.62, 0.52}, {0.86, 0.6, 0.55}}};
    std::array<double,3> alt{8, 18, 15};
    std::array<double,2> ak{0.85, 0.18};
    double cap = 0.84;
    std::array<double,2> sakalAk{0.6, 0.8};
} FAVORI{};
inline constexpr struct CheekSettings {
    std::array<double,12> ust{36, 16, 42, 0, 48, -12, 54, -28, 66, -30, 90, -33};
    double en = 20, dalga = 18, dip = 0.12;
    struct Isolated {
        double alt = 6, sik = 13, son = 4;
        std::array<double,2> boy{1.3, 2};
        double cap = 46;
        std::array<double,2> ak{0.6, 0.06};
    } tek{};
} YANAKKIYI{};
inline constexpr struct EarSettings {
    std::array<V3,6> iz{{{74.5, 3, 1}, {75.5, 0, 2.2}, {75.5, -4, 3.2}, {74.8, -7, 3.6}, {73, -9.5, 2.8}, {71, -11, 1.2}}};
    double sag = 2.5;
    int sayi = 110;
    double kalan = 3;
    std::array<double,2> boy{2.4, 2.8};
    double cap = 34;
} KULAKKIL{};
inline constexpr struct BrowSettings {
    double yukseklik(double s) const { return parca(s, {0, 9, 0.12, 11.5, 0.3, 13.2, 0.45, 13.8, 0.65, 13.2, 1, 9.5}); }
    double asagi(double s) const { return parca(s, {0, 1.6, 0.14, 0.5, 0.3, -0.6, 0.6, -0.9, 0.85, -0.7, 1, 0, 1.25, 2}); }
} KAS{};
inline constexpr struct MoustacheSettings {
    std::array<double,12> ac{0, 0, 4, 10, 12, 30, 20, 34, 30, 30, 36, 22};
    std::array<double,2> kavis{560, 250};
    double boy = 1.6, cap = 0.9, sap = 24, tu = 1.05, tutam = 150, tutamS = 60;
    std::array<double,3> ak{1.3, 0.75, 0.8};
} BIYIK{};

struct SerpTur {
    double sik;
    std::array<double,2> d, boy;
    std::array<double,4> koyu;
    double ak;
};
struct Serp {
    double (*yer)(double X, double Y, double Z, double x);
    double (*aci)(double X);
    std::vector<SerpTur> tur;
    double sap, ortak, teta;
    std::array<double,2> kavis;
    double don, tutam, obek, akKose = 0, yatis = 1;
};
extern const std::vector<Serp> SERP, KENAR;
inline constexpr struct JawSettings {
    std::array<V3,4> iz{{{66, -38, 18}, {60, -60, 33}, {52, -79, 50}, {43, -90, 59}}};
    double en = 7.5, sag = 0.4;
} CENEKENAR{};
inline constexpr double ALTKIYI = 0.5;

inline constexpr struct SidePatches {
    struct Left {
        std::array<double,2> z{-36, 46};
        double pigment = 0.35, sari = 0, koyu = 0.2, cap = 0.95;
        std::array<double,4> gri{0.55, 0.1, 0.34, 0.03};
    } sol{};
    struct Corner {
        std::array<double,2> kutu{74, 109};
        double x = 30, en = 12;
        std::array<double,2> pay{0.95, 0.25};
    } kose{};
    struct Right {
        std::array<double,4> kutu{60, 94, 12, 44};
        double en = 9, pay = 0.55;
    } sag{};
} YANLAR{};
inline constexpr struct PaleCorner {
    std::array<double,2> y{78, 126};
    double on = 10.5, en = 7, arka = 16, sik = 145;
    std::array<double,2> boy{2.6, 3}, cap{46, 28};
    double ak = 0.82, sap = 15;
    std::array<double,2> gri{0.3, 0.05};
} KOSEAK{};
inline constexpr struct ForeheadStrays {
    double sik = 38, son = 6;
    std::array<double,2> boy{3.5, 5}, cap{24, 16};
    double kavis = 170;
} ONCU{};
inline constexpr struct TempleSettings {
    struct Patch {
        std::array<double,4> kutu;
        double en, sik;
        std::array<double,2> cap;
        double boy, ak;
    } ust{{65, 112, -10, 25}, 9, 60, {54, 32}, 1, 0.24}, on{{20, 82, 24, 50}, 11, 42, {48, 28}, 0.95, 0.3};
    struct Bottom {
        std::array<double,4> kutu{16, 76, 20, 58};
        double en = 9, pay = 0.8, cap = 1.2;
    } alt{};
} SAKAK{};
// The ear exclusions are in metres, matching the head mesh.
inline constexpr std::array<std::array<double,6>,2> KULAKDIP{{
    {1, 0.0785, 0.0305, 0.0345, -0.015, -0.006},
    {-1, 0.072, 0.0145, 0.0212, 0.0125, 0.0168}
}};
inline constexpr struct HairBoundary {
    std::array<double,2> alin{4, 16};
    std::array<double,3> tuy{0.85, 22, 14};
    double ince = 0.6, ak = 0.35;
} SINIR{};

} // namespace nobody::hair
