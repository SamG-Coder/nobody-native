#pragma once

#include <array>
#include <cstdint>
#include <map>
#include <string>
#include <string_view>
#include <vector>

namespace nobody::skin::ages {

// Encoded measurements in src/doku/yasogrenci.ts and yasharita.ts.
struct YasKanal { int g; double a,b; std::string_view t; };
struct AtomPack { int n; std::string_view kar,yl,xl,t,s,p,q; };
struct Kayit {
    std::map<std::string,YasKanal> grid;
    std::array<double,16> en;
    AtomPack kab,renk;
    std::array<double,2> kabO,renkO;
};
struct YasTablo {
    std::array<YasKanal,3> taban,orta;
    double renk;
    std::string_view leke,damar;
};
struct KabTablo { int n; double adim; std::string_view kap,kod; };
struct BurunVeri { double scale; std::string_view mel,kan; };
struct SolKanal { double lo,hi; std::string_view t; };

// Age-specific tables index 8, 24 and 90 as 0, 1 and 2, respectively.
extern const std::array<Kayit,3> YAS_OGRENCI;
extern const std::array<YasTablo,3> YAS_BOYA;
extern const std::array<std::array<YasKanal,4>,3> YAS_PARLAK;
extern const KabTablo KAB90;
extern const std::array<BurunVeri,2> BURUN;
extern const std::array<std::string_view,2> ENBOY;
extern const std::array<SolKanal,3> TABLO,TABLO24;
extern const std::array<YasKanal,4> SAPMA_TABLO;

inline constexpr int IZGARA=96;
inline constexpr std::array<double,4> YAS_KUTU{0,.2,1,.7}, YAS_ORTA{.2,.27,.6,.6}, YAS_BENEK{.12,.22,.76,.76};
inline constexpr std::array<std::array<double,2>,3> YAS_AR{{{-6.5,-1.4},{-5.5,-1},{0,1}}};
inline constexpr std::array<std::array<double,2>,4> YAS_LR{{{-3,1.8},{-3,1.8},{-.6,.6},{0,1}}};
inline constexpr std::array<std::array<double,3>,5> KIMLIK_BEN{{
    {248,219.4,1},{220.5,315.3,.75},{200,247.1,.7},{162.5,221,.95},{207.1,80.3,.8}}};
inline constexpr double GENIS_MEL=.25;
inline constexpr auto KOD64=[] {
    std::array<int,128> result{};
    constexpr std::string_view letters="ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    for(int i=0;i<64;++i) result[letters[i]]=i;
    return result;
}();
double genisKat(int y,double v);
std::array<double,4> yasAgirlik(double age);
std::vector<float> katsayi(const YasKanal& t);
std::vector<float> ornekle(const std::vector<float>& v,int g,int X,int Y,
                           std::array<double,4> bounds={0,0,1,1});

} // namespace nobody::skin::ages
