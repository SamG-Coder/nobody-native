#pragma once

#include "common.hpp"

#include <functional>
#include <utility>

namespace nobody::skin {

using N2 = std::array<double, 2>;
using Weights = std::array<double, 19>;
using Parlak = std::array<double, 4>;

// The order is shared by the UV raster, wrinkle samples and packed material planes.
inline constexpr std::array<std::string_view, 19> ADLAR{
    "alin", "kasarasi", "sakak", "gozalti", "kazayagi",
    "burunsirti", "burunucu", "burunkanadi", "elmacik", "yanak",
    "oluk", "ustdudak", "dudak", "cene", "cenealti",
    "boyun", "kulak", "kapak", "kafa"
};
constexpr int idx(std::string_view ad) {
    for (int i = 0; i < int(ADLAR.size()); ++i)
        if (ADLAR[i] == ad) return i;
    return -1;
}
struct Bolge {
    double n, nG, d, Dg, uz, L, D, a, yag, mel, kan, ok, sakal;
};
extern const std::array<Bolge, 19> BOLGE;

using RegionValue = std::pair<std::string_view, double>;
inline constexpr std::array<RegionValue, 7> AG_TABAN{{
    {"kazayagi", .011}, {"elmacik", .014}, {"sakak", .014}, {"yanak", .013},
    {"alin", .013}, {"cene", .008}, {"oluk", .008}
}};
inline constexpr std::array<RegionValue, 14> KIZARIK{{
    {"burunucu", 1.1}, {"burunkanadi", 1.2}, {"burunsirti", .9}, {"elmacik", 1.15},
    {"yanak", 1.25}, {"alin", .8}, {"kasarasi", .5}, {"cene", .45}, {"oluk", .5},
    {"kazayagi", .45}, {"sakak", .75}, {"ustdudak", .3}, {"boyun", .35}, {"kulak", .4}
}};
struct Kisi {
    std::string_view ad;
    uint32_t tohum;
    double yas;
    int erkek;
    double melanin, kan, oksijen;
};
inline constexpr Kisi ADAM{"adam", 581967u, 58, 1, .020, .023, .75};
struct Nokta {
    double x, y, r, kenar, mel, kan, h;
};
struct Ten {
    double cil = 0, cilKoyu = 1.4, alaca = 1.1, kuru = .45;
    V3 dudak{1.25, 1.55, .88};
    double gozenek = .8, kubbe = .06, kubRenk = .02, kubYag = 3, ortak = .8;
    double hucreSuz = .3, hucreSakal = .35, benek = .1, capraz = .7, yagInce = .65, leke2 = .6;
    V3 kapak{1.1, 1.4, .65};
    Weights mel, kan, yag;
    std::array<Parlak, 19> parlak;
    std::string_view renk, renk2, oksijen, sozluk, yonler;
    double hucre = 1, sozlukGuc = 2, ogrenci = 1, kulak = 1;
    std::vector<Nokta> nokta;
    double leke = 1, iz = 0;
    bool yara = true;
    double sakakDamari = .15;
};
struct YasCarpan {
    double gozenek, uzama, L, D, ikincil, a, D0, D1, ince, leke, damar, mel, kan, ok, yag, ak;
};
using RenkHarita = std::function<N2(double, double)>;

const Ten& ten(const Kisi& k = ADAM);
YasCarpan yasCarpan(double yas);
inline YasCarpan yasCarpan(const Kisi& k) { return yasCarpan(k.yas); }
N2 yon(double x, double y);
double dudakMi(double x, double y);
Weights agirlik(double x, double y, bool dudakla = true);
N2 belirisYasi(const Weights& w);
double kuruYeri(double x, double y, double z, double ayna);
V3 filmYeri(double x, double y, double z, double ayna, double film, double moz);
RenkHarita renkHarita(std::string_view text, bool yonler = false);
std::array<double, 25> sayi(int i, const Ten& tn = ten());

} // namespace nobody::skin
