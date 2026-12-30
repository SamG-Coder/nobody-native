// Vertex attributes from kafes/nitelik.ts. All distances here are in millimetres.
#include "head.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <map>
#include <string>
#include <string_view>
#include <utility>

namespace nobody::head {

// kafes/olcu.ts landmarks in the original coordinate system. YAN stores
// the same average as YON, with the right-side x component reflected.
static constexpr V3 yon(const V3& l, const V3& r) {
    return {(l[0] - r[0]) / 2, (l[1] + r[1]) / 2, (l[2] + r[2]) / 2};
}

const std::map<std::string, V3> ORTA{
    {"v", {0, 131, -10}},
    {"bregma", {0, 124, 24}},
    {"tr", {0, 97, 78}},
    {"met", {0, 75, 93.3}},
    {"supg", {0, 54, 99.8}},
    {"g", {0, 41, 102.5}},
    {"n", {0, 27, 98}},
    {"se", {0, 22, 97.2}},
    {"nasmid", {-2, 14, 104.5}},
    {"rhi", {-3, 5, 112.3}},
    {"supratip", {-1.5, -11, 121.3}},
    {"prn", {-0.5, -19.5, 126}},
    {"infratip", {-0.3, -26.5, 122.6}},
    {"c", {0, -30, 116.5}},
    {"sn", {0, -30.5, 106}},
    {"filtrum", {0, -39.5, 103.6}},
    {"ls", {0, -47.8, 104.6}},
    {"tuberkul", {0, -50.3, 104.8}},
    {"sto", {0, -53, 99.5}},
    {"li_tepe", {0.2, -57.8, 103.2}},
    {"li", {0.3, -61.5, 101.6}},
    {"sl", {0.5, -70, 94.2}},
    {"pg", {1, -82, 97}},
    {"gn", {1, -91.5, 93.8}},
    {"me", {1, -96.4, 87}},
    {"cenealti", {0.5, -101.5, 71}},
    {"C", {0, -109, 52}},
    {"hyoid_kemik", {0, -102, 41}},
    {"tiroid", {0, -130, 52}},
    {"krikoid", {0, -147, 43}},
    {"trakea", {0, -168, 33}},
    {"ss", {0, -189, 24}},
    {"tepe_arka", {0, 125, -45}},
    {"tac", {0, 108, -70}},
    {"lambda", {0, 68, -90}},
    {"op", {0, 35, -95.4}},
    {"inion", {0, 3, -88}},
    {"ense_cukuru", {0, -45, -69}},
    {"ense_C4", {0, -75, -68}},
    {"C7", {0, -107, -77}},
};
const std::map<std::string, V3> YAN{
    {"alin_yumrusu", yon({30, 72, 87.5}, {-30, 72, 87.5})},
    {"sac_sakak", yon({46, 86, 66}, {-46, 86, 66})},
    {"ft", yon({56, 52, 73}, {-56, 52, 73})},
    {"eu", yon({77.5, 62, -18}, {-78.5, 62, -18})},
    {"sakak_cukuru", yon({66, 24, 46}, {-66, 24, 46})},
    {"kas_kemeri", yon({21, 39.5, 101.3}, {-21, 38.5, 100.7})},
    {"kas_ic", yon({12, 34, 99}, {-12, 32.5, 99})},
    {"kas_orta", yon({30, 39, 97}, {-30, 37.5, 97})},
    {"kas_tepe", yon({42, 41, 89.5}, {-42, 39.5, 89.5})},
    {"kas_dis", yon({57, 33.8, 72.5}, {-57, 32.3, 72.5})},
    {"goz_cukuru_ust", yon({32, 33, 95}, {-32, 33, 95})},
    {"dis_kenar", yon({54.5, 17, 71.5}, {-54.5, 17, 71.5})},
    {"kure_merkez", yon({32.2, 17.8, 74.6}, {-32.2, 16.2, 74.6})},
    {"kornea_tepe", yon({32.2, 17.8, 87.2}, {-32.2, 16.2, 87.2})},
    {"or", yon({32, 0, 86.3}, {-32, 0, 86.3})},
    {"en", yon({17, 16, 79.5}, {-17, 14.4, 79.5})},
    {"ex", yon({45.6, 17.2, 73.8}, {-45.6, 15.8, 73.8})},
    {"ps", yon({31.5, 21.3, 88.3}, {-31.5, 19.5, 88.3})},
    {"ust_ic", yon({24.5, 19.8, 84.4}, {-24.5, 18.2, 84.4})},
    {"ust_dis", yon({39, 20.2, 84.9}, {-39, 18.4, 84.9})},
    {"pi", yon({33, 12.4, 86.3}, {-33, 10.8, 86.3})},
    {"alt_ic", yon({25, 13.4, 83.8}, {-25, 11.8, 83.8})},
    {"alt_dis", yon({40, 13.6, 83.4}, {-40, 12.2, 83.4})},
    {"kapak_oluk", yon({31.5, 26.8, 87.5}, {-31.5, 25.2, 87.5})},
    {"sarkik_kapak", yon({42, 22.2, 82.5}, {-42, 20.8, 82.5})},
    {"torba", yon({30, 4.2, 88.3}, {-30, 2.8, 88.3})},
    {"gozyasi_oluk", yon({18, 3.8, 85}, {-18, 2.2, 85})},
    {"torba_alt", yon({32, -3.2, 84.8}, {-32, -4.8, 84.8})},
    {"burun_koku", yon({8.5, 22, 89.5}, {-8.5, 22, 89.5})},
    {"burun_yan_dip", yon({15, 3, 90.5}, {-15, 3, 90.5})},
    {"sirt_kenar", yon({3.5, 4, 108.5}, {-9.5, 4, 108.2})},
    {"uc_nokta", yon({5.5, -17.5, 123.8}, {-6.5, -17.5, 123.8})},
    {"kanat_ust", yon({14.5, -12, 108}, {-14.5, -12, 108})},
    {"al", yon({19.7, -20.2, 101.5}, {-20.3, -20.8, 101.5})},
    {"ac", yon({19, -25, 93.5}, {-19, -25, 93.5})},
    {"sbal", yon({11.5, -31, 99.5}, {-11.5, -31, 99.5})},
    {"delik_ic", yon({4, -28.8, 109.5}, {-4, -28.8, 109.5})},
    {"delik_dis", yon({13, -26.3, 107.5}, {-13, -26.3, 107.5})},
    {"delik_on", yon({6.5, -25.3, 116.5}, {-6.5, -25.3, 116.5})},
    {"delik_arka", yon({9.5, -30.3, 102.5}, {-9.5, -30.3, 102.5})},
    {"zy", yon({71.8, -3, 34}, {-71.2, -3, 34})},
    {"elmacik", yon({46, -5.5, 80}, {-46, -6.5, 80.5})},
    {"nlo_ust", yon({22.5, -24, 92.5}, {-22.5, -24, 92.5})},
    {"nlo_orta", yon({28.5, -38, 90.3}, {-28.5, -38, 90.3})},
    {"nlo_alt", yon({33, -51, 86}, {-33, -51, 86})},
    {"yanak_tepe", yon({36, -28, 90.6}, {-36, -28, 91.4})},
    {"elmacik_alti", yon({55, -30, 67}, {-55, -30, 67})},
    {"yanak_alt", yon({47, -50, 77.3}, {-47, -50, 76.7})},
    {"masseter", yon({65, -45, 28}, {-64, -45, 28})},
    {"cph", yon({6, -46.4, 104}, {-6, -46.7, 104})},
    {"ust_dudak_orta", yon({16, -49.6, 100}, {-16, -49.6, 100})},
    {"ch", yon({27.2, -55.3, 88}, {-26.8, -54.3, 88})},
    {"alt_dudak_orta", yon({14, -60.6, 99}, {-14, -60.6, 99})},
    {"marionet", yon({31.5, -66, 81.5}, {-31.5, -66, 81.5})},
    {"cene_yumru", yon({15, -85, 93}, {-13, -85, 93})},
    {"cene_yan", yon({22, -74, 87}, {-22, -74, 87})},
    {"gerdan_onu", yon({27, -91, 72.5}, {-27, -91, 72.5})},
    {"gerdan", yon({37.5, -91.8, 58}, {-37.5, -90.7, 58})},
    {"cene_kenar", yon({46, -83, 42}, {-46, -83, 42})},
    {"go", yon({57.3, -66, 12}, {-55.7, -66, 12})},
    {"kulak_onu", yon({72.5, 0, 14}, {-72.5, 0, 14})},
    {"mastoid", yon({67, -27, -14}, {-67, -27, -14})},
    {"cene_alti_yan", yon({38, -101, 40}, {-38, -101, 40})},
    {"scm_orta", yon({57, -85, -6}, {-57, -85, -6})},
    {"scm_alt", yon({38, -150, 18}, {-38, -150, 18})},
    {"scm_ss", yon({14, -186, 22}, {-14, -186, 22})},
    {"boyun_yan", yon({59, -112, -12}, {-59, -112, -12})},
    {"trapez", yon({52, -112, -42}, {-52, -112, -42})},
    {"ense_yan", yon({62, 30, -62}, {-62, 30, -62})},
    {"yan_tepe", yon({74, 95, -15}, {-74, 95, -15})},
    {"k_delik", yon({70, -2, 0}, {-70, -5, 0})},
    {"k_t", yon({73.5, 3, 4.5}, {-73.5, 0, 4.5})},
    {"k_tragus", yon({76.5, -3.5, 6}, {-76.5, -6.5, 6})},
    {"k_pra", yon({73, 9.5, 5}, {-73, 6.5, 5})},
    {"k_obs", yon({74.5, 22.5, 1}, {-74.5, 19.5, 1})},
    {"k_obi", yon({70.3, -23.5, 8}, {-70.3, -26.5, 8})},
    {"k_sa", yon({92, 34.7, -15}, {-90, 31.7, -15})},
    {"k_pa", yon({96.5, 14.5, -25.5}, {-94.5, 11.5, -25.5})},
    {"k_sba", yon({80.5, -31.3, 2}, {-79.5, -34.3, 2})},
    {"k_kok", yon({75.5, 4.5, -4}, {-75.5, 1.5, -4})},
    {"k_on_kivrim", yon({83.7, 29.5, -3}, {-82.3, 26.5, -3})},
    {"k_arka_ust", yon({96, 28.5, -22.5}, {-94, 25.5, -22.5})},
    {"k_arka_alt", yon({91.8, -6.5, -19.5}, {-90.2, -9.5, -19.5})},
    {"k_antiheliks", yon({88.7, 9.5, -14.5}, {-87.3, 6.5, -14.5})},
    {"k_ah_catal", yon({86.7, 19.5, -11}, {-85.3, 16.5, -11})},
    {"k_ucgen_cukur", yon({82.5, 22.5, -8}, {-81.5, 19.5, -8})},
    {"k_skafa", yon({89.7, 14.5, -21.7}, {-88.1, 11.5, -21.7})},
    {"k_konka", yon({70.5, -1.5, -10}, {-70.5, -4.5, -10})},
    {"k_simba", yon({73, 10.5, -9}, {-73, 7.5, -9})},
    {"k_antitragus", yon({82.5, -11.5, -4}, {-81.5, -14.5, -4})},
    {"k_centik", yon({76.8, -13.5, 2}, {-76.2, -16.5, 2})},
    {"k_meme_orta", yon({81.5, -21.5, -1}, {-80.5, -24.5, -1})},
    {"k_meme_arka", yon({86.2, -20.5, -8}, {-84.8, -23.5, -8})},
};

namespace {
// Keep the order of K_ORTA and K_YAN for accumulation of the weights.
const std::pair<V3, double> KAL[]{
    {ORTA.at("v"), 6},
    {ORTA.at("met"), 5},
    {ORTA.at("supg"), 5},
    {ORTA.at("g"), 5.5},
    {ORTA.at("n"), 6.5},
    {ORTA.at("nasmid"), 4},
    {ORTA.at("rhi"), 3},
    {ORTA.at("sn"), 13},
    {ORTA.at("filtrum"), 11},
    {ORTA.at("ls"), 11.5},
    {ORTA.at("li"), 13},
    {ORTA.at("sl"), 11},
    {ORTA.at("pg"), 11.5},
    {ORTA.at("gn"), 8.5},
    {ORTA.at("me"), 7},
    {ORTA.at("op"), 6.5},
    {ORTA.at("inion"), 8},
    {ORTA.at("lambda"), 6},
    {ORTA.at("supratip"), 2.5},
    {ORTA.at("prn"), 4.5},
    {ORTA.at("infratip"), 4},
    {ORTA.at("cenealti"), 12},
    {ORTA.at("C"), 22},
    {ORTA.at("tiroid"), 7},
    {ORTA.at("krikoid"), 9},
    {ORTA.at("ense_cukuru"), 22},
    {ORTA.at("C7"), 14},
    {YAN.at("alin_yumrusu"), 5},
    {YAN.at("ft"), 5},
    {YAN.at("kas_orta"), 6},
    {YAN.at("kas_kemeri"), 6.5},
    {YAN.at("dis_kenar"), 5},
    {YAN.at("kas_dis"), 6},
    {YAN.at("or"), 7},
    {YAN.at("torba_alt"), 8},
    {YAN.at("burun_yan_dip"), 5},
    {YAN.at("ac"), 9.5},
    {YAN.at("elmacik"), 10},
    {YAN.at("zy"), 6},
    {YAN.at("sakak_cukuru"), 14},
    {YAN.at("eu"), 6},
    {YAN.at("yanak_tepe"), 20},
    {YAN.at("nlo_orta"), 14},
    {YAN.at("elmacik_alti"), 26},
    {YAN.at("yanak_alt"), 20},
    {YAN.at("masseter"), 18.5},
    {YAN.at("go"), 10},
    {YAN.at("cene_kenar"), 10.5},
    {YAN.at("cene_yumru"), 10},
    {YAN.at("cene_yan"), 12},
    {YAN.at("gerdan"), 14},
    {YAN.at("kulak_onu"), 9},
    {YAN.at("mastoid"), 9},
    {YAN.at("uc_nokta"), 4},
    {YAN.at("al"), 3.5},
    {YAN.at("kanat_ust"), 3},
    {YAN.at("scm_orta"), 25},
    {YAN.at("boyun_yan"), 28},
    {YAN.at("trapez"), 25},
    {YAN.at("scm_alt"), 25},
};

// The ordinal values are used directly by the GPU (sozlesme/kafa.ts).
enum Region : uint8_t {
    alin = 0,
    kasarasi = 1,
    sakak = 2,
    gozalti = 3,
    kazayagi = 4,
    burunsirti = 5,
    burunucu = 6,
    burunkanadi = 7,
    elmacik = 8,
    yanak = 9,
    oluk = 10,
    ustdudakderisi = 11,
    dudak = 12,
    cene = 13,
    cenealti = 14,
    boyun = 15,
    kulak = 16,
    kafaderisi = 17,
    kapak = 18,
    kapakici = 19,
    agizici = 20,
    burunici = 21,
    govde = 22,
};

constexpr V3 NLO[]{
    {19.2, -25, 93.6}, {22.8, -28, 92.2}, {26.3, -33, 91.2},
    {29.3, -40, 89.9}, {32.3, -47.5, 87.3}, {34.8, -55, 84.6},
};
constexpr V3 KAS[]{
    {10.5, 33, 99}, {21, 38, 101}, {31, 39.5, 97}, {42, 40.5, 89.5}, {57, 33, 72.5},
};
constexpr V3 SAC[]{
    {0, 97, 78}, {22, 100, 75}, {46, 86, 66}, {57, 62, 60},
    {66, 45, 40}, {70, 30, 22}, {73, 21, 6},
};

std::pair<std::string_view, std::string_view> ayir(std::string_view part) {
    const auto i = part.find('/');
    if (i == std::string_view::npos) return {part, {}};
    const auto rest = part.substr(i + 1);
    return {part.substr(0, i), rest.substr(0, rest.find('/'))};
}

bool innerMouth(std::string_view h) {
    return h.starts_with('b') || h.starts_with('i') || h.starts_with('g');
}

constexpr double sq(double x) { return x * x; }

double scaledHypot(double x, double y) {
    const double m = std::max(std::abs(x), std::abs(y));
    return m == 0 ? 0 : std::sqrt(sq(x / m) + sq(y / m)) * m;
}

// Closest point on a polyline after anisotropic scaling. Parameterize by
// segment number, since the control points are deliberately non-uniform.
template<size_t N>
std::pair<double, double> cizgi(const V3& p, const V3 (&c)[N], const V3& mek = {1, 1, 1}) {
    double en = 1e9, yer = 0;
    for (size_t i = 0; i + 1 < N; ++i) {
        double ab = 0, ap = 0;
        for (int a = 0; a < 3; ++a) {
            const double u = (c[i + 1][a] - c[i][a]) * mek[a];
            ab += u * u;
            ap += u * (p[a] - c[i][a]) * mek[a];
        }
        const double t = std::clamp(ap / (ab ? ab : 1), 0.0, 1.0);
        double d = 0;
        for (int a = 0; a < 3; ++a)
            d += sq((p[a] - c[i][a] - t * (c[i + 1][a] - c[i][a])) * mek[a]);
        if (d < en) {
            en = d;
            yer = (i + t) / (N - 1);
        }
    }
    return {std::sqrt(en), yer};
}

double sacBul(const V3& p) {
    const double x = std::abs(p[0]), y = p[1], z = p[2];
    if (z < 4) {
        return yum(-60, -46, y + 0.12 * std::max(0.0, x - 40))
            * (y < 30 ? yum(-19, -26, z - 0.12 * y) : 1);
    }
    double yy = SAC[0][1];
    for (size_t i = 0; i + 1 < std::size(SAC); ++i) {
        const V3& a = SAC[i];
        const V3& b = SAC[i + 1];
        if (x >= a[0] && x <= b[0])
            yy = a[1] + (b[1] - a[1]) * (x - a[0]) / (b[0] - a[0]);
    }
    if (x > 57) {
        double zz = 60;
        for (size_t i = 3; i + 1 < std::size(SAC); ++i) {
            const V3& a = SAC[i];
            const V3& b = SAC[i + 1];
            if (y <= a[1] && y >= b[1])
                zz = a[2] + (b[2] - a[2]) * (a[1] - y) / (a[1] - b[1]);
        }
        return y > 62 ? 1 : y < 21 ? 0 : yum(zz + 2, zz - 6, z);
    }
    return yum(yy - 3, yy + 5, y);
}

constexpr std::pair<double, double> YARIK[]{
    {0, -54.28}, {3.7, -53.8}, {7.6, -53.45}, {11.9, -53.84}, {15.5, -54.4},
    {18.1, -54.95}, {20.6, -55.43}, {23.6, -55.62}, {25.4, -55.7},
};
constexpr double ODAK = 25.9;

double yarikY(double x) {
    for (size_t i = 1; i < std::size(YARIK); ++i) {
        if (x < YARIK[i].first) {
            const auto [a, b] = YARIK[i - 1];
            const auto [c, d] = YARIK[i];
            return b + (d - b) * (x - a) / (c - a);
        }
    }
    return YARIK[std::size(YARIK) - 1].second;
}
} // namespace

uint8_t bolgeBul(std::string_view parca, const V3& p) {
    const auto [blok, h] = ayir(parca);
    const double x = std::abs(p[0]), y = p[1], z = p[2];
    const V3 side{x, y, z};
    if (blok == "goz") {
        if (h == "I2" || h == "I1" || h == "B") return kapakici;
        if (h == "F" || h == "P" || h == "C") return kapak;
        if (x > 49 && y > 6) return kazayagi;
        return y < 13 ? gozalti : h == "H" ? kapak : y > 33 ? alin : x < 12.5 ? burunsirti : kapak;
    }
    if (blok == "agiz") {
        if (innerMouth(h)) return agizici;
        if (h == "C" || h == "M") return dudak;
        if (y > -55) return cizgi(side, NLO).first < 3 ? oluk : ustdudakderisi;
        return cene;
    }
    if (blok == "delik") return h != "d1" ? burunici : x > 7 ? burunkanadi : burunucu;
    if (blok == "burun") return h == "ic" || (h == "N0" && x < 8)
        ? burunucu : x > 9 && y < -5 ? burunkanadi : burunsirti;
    if (blok == "kulak") return kulak;
    if (blok == "t") return kafaderisi;
    if (y < -175 || (y < -150 && x > 60)) return govde;
    const bool underChin = y < -96 + 0.55 * std::max(0.0, 87 - z) * (z > 20 ? 0.75 : 1);
    if (z < -8 && y > -62) return kafaderisi;
    if (z > 0 && y > -115 && y < -60 && underChin) return cenealti;
    if (y < -95 || (z < 5 && y < -62) || (underChin && y < -40)) return boyun;
    if (sacBul(p) > 0.5) return kafaderisi;
    if (y > 26) return x < 11 && y < 47 ? kasarasi : x > 56 ? sakak : alin;
    if (x < 15 && y > -10 && z > 88) return burunsirti;
    if (y > 6 && x > 52) return x < 63 ? kazayagi : sakak;
    if (cizgi(side, NLO).first < 3) return oluk;
    if (y < -62 && x < 34) return cene;
    return y > -22 ? elmacik : yanak;
}

std::array<double, 9> maskeBul(std::string_view parca, const V3& p) {
    const auto [blok, h] = ayir(parca);
    const double x = std::abs(p[0]), y = p[1], z = p[2];
    const bool deri = !(blok == "delik" || (blok == "agiz"
        && (innerMouth(h) || h.starts_with('C') || h.starts_with('M'))));
    const bool yuz = deri && blok != "kulak" && z > 0;
    constexpr std::pair<double, double> uzak{99, 0};
    const auto [dk, tk] = yuz && y > 24 ? cizgi({x, y, z}, KAS, {1, 1, 0.3}) : uzak;
    const double kas = yuz * yum(1.15, 0.6, dk / (5.5 - 2.5 * tk)) * (y > 24);
    const double dn = yuz && x > 20 ? cizgi({x, y, z}, NLO, {1, 1, 0.5}).first : uzak.first;
    const double icte = yum(1, -1, x - (19 + 0.55 * std::max(0.0, -30 - y)));
    const double biyik = yuz * icte * yum(-55, -53, y) * yum(-31, -34, y + 0.1 * x);
    const double alt = yum(-60, -64, y + 0.04 * x);
    const double chin = yuz * alt * yum(36, 28, x) * yum(-103, -96, y) * yum(58, 66, z);
    const double ust = -32 - 0.42 * (62 - x);
    const double cheek = yuz * yum(ust + 8, ust - 9, y)
        * yum(1.5, 5, dn + (y < -58 ? 9 : 0) + (x > 36 ? 9 : 0)) * (x > 20)
        * yum(-100, -88, y - 0.4 * std::max(0.0, 60 - z)) * (1 - chin) * (1 - biyik) * yum(0, 14, z);
    const double neck = deri * (blok == "g") * yum(-86, -98, y - 0.4 * std::max(0.0, 80 - z) + 6)
        * yum(-150, -125, y) * yum(-18, 20, z) * (1 - chin) * (1 - cheek);
    const double favori = yuz * yum(22, 17, z) * yum(5, 9, z) * yum(-38, -24, y)
        * yum(34, 26, y) * (x > 60);
    const double kulakkil = blok == "kulak" ? yum(9, 4, hypot3(x - 76, y + 6, z - 4)) : 0;
    return {blok == "kulak" ? 0 : deri * sacBul(p), p[0] > 0 ? kas : 0, p[0] < 0 ? kas : 0,
            biyik, chin, cheek, neck, favori, kulakkil};
}

double kalinlikBul(std::string_view parca, const V3& p) {
    const auto [blok, h] = ayir(parca);
    const double x = std::abs(p[0]);
    if (blok == "kulak") return p[1] < -19 ? 3 : 1.3;
    if (blok == "goz" && (h == "I2" || h == "I1" || h == "B"
        || h == "F" || h == "P" || h == "C")) return 1.6;
    if (blok == "delik") return 1.5;
    double w = 0, s = 0;
    for (const auto& [q, k] : KAL) {
        const double d = sq(x - q[0]) + sq(p[1] - q[1]) + sq(p[2] - q[2]);
        const double u = 1 / sq(d + 9);
        w += u;
        s += u * k;
    }
    return s / w;
}

double ceneBul(std::string_view parca, const V3& p, double alt) {
    const auto [blok, h] = ayir(parca);
    const double x = std::abs(p[0]), y = p[1], z = p[2], side = yum(32, 58, x);
    if (blok == "kulak" || blok == "goz" || blok == "burun" || blok == "delik") return 0;
    if (blok == "agiz" && (h == "ic" || h == "b2" || h == "b1" || h == "g4"
        || h == "g3" || h == "g2" || h == "g1")) return yum(0.05, 0.95, alt);

    // The ellipse has its foci at the corners of the mouth. The lip rings
    // carry an explicit top/bottom label so their weights can be discontinuous.
    const double Y = y - yarikY(x);
    const double d1 = scaledHypot(x - ODAK, Y), d2 = scaledHypot(x + ODAK, Y);
    const double c = std::min(1.0, (d2 - d1) / (2 * ODAK)), s = std::sqrt(1 - c * c);
    const bool ust = blok == "agiz" && (h == "i3" || h == "i2" || h == "i1" || h == "C")
        ? alt < 0.5 : Y > 0;
    const double on = 0.5 + (ust ? -0.5 : 0.5) * yum(0, 0.75, s);
    const double kenar = yum(-34 - 0.1 * std::max(0.0, 60 - z), -74 + 0.45 * std::max(0.0, 50 - z), y);
    return (on * (1 - side) + kenar * side) * yum(-142, -100, y) * yum(-22, 22, z);
}

} // namespace nobody::head
