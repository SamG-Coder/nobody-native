#pragma once

#include "common.hpp"
#include "bolge.hpp"
#include <optional>

namespace nobody::skin {
// Order of the numeric face region IDs in src/sozlesme/kafa.ts.
inline constexpr std::array<std::string_view,23> BOLGELER{
    "alin", "kasarasi", "sakak", "gozalti", "kazayagi", "burunsirti",
    "burunucu", "burunkanadi", "elmacik", "yanak", "oluk", "ustdudakderisi",
    "dudak", "cene", "cenealti", "boyun", "kulak", "kafaderisi", "kapak",
    "kapakici", "agizici", "burunici", "govde"
};

struct Vadi {
    std::vector<N2> n; // valley centreline in UV millimetres
    std::vector<double> k; // concave curvature, 1/mm
    std::string bolge;
};
std::vector<Vadi> vadiBul(const std::vector<float>& R,
                          const std::vector<uint8_t>& B, int N, double h);

// The head's skin in the 400 mm UV square, matching src/doku/basta.ts.
// Inputs u,v and uv() are normalised. World space and curves use mm.
struct BasYuz {
    static constexpr double mm = 400.0;
    std::vector<Vadi> vadi;
    N2 konum(double u, double v) const;
    N2 uv(double x, double y) const;
    Weights agirlik(double u, double v) const;
    V3 olcek(double u, double v) const;
    N2 yonu(double u, double v) const;
    double sakal(double u, double v) const;
    double dudak(double u, double v) const;
    double islak(double u, double v) const;
    double ic(double u, double v) const;
    double oncelik(double u, double v) const;
    V3 yer(double u, double v) const;
    N2 uv3(const V3& p) const;
    std::vector<N2> egri(std::string_view ad) const;
    std::optional<V3> nokta(std::string_view ad) const;

private:
    friend BasYuz yuzKur(const Kafa&);
    std::vector<float> V, U, R, S, on, onc;
    std::vector<uint8_t> B, bolge;
    std::map<std::string,std::vector<N2>,std::less<>> curves;
    std::map<std::string,V3,std::less<>> landmarks;
    std::vector<N2> cok, icler;
    double bx0{}, bx1{}, by0{}, by1{};
    double cek(double u, double v, int k) const;
    bool icte(size_t v) const;
    void setupLips();
    void setupGrid();
};
BasYuz yuzKur(const Kafa& K);
} // namespace nobody::skin
