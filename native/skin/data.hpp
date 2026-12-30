#pragma once
#include "common.hpp"

namespace nobody::skin {
struct DeriData {
    // Full-size deriVeri output and the auxiliary datasets used by deriKart.
    std::vector<uint16_t> P,B; // IEEE half
    std::vector<uint8_t> Y;
    std::vector<float> bel;
    std::vector<uint32_t> tablo;
    uint32_t ks=0;
    std::vector<std::array<double,12>> parca,iz,oluk;
    std::vector<double> leke; // LEKE_ADAM
    struct { std::vector<float> izgara,kab,renk; } ogr;
    struct { std::vector<float> kab,renk,ince; } cv;
    std::vector<float> sozluk;
    std::vector<uint8_t> kulakIzi;
    std::vector<uint32_t> kub,ag,yuzey;
    uint32_t cgBytes=0;
    std::vector<float> uv;
    std::vector<uint8_t> cap;
};
// atlas constructs BasYuz, calls fillExtra, populates its own buffers.
void fillAtlas(DeriData& out, const Kafa& head);
}
