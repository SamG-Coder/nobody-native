#pragma once

#include "skin/data.hpp"
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <type_traits>

namespace nobody::skin::tests {

template<class T>
std::vector<T> read(const std::filesystem::path& file) {
    static_assert(std::is_trivially_copyable_v<T>);
    std::ifstream in(file, std::ios::binary | std::ios::ate);
    if (!in) throw std::runtime_error("Missing skin test input " + file.string());
    const std::streamoff bytes = in.tellg();
    if (bytes < 0 || bytes % sizeof(T)) throw std::runtime_error("Bad length for " + file.string());
    std::vector<T> data(bytes / sizeof(T));
    in.seekg(0);
    if (bytes && !in.read(reinterpret_cast<char*>(data.data()), bytes))
        throw std::runtime_error("Short read for " + file.string());
    return data;
}

// Oracle inputs only. The production target uses native fillAtlas instead.
inline DeriData inputs(const std::filesystem::path& dir = "build/skin-passes") {
    DeriData d;
    const auto load = [&]<class T>(std::vector<T>& v, const char* name) { v = read<T>(dir / name); };
    load(d.P, "P.bin");
    load(d.B, "B.bin");
    load(d.Y, "Y.bin");
    load(d.bel, "bel.bin");
    load(d.tablo, "tablo.bin");
    d.ks = read<uint32_t>(dir / "ks.bin").at(0);
    load(d.parca, "parca.bin");
    load(d.iz, "iz.bin");
    load(d.oluk, "oluk.bin");
    load(d.leke, "leke.bin");
    load(d.ogr.izgara, "ogr.izgara.bin");
    load(d.ogr.kab, "ogr.kab.bin");
    load(d.ogr.renk, "ogr.renk.bin");
    load(d.cv.kab, "cv.kab.bin");
    load(d.cv.renk, "cv.renk.bin");
    load(d.cv.ince, "cv.ince.bin");
    load(d.sozluk, "sozluk.bin");
    load(d.kulakIzi, "kulakIzi.bin");
    load(d.kub, "kub.bin");
    load(d.ag, "ag.bin");
    load(d.yuzey, "yuzey.bin");
    d.cgBytes = read<uint32_t>(dir / "cgBytes.bin").at(0);
    load(d.uv, "uv.bin");
    load(d.cap, "cap.bin");
    return d;
}

} // namespace nobody::skin::tests
