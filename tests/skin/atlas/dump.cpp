#include "skin/data.hpp"

#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>

namespace fs = std::filesystem;

int main(int argc, char** argv) try {
    if (argc != 2) throw std::runtime_error("usage: skin_atlas_dump OUTPUT_DIRECTORY");
    const fs::path root(argv[1]);
    fs::create_directories(root);
    auto write = [&](const char* name, const auto& values) {
        std::ofstream stream;
        stream.exceptions(std::ios::failbit | std::ios::badbit);
        stream.open(root / (std::string(name) + ".bin"), std::ios::binary);
        if (!values.empty())
            stream.write(reinterpret_cast<const char*>(values.data()),
                         std::streamsize(values.size() * sizeof(values[0])));
    };
    const auto head = nobody::kafaKur(58);
    nobody::skin::DeriData data;
    nobody::skin::fillAtlas(data, head);
    write("P", data.P);
    write("B", data.B);
    write("Y", data.Y);
    write("bel", data.bel);
    write("tablo", data.tablo);
    write("ks", std::array{data.ks});
    write("parca", data.parca);
    write("oluk", data.oluk);
    write("iz", data.iz);
    write("leke", data.leke);
    write("ogr.izgara", data.ogr.izgara);
    write("ogr.kab", data.ogr.kab);
    write("ogr.renk", data.ogr.renk);
    write("cv.kab", data.cv.kab);
    write("cv.renk", data.cv.renk);
    write("cv.ince", data.cv.ince);
    write("sozluk", data.sozluk);
    write("kulakIzi", data.kulakIzi);
    write("kub", data.kub);
    write("ag", data.ag);
    write("cgBytes", std::array{data.cgBytes});
    write("headUV", head.uv);
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
