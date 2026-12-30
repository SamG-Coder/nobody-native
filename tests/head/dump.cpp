// Test transport only. No assets are read from the TypeScript reference.
#include "common.hpp"
#include "head/head.hpp"
#include "head/display_age.hpp"

#include <bit>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <stdexcept>
#include <type_traits>

#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif

namespace {
// ASCII field header followed by the exact array bytes, with no padding.
template<class Values>
void emit(const std::string& name, const Values& data) {
    using T = typename Values::value_type;
    static_assert(std::endian::native == std::endian::little);
    static_assert(std::is_same_v<T, uint8_t> || std::is_same_v<T, uint32_t> ||
                  std::is_same_v<T, float>   || std::is_same_v<T, double>);
    const char* type = std::is_same_v<T, uint8_t>  ? "Uint8Array" :
                       std::is_same_v<T, uint32_t> ? "Uint32Array" :
                       std::is_same_v<T, float>    ? "Float32Array" : "Float64Array";
    std::cout << name << ' ' << type << ' ' << data.size() << '\n';
    std::cout.write(reinterpret_cast<const char*>(data.data()),
                    static_cast<std::streamsize>(data.size() * sizeof(T)));
}

void dump(const nobody::Kafa& k) {
    emit("konum", k.konum);
    emit("uv", k.uv);
    emit("ucgen", k.ucgen);
    emit("asil", k.asil);
    emit("bolge", k.bolge);
    emit("kalinlik", k.kalinlik);
    emit("cene", k.cene);
    emit("vekil.kose", k.vekil.kose);
    emit("vekil.ucgen", k.vekil.ucgen);
    emit("fizik.kose", k.fizik.kose);
    emit("fizik.ucgen", k.fizik.ucgen);
    emit("S", k.S);
    for (const auto& [name, mask] : k.maske) emit("maske." + name, mask);
    for (const auto& [name, point] : k.nokta) emit("nokta." + name, std::array{point});
    for (const auto& [name, curve] : k.egri) emit("egri." + name, curve);
    for (const auto& [name, eye] : k.goz) {
        emit("goz." + name + ".merkez", eye.merkez);
        emit("goz." + name + ".yaricap", std::array{eye.yaricap});
    }
}
} // namespace

int main(int argc, char** argv) try {
    if (argc != 2) throw std::invalid_argument("usage: nobody_head_dump <age>");
#ifdef _WIN32
    if (_setmode(_fileno(stdout), _O_BINARY) < 0) throw std::runtime_error("binary output failed");
#endif
    std::cout.exceptions(std::ios::failbit | std::ios::badbit);
    if (std::string_view(argv[1]) == "--slider") {
        std::array<double, 329> slider;
        for (size_t i=0; i<slider.size(); ++i) slider[i]=nobody::head::modelAge(8. + i*.25);
        emit("icYas",slider);
        return 0;
    }
    const double age = std::stod(argv[1]);
    if (!std::isfinite(age)) throw std::invalid_argument("non-finite age");
    dump(nobody::kafaKur(age));
    emit("yasKonum", nobody::head::yasKonum(age));
    const auto eyes = nobody::head::yasGozler(age);
    emit("yasGozler.L", eyes[0]);
    emit("yasGozler.R", eyes[1]);
    // One set of deltas covers all ages. Test it once per suite.
    if (age == 58) emit("yasAlan", nobody::head::yasAlan());
    std::cout.flush();
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
