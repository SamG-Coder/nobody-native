#include "skin/atlas/ogrencikur.hpp"

#include <fstream>
#include <stdexcept>

int main(int argc, char** argv) {
    using namespace nobody::skin;
    if (argc != 2) return 2;
    std::ofstream out(argv[1], std::ios::binary);
    out.exceptions(std::ios::badbit | std::ios::failbit);
    const auto emit = [&](const auto& values) {
        out.write(reinterpret_cast<const char*>(values.data()), values.size()*sizeof(values[0]));
    };
    const auto o = ogrenciAc();
    const auto ear = kulakAc();
    const auto neck = boyunAc();
    const auto mid = ortaAc();
    const auto side = yanAc();
    emit(o.kab);
    emit(o.renk);
    emit(o.izgara);
    for (int j = 0; j <= 40; ++j) for (int i = 0; i <= 40; ++i) {
        const double u = i/40.0, v = j/40.0;
        for (const auto name : {"ph","pr","hlo","hin","mel","kan","ok","gm","gk",
                                "hor","parla","puruz","goz","aGuc","aOlcek"})
            emit(std::array{o.oku(name, u, v)});
        emit(mid(u,v).value_or(nobody::V3{-100,-100,-100}));
        emit(side(u,v));
        for (int sign : {-1, 1}) {
            emit(ear({sign*(66+31*u), -33+69*v, -29+44*u}));
            emit(neck({sign*(60-60*u), -190+155*v, -45+60*v}));
        }
    }
    out.close();
}
