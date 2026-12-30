#include "skin/ages/paint.hpp"

#include <fstream>

int main(int argc, char** argv) {
    if (argc<3) return 2;
    constexpr int n=512, m=129;
    nobody::skin::DeriData data;
    data.bel.resize(m*m*2);
    data.Y.resize(n*n*32);
    // Standalone probe of the age painter. Vary both strength and anisotropy
    // so that fractional coverage, bilinear lookup and edge behavior matter.
    for (int i=0;i<m*m;++i) {
        data.bel[2*i]=float(15+(i%233)*.25);
        data.bel[2*i+1]=float((i%101)/64.0);
    }
    for (int i=0;i<n*n;++i) {
        data.Y[4*(n*n+i)+2]=uint8_t((i*17+i/n)%156);
        data.Y[16*n*n+4*i]=uint8_t(64+(i*7)%70);
        data.Y[16*n*n+4*i+1]=uint8_t(110+(i*23)%37);
        data.Y[16*n*n+4*i+2]=uint8_t(52+(i*11)%65);
    }
    std::ofstream out(argv[1],std::ios::binary);
    const auto write=[&](const auto& a) {
        out.write(reinterpret_cast<const char*>(a.data()),a.size()*sizeof(a[0]));
    };
    for (int arg=2;arg<argc;++arg) {
        const auto paint=nobody::skin::ages::yasBoyaKur(data,std::stod(argv[arg]));
        if (arg==2) {
            write(paint.sabit);
            write(paint.sabit2);
            for (const auto& map:paint.benek) write(map);
        }
        write(paint.karo);
        write(paint.isik);
        write(paint.sayi);
    }
    return out.good()?0:1;
}
