// Compile this probe with kubbe.cpp and strokes.cpp only. Its surface has UV
// holes and duplicate border samples, so it tests the three extension passes.
#include "skin/extra/extra.hpp"
#include "tables.hpp"
#include <algorithm>
#include <cstdio>
#include <stdexcept>
#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif

namespace nobody::skin {
V3 BasYuz::yer(double u,double v) const {
    if (u<.2 || v<.2 || (u>.55 && u<.57)) return {u*400,v*400,0};
    const double x=std::min(u,.89)-.5, y=v-.5;
    return {x*300,y*360,95-80*x*x-70*y*y};
}
Weights BasYuz::agirlik(double u,double v) const {
    Weights result{};
    const auto i=static_cast<int>(u*19);
    result[i]=v;
    result[(i+3)%19]=1-v;
    return result;
}
std::optional<V3> BasYuz::nokta(std::string_view name) const {
    if (name!="prn") throw std::runtime_error("Unexpected landmark");
    return V3{.1,-3.5,96};
}
}

template<typename T>
void emit(const std::vector<T>& data) {
    if (std::fwrite(data.data(),sizeof(T),data.size(),stdout)!=data.size())
        throw std::runtime_error("Could not write skin probe");
}

int main() {
#ifdef _WIN32
    _setmode(_fileno(stdout),_O_BINARY);
#endif
    using namespace nobody::skin;
    BasYuz face;
    emit(extra::kubbeTablo(face));
    std::vector<double> weights;
    for (int i=0; i<19; ++i) {
        auto w=kubPay(face.agirlik((i+.5)/19,.75));
        weights.insert(weights.end(),w.begin(),w.end());
    }
    emit(weights);
    emit(extra::sozlukAc(nobody::tables::doku_cizgisozluk_SOZLUK_ADAM,400,2));
    for (int age : {8,24,58,90}) emit(extra::kulakIzKaro(age));
    return std::fflush(stdout)!=0;
}
