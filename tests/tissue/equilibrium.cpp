#include "tissue/equilibrium.hpp"
#include "tissue/denetim.hpp"
#include <iostream>
#include <cstdio>
#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif

int main(){
    using namespace nobody::tissue;
    auto k=nobody::kafaKur(58);
    auto ag=agKur(k);
    kasKur(ag,k);
    const int smile=kasNo("elmacik_buyuk",0)/2, jaw=int(KASLAR.size());
    const auto fields=alanKur(ag,k,{smile,jaw,smile});
#ifdef _WIN32
    _setmode(_fileno(stdout),_O_BINARY);
#endif
    const auto stride=size_t(ALAN_B)*ag.n;
    for(int j:{2*smile,2*smile+1,2*jaw}){
        const char* start=reinterpret_cast<const char*>(fields.data()+stride*j);
        std::cout.write(start, std::streamsize(stride*sizeof(float)));
    }
    return std::cout?0:1;
}
