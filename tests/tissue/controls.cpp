#include "tissue/denetim.hpp"
#include <cstdio>
#include <iostream>
#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif

int main(int argc,char** argv) {
#ifdef _WIN32
    if (_setmode(_fileno(stdout), _O_BINARY)==-1) return 1;
#endif
    using namespace nobody::tissue;
    // A frame has no node-dependent entries. Contacts and the full
    // tetrahedral solve are exercised by the separate tissue probe.
    const YuzAg model{};
    const auto head=nobody::kafaKur(58);
    Denetim d(model,head);
    const auto run=[&](const std::map<int,double>& weights,int duration) {
        d.set(weights);
        for(int i=0;i<duration;++i) {
            const auto& frame=d.adim(AYAR.h);
            const auto lids=d.kapakIstek();
            const double eyes[]={d.kisma(),lids.kapali[0],lids.kapali[1],lids.kalkik};
            std::cout.write(reinterpret_cast<const char*>(frame.data()),frame.size()*sizeof(float));
            std::cout.write(reinterpret_cast<const char*>(eyes),sizeof(eyes));
        }
    };
    for(int i=1;i<argc;++i) {
        run({{std::stoi(argv[i]),1}},96);
        run({},24);
    }
    run({{4,.2},{6,.08},{12,.31}},240);
    run({{6,.5},{9,.25},{10,.65},{12,.73},{26,.72},{43,.15}},240);
    run({},240);
    return !std::cout.good();
}
