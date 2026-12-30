#include "tissue.hpp"
#include "kas.hpp"
#include "basvuru.hpp"
#include "denetim.hpp"
#include "cikis.hpp"
#include <limits>

namespace nobody::tissue {
Pose pose(Kafa& k,const std::map<int,double>& actionUnits,double seconds) {
    if (actionUnits.empty()) return {};
    if (!(seconds>0 && seconds<std::numeric_limits<int>::max()*AYAR.h))
        throw std::invalid_argument("Invalid facial simulation duration");
    for (const auto& [id,weight]:actionUnits) {
        if (!(weight>=0 && weight<=1))
            throw std::invalid_argument("Action unit "+std::to_string(id)+" needs a weight in [0,1]");
    }
    const auto steps=std::max(1,int(std::round(seconds/AYAR.h)));
    auto ag=agKur(k);
    kasKur(ag,k);
    Denetim d(ag,k);
    d.set(actionUnits);
    d.prepareFields(k);
    Basvuru z(ag);
    for(int step=0;step<steps;++step) {
        d.step(z,z.a.h);
        z.adim();
    }
    if (z.kacak || !std::all_of(z.u.begin(),z.u.end(),[](double x){return std::isfinite(x);}))
        throw std::runtime_error("Facial simulation diverged");
    const Alt alt=altKur(k);
    cikis(k,alt,ag,z,d);
    Pose result;
    std::copy_n(d.kare.begin()+KARE.cene,12,result.jaw.begin());
    const auto lids=d.kapakIstek();
    result.squint=d.kisma();
    result.closed=lids.kapali;
    result.raised=lids.kalkik;
    return result;
}
}
