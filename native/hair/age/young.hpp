#pragma once
#include "../hair.hpp"

namespace nobody::hair {
inline constexpr int YAS58=58, PARCA_SON=1<<20;
// Input is one of the two original planting batches. As in yas.ts the
// supplemental strand count lives in kok.sayi, while its per-root vectors
// still describe the base skin follicles. Read the new rows through tel.
Teller gencTeller(const Kafa& planted,const Kisi& kisi,const Teller& t,bool scalp);
int gencSac(const Teller& b);
Teller sigdir(Teller b,int yer);
// The native renderer keeps the near rows separately in .yakin. kuyruk()
// produces the shader's tail-packed representation when required.
Teller ardina(const Teller& a,const Teller* b=nullptr);
namespace age {
double sakakIcJ(double x,double y,double z);
double ic24(double x,double y,double z);
double gencOnu(double x,double y);
}
}
