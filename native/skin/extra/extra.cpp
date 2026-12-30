#include "extra.hpp"
#include "eyes/eyes.hpp"
#include "grid/grid.hpp"
#include <utility>

namespace nobody::skin {
void fillExtra(DeriData& out, const BasYuz& face) {
    auto cv = extra::cevre([&face](double u, double v) { return face.yer(u,v); });
    out.cv.kab = std::move(cv.kab);
    out.cv.renk = std::move(cv.renk);
    out.cv.ince = std::move(cv.ince);
    const auto& skin = ten();
    out.sozluk = extra::sozlukAc(skin.sozluk, face.mm, skin.sozlukGuc);
    out.kulakIzi = extra::kulakIzKaro(58);
    out.kub = extra::kubbeTablo(face);
    out.ag = extra::grid();
    out.cgBytes = 0; // CGPAY.bayt, extra space used only for measurements
}
}
