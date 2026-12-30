// The JS reference driver supplies the same sample positions to both implementations.
#include "skin/atlas/bolge.hpp"
#include <iomanip>
#include <iostream>
#include <string>

using namespace nobody::skin;

template<class... T>
void values(T... v) {
    ((std::cout << v << ' '), ...);
}

void arrayValues(const auto& items) {
    for (const auto n : items) values(n);
}

int main() {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    std::cout << std::setprecision(17);
    const auto& t = ten(ADAM);
    const auto a = renkHarita(t.renk), b = renkHarita(t.renk2);
    const auto c = renkHarita(t.oksijen), d = renkHarita(t.yonler, true);
    std::string kind;
    while (std::cin >> kind) {
        if (kind == "adam") {
            values(ADAM.tohum, ADAM.yas, ADAM.erkek, ADAM.melanin, ADAM.kan, ADAM.oksijen);
            values(t.cil, t.cilKoyu, t.alaca, t.kuru, t.gozenek, t.kubbe, t.kubRenk,
                   t.kubYag, t.ortak, t.benek, t.capraz, t.yagInce, t.leke2, t.leke,
                   t.iz, t.yara, t.sakakDamari, t.sozlukGuc, t.nokta.size());
            arrayValues(t.kapak);
            arrayValues(t.dudak);
            for (auto [name, v] : AG_TABAN) values(idx(name), v);
            for (auto [name, v] : KIZARIK) values(idx(name), v);
        } else if (kind == "region") {
            std::string name;
            std::cin >> name;
            const int i = idx(name);
            if (i < 0 || i >= static_cast<int>(ADLAR.size()) || ADLAR[i] != name) return 2;
            values(i);
            const auto& r = BOLGE[i];
            values(r.n, r.nG, r.d, r.Dg, r.uz, r.L, r.D, r.a, r.yag, r.mel, r.kan, r.ok, r.sakal);
            arrayValues(sayi(i));
        } else if (kind == "age") {
            double age;
            std::cin >> age;
            const auto y = yasCarpan(age);
            values(y.gozenek, y.uzama, y.L, y.D, y.ikincil, y.a, y.D0, y.D1, y.ince,
                   y.leke, y.damar, y.mel, y.kan, y.ok, y.yag, y.ak);
        } else if (kind == "weights") {
            Weights w{};
            for (double& v : w) std::cin >> v;
            arrayValues(belirisYasi(w));
        } else if (kind == "point") {
            double x, y, z;
            std::cin >> x >> y >> z;
            values(dudakMi(x, y));
            arrayValues(agirlik(x, y, true));
            arrayValues(agirlik(x, y, false));
            arrayValues(yon(x, y));
            const double dry = kuruYeri(x, y, z, 1.25);
            values(dry);
            arrayValues(filmYeri(x, y, z, dry, 0.4, 0.02));
        } else if (kind == "uv") {
            double u, v;
            std::cin >> u >> v;
            arrayValues(a(u, v));
            arrayValues(b(u, v));
            arrayValues(c(u, v));
            arrayValues(d(u, v));
        } else {
            return 3;
        }
        if (!std::cin) return 4;
        std::cout << '\n';
    }
}
