#include "atoms.hpp"
#include "adjust/adjust.hpp"
#include "burun.hpp"
#include "shared.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <utility>

namespace nobody::skin::ages {
namespace {
// src/doku/yaskatman.ts. Grid and stroke values intentionally round to
// binary32 only on assignment to the corresponding Float32Array.
constexpr std::array<std::array<double, 8>, 3> PAY{{
    {1, 1, 1, 1, 1, 1, 1.6, 1.5},
    {1, 0.95, 0.9, 0.95, 1, 1, 1.6, 1.45},
    {1, 0, 0, 1, 1, 1, 1.65, 1.5}
}};
constexpr std::array<std::array<double, 2>, 5> SAKAK_YOL{{
    {243, 359}, {253.5, 351}, {259, 337}, {265, 325.5}, {272, 317}
}};
constexpr double SAKAK_DER = 0.09;
constexpr int G = IZGARA;
constexpr int cells = G * G;
constexpr double pi = std::numbers::pi_v<double>;

double templeDepth(double x, double y) {
    double d = 1e9;
    for (size_t k = 1; k < SAKAK_YOL.size(); ++k) {
        auto [a,b] = SAKAK_YOL[k - 1];
        auto [p,q] = SAKAK_YOL[k];
        const double dx = p - a, dy = q - b;
        const double t = std::clamp(((x-a)*dx + (y-b)*dy) / (dx*dx + dy*dy), 0.0, 1.0);
        d = std::min(d, std::hypot(x - a - t*dx, y - b - t*dy));
    }
    const double r = d / 10;
    return SAKAK_DER * std::exp(-0.5 * (r*r));
}

// Each group of four channels occupies a full layer, not a strip.
std::vector<float> coefficients(const Kayit& source, int yas) {
    std::vector<float> grid(12 * cells);
    const auto& pay = PAY[yas];
    const auto put = [&](const char* name, int slot, double scale) {
        auto found = source.grid.find(name);
        if (found == source.grid.end()) return;
        const auto& z = found->second;
        auto values = katsayi(z);
        if (z.g != G) values = ornekle(values, z.g, G, G);
        const int base = (slot >> 2) * cells * 4 + (slot & 3);
        for (int i = 0; i < cells; ++i)
            grid[base + 4*i] = static_cast<float>(values[i] * scale);
    };
    put("hlo",0,0.001*pay[0]);
    put("hin",1,pay[1]);
    put("hor",2,pay[2]);
    put("ph",3,1);
    put("gm",4,pay[6]);
    put("gk",5,pay[7]);
    put("aGuc",6,0.001*pay[3]);
    put("aOlcek",7,1);
    put("pr",8,1);

    const auto mel = kabaRenk(source.grid.at("mel"), GENIS_MEL, yas, genisKat);
    const auto kan = kabaRenk(source.grid.at("kan"), 1, yas, genisKat);
    for (int i = 0; i < cells; ++i) {
        const double x = ((i % G + 0.5) / G) * 400;
        const double y = ((i / G + 0.5) / G) * 400;
        if (yas == 0 && cilYeri(x, y)) {
            for (int k : {0, 1}) {
                float& a = grid[(cells+i)*4+k];
                a = static_cast<float>(a * CIL_ALACA);
            }
        }
        const int base = (2*cells + i)*4;
        const double colourWeight = yas < 2
            ? (yas ? gencAlaca(x,y) : yakaPay(x,y)*alaca8(x,y)) * (1 - olukPay(x,y))
            : 1 - morPay(x,y);
        grid[base+1] = static_cast<float>(mel[i] * colourWeight);
        grid[base+2] = static_cast<float>(kan[i] * colourWeight);
        grid[base+3] = static_cast<float>(yas == 2 ? templeDepth(x,y) : burunEnBoy(yas,x,y) - 1);
        if (yas < 2) {
            const double c = (1 - 0.8 * cepPay(x,y)) * (yas ? 1 : solAtom(x,y));
            for (int k : {1,2}) {
                grid[base+k] = static_cast<float>(grid[base+k] * c);
                if (yas) grid[4*i+k] = static_cast<float>(grid[4*i+k] * gencTane(x,y));
            }
        }
    }
    return grid;
}

bool nearIdentityMole(double x, double y) {
    for (const auto& [bx,by,r] : KIMLIK_BEN)
        if (std::hypot(x-bx, y-by) < 1.3*r + 0.8) return true;
    return false;
}

std::vector<float> strokes(const Kayit& source, int yas, int colour) {
    const auto& pack = colour ? source.renk : source.kab;
    const auto& scale = colour ? source.renkO : source.kabO;
    const auto& en = source.en;
    const double gain = PAY[yas][colour ? 5 : 4];
    const auto decode = [](std::string_view s, int i) {
        return KOD64.at(static_cast<unsigned char>(s.at(i)));
    };
    std::vector<float> result;
    result.reserve(8 * pack.n);
    int tile = -1, countIndex = 0, left = 0;
    for (int i = 0; i < pack.n; ++i) {
        // The tile stream counts strokes on a 64 x 64 grid. A count of
        // 63 is a continuation, including the case 63 followed by 0.
        while (!left) {
            if (++tile >= 4096) throw std::runtime_error("Invalid skin stroke tile count");
            int n;
            do {
                n = decode(pack.kar, countIndex++);
                left += n;
            } while (n == 63);
        }
        --left;
        const double a = (decode(pack.t,i) / 64.0) * pi;
        const int shape = decode(pack.s,i), iv = shape >> 2, ib = shape & 3;
        const double x = (((tile & 63) * 64 + decode(pack.xl,i) + 0.5) / 4096) * 400;
        const double y = (((tile >> 6) * 64 + decode(pack.yl,i) + 0.5) / 4096) * 400;
        double g1, g2;
        if (colour) {
            g1 = ((decode(pack.p,i) - 31) / 31.0) * scale[0];
            g2 = ((decode(pack.q,i) - 31) / 31.0) * scale[0];
            if (8.4*g1 + 8*g2 > 2 && nearIdentityMole(x,y)) continue;
        } else {
            const double u = std::exp(scale[0] + (decode(pack.p,i)/27.0) * (scale[1]-scale[0]));
            const double f = (decode(pack.q,i)/24.0) * 2 * pi;
            const double weight = yas == 0 ? alinYatay(x,y,a) : 1;
            g1 = weight * u * std::cos(f);
            g2 = weight * u * std::sin(f);
        }
        if (yas == 0 && yakaPay(x,y) < 0.35) continue;
        const double roundness = yas == 0 && colour ? yuvarla(x,y,ib) : 1;
        const double sigma = en.at(8*colour + iv) * roundness;
        if (yas < 2) {
            const double darkness = colour ? 8.4*g1 + 8*g2 : 0;
            if (!burunAtom(x,y,colour,iv,ib,darkness) ||
                (yas == 0 && colour && !cilAtom(x,y,iv,ib,darkness)) ||
                (yas == 1 && colour && !yanAtom(x,y,ib))) continue;
            const double weight = (yas ? gencAtom(x,y,a,colour,ib,darkness) : 1)
                * (colour ? (1 - 0.7 * cepPay(x,y)) * (yas ? 1 : solAtom(x,y)) : 1);
            g1 *= weight;
            g2 *= weight;
        } else if (!doksanAtom(x,y,colour)) continue;
        const double halfLength = colour ? sigma * en[12 + (roundness > 1 ? 0 : ib)] : en[4+ib];
        for (double value : {x,y,std::cos(a),std::sin(a),sigma,halfLength,gain*g1,gain*g2})
            result.push_back(static_cast<float>(value));
    }
    if (colour) {
        result = burunEk(yas, std::move(result));
        result = yas < 2 ? cilEk(yas,std::move(result)) : lekeEk(std::move(result));
    }
    return result;
}
} // namespace

Atoms ac(int yas) {
    const auto& source = YAS_OGRENCI.at(yas);
    Atoms result;
    result.izgara = coefficients(source, yas);
    if (yas < 2) {
        auto copyTemple = cepDoku(result.izgara, G);
        result.kab = copyTemple(strokes(source, yas, 0));
        result.renk = copyTemple(strokes(source, yas, 1));
    } else {
        result.kab = strokes(source, yas, 0);
        result.renk = strokes(source, yas, 1);
    }
    return result;
}
} // namespace nobody::skin::ages
