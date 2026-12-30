// src/kil/yas.ts gencKas, yonUcgen, kasEk and src/kil/kas.ts AKTEL, ekAk, kasAk.
namespace nobody::hair::age {
namespace {
struct WhiteGuide {
    double s, v, angle, bend, length, radius;
};

double whiteFlow(double s) { return 52 - 92 * s; }

std::vector<WhiteGuide> whiteGuides(bool right, bool extras, Random& rng) {
    const int count = extras ? 38 : right ? 28 : 12;
    std::vector<WhiteGuide> result;
    result.reserve(count);
    for (int n = 0; n < count; ++n) {
        // Exactly eight uniform variates per guide, including hidden slots.
        const double u = rng(), v = rng(), p = rng(), q = rng();
        const double b = rng(), sign = rng() < .2 ? -1 : 1, l = rng(), r = rng();
        if (extras) {
            const double s = .02 + .86 * (n + u) / 38;
            result.push_back({s, -4 + (n % 3) * 3 + 3 * v, whiteFlow(s) + 24 * (p + q - 1),
                -(10 + 32 * b) * sign, (s < .3 ? 5.5 : 7.5) + 5.5 * std::pow(l, 1.3), 38 + 18 * r});
        } else {
            const double s = .07 + (right ? .62 : .68) * ((n * (right ? 11 : 5)) % count + .2 + .6 * u) / count;
            result.push_back({s, (right ? -3.6 : -2.5) + (n % 3) * (right ? 3.2 : 2.4) + 1.8 * v,
                (right ? 46 : 34) * (p + q - 1), (12 + 38 * b) * sign,
                (5 + 6 * l) * (s > .6 ? .75 : 1), 32 + 16 * r});
        }
    }
    return result;
}

struct WhiteStrand {
    const BrowRoot& root;
    V3 direction;
    double te, length, radius, kn, ks, p0, p1;
};

std::vector<WhiteStrand> whiteStrands(const std::vector<BrowRoot>& roots, Random& rng, bool extras) {
    Random r71 = rast(71), r72 = rast(72);
    const auto left = whiteGuides(false, false, r71), right = whiteGuides(true, false, r72);
    const auto extra = extras ? whiteGuides(false, true, rng) : std::vector<WhiteGuide>{};
    const int count = extras ? 38 : 57;
    std::vector<WhiteStrand> result;
    result.reserve(count);
    if (roots.empty()) return result;
    for (int n = 0; n < count; ++n) {
        const bool sol = extras ? n % 8 < 4 : n < 29;
        const int side = sol ? 1 : -1;
        const auto& guides = extras ? extra : sol ? left : right;
        const size_t index = extras || sol ? n : n - 29;
        const auto& guide = index < guides.size() ? guides[index] : left.front();
        const bool visible = index < guides.size() && (!extras || (n % 4 == 1 && !sol && guide.s < .7));
        const double u = rng(), v = rng(), g = u + v + rng() - 1.5;
        const double a = ((extras ? guide.angle : whiteFlow(guide.s) + guide.angle) + 6 + 4 * g) * RAD;
        const double bend = kis(1.2 * guide.bend + 14 * (guide.bend < 0 ? -1 : 1), -90, 90) * RAD;
        const double length = guide.length * (.95 + .1 * rng()), te = .44 + .22 * rng();
        const double p0 = (sol ? .008 : .014) + .012 * rng(), p1 = (sol ? .04 : .05) + .03 * rng();
        const BrowRoot* best = &roots.front();
        double distance = 1e9;
        if (visible) for (const auto& k : roots) if (k.sol == sol) {
            const double d = std::abs(k.s - guide.s) * 48 + std::abs(k.v - guide.v);
            if (d < distance) { best = &k; distance = d; }
        }
        const V3 N = best->N;
        const double h = std::hypot(N[0], N[2]);
        const V3 H{N[2] / (h ? h : 1), 0, -N[0] / (h ? h : 1)};
        const V3 D{-N[1] * N[0], 1 - N[1] * N[1], -N[1] * N[2]};
        const double m = std::hypot(D[0], D[1], D[2]);
        V3 y{};
        for (int j = 0; j < 3; ++j) y[j] = std::cos(a) * side * H[j] + std::sin(a) * D[j] / (m ? m : 1);
        const double randomKn = rng();
        const double kn = n % 4 == 1 ? 1000 * (.45 + .4 * randomKn) / length : -14;
        result.push_back({*best, y, te, visible ? length : .03, visible ? (sol ? 1.1 : 1.6) * guide.radius : 0,
                          kn, -1000 * side * bend / length, p0, p1});
    }
    return result;
}

std::array<V3, 2> browEdges(const std::vector<double>& P, const std::vector<uint32_t>& U, int i) {
    const auto v = [&](int j) {
        const int k = 3 * U[3 * i + j];
        return V3{P[k], P[k + 1], P[k + 2]};
    };
    return {v(1) - v(0), v(2) - v(0)};
}

uint32_t yonUcgen(V3 e, V3 f, V3 h, double jitter, Random& rng) {
    const double ee = ic(e,e), ef = ic(e,f), ff = ic(f,f), g = ic(h,e), r = ic(h,f);
    const double a = ff * g - ef * r, c = ee * r - ef * g;
    const double b = std::max(std::abs(a), std::abs(c));
    const double u = rng(), v = rng();
    return sn(a / (b ? b : 1) + jitter * (u - .5), c / (b ? b : 1) + jitter * (v - .5));
}
}

void Young::gencKas() {
    browRoots = gencKasKok(kafa, nor, kisi.tohum + 2526);
    Random rng = rast(kisi.tohum + 2526 + 77);
    for (const auto& k : browRoots) {
        const auto [e, f] = browEdges(P, U, k.i);
        const V3 n = capraz(e, f);
        const double area2 = std::hypot(n[0], n[1], n[2]);
        const uint32_t z = uint32_t(rng() * 65536) << 16;
        S.push_back({8, {uint32_t(k.i), un(k.b1, k.b2), 0, 0, 0, 0, 0, TUR.kas | (8u << 8) | z,
                         0, yari(1000 * std::sqrt(area2), 0), 0, yari(k.s, k.v)}});
    }
}

void Young::kasAk(bool extras) {
    // Build all guides and shape all roots before drawing any jitter or strand
    // seeds. Interleaving these stages would shift the source random stream.
    Random rng = rast(kisi.tohum + (extras ? 2828 : 2527));
    const auto strands = whiteStrands(browRoots, rng, extras);
    for (const auto& a : strands) {
        const auto& k = a.root;
        const auto [e,f] = browEdges(P, U, k.i);
        const uint32_t dir = yonUcgen(e, f, a.direction, .03, rng);
        const uint32_t z = uint32_t(rng() * 65536) << 16;
        S.push_back({8, {uint32_t(k.i), un(k.b1, k.b2), dir, yari(a.te, 0), yari(a.length, a.radius),
                         yari(a.kn, a.ks), yari(a.p0, a.p1), TUR.kas | (8u << 8) | z,
                         0, yari(.5, .01), 0, 4}});
    }
    if (!extras) for (int i = 0; i < 1249; ++i) R();
}
}
