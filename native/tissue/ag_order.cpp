#include "ag_impl.hpp"
#include <algorithm>
#include <cmath>
#include <numeric>
#include <utility>

namespace nobody::tissue::mesh {
namespace {
// JS Set visits neighbors in insertion order. The conflict queue below depends on
// that order when several adjacent nodes are evicted by one color assignment.
using Graph = std::vector<U32>;
Graph komsuKur(int n, const U32& tet, const U32& es) {
    Graph neighbors(n);
    for (const auto* list : {&tet, &es}) {
        for (size_t offset = 0; offset < list->size(); offset += 4) {
            const auto* quad = list->data() + offset;
            for (int i = 0; i < 4; ++i) {
                auto& adjacent = neighbors[quad[i]];
                for (int j = 0; j < 4; ++j) {
                    if (quad[i] != quad[j] &&
                        std::find(adjacent.begin(), adjacent.end(), quad[j]) == adjacent.end())
                        adjacent.push_back(quad[j]);
                }
            }
        }
    }
    return neighbors;
}

// Greedy degree order, then repeatedly try one fewer color. The random stream
// and truncation of the tabu expiry times are the same as in fizik/ag.ts.
std::pair<U32, U32> boya(int n, const Graph& komsu, const U32& anahtar) {
    I32 r(n, -1);
    U32 sira(n);
    std::iota(sira.begin(), sira.end(), 0u);
    std::stable_sort(sira.begin(), sira.end(), [&](auto a, auto b) {
        return komsu[a].size() > komsu[b].size();
    });
    int en = 0;
    U8 used;
    for (auto v : sira) {
        used.assign(en + 1, 0);
        for (auto w : komsu[v])
            if (r[w] >= 0) used[r[w]] = 1;
        int c = 0;
        while (used[c]) ++c;
        r[v] = c;
        en = std::max(en, c + 1);
    }
    for (int k = en - 1; k > 3; --k) {
        I32 q = r, yasak(n * k), pay(k);
        U32 kuy;
        for (int i = 0; i < n; ++i) {
            if (q[i] >= k) {
                q[i] = -1;
                kuy.push_back(i);
            }
        }
        int64_t z = 1;
        auto ras = [&]() {
            z = z * 48271 % 2147483647;
            return double(z) / 2147483647;
        };
        for (int it = 0; !kuy.empty() && it < 100000; ++it) {
            const size_t j = size_t(ras() * double(kuy.size()));
            const auto v = kuy[j];
            std::fill(pay.begin(), pay.end(), 0);
            for (auto w : komsu[v])
                if (q[w] >= 0) ++pay[q[w]];
            double best = 1e9;
            int c = 0;
            for (int a = 0; a < k; ++a) {
                const double x = pay[a] + (pay[a] && yasak[v * k + a] > it ? 100 : 0) + 0.5 * ras();
                if (x < best) {
                    best = x;
                    c = a;
                }
            }
            kuy[j] = kuy.back();
            kuy.pop_back();
            if (pay[c]) {
                for (auto w : komsu[v]) {
                    if (q[w] != c) continue;
                    q[w] = -1;
                    yasak[w * k + c] = int32_t(it + 10 + 0.6 * double(kuy.size()) + 10 * ras());
                    kuy.push_back(w);
                }
            }
            q[v] = c;
        }
        if (!kuy.empty()) break;
        r.swap(q);
        en = k;
    }
    U32 renk(en + 1);
    for (auto c : r) ++renk[c+1];
    std::partial_sum(renk.begin(), renk.end(), renk.begin());
    std::sort(sira.begin(), sira.end(), [&](auto a, auto b) {
        if (r[a] != r[b]) return r[a] < r[b];
        if (anahtar[a] != anahtar[b]) return anahtar[a] < anahtar[b];
        return a < b;
    });
    return {std::move(sira), std::move(renk)};
}
} // namespace

YuzAg Build::finish() {
    // Put lips, eyes and the moving upper part of the chin first in each
    // color. A reduced sweep can then visit just that contiguous range.
    const auto hassasMi = [&](int i) {
        const auto b = B(kok[i]);
        return HASSAS(b) || (b == region::cene && RS[3 * kok[i] + 1] > -70);
    };
    U32 anahtar(n);
    for (int i = 0; i < n; ++i)
        anahtar[i] = morton(P(X, i)) + (hassasMi(i) ? 0 : (1 << 25));
    auto [sira, renk] = boya(n, komsuKur(n, tet, esU), anahtar);
    YuzAg out{};
    out.n = n;
    out.m = m;
    out.renk.assign(renk.begin(), renk.end());
    for (size_t c = 0; c + 1 < renk.size(); ++c) {
        auto k = renk[c];
        while (k < renk[c+1] && hassasMi(sira[k])) ++k;
        out.hassas.push_back(k - renk[c]);
    }
    U32 yeni(n);
    for (int i = 0; i < n; ++i) yeni[sira[i]] = i;
    const auto dz = [&](const F64& values, int stride) {
        F64 result(values.size());
        for (int i = 0; i < n; ++i)
            for (int a = 0; a < stride; ++a)
                result[stride * i + a] = values[stride * sira[i] + a];
        return result;
    };

    // Limit a node's step to 30% of its shortest incident tetrahedron edge.
    F64 adim(n, 1);
    for (int e = 0; e < 4 * m; e += 4) {
        for (int i = 0; i < 4; ++i) {
            for (int j = 0; j < i; ++j) {
                const auto a = tet[e + i], b = tet[e + j];
                const auto [x,y,z] = cik(P(X, a), P(X, b));
                const double l = 0.3 * std::sqrt(x*x + y*y + z*z);
                adim[a] = std::min(l, adim[a]);
                adim[b] = std::min(l, adim[b]);
            }
        }
    }
    out.deri.assign(ns, -1);
    out.deriNo.assign(n, -1);
    for (int i = 0; i < ns; ++i) {
        if (!etkin[i]) continue;
        out.deri[i] = yeni[ilk[i]];
        out.deriNo[out.deri[i]] = i;
    }
    out.XR.resize(3 * n);
    out.asiri.resize(n);
    out.kok.resize(n);
    out.kat.resize(n);
    for (int i = 0; i < n; ++i) {
        const auto v = sira[i];
        const int root = kok[v];
        for (int a = 0; a < 3; ++a)
            out.XR[3 * i + a] = RS[3 * root + a] + 1000 * (X[3 * v + a] - S0[3 * root + a]);
        out.asiri[i] = kulakta[root] && RS[3 * root + 1] > -15 ? KULAK_ASIRI : 1;
        out.kok[i] = root;
        out.kat[i] = kat[v];
    }
    out.X = dz(X, 3);
    out.kutle = dz(kutle, 1);
    out.kn = dz(kn, 1);
    out.kt = dz(kt, 1);
    out.yon = dz(yon, 3);
    out.cene = dz(cene, 1);
    out.adim = dz(adim, 1);
    for (auto* indices : {&tet, &ke, &esU})
        for (auto& v : *indices) v = yeni[v];
    out.tet = std::move(tet);
    out.G = std::move(G);
    out.V = std::move(V_);
    out.mal = std::move(mal);
    out.kasNo.assign(3 * m, -1);
    out.kasA.resize(9 * m);
    out.kasK.resize(3 * m);
    out.kenar = std::move(ke);
    out.L0 = std::move(kl);
    out.K = std::move(kk);
    out.es = std::move(esU);
    out.esB = std::move(esB);
    out.esK = std::move(esK);
    out.bolge = std::move(bol);
    out.alan = std::move(alan);
    out.normal = std::move(N);
    return out;
}
} // namespace nobody::tissue::mesh
