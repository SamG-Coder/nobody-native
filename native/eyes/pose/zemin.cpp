#include "internal.hpp"

#include <stdexcept>
#include <utility>

namespace nobody::eyes::pose {
namespace {
// src/goz/kapak_oynat.ts, topo. Collapse the UV seam before walking the skin.
// Sorting edges by both endpoints reproduces the neighbour visitation order.
Topo topo(const Kafa& K, const V3& C, double yon) {
    Topo t;
    t.no.assign(K.asil.size(), -1);
    for (uint32_t i = 0; i < K.asil.size(); ++i) {
        if (K.asil[i] != i) continue;
        const double x = (K.konum[3*i] - C[0]) * yon * 1000;
        if (x > -27 && boy({x, (K.konum[3*i+1]-C[1])*1000, (K.konum[3*i+2]-C[2])*1000}) < 44) {
            t.no[i] = static_cast<int32_t>(t.id.size());
            t.id.push_back(i);
        }
    }
    std::vector<std::pair<uint32_t,uint32_t>> edges;
    auto edge = [&](int32_t a, int32_t b) {
        if (a >= 0 && b >= 0) {
            edges.emplace_back(a, b);
            edges.emplace_back(b, a);
        }
    };
    for (size_t f = 0; f < K.ucgen.size(); f += 3) {
        const auto a=t.no[K.asil[K.ucgen[f]]], b=t.no[K.asil[K.ucgen[f+1]]], c=t.no[K.asil[K.ucgen[f+2]]];
        edge(a,b);
        edge(b,c);
        edge(c,a);
    }
    std::sort(edges.begin(),edges.end());
    edges.erase(std::unique(edges.begin(),edges.end()),edges.end());
    t.bas.resize(t.id.size()+1);
    t.kom.reserve(edges.size());
    for (auto [a,b] : edges) {
        ++t.bas[a+1];
        t.kom.push_back(b);
    }
    for (size_t i = 0; i < t.id.size(); ++i) t.bas[i+1] += t.bas[i];
    for (uint32_t i = 0; i < K.asil.size(); ++i) {
        const auto a = t.no[K.asil[i]];
        if (a >= 0) {
            t.ka.push_back(i);
            t.kb.push_back(a);
        }
    }
    return t;
}

struct Paths {
    std::vector<double> distance;
    std::vector<uint32_t> column;
};

// Multi-source geodesic distances with the same binary heap tie breaking as
// yol(). A tied path can pick a different column and alter the smoothing pass.
Paths yol(const Topo& T, const std::vector<double>& W, const std::vector<uint32_t>& source,
          double cutoff, const std::vector<uint8_t>* barrier = nullptr) {
    Paths p;
    p.distance.assign(T.id.size(), 1e9);
    p.column.resize(T.id.size());
    struct Entry { double d; uint32_t vertex; };
    std::vector<Entry> heap;
    auto push = [&](double d, uint32_t i) {
        size_t k = heap.size();
        heap.emplace_back();
        while (k > 0) {
            const auto parent = (k-1)/2;
            if (heap[parent].d <= d) break;
            heap[k] = heap[parent];
            k = parent;
        }
        heap[k] = {d,i};
    };
    for (uint32_t i = 0; i < source.size(); ++i) {
        p.distance[source[i]] = 0;
        p.column[source[i]] = i;
        push(0,source[i]);
    }
    while (!heap.empty()) {
        const auto [d,i] = heap.front();
        const auto last = heap.back();
        heap.pop_back();
        if (!heap.empty()) {
            size_t k=0;
            for (;;) {
                auto c=2*k+1;
                if (c >= heap.size()) break;
                if (c+1 < heap.size() && heap[c+1].d < heap[c].d) ++c;
                if (last.d <= heap[c].d) break;
                heap[k]=heap[c];
                k=c;
            }
            heap[k]=last;
        }
        if (d > p.distance[i] || d > cutoff) continue;
        for (auto o=T.bas[i]; o<T.bas[i+1]; ++o) {
            const auto j = T.kom[o];
            if (barrier && (*barrier)[j]) continue;
            const double g = d+W[o];
            if (g < p.distance[j]) {
                p.distance[j]=g;
                p.column[j]=p.column[i];
                push(g,j);
            }
        }
    }
    return p;
}

void skinCoordinates(Zemin& z, const std::vector<double>& W, const std::vector<uint8_t>& innerEdge) {
    const auto n=z.T.id.size();
    const auto DU=yol(z.T,W,z.uo,60), DA=yol(z.T,W,z.ao,60);
    const auto IU=yol(z.T,W,z.ua,40,&z.kenar), IA=yol(z.T,W,z.aa,40,&z.kenar);
    double widths[2][SUTUN];
    for (int g=0; g<2; ++g) for (int j=0; j<SUTUN; ++j) {
        const auto a=3*(g?z.ao:z.uo)[j], b=3*(g?z.aa:z.ua)[j];
        const auto& P=z.P;
        widths[g][j]=std::max(0.3,boy({P[a]-P[b],P[a+1]-P[b+1],P[a+2]-P[b+2]}));
    }
    z.s.resize(n);
    z.ust.resize(n);
    z.u.resize(n);
    z.k_.resize(n);
    z.icte.resize(n);
    for (size_t i=0; i<n; ++i) {
        const double ic=std::min(IU.distance[i],IA.distance[i]);
        const bool inside=!z.kenar[i] && ic<38;
        const auto& upper=inside?IU:DU;
        const auto& lower=inside?IA:DA;
        const bool isUpper=upper.distance[i]<lower.distance[i];
        const auto col=(isUpper?upper:lower).column[i];
        z.icte[i]=inside;
        z.ust[i]=isUpper;
        z.u[i]=col;
        // s is positive on the outside and negative on the shelf and inside.
        if (inside) {
            const double G=widths[!isUpper][col], on=(isUpper?DU:DA).distance[i];
            const bool shelf=on<G-0.02 && ic<G;
            z.s[i]=static_cast<float>(shelf?-on:-(G+ic));
            z.k_[i]=shelf?static_cast<float>(kis(on/(on+ic==0?1:on+ic))):1.f;
        } else z.s[i]=static_cast<float>(std::min(DU.distance[i],DA.distance[i]));
    }
    std::vector<double> previous(n);
    for (int t=0; t<24; ++t) {
        previous=z.u;
        for (size_t i=0; i<n; ++i) {
            if (z.kenar[i] || innerEdge[i]) continue;
            const double c=previous[i];
            double sum=0;
            int count=0;
            for (auto q=z.T.bas[i]; q<z.T.bas[i+1]; ++q) {
                const auto j=z.T.kom[q];
                if (z.ust[j]==z.ust[i] && std::abs(previous[j]-c)<12) {
                    sum+=previous[j];
                    ++count;
                }
            }
            if (count) z.u[i]=0.4*c+0.6*sum/count;
        }
    }
}

// The upper fold first projects 0.35 mm beyond the front lid edge. Estimate
// its distance in coarse bands, smooth those bands and sample each column.
void foldDistances(Zemin& z) {
    constexpr int B=19, H=24;
    struct Bin { double sum{}; int count{}; };
    Bin bins[B][H]{};
    for (size_t i=0; i<z.T.id.size(); ++i) {
        if (z.ust[i] && z.s[i]>0 && !z.icte[i] && z.s[i]<H*0.35) {
            auto& q=bins[int(std::round(z.u[i]/4))][int(z.s[i]/0.35)];
            q.sum+=z.r[i];
            ++q.count;
        }
    }
    std::array<double,B> f{};
    double sum=0;
    int count=0;
    for (int b=4; b<=16; ++b) {
        const double r0=z.r[z.uo[4*b]];
        for (int h=4; h<H; ++h) {
            const auto& q=bins[b][h];
            if (q.count && q.sum/q.count-r0>0.35) {
                f[b]=kis(0.35*(h+0.5),1.8,5.5);
                sum+=f[b];
                ++count;
                break;
            }
        }
    }
    for (auto& v:f) if (v==0) v=count?sum/count:3.5;
    for (int t=0; t<3; ++t) {
        const auto prev=f;
        for (int i=0; i<B; ++i)
            f[i]=(prev[std::max(0,i-1)]+2*prev[i]+prev[std::min(B-1,i+1)])/4;
    }
    for (int j=0; j<SUTUN; ++j) {
        const double q=kis(j/4.,0,B-1.001);
        const int i=int(q);
        z.kv[j]=ara(f[i],f[i+1],q-i);
    }
}
void sphericalCoordinates(const Kafa& K, Zemin& z) {
    const auto& T=z.T;
    const auto n=T.id.size();
    z.P.resize(3*n);
    z.r.resize(n);
    z.la.resize(n);
    z.be.resize(n);
    for (size_t i=0; i<n; ++i) {
        for (int a=0; a<3; ++a)
            z.P[3*i+a]=(K.konum[3*T.id[i]+a]-z.C[a])*1000*(a?1:z.yon);
        const double x=z.P[3*i], y=z.P[3*i+1], depth=z.P[3*i+2];
        z.r[i]=static_cast<float>(boy({x,y,depth}));
        z.la[i]=static_cast<float>(std::atan2(x,depth));
        z.be[i]=static_cast<float>(std::asin(y/z.r[i]));
    }
}
} // namespace

Zemin zemin(const Kafa& K, bool left) {
    const std::string side=left?"L":"R";
    Zemin z{};
    z.C=K.goz.at(side).merkez;
    z.yon=left?1:-1;
    z.T=topo(K,z.C,z.yon);
    sphericalCoordinates(K,z);
    const auto& T=z.T;
    const auto n=T.id.size();
    std::vector<double> W(T.kom.size());
    for (size_t i=0; i<n; ++i) for (auto o=T.bas[i]; o<T.bas[i+1]; ++o) {
        const auto j=T.kom[o];
        const double x=z.P[3*i]-z.P[3*j], y=z.P[3*i+1]-z.P[3*j+1], depth=z.P[3*i+2]-z.P[3*j+2];
        W[o]=std::sqrt(x*x+y*y+depth*depth);
    }
    z.kenar.resize(n);
    std::vector<uint8_t> innerEdge(n);
    auto ring=[&](const std::string& label, std::vector<uint32_t>& dst, std::vector<uint8_t>& mask) {
        const auto& curve=K.egri.at("kapak_"+label+"_"+side);
        if (curve.size()!=SUTUN) throw std::runtime_error("Unexpected lid ring size");
        for (auto v:curve) {
            const auto i=T.no.at(K.asil.at(v));
            if (i<0) throw std::runtime_error("Lid vertex outside socket patch");
            dst.push_back(i);
            mask[i]=1;
        }
    };
    ring("ust_on",z.uo,z.kenar);
    ring("alt_on",z.ao,z.kenar);
    ring("ust_arka",z.ua,innerEdge);
    ring("alt_arka",z.aa,innerEdge);
    skinCoordinates(z,W,innerEdge);
    foldDistances(z);
    return z;
}

// zemin(K, yan, true) shares the resting head's topology and geodesics. This
// preserves correspondence between columns when blending ages.
Zemin zeminForAge(const Kafa& K, const Zemin& base) {
    Zemin z=base;
    z.C=K.goz.at(base.yon>0?"L":"R").merkez;
    sphericalCoordinates(K,z);
    foldDistances(z);
    return z;
}
} // namespace nobody::eyes::pose
