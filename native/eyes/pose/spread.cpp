#include "internal.hpp"

namespace nobody::eyes::pose {
namespace {
double distance(const std::vector<double>& positions, uint32_t i, uint32_t j) {
    i*=3;
    j*=3;
    return boy({positions[i]-positions[j],positions[i+1]-positions[j+1],positions[i+2]-positions[j+2]});
}
} // namespace

// src/goz/kapak_oynat.ts, kapali58. Extend the motion of the corners and lower
// lid into adjacent skin, then solve the upper membrane and hold it fixed for
// the second, shorter relaxation. V excludes the muscle displacement cv.
void spread(std::vector<double>& X, const Zemin& z, const std::vector<uint32_t>& ozgur,
            const std::vector<double>& cv, std::vector<double>& V,
            const std::vector<uint8_t>& ser, const std::vector<uint8_t>& sat, double age) {
    const auto n=z.s.size();
    const auto& T=z.T;
    struct Neighbour { uint32_t offset; double weight; };
    struct Row { size_t first, last; double scale; };
    std::vector<Neighbour> edges;
    std::vector<Row> rows(n);
    edges.reserve(6*ozgur.size());
    for (const auto i:ozgur) {
        const size_t begin=edges.size();
        double total=0;
        for (auto q=T.bas[i]; q<T.bas[i+1]; ++q) {
            const auto j=T.kom[q];
            if (z.icte[j]) continue;
            const double m=1/(0.12+distance(z.P,i,j));
            edges.push_back({3*j,m});
            total+=m;
        }
        const double falloff=yum(2,16,z.s[i]);
        rows[i]={begin,edges.size(),total?(1-0.3*(falloff*falloff))/total:0};
    }
    // The source updates in place, traversing the vertices in reverse first.
    auto relax=[&](bool hold, int rounds) {
        for (int t=0; t<rounds; ++t) {
            for (size_t a=0; a<ozgur.size(); ++a) {
                const auto i=ozgur[(t&1)?a:ozgur.size()-1-a];
                const auto& row=rows[i];
                if ((hold && ser[i]) || !row.scale) continue;
                V3 displacement{};
                for (auto q=row.first; q<row.last; ++q) {
                    const auto [j,g]=edges[q];
                    for (int c=0; c<3; ++c) displacement[c]+=g*V[j+c];
                }
                for (int c=0; c<3; ++c) V[3*i+c]=displacement[c]*row.scale;
            }
        }
        for (const auto i:ozgur) if (!ser[i]) {
            for (int c=0; c<3; ++c) {
                const auto v=3*i+c;
                X[v]=z.P[v]+V[v]+cv[v];
            }
        }
    };
    relax(false,160);
    gerginZar(X,T,ser,sat,[age](double x, double y, double depth, uint32_t) {
        const double R=boy({x,y,depth});
        return yuzeyR(depth/R)+(age==58?2.05:1.95)-(GERI*depth)/R;
    });
    for (const auto i:ozgur) if (ser[i]) {
        for (int c=0; c<3; ++c) {
            const auto v=3*i+c;
            V[v]=X[v]-z.P[v]-cv[v];
        }
    }
    relax(true,80);
    for (const auto i:ozgur) if (!ser[i]) {
        const auto v=3*i;
        const double R=boy({X[v],X[v+1],X[v+2]});
        const double e=yuzeyR(X[v+2]/R)+1.75*yum(-0.4,1.6,z.s[i]);
        const double puff=0.25*yum(0.8,3,z.s[i])*(1-yum(4,10,z.s[i]))
                          *yum(8,24,z.u[i])*(1-yum(50,66,z.u[i]));
        const double k=std::max(R,e)/R+(z.ust[i]?0:puff/R);
        for (int c=0; c<3; ++c) X[v+c]*=k;
    }

    // Smooth the outer corner and the raised lower lid as a second membrane.
    // A float32 mask keeps the original precision of the final blend.
    std::vector<float> w(n);
    std::vector<uint8_t> se(n),sy(n);
    const bool young=age<40, earlyAdult=young && age>=16;
    for (const auto i:ozgur) if (z.s[i]>0.4) {
        const double lower=z.ust[i]?0:(1-yum(earlyAdult?5:7,earlyAdult?13:14,z.s[i]))
                                         *yum(3,9,distance(X,i,z.uo.front()));
        const double corner=1-yum(young?8:5.5,young?14:11,distance(X,i,z.uo.back()));
        w[i]=static_cast<float>((young?1:0.7)*std::max(lower,corner));
        se[i]=w[i]>0;
    }
    for (size_t i=0; i<n; ++i) if (se[i]) {
        sy[i]=1;
        for (auto q=T.bas[i]; q<T.bas[i+1]; ++q) {
            const auto j=T.kom[q];
            if (!se[j] && !z.kenar[j] && !z.icte[j] && z.s[j]>0.8) sy[j]=1;
        }
    }
    auto Y=X;
    gerginZar(Y,T,se,sy,[&](double x, double y, double depth, uint32_t i) {
        return yuzeyR(depth/boy({x,y,depth}))+1.85*yum(-0.4,1.6,z.s[i]);
    });
    for (size_t i=0; i<n; ++i) if (se[i]) {
        for (int c=0; c<3; ++c) {
            const auto v=3*i+c;
            X[v]=ara(X[v],Y[v],w[i]);
        }
    }
}
} // namespace nobody::eyes::pose
