#include "ag_impl.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace nobody::tissue::mesh {
namespace {
// Precompute the three edge vectors and all four oriented face normals.
// The fourth normal opposes the sum of the first three (src/fizik/ag.ts).
struct Faces {
    V3 e1;
    std::array<V3,4> normals;

    Faces(const F64& points, const U32& indices, int offset) {
        const V3 origin=P(points,indices[offset]);
        e1=cik(P(points,indices[offset+1]),origin);
        const V3 e2=cik(P(points,indices[offset+2]),origin);
        const V3 e3=cik(P(points,indices[offset+3]),origin);
        normals[1]=cap(e2,e3);
        normals[2]=cap(e3,e1);
        normals[3]=cap(e1,e2);
        for(int a=0;a<3;++a)
            normals[0][a]=-normals[1][a]-normals[2][a]-normals[3][a];
    }
};

double enAci(const F64& points, const U32& indices, int offset) {
    Faces faces(points,indices,offset);
    auto& f=faces.normals;
    for(auto& normal:f) {
        const double len=std::sqrt(ic(normal,normal));
        const double scale=1/(len ? len : 1e-30);
        for(double& x:normal) x*=scale;
    }
    const double cosine=std::min({ic(f[1],f[2]),ic(f[1],f[3]),ic(f[1],f[0]),
                                  ic(f[2],f[3]),ic(f[2],f[0]),ic(f[3],f[0])});
    return 180-std::acos(std::clamp(cosine,-1.,1.))*180/std::numbers::pi;
}

// A JS Set iterates in insertion order. The order matters because the
// column updates are Gauss-Seidel, as are the later node adjustments.
struct OrderedIndices {
    I32 indices;
    U8 seen;
    explicit OrderedIndices(size_t count) : seen(count) {}
    void add(int id) {
        if(!seen[id]) {
            seen[id]=1;
            indices.push_back(id);
        }
    }
};
} // namespace

void Build::optimise() {
    // First shorten and steer only columns shared by nonpositive tetrahedra.
    F64 taban(ns,1.);
    for(int tur=0;tur<25;++tur) {
        OrderedIndices kis(ns);
        for(int t=0;t<m;++t) if(tetKur(X,tet,4*t)<=1e-14)
            for(int k=0;k<4;++k) kis.add(kok[tet[4*t+k]]);
        if(kis.indices.empty()) break;
        for(int i:kis.indices) if(taban[i]>.12) {
            taban[i]*=.88;
            V3 s{};
            int w=0;
            for(int j:kom[i]) if(etkin[j]) {
                const double len=hypot3(P(C,j));
                for(int a=0;a<3;++a) s[a]+=C[3*j+a]/(len ? len : 1.);
                ++w;
            }
            const double L=.88*hypot3(P(C,i));
            V3 y=P(C,i);
            for(int a=0;a<3;++a) y[a]=y[a]/(L/.88)+.35*s[a]/(w ? w : 1);
            const double len=hypot3(y);
            for(int a=0;a<3;++a) C[3*i+a]=L*y[a]/len;
        }
        if(tur>8 && tur%3==0) {
            gevset(kis.indices,.0045);
            for(int i:kis.indices) {
                const double L=hypot3(P(C,i));
                for(int a=0;a<3;++a) C[3*i+a]=.5*C[3*i+a]-.5*L*N[3*i+a];
            }
        }
        yerles();
    }

    // Search for the greatest minimum dihedral angle around each inner node.
    std::vector<I32> cev(n);
    for(int i=0;i<4*m;++i) cev[tet[i]].push_back(i>>2);
    auto en=[&](int v) {
        double angle=180;
        for(int t:cev[v]) {
            if(tetKur(X,tet,4*t)<=1e-14) return -1.;
            angle=std::min(angle,enAci(X,tet,4*t));
        }
        return angle;
    };
    auto ac=[&](int v) {
        // An inverted cell must cross its offending plane first. At each
        // step use the face with the smallest signed height as the target.
        double best=en(v);
        V3 good=P(X,v);
        const double depth=hypot3(cik(P(X,v),P(S,kok[v])));
        const double L=depth ? depth : 1e-3;
        for(int k=0;k<40;++k) {
            double h=1e9;
            V3 normal{};
            for(int t:cev[v]) {
                const Faces faces(X,tet,4*t);
                const auto first=tet.begin()+4*t;
                const auto j=std::find(first,first+4,uint32_t(v))-first;
                const V3& g=faces.normals[j];
                const double len=hypot3(g);
                const double A=len ? len : 1e-20;
                const double H=ic(faces.e1,faces.normals[1])/A;
                if(H<h) {
                    h=H;
                    for(int a=0;a<3;++a) normal[a]=g[a]/A;
                }
            }
            const double step=std::max(.02*L,.2*L-h)*(k<20 ? 1. : .4);
            for(int a=0;a<3;++a) X[3*v+a]+=step*normal[a];
            const double quality=en(v);
            if(quality>best) {
                best=quality;
                good=P(X,v);
            }
        }
        for(int a=0;a<3;++a) X[3*v+a]=good[a];
    };
    for(int tur2=0;tur2<40;++tur2) {
        OrderedIndices d(n), ters(ns);
        for(int t=0;t<m;++t) {
            const bool inverted=tetKur(X,tet,4*t)<=1e-14;
            if(inverted) for(int k=0;k<4;++k) ters.add(kok[tet[4*t+k]]);
            if(inverted || (tur2<6 && enAci(X,tet,4*t)<10)) {
                for(int k=0;k<4;++k) {
                    const int vertex=tet[4*t+k];
                    if(kat[vertex]) d.add(vertex);
                }
            }
        }
        if(d.indices.empty() || (tur2>=6 && ters.indices.empty())) break;
        if(tur2>6 && tur2%4==3) {
            const F64 previous=S;
            gevset(ters.indices,.0045+.0001*tur2);
            for(int v=0;v<n;++v) for(int a=0;a<3;++a) {
                const int i=3*kok[v]+a;
                X[3*v+a]+=S[i]-previous[i];
            }
        }
        for(int v:d.indices) {
            // Per-node Park-Miller stream, including the first discarded
            // sample, keeps each trial independent of the other columns.
            int64_t z=1+((int64_t(kok[v])*7919+kat[v]*104729+tur2*1299709)%2147483645);
            auto ras=[&] {
                z=(z*48271)%2147483647;
                return double(z)/1073741823.5-1;
            };
            ras();
            if(en(v)<0) ac(v);
            double best=en(v);
            const double L=hypot3(cik(P(X,v),P(S,kok[v])));
            for(int k=0;k<14;++k) {
                const V3 old=P(X,v);
                const double step=.45*L*(.25+.75*std::abs(ras()));
                for(int a=0;a<3;++a) X[3*v+a]+=step*ras();
                const double quality=en(v);
                if(quality>best) best=quality;
                else for(int a=0;a<3;++a) X[3*v+a]=old[a];
            }
        }
    }
}
} // namespace nobody::tissue::mesh
