#include "ag_impl.hpp"

namespace nobody::tissue::mesh {
namespace {
bool disMi(double x,double y,double z,V3 n) {
    const double p=x/36,q=std::max(0.,z-48)/43.5,r=hypot2(p,q),a=p/36,b=q/43.5;
    double l=hypot2(a,b);
    if (!l) l=1;
    return r<.8 || (r<1.03 && (std::abs(x)<17 || std::abs(y+55)>7)
        && (n[0]*a+n[2]*b)/l>(r<.92?-.2:.2));
}
bool sabit(uint8_t b,V3 p,V3 n) {
    const auto [x,y,z]=p;
    return b==region::govde || y< -152 || (b==region::kafaderisi && (z< -34 || y>104 || (y>45 && z<8)))
        || (b==region::boyun && z< -34+.1*std::abs(x)) || (b==region::agizici && (z<38 || disMi(x,y,z,n)));
}
void addUnique(I32& neighbours,int v) {
    if (std::find(neighbours.begin(),neighbours.end(),v)==neighbours.end()) neighbours.push_back(v);
}
struct Cell { int offset; double distance; };
std::vector<Cell> cellList() {
    std::vector<Cell> cells;
    constexpr int D=7;
    auto edge=[](int a){return std::max(0,std::abs(a)-1)*HB;};
    for (int a=-D;a<=D;++a) for (int b=-D;b<=D;++b) for (int c=-D;c<=D;++c) {
        cells.push_back({a*16384+b*128+c,hypot3({edge(a),edge(b),edge(c)})});
    }
    std::stable_sort(cells.begin(),cells.end(),[](Cell a,Cell b){return a.distance<b.distance;});
    return cells;
}
}

Build::Build(const Kafa& head)
    : kafa(head),ucgen(head.fizik.ucgen),kose(head.fizik.kose),ns(int(kose.size())),
      S(3*ns),N(3*ns),alan(ns),boy(ns),C(3*ns),ilk(ns,-1),etkin(ns),katman(ns),
      tip(ns),bol(ns),kom(ns),uc(ns) {}

V3 Build::faceNormal(int t) const {
    const auto a=P(S,ucgen[t]);
    return cap(cik(P(S,ucgen[t+1]),a),cik(P(S,ucgen[t+2]),a));
}

// Jacobi relaxation of the physical skin only. Render vertices stay at their
// measured rest positions and later receive the relative displacements.
void Build::gevset(const I32& keys,double enCok) {
    U8 seen(ns);
    I32 active;
    auto add=[&](int i) {
        if (etkin[i] && !seen[i]) {
            active.push_back(i); seen[i]=1;
        }
    };
    for (int i:keys) {
        add(i);
        for (int j:kom[i]) add(j);
    }
    std::vector<V3> Y;
    Y.reserve(active.size());
    for (int i:active) {
        int count=0;
        V3 y{};
        for (int j:kom[i]) if (etkin[j]) {
            ++count;
            for (int a=0;a<3;a++) y[a]+=S[3*j+a];
        }
        if (count<4) { Y.push_back(P(S,i)); continue; }
        for (int a=0;a<3;a++) {
            int p=3*i+a;
            y[a]=S[p]+.4*(y[a]/count-S[p])-S0[p];
        }
        const double d=hypot3(y),o=d>enCok?enCok/d:1;
        for (int a=0;a<3;a++) y[a]=S0[3*i+a]+o*y[a];
        Y.push_back(y);
    }
    for (size_t j=0;j<active.size();j++)
        for (int a=0;a<3;a++) S[3*active[j]+a]=Y[j][a];
    for (int i:active) {
        V3 v{};
        for (int t:uc[i]) {
            const auto q=faceNormal(t);
            double l=hypot3(q);
            if (!l) l=1;
            for (int a=0;a<3;a++) v[a]+=q[a]/l;
        }
        double l=hypot3(v);
        if (!l) l=1;
        for (int a=0;a<3;a++) N[3*i+a]=v[a]/l;
    }
}

void Build::surface() {
    for (int i=0;i<ns;i++) {
        const int v=kose[i];
        for (int k=0;k<3;k++) S[3*i+k]=kafa.konum[3*v+k];
        bol[i]=kafa.bolge[v];
    }
    for (int t=0;t<int(ucgen.size());t+=3) {
        const V3 v=faceNormal(t);
        const double A=hypot3(v)/6;
        const int tri[]={int(ucgen[t]),int(ucgen[t+1]),int(ucgen[t+2])};
        for (int i:tri) {
            uc[i].push_back(t);
            alan[i]+=A;
            for (int k=0;k<3;k++) N[3*i+k]+=v[k];
            for (int j:tri) if (i!=j) addUnique(kom[i],j);
        }
    }
    for (int i=0;i<ns;i++) {
        const double l=hypot3(P(N,i));
        for (int k=0;k<3;k++) N[3*i+k]/=l;
    }
    RS=sablonda(kafa,S);
    for (int i=0;i<ns;i++) etkin[i]=!sabit(B(i),P(RS,i),P(N,i));
    S0=S;
    U8 bak(ns,1);
    for (int tur=0;tur<60;tur++) {
        I32 kis;
        for (int i=0;i<ns;i++) if (bak[i] && etkin[i]) {
            for (int t:uc[i]) {
                auto q=faceNormal(t);
                if (ic(q,P(N,i))<.17*std::sqrt(ic(q,q))) {
                    kis.push_back(i); break;
                }
            }
        }
        if (kis.empty()) break;
        gevset(kis,tur<40?.0025:.0045);
        std::fill(bak.begin(),bak.end(),uint8_t{0});
        for (int i:kis) for (int j:kom[i]) {
            bak[j]=1;
            for (int k:kom[j]) {
                bak[k]=1;
                for (int q:kom[k]) bak[q]=1;
            }
        }
    }
}

void Build::columns() {
    // Largest internally tangent ball. Skip nearby samples of the same
    // surface and ignore the opposite lip as the two can touch at rest.
    std::unordered_map<int,I32> h;
    for (int v:kafa.vekil.kose) {
        auto [x,y,z]=P(kafa.konum,v);
        h[hk(x,y,z)].push_back(v);
    }
    const auto cells=cellList();
    for (int i=0;i<ns;i++) if (etkin[i]) {
        const double kal=std::min(BOL[B(i)].depth/1000,B(i)==region::kulak?1.:double(kafa.kalinlik[kose[i]]));
        const V3 p=P(S,i),normal=P(N,i);
        const double ci=kafa.cene[kose[i]];
        const bool dudakta=AGIZDA(B(i));
        double r=kal/.94;
        const int base=hk(p[0],p[1],p[2]);
        bool kars=false;
        for (const Cell& cell:cells) {
            if (cell.distance>=2*r) break;
            const auto it=h.find(base+cell.offset);
            if (it==h.end()) continue;
            for (int v:it->second) {
                if (dudakta && std::abs(kafa.cene[v]-ci)>.6) continue;
                const V3 e=cik(p,P(kafa.konum,v));
                const double dot=ic(e,normal);
                if (dot<1e-5) continue;
                const double q=ic(e,e),R=q/2/dot;
                if (R<r && q>R*R) { r=R; kars=true; }
            }
        }
        boy[i]=std::max(.0004,.94*r);
        tip[i]=kars?2:1;
    }
    for (int i=0;i<ns;i++) for (int k=0;k<3;k++) C[3*i+k]=-N[3*i+k]*boy[i];
    for (int tur=0;tur<6;tur++) {
        F64 Y=C;
        for (int i=0;i<ns;i++) if (etkin[i]) {
            int count=0;
            V3 sums{};
            for (int j:kom[i]) if (etkin[j] && tip[j]==tip[i]) {
                count++;
                for (int k=0;k<3;k++) sums[k]+=C[3*j+k];
            }
            if (count<3) continue;
            for (int k=0;k<3;k++) Y[3*i+k]=.5*C[3*i+k]+.5*sums[k]/count;
        }
        C.swap(Y);
    }
    for (int i=0;i<ns;i++) if (etkin[i]) {
        const double l=hypot3(P(C,i));
        katman[i]=l<.0068?1:l<.0145?2:3;
        ilk[i]=n; n+=1+katman[i];
    }
    X.resize(3*n); kok.resize(n); kat.resize(n);
    yerles();
}

void Build::yerles() {
    constexpr double ratio[3][3]={{1},{.4,1},{.2,.55,1}};
    for (int i=0;i<ns;i++) if (etkin[i]) for (int k=0;k<=katman[i];k++) {
        const int v=ilk[i]+k;
        const double o=k?ratio[katman[i]-1][k-1]:0;
        kok[v]=i;
        kat[v]=uint8_t(k);
        for (int a=0;a<3;a++) X[3*v+a]=S[3*i+a]+o*C[3*i+a];
    }
}

void Build::tetrahedra() {
    struct Tet { int key; std::array<int,4> vertices; };
    std::vector<Tet> tl;
    auto at=[&](int i,int k){ return ilk[i]+std::min(k,int(katman[i])); };
    // Splitting prisms by sorted skin index keeps diagonals consistent
    // between neighbouring columns with different numbers of layers.
    for (int t=0;t<int(ucgen.size());t+=3) {
        const std::array<int,3> u{int(ucgen[t]),int(ucgen[t+1]),int(ucgen[t+2])};
        if (!etkin[u[0]] || !etkin[u[1]] || !etkin[u[2]]) continue;
        auto s=u;
        std::sort(s.begin(),s.end());
        const bool tek=(u[0]==s[0] && u[1]==s[1]) || (u[1]==s[0] && u[2]==s[1])
                    || (u[2]==s[0] && u[0]==s[1]);
        const int Lm=std::max({katman[s[0]],katman[s[1]],katman[s[2]]});
        for (int k=0;k<Lm;k++) {
            int U[3],D[3];
            for (int j=0;j<3;j++) { U[j]=at(s[j],k); D[j]=at(s[j],k+1); }
            for (int j=0;j<3;j++) {
                if (U[2-j]==D[2-j]) continue;
                std::array<int,4> q{U[0],j==2?D[0]:U[1],j==0?U[2]:D[1],D[2]};
                if (tek==(j!=1)) std::swap(q[1],q[2]);
                V3 p{};
                for (int v:q) for (int a=0;a<3;a++) p[a]+=X[3*v+a];
                for (double& x:p) x/=4;
                tl.push_back({morton(p),q});
            }
        }
    }
    std::stable_sort(tl.begin(),tl.end(),[](const Tet& a,const Tet& b){return a.key<b.key;});
    m=int(tl.size()); tet.reserve(4*m);
    for (const auto& t:tl) for (int v:t.vertices) tet.push_back(v);
}
} // namespace nobody::tissue::mesh

namespace nobody::tissue {
YuzAg agKur(const Kafa& kafa) {
    mesh::Build build(kafa);
    build.surface();
    build.columns();
    build.tetrahedra();
    build.optimise();
    build.material();
    return build.finish();
}
}
