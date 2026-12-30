// CPU skin atlas registration, ported from src/doku/basta.ts. Storage at each
// step is Float32 just as in the source, with double arithmetic between writes.
#include "basta.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace nobody::skin {
namespace {
constexpr int N = 1024, G = 256, q = N/G, M = int(ADLAR.size()), NK = M + 6;
constexpr int GX = 240, GY = 360, X0 = -120, Y0 = -215;
constexpr double h = BasYuz::mm/N;
constexpr int kafa = idx("kafa"), boyun = idx("boyun");
static_assert(kafa >= 0 && boyun >= 0);

// Under the lip paint, use the upper lip's skin. The inner surfaces have
// a different mucosa mask, independent of the surrounding region ID.
constexpr auto es = [] {
    std::array<int,BOLGELER.size()> map{};
    for (size_t i=0; i<map.size(); ++i) {
        auto name = BOLGELER[i];
        if (name == "ustdudakderisi" || name == "dudak" || name == "agizici") name = "ustdudak";
        if (name == "kafaderisi") name = "kafa";
        if (name == "kapakici") name = "gozalti";
        if (name == "burunici") name = "burunkanadi";
        if (name == "govde") name = "boyun";
        map[i] = idx(name);
    }
    return map;
}();
static_assert(std::find(es.begin(),es.end(),-1)==es.end());

double yum(double a, double b, double x) {
    const double t = std::clamp((x-a)/(b-a),0.,1.);
    return t*t*(3-2*t);
}
double length3(const V3& p) {
    // Math.hypot scales the inputs before summing their squares.
    const double m = std::max({std::abs(p[0]), std::abs(p[1]), std::abs(p[2])});
    if (!m) return 1.;
    const double x = p[0]/m, y = p[1]/m, z = p[2]/m;
    const double xy = x*x+y*y;
    return std::sqrt(xy + (z*z-((xy-x*x)-y*y))) * m;
}

// Square root of a symmetric positive definite 2x2 matrix.
V3 karekok(double a, double b, double c) {
    const double s = std::sqrt(std::max(1e-9,a*c-b*b)), t = std::sqrt(a+c+2*s);
    return {(a+s)/t,b/t,(c+s)/t};
}

template<class XCoord, class YCoord, class Emit>
void tara(const std::vector<uint32_t>& F, XCoord X, YCoord Y, int W, int H, Emit emit) {
    for (size_t t=0; t<F.size(); t+=3) {
        const auto a=F[t], b=F[t+1], c=F[t+2];
        const double ax=X(a), ay=Y(a), bx=X(b), by=Y(b), cx=X(c), cy=Y(c);
        const double d=(bx-ax)*(cy-ay)-(by-ay)*(cx-ax);
        if (std::abs(d)<1e-9) continue;
        const int x0=std::max(0,int(std::ceil(std::min({ax,bx,cx})-1e-4)));
        const int y0=std::max(0,int(std::ceil(std::min({ay,by,cy})-1e-4)));
        const double x1=std::min(W-1.,std::max({ax,bx,cx})+1e-4);
        const double y1=std::min(H-1.,std::max({ay,by,cy})+1e-4);
        for (int y=y0; y<=y1; ++y) for (int x=x0; x<=x1; ++x) {
            const double i=((bx-x)*(cy-y)-(by-y)*(cx-x))/d;
            const double j=((cx-x)*(ay-y)-(cy-y)*(ax-x))/d;
            const double k=1-i-j;
            if (i>-1e-4 && j>-1e-4 && k>-1e-4) emit(y*W+x,a,b,c,i,j,k);
        }
    }
}

// Precompute direction anchors every 4 mm in head space.
struct Directions {
    std::array<float,61*91*2> table;
    Directions() {
        for (int j=0; j<91; ++j) for (int i=0; i<61; ++i) {
            const auto d=yon(-120+4*i,-215+4*j);
            const int o=2*(j*61+i);
            table[o]=float(d[0]); table[o+1]=float(d[1]);
        }
    }
    N2 operator()(double x,double y) const {
        const double a=std::clamp((x+120)/4,0.,59.99), b=std::clamp((y+215)/4,0.,89.99);
        const int i=int(a), j=int(b), o=2*(j*61+i);
        const double f=a-i, g=b-j;
        auto at = [&](int k) {
            return (table[o+k]*(1-f)+table[o+2+k]*f)*(1-g)
                 + (table[o+122+k]*(1-f)+table[o+124+k]*f)*g;
        };
        return {at(0),at(1)};
    }
};
} // namespace

BasYuz yuzKur(const Kafa& K) {
    BasYuz yuz;
    const auto& F=K.ucgen;
    const auto& asil=K.asil;
    const auto& U=K.uv;
    const size_t nv=U.size()/2;
    if (nv==0 || U.size()!=2*nv || K.konum.size()!=3*nv || K.bolge.size()!=nv ||
        asil.size()!=nv || F.size()%3 || std::any_of(K.bolge.begin(),K.bolge.end(),
            [](uint8_t b){return b>=BOLGELER.size();})) {
        throw std::invalid_argument("yuzKur: invalid head mesh layout");
    }
    const auto invalidIndex=[nv](uint32_t i){return i>=nv;};
    if (std::any_of(F.begin(),F.end(),invalidIndex) ||
        std::any_of(asil.begin(),asil.end(),invalidIndex))
        throw std::invalid_argument("yuzKur: head vertex index out of range");
    yuz.U=U;
    yuz.bolge=K.bolge;
    auto& V=yuz.V;
    V.resize(nv*3);
    for (size_t i=0; i<V.size(); ++i) V[i]=float(double(K.konum[i])*1000);
    std::vector<float> Nk(nv*3);
    for (size_t i=0; i<F.size(); i+=3) {
        const auto a=3*F[i], b=3*F[i+1], c=3*F[i+2];
        const double x1=double(V[b])-V[a], y1=double(V[b+1])-V[a+1], z1=double(V[b+2])-V[a+2];
        const double x2=double(V[c])-V[a], y2=double(V[c+1])-V[a+1], z2=double(V[c+2])-V[a+2];
        const double nx=y1*z2-z1*y2, ny=z1*x2-x1*z2, nz=x1*y2-y1*x2;
        for (auto v : {a,b,c}) {
            const auto s=3*asil[v/3];
            Nk[s]=float(Nk[s]+nx); Nk[s+1]=float(Nk[s+1]+ny); Nk[s+2]=float(Nk[s+2]+nz);
        }
    }
    for (size_t v=0; v<nv; ++v) if (asil[v]==v) {
        const auto s=3*v;
        const double l=length3({Nk[s],Nk[s+1],Nk[s+2]});
        for (int e=0; e<3; ++e) Nk[s+e]=float(Nk[s+e]/l);
    }
    for (size_t v=0; v<nv; ++v) if (asil[v]!=v)
        for (int e=0; e<3; ++e) Nk[3*v+e]=Nk[3*asil[v]+e];
    std::vector<float> sakal(nv);
    const auto& jaw=K.maske.at("cenesakal");
    const auto& moustache=K.maske.at("biyik");
    const auto& cheek=K.maske.at("yanaksakal");
    const auto& neck=K.maske.at("boyunsakal");
    const auto& temples=K.maske.at("favori");
    for (const auto* mask : {&jaw,&moustache,&cheek,&neck,&temples})
        if (mask->size()!=nv) throw std::invalid_argument("yuzKur: head mask length mismatch");
    for (size_t v=0; v<nv; ++v)
        sakal[v]=float(std::max<double>({jaw[v],moustache[v],.55*cheek[v],.5*neck[v],temples[v]}));

    auto& R=yuz.R;
    auto& B=yuz.B;
    R.resize(7*N*N);
    B.assign(N*N,255);
    tara(F,[&](auto v){return U[2*v]*N-.5;},[&](auto v){return U[2*v+1]*N-.5;},N,N,
        [&](int o,auto a,auto b,auto c,double i,double j,double k) {
            for (int e=0; e<3; ++e) {
                R[7*o+e]=float(i*V[3*a+e]+j*V[3*b+e]+k*V[3*c+e]);
                R[7*o+3+e]=float(i*Nk[3*a+e]+j*Nk[3*b+e]+k*Nk[3*c+e]);
            }
            R[7*o+6]=float(i*sakal[a]+j*sakal[b]+k*sakal[c]);
            B[o]=K.bolge[i>j && i>k ? a : j>k ? b : c];
        });
    yuz.setupGrid();

    // Front projection at one millimetre per pixel. Keep visible exterior only.
    auto& on=yuz.on;
    on.assign(3*GX*GY,-1e9f);
    tara(F,[&](auto v){return double(V[3*v])-X0;},[&](auto v){return double(V[3*v+1])-Y0;},GX,GY,
        [&](int o,auto a,auto b,auto c,double i,double j,double k) {
            const double z=i*V[3*a+2]+j*V[3*b+2]+k*V[3*c+2];
            if (z<=on[3*o+2] || Nk[3*a+2]<.05 || yuz.icte(a)) return;
            on[3*o]=float(i*U[2*a]+j*U[2*b]+k*U[2*c]);
            on[3*o+1]=float(i*U[2*a+1]+j*U[2*b+1]+k*U[2*c+1]);
            on[3*o+2]=float(z);
        });
    for (const auto& [name,indices]: K.egri) {
        if (std::any_of(indices.begin(),indices.end(),invalidIndex))
            throw std::invalid_argument("yuzKur: curve vertex index out of range");
        auto& curve=yuz.curves[name];
        for (const auto v: indices) curve.push_back({U[2*v]*yuz.mm,U[2*v+1]*yuz.mm});
    }
    for (const auto& [name,v]: K.nokta) {
        if (invalidIndex(v)) throw std::invalid_argument("yuzKur: landmark vertex index out of range");
        yuz.landmarks.emplace(name,V3{V[3*v],V[3*v+1],V[3*v+2]});
    }
    yuz.setupLips();
    yuz.vadi=vadiBul(R,B,N,h);
    return yuz;
}

void BasYuz::setupGrid() {
    S.assign(G*G*NK,0);
    std::vector<uint8_t> dolu(G*G);
    const Directions yonT;
    for (int gy=0; gy<G; ++gy) for (int gx=0; gx<G; ++gx) {
        const int o=gy*G+gx, s=o*NK;
        double n=0, E=0, Fm=0, H=0, sk=0, m=0;
        V3 P{}, T{}, pu{}, pv{}, nr{};
        for (int y=0; y<q; ++y) for (int x=0; x<q; ++x) {
            const int X=gx*q+x, Y=gy*q+y, t=Y*N+X;
            if (B[t]==255) continue;
            ++n; ++S[s+es[B[t]]]; sk+=R[7*t+6];
            for (int e=0; e<3; ++e) {
                P[e]+=R[7*t+e]; nr[e]+=R[7*t+3+e];
            }
            if (X+1>=N || B[t+1]==255 || Y+1>=N || B[t+N]==255) continue;
            ++m;
            for (int e=0; e<3; ++e) {
                const double a=(double(R[7*(t+1)+e])-R[7*t+e])/h;
                const double b=(double(R[7*(t+N)+e])-R[7*t+e])/h;
                E+=a*a; Fm+=a*b; H+=b*b; pu[e]+=a; pv[e]+=b;
            }
        }
        if (!n || !m) continue;
        for (int k=0; k<M; ++k) S[s+k]=float(S[s+k]/n);
        dolu[o]=1;
        const auto [a11,a12,a22]=karekok(E/m,Fm/m,H/m);
        const double det=a11*a22-a12*a12;
        S[s+M]=float(a11); S[s+M+1]=float(a12); S[s+M+2]=float(a22); S[s+M+5]=float(sk/n);

        // Project the forehead and cheek anchors onto the tangent plane,
        // fading to the horizontal direction around the neck, skull and ears.
        const double nl=length3(nr), X=P[0]/n, Y=P[1]/n, Z=P[2]/n;
        const auto [c2,s2]=yonT(X,Y);
        const double th=std::atan2(s2,c2)/2, front=yum(5,45,Z)*(Y < -100 ? 0 : 1);
        const V3 yt{nr[2]/nl,0,-nr[0]/nl};
        const int sg=yt[0]*std::cos(th)<0 ? -1 : 1;
        double tu=0,tv=0;
        for (int e=0; e<3; ++e) {
            T[e]=front*(e==0 ? std::cos(th) : e==1 ? std::sin(th) : 0)+(1-front)*sg*yt[e];
            tu+=(pu[e]/m)*T[e]; tv+=(pv[e]/m)*T[e];
        }
        const double rx=(a22*tu-a12*tv)/det, ry=(a11*tv-a12*tu)/det;
        const double l2=rx*rx+ry*ry;
        S[s+M+3]=float((rx*rx-ry*ry)/(l2 ? l2 : 1));
        S[s+M+4]=float((2*rx*ry)/(l2 ? l2 : 1));
    }
    // Pad UV seams. Coverage is saved after two rings, attributes after 20.
    auto ada=dolu;
    constexpr std::array<std::array<int,2>,4> neighbours{{{1,0},{-1,0},{0,1},{0,-1}}};
    for (int r=0; r<20; ++r) {
        if (r==2) ada=dolu;
        auto d2=dolu;
        for (int y=0; y<G; ++y) for (int x=0; x<G; ++x) {
            const int o=y*G+x;
            if (dolu[o]) continue;
            int n=0;
            for (auto [i,j]: neighbours) {
                const int X=x+i,Y=y+j,p=Y*G+X;
                if (X<0 || Y<0 || X>=G || Y>=G || !dolu[p]) continue;
                ++n;
                for (int k=0; k<NK; ++k) S[o*NK+k]+=S[p*NK+k];
            }
            if (n) {
                for (int k=0; k<NK; ++k) S[o*NK+k]=float(S[o*NK+k]/double(n));
                d2[o]=1;
            }
        }
        dolu.swap(d2);
    }
    for (int o=0; o<G*G; ++o) if (!dolu[o]) {
        S[o*NK+kafa]=1;
        S[o*NK+M]=S[o*NK+M+2]=S[o*NK+M+3]=1;
    }
    std::vector<float> temp(S.size());
    for (int g=0; g<2; ++g) for (int axis=0; axis<2; ++axis) {
        std::fill(temp.begin(),temp.end(),0.f);
        for (int y=0; y<G; ++y) for (int x=0; x<G; ++x) {
            const int o=(y*G+x)*NK;
            for (int r=-1; r<=1; ++r) {
                const int p=(std::clamp(y+r*axis,0,G-1)*G+std::clamp(x+r*(1-axis),0,G-1))*NK;
                for (int k=0; k<NK; ++k) temp[o+k]=float(temp[o+k]+S[p+k]/3.);
            }
        }
        S.swap(temp);
    }
    // Retain cell records on visible skin and a 25 mm band behind the hairline.
    onc.resize(G*G);
    std::vector<int> frontier;
    std::vector<uint8_t> visited(G*G);
    for (int o=0; o<G*G; ++o) {
        double t=0;
        for (int k=0; k<M; ++k) if (k!=kafa) t+=S[o*NK+k];
        const int x=(o%G)*q+1, y=(o/G)*q+1, p=7*(y*N+x);
        t*=1-S[o*NK+boyun]*(1-yum(-25,0,R[p+2])*yum(-185,-165,R[p+1]));
        onc[o]=float(!ada[o] ? -1 : B[y*N+x]==255 ? .06*(t>.5) : t);
        if (ada[o] && onc[o]>.5 && S[o*NK+boyun]<.5) {
            visited[o]=1; frontier.push_back(o);
        }
    }
    for (int t=0; t<16; ++t) {
        std::vector<int> next;
        for (const int o: frontier) for (const int p: {o-1,o+1,o-G,o+G}) {
            if (p<0 || p>=G*G || visited[p] || !ada[p]) continue;
            visited[p]=1;
            const int n=7*((p/G*q+1)*N+p%G*q+1);
            if (S[p*NK+kafa]<.3 || R[n+2]<-30) continue;
            onc[p]=std::max(onc[p],.95f); next.push_back(p);
        }
        frontier.swap(next);
    }
}

void BasYuz::setupLips() {
    cok=egri("dudak_ust_sinir");
    const auto lower=egri("dudak_alt_sinir");
    cok.insert(cok.end(),lower.rbegin(),lower.rend());
    if (!cok.empty()) {
        bx0=bx1=cok.front()[0];
        by0=by1=cok.front()[1];
        for (const auto& [x,y]: cok) {
            bx0=std::min(bx0,x); bx1=std::max(bx1,x);
            by0=std::min(by0,y); by1=std::max(by1,y);
        }
        bx0-=8; bx1+=8; by0-=8; by1+=8;
    }
    for (auto s: {"dudak_ust_ic","dudak_alt_ic"}) {
        const auto curve=egri(s);
        icler.insert(icler.end(),curve.begin(),curve.end());
    }
}

bool BasYuz::icte(size_t v) const {
    return BOLGELER[bolge[v]].ends_with("ici");
}

double BasYuz::cek(double u, double v, int k) const {
    const double x=std::clamp(u*G-.5,0.,G-1.001), y=std::clamp(v*G-.5,0.,G-1.001);
    const int i=int(x),j=int(y),o=(j*G+i)*NK+k;
    const double a=x-i,b=y-j;
    return (S[o]*(1-a)+S[o+NK]*a)*(1-b)+(S[o+G*NK]*(1-a)+S[o+(G+1)*NK]*a)*b;
}

Weights BasYuz::agirlik(double u, double v) const {
    Weights w;
    for (int k=0; k<M; ++k) w[k]=cek(u,v,k);
    return w;
}
V3 BasYuz::olcek(double u, double v) const {
    return {cek(u,v,M),cek(u,v,M+1),cek(u,v,M+2)};
}
N2 BasYuz::yonu(double u, double v) const {
    return {cek(u,v,M+3),cek(u,v,M+4)};
}
double BasYuz::sakal(double u, double v) const {
    return cek(u,v,M+5);
}
double BasYuz::oncelik(double u, double v) const {
    return onc[std::clamp(int(v*G),0,G-1)*G+std::clamp(int(u*G),0,G-1)];
}
N2 BasYuz::konum(double u, double v) const {
    const int o=7*(std::clamp(int(v*N),0,N-1)*N+std::clamp(int(u*N),0,N-1));
    return {R[o],R[o+1]};
}

N2 BasYuz::uv(double x, double y) const {
    const double fx=x-X0,fy=y-Y0;
    const int i=int(std::floor(fx)), j=int(std::floor(fy));
    double w=0,u=0,v=0;
    for (int r=0; r<2; ++r) for (int p=0; p<2; ++p) {
        const int X=i+p,Y=j+r,o=3*(Y*GX+X);
        if (X<0 || Y<0 || X>=GX || Y>=GY || on[o+2]<-1e8) continue;
        const double g=std::abs(1-p-(fx-i))*std::abs(1-r-(fy-j))+1e-6;
        w+=g; u+=g*on[o]; v+=g*on[o+1];
    }
    return w>0 ? N2{u/w,v/w} : N2{-9,-9};
}

double BasYuz::dudak(double u, double v) const {
    const double x=u*mm,y=v*mm;
    if (cok.empty() || x<bx0 || x>bx1 || y<by0 || y>by1) return -8;
    double en=64;
    bool inside=false;
    for (size_t i=0,j=cok.size()-1; i<cok.size(); j=i++) {
        const auto [ax,ay]=cok[j];
        const auto [bx,by]=cok[i];
        const double ex=bx-ax, ey=by-ay, l2=ex*ex+ey*ey;
        const double t=std::clamp(((x-ax)*ex+(y-ay)*ey)/(l2 ? l2 : 1.),0.,1.);
        const double dx=x-ax-t*ex, dy=y-ay-t*ey;
        en=std::min(en,dx*dx+dy*dy);
        if ((ay>y)!=(by>y) && x<ax+((y-ay)/(by-ay))*ex) inside=!inside;
    }
    return (inside ? 1 : -1)*std::sqrt(en);
}
double BasYuz::islak(double u, double v) const {
    const double x=u*mm,y=v*mm;
    if (x<bx0 || x>bx1 || y<by0 || y>by1) return 8;
    double en=64;
    for (const auto& p:icler) {
        const double dx=p[0]-x,dy=p[1]-y;
        en=std::min(en,dx*dx+dy*dy);
    }
    return std::sqrt(en);
}
V3 BasYuz::yer(double u, double v) const {
    const int X=std::clamp(int(u*N),0,N-1),Y=std::clamp(int(v*N),0,N-1);
    for (int r=0; r<7; ++r) for (int j=-r; j<=r; ++j) {
        const int step=std::abs(j)==r ? 1 : 2*r;
        for (int i=-r; i<=r; i+=step) {
            const int x=X+i,y=Y+j,o=y*N+x;
            if (x>=0 && y>=0 && x<N && y<N && B[o]!=255)
                return {R[7*o],R[7*o+1],R[7*o+2]};
        }
    }
    return {u*mm,v*mm,0};
}
double BasYuz::ic(double u, double v) const {
    const int X=int(std::floor(u*N-.5)),Y=int(std::floor(v*N-.5));
    int n=0, t=0;
    for (int j=-1; j<3; ++j) for (int i=-1; i<3; ++i) {
        const int o=std::clamp(Y+j,0,N-1)*N+std::clamp(X+i,0,N-1);
        if (B[o]!=255) {
            ++n;
            const auto region=BOLGELER[B[o]];
            t+=region=="kapakici" || region=="agizici";
        }
    }
    return n ? double(t)/n : 0.;
}
N2 BasYuz::uv3(const V3& p) const {
    double en=1e9;
    size_t y=0;
    for (size_t v=0; v<V.size()/3; ++v) {
        const double dx=V[3*v]-p[0],dy=V[3*v+1]-p[1],dz=V[3*v+2]-p[2];
        const double d=dx*dx+dy*dy+dz*dz;
        if (d<en && !icte(v)) { en=d; y=v; }
    }
    return {U[2*y]*mm,U[2*y+1]*mm};
}
std::vector<N2> BasYuz::egri(std::string_view ad) const {
    const auto it=curves.find(ad);
    return it!=curves.end() ? it->second : std::vector<N2>{};
}
std::optional<V3> BasYuz::nokta(std::string_view ad) const {
    const auto it=landmarks.find(ad);
    if (it==landmarks.end()) return {};
    return it->second;
}
} // namespace nobody::skin
