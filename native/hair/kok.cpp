#include "hair.hpp"
#include "yon.hpp"
#include <bit>
#include <limits>

namespace nobody::hair {

// ECMAScript Float16Array rounds directly from double, ties to even. Using
// binary32 as an intermediate changes some values very near a rounding tie.
uint16_t packHalf(double x) {
    const uint64_t bits=std::bit_cast<uint64_t>(x);
    const unsigned sign=unsigned(bits>>48)&0x8000;
    const int exponent=int((bits>>52)&2047)-1023;
    const uint64_t fraction=bits&0xfffffffffffffull;
    if(exponent>15) return uint16_t(sign | ((exponent==1024 && fraction)?0x7e00:0x7c00));
    if(exponent < -25) return uint16_t(sign);
    const int shift=42+std::max(0,-14-exponent);
    const uint64_t v=fraction | (1ull<<52);
    const auto rounded=(v+((1ull<<(shift-1))-1)+((v>>shift)&1))>>shift;
    return uint16_t(sign | ((std::max(0,exponent+14)<<10)+rounded));
}
double unpackHalf(uint16_t h) {
    const int e=(h>>10)&31, f=h&1023;
    const double x = !e ? f*0x1p-24 :
        e==31 ? (f ? std::numeric_limits<double>::quiet_NaN() : std::numeric_limits<double>::infinity()) :
        std::bit_cast<double>((uint64_t(e+1008)<<52) | (uint64_t(f)<<42));
    return (h&0x8000)?-x:x;
}
uint32_t sn(double x,double y) {
    const auto pack=[](double a){ return uint32_t(int(std::floor(kis(a,-1,1)*32767+.5))) & 65535; };
    return pack(x)|(pack(y)<<16);
}
uint32_t un(double x,double y) {
    const auto pack=[](double a){ return uint32_t(kis(a,0,1)*65535+.5); };
    return pack(x)|(pack(y)<<16);
}

double gurultu(double x,double y,double z,uint32_t t) {
    const int X=int(std::floor(x)), Y=int(std::floor(y)), Z=int(std::floor(z));
    const auto smooth=[](double a){ return a*a*(3-2*a); };
    const double u=smooth(x-X),v=smooth(y-Y),w=smooth(z-Z);
    auto karma=[t](uint32_t a,uint32_t b,uint32_t c) {
        uint32_t h=a*374761393u ^ b*668265263u ^ c*2147483647u ^ t*1274126177u;
        h=(h^(h>>13))*1103515245u;
        return (h^(h>>16))/4294967296.;
    };
    auto layer=[&](int k) {
        const double p=karma(X,Y,k), q=karma(X+1,Y,k), r=karma(X,Y+1,k), s=karma(X+1,Y+1,k);
        const double e=p+u*(q-p);
        return e+v*(r+u*(s-r)-e);
    };
    const double e=layer(Z);
    return e+w*(layer(Z+1)-e);
}
V3 tutamOrta(double x,double y,double z) {
    constexpr double step=.0036;
    const int a0=int(std::floor(x/step-.5)), b0=int(std::floor(y/step-.5)), c0=int(std::floor(z/step-.5));
    V3 centre{};
    double best=1e9;
    for(int i=0;i<8;++i) {
        const int a=a0+(i&1), b=b0+((i>>1)&1), c=c0+(i>>2);
        uint32_t h=a*73856093u ^ b*19349663u ^ c*83492791u;
        h=(h^(h>>13))*1274126177u;
        h^=h>>16;
        auto axis=[&](int k,int s){return (k+.5+.7*(((h>>s)&1023)/1023.-.5))*step;};
        const V3 offset{axis(a,0)-x,axis(b,10)-y,axis(c,20)-z};
        double d=ic(offset,offset);
        if(d<best) {best=d; centre=offset;}
    }
    return centre;
}

std::vector<double> normaller(const Kafa& kafa) {
    const auto& P=kafa.konum;
    const auto& U=kafa.ucgen;
    const auto& asil=kafa.asil;
    auto original=[&](int v){ return asil.empty()?v:int(asil[v]); };
    auto vertex=[&](int v) -> V3 {return {P[3*v],P[3*v+1],P[3*v+2]};};
    // Normal accumulation is rounded to float after *each* triangle.
    std::vector<float> N(P.size());
    for(size_t j=0;j<U.size();j+=3) {
        V3 a=vertex(U[j]), n=capraz(vertex(U[j+1])-a,vertex(U[j+2])-a);
        for(int e=0;e<3;++e) {
            int o=3*original(U[j+e]);
            for(int k=0;k<3;++k) N[o+k]=float(N[o+k]+n[k]);
        }
    }
    for(int i=0;i<int(N.size());i+=3) {
        const int s=3*original(i/3);
        if(i!=s) { for(int j=0;j<3;++j) N[i+j]=N[s+j]; }
        else {
            double l=std::hypot(double(N[i]),double(N[i+1]),double(N[i+2]));
            if(l) for(int j=0;j<3;++j) N[i+j]=float(N[i+j]/l);
        }
    }
    return {N.begin(),N.end()};
}
Batch::Batch(const Kafa& k, Kisi person, bool scalp):
    kafa(k),kisi(person),SAC_(scalp),U(k.ucgen),P(k.konum.begin(),k.konum.end()),nor(normaller(k)),
    nU(int(U.size()/3)),nV(int(P.size()/3)),Z0(rast(kisi.tohum+(scalp?0:7001))),
    ton(kis(.0125*(kisi.yas-58),-.6,.35)),sacK(SAC),sakK(SAKAL) {
    const int count=scalp?150000:60000;
    V.reserve(count*KELIME); kB.reserve(2*count); kS.reserve(4*count);
}
double Batch::gauss() {
    if(varmi) {varmi=false; return yedek;}
    const double r=std::sqrt(-2*std::log(1-R())), a=2*std::numbers::pi*R();
    yedek=r*std::sin(a); varmi=true;
    return r*std::cos(a);
}
void Batch::zarKur(int n,double y) {
    Z0=rast(kisi.tohum+7001u+n*0x6d2b79f5u);
    yedek=y; varmi=(y!=0);
}

// Store strand direction as signed coefficients of the two triangle edges.
// The shader recovers it in the deformed triangle, keeping the root attached.
void Batch::telS(int i,double b1,double b2,double Nx,double Ny,double Nz,double yx,double yy,double yz,
                 double teta,double kaldir,double L,double d,double kn,double ks,int ak,int tur,
                 int nokta,double nd,std::optional<Palette> koyu) {
    const V3 p=kose(U[3*i]), e=kose(U[3*i+1])-p, f=kose(U[3*i+2])-p;
    const V3 N{Nx,Ny,Nz}, dir{yx,yy,yz}, h=dir-ic(dir,N)*N;
    const double a=ic(e,e), b=ic(e,f), c=ic(f,f), det=a*c-b*b;
    const double D=det?det:1e-30, x=ic(h,e), y=ic(h,f);
    const double u=(c*x-b*y)/D, v=(a*y-b*x)/D;
    const double m=std::max(std::abs(u),std::abs(v));
    const auto& q=SACAYAR;
    const bool ara=!ak && !koyu && R()<q.ara*araPay;
    const auto& Ce=ara?q.araCe:q.koyu;
    const auto& Ne=ara?q.araN:q.notr;
    const auto C=koyu.value_or(Palette{Ce[0],Ce[1],Ne[0],Ne[1]});
    double ce,cp;
    if(ak && tur) {
        ce=.005+.03*R();
        cp=.015+.065*R();
    } else if(ak) {
        ce=(q.akCe[0]+q.akCe[1]*R())*(1-.4*gri)*(1-SOLYAN.ak*sy_);
        cp=(1-gri)*(1-SOLYAN.sari*sy_)*(BOYA.akSac[0]+BOYA.akSac[1]*R());
        cp-=gri*(.05+.08*R()+.13*onde);
    } else {
        ce=(C[0]+C[1]*R())*(ara||koyu?1:koyuluk);
        cp=-(C[2]+C[3]*R())*(ara||koyu?1:koyulukN);
    }
    const int o=nT*KELIME, j=2*o;
    V.resize(o+KELIME);
    V[o]=i;
    V[o+1]=un(b1,b2);
    V[o+2]=sn(u/(m?m:1),v/(m?m:1));
    Vh[j+6]=teta*RAD; Vh[j+7]=kaldir;
    Vh[j+8]=L; Vh[j+9]=d/2;
    Vh[j+10]=kn; Vh[j+11]=ks;
    Vh[j+12]=ce; Vh[j+13]=cp;
    Vh[j+18]=std::sqrt(std::sqrt(D))*1000; Vh[j+19]=nd;
    // Rejected hairs may rewind nT. The next write must reuse the slot in
    // every parallel buffer, including its barycentrics and shape metadata.
    kB.resize(2*nT+2);
    kS.resize(4*nT+4);
    kB[2*nT]=float(b1); kB[2*nT+1]=float(b2);
    kS[4*nT]=uint8_t(tur);
    kS[4*nT+1]=uint8_t(int(std::min(255.,std::floor(d+.5))));
    kS[4*nT+2]=uint8_t(ak); kS[4*nT+3]=uint8_t(nokta);
    ++nT;
}
}
