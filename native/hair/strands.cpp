#include "hair.hpp"

namespace nobody::hair {
namespace {
void sonTel(HalfView f,int a,int zar) {
    const double L=f[a+8], u=((zar*157)&1023)/1023.;
    const double L1=L<.3?L:std::min(L,((zar*73)&255)/255.<.12?3.6:.45+2.5*std::pow(u,1.3));
    f[a+8]=L1;
    f[a+9]*=.65;
    const double e=std::min(1.8,std::sqrt(L/std::max(L1,.05)));
    f[a+10]*=e;
    f[a+11]*=e;
}
template<class T> void append(std::vector<T>& a,const std::vector<T>& b) {
    a.insert(a.end(),b.begin(),b.end());
}
}

Teller Batch::finish(int s0,int s1) {
    const int n0=nT;
    std::vector<uint16_t> zar(n0);
    for(int t=0;t<8;++t) for(int i=0;i<n0;++i)
        if(kS[4*i]==t && !(i>=s0 && i<s1)) zar[i]=uint16_t(R()*65536);
    extras();
    zar.resize(nT);
    for(int i=n0;i<nT;++i) zar[i]=uint16_t(R()*65536);
    for(int i=s0;i<s1;++i) zar[i]=uint16_t(R()*65536);

    int n=0,nn=0;
    int say[8]{},bas_[8]{},gor[8]{};
    for(int i=0;i<nT;++i) if(kS[4*i+3]) {
        ++n; ++say[kS[4*i]]; nn+=kS[4*i+3];
    }
    for(int i=1;i<8;++i) bas_[i]=bas_[i-1]+say[i-1];
    std::vector<int> d(n);
    for(int i=0;i<nT;++i) if(kS[4*i+3]) d[bas_[kS[4*i]]++]=i;
    // Interleave the extra patches so an LOD prefix preserves their density.
    const int t0=SAC_?0:say[TUR.sac], m=say[SAC_?TUR.sac:TUR.sakal];
    std::vector<int> l(d.begin()+t0,d.begin()+t0+m);
    auto cut=std::find_if(l.begin(),l.end(),[&](int i){return i>=(SAC_?n0:s0);});
    std::vector<int> e(cut,l.end());
    for(int i=int(e.size())-1;i>0;--i) std::swap(e[i],e[int(R()*(i+1))]);
    for(size_t p=0,a=0,b=0;p<l.size();++p)
        d[t0+p]=((p+1)*e.size())/l.size()>b?e[b++]:l[a++];

    BeardData A58{P,U,nor,V,Vh,kB,kS,kisi.tohum};
    if(!SAC_) for(int i=0;i<nT;++i) if(kS[4*i]==TUR.sakal && kS[4*i+3]) {
        boyun58(A58,i);
        arka58(A58,i);
    }
    Teller out;
    auto& kok=out.kok;
    kok.sayi=n;
    kok.uv.resize(n*2); kok.tur.resize(n); kok.cap.resize(n); kok.ak.resize(n);
    kok.ucgen.resize(n); kok.agirlik.resize(n*2);
    auto& T=out.tel;
    T.resize(n*KELIME);
    HalfView F16{T};
    out.nokta.reserve(nn);
    out.parca.reserve(nn-n);
    const auto& uv=kafa.uv;
    nn=0;
    for(int i=0;i<n;++i) {
        const int s=d[i],o=i*KELIME,so=s*KELIME,u=V[so],tur=kS[4*s],points=kS[4*s+3];
        const double b1=kB[2*s],b2=kB[2*s+1];
        std::copy_n(V.begin()+so,KELIME,T.begin()+o);
        T[o+7]=tur|(points<<8)|(uint32_t(zar[s])<<16);
        T[o+8]=nn;
        T[o+10]=un((gor[tur]++ + .5)/say[tur],0);
        if(tur==TUR.sac) T[o+10]|=sacTutam(u,b1,b2,V[so+2],Vh[2*so+6],Vh[2*so+8],zar[s])<<16;
        if(tur==TUR.sakal && kS[4*s+2]) sonTel(F16,2*o,zar[s]);
        for(int j=0;j<points;++j) {
            if(j<points-1) out.parca.push_back(nn);
            out.nokta.push_back(i|(j<<20)|(points<<26));
            ++nn;
        }
        for(int j=0;j<2;++j)
            kok.uv[2*i+j]=float((1-b1-b2)*uv[2*U[3*u]+j]+b1*uv[2*U[3*u+1]+j]+b2*uv[2*U[3*u+2]+j]);
        kok.tur[i]=uint8_t(tur);
        kok.cap[i]=kS[4*s+1]; kok.ak[i]=kS[4*s+2]; kok.ucgen[i]=u;
        kok.agirlik[2*i]=float(b1); kok.agirlik[2*i+1]=float(b2);
    }
    // The primary strand list is already copied, leaving the staging arrays
    // available for the near beard rows, exactly as in the source's V2 copy.
    if(!SAC_) {
        std::vector<int> sk;
        std::vector<Bicim> B;
        for(int i=0;i<n;++i) if(kok.tur[i]==TUR.sakal) {
            const int s=d[i];
            sk.push_back(i);
            sekil58(A58,s);
            if(kS[4*s+3]) {
                V[s*KELIME+7]=TUR.sakal|(uint32_t(zar[s])<<16);
                Bicim b{i,kS[4*s+3],{}};
                std::copy_n(V.begin()+s*KELIME,KELIME,b.k.begin());
                B.push_back(b);
            }
        }
        out.yakin=yuvala(T,sk,B,1);
    }
    return out;
}

Teller kilYari(const Kafa& kafa,Kisi kisi,bool scalp) {
    Batch b(kafa,kisi,scalp);
    b.fields();
    b.seed();
    b.grow();
    const int s0=b.nT;
    if(!scalp) b.moustache();
    const int s1=b.nT;
    if(!scalp) {
        b.brow();
        b.lashes();
        b.zarKur(927444,-.4407555039618504);
    }
    return b.finish(s0,s1);
}
Teller birlestir(Teller a,const Teller& b) {
    const int n=a.kok.sayi;
    const size_t nn=a.nokta.size(),np=a.parca.size();
    append(a.tel,b.tel); append(a.nokta,b.nokta); append(a.parca,b.parca);
    for(size_t i=n*KELIME+8;i<a.tel.size();i+=KELIME) a.tel[i]+=uint32_t(nn);
    for(size_t i=nn;i<a.nokta.size();++i) a.nokta[i]+=n;
    for(size_t i=np;i<a.parca.size();++i) a.parca[i]+=uint32_t(nn);
    a.kok.sayi+=b.kok.sayi;
    append(a.kok.uv,b.kok.uv); append(a.kok.tur,b.kok.tur); append(a.kok.cap,b.kok.cap);
    append(a.kok.ak,b.kok.ak); append(a.kok.ucgen,b.kok.ucgen); append(a.kok.agirlik,b.kok.agirlik);
    if(a.yakin.empty()) a.yakin=b.yakin;
    return a;
}
Teller kilKur(const Kafa& kafa,Kisi kisi) {
    return birlestir(kilYari(kafa,kisi,true),kilYari(kafa,kisi,false));
}
}
