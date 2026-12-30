// Startup workers for supplemental age-dependent hair (src/kil/yas.ts).
#include "internal.hpp"
#include "scalp.inc"
#include "brow.inc"
#include "lashes.inc"
#include "beard.inc"
#include "close.inc"

namespace nobody::hair::age {

// The two or three hairs in a follicle stay on the same source triangle.
uint32_t Young::kaydir(int i,uint32_t b,double x,double y) const {
    if(x==0 && y==0) return b;
    const int u=3*U[3*i];
    const auto length=[&](int v) {
        const double d=1000*std::hypot(P[v]-P[u],P[v+1]-P[u+1],P[v+2]-P[u+2]);
        return d?d:1.;
    };
    const double b1=kis((b&65535)/65535.+x/length(3*U[3*i+1]),0,1);
    const double b2=kis((b>>16)/65535.+y/length(3*U[3*i+2]),0,1);
    const double t=std::max(1.,b1+b2);
    return un(b1/t,b2/t);
}

// Region numbers follow src/sozlesme/kafa.ts. A change in the number of
// vellus hairs also shifts the shared stream used for the senior groom.
void Young::vellus() {
    constexpr double weights[23]={.8,.5,1,0,.5,0,0,0,.75,1,.5,.3,0,.5,.4,.35};
    for(uint32_t i=0;i<U.size()/3;++i) {
        const auto vertex=U[3*i];
        const auto region=kafa.bolge[vertex];
        if(region>=std::size(weights) || !weights[region]) continue;
        const int a=3*vertex;
        const double x=1000*P[a],y=1000*P[a+1],z=1000*P[a+2];
        if(y< -118||z< -20) continue;
        double inside=-20;
        if(y>40) {
            const auto edge=cizgi(x,y,z,0);
            inside=std::max(edge[0],edge[1]);
        }
        const double w=weights[region]*yum(2,-8,inside);
        if(w<=0) continue;
        const double sign=x<0?-1:1,upper=yum(30,55,y);
        serp(i,130*w,[&](uint32_t b,V3,auto yon,double size) {
            const auto direction=yon({sign*(.55+.3*upper)+.25*gs(),-.8+.7*upper+.25*gs(),-.3});
            const double angle=.3+.12*gs();
            const double length=.8+1.1*R(),radius=(3+2.3*R())/2;
            const double kn=-80-60*R(),ks=60*gs();
            S.push_back({2,{i,b,direction,yari(angle,0),yari(length,radius),yari(kn,ks),
                yari(.06,.02),TUR.sakal|(2u<<8)|zar(),0,yari(size,0),0,1}});
        });
    }
}

void Young::senior() {
    // Eight points along the long white curls, which first appear after 64.
    const auto add=[&](uint32_t i,uint32_t b,uint32_t direction,double tilt,double length,
                       double radius,double bend,double side,double size,bool dark=false) {
        const double ton=R();
        S.push_back({8,{i,b,direction,yari(tilt,0),yari(length,radius),
            yari((-1000*bend)/length,(1000*side)/length),
            dark?yari(.9+.7*ton,-.5):yari(.005+.02*ton,-.02),
            TUR.sac|(8u<<8)|zar(),0,yari(size,.01),0,4}});
    };
    for(uint32_t i=0;i<U.size()/3;++i) {
        const int a=3*U[3*i];
        const double x=1000*P[a],y=1000*P[a+1],z=1000*P[a+2];
        if(y<78||kafa.bolge[U[3*i]]==KULAK) continue;
        const double w=yum(80,108,y+(z>0?.3*z:0))*yum(-95,-70,z)*yum(66,48,std::abs(x))*yum(74,40,z);
        if(w<=0) continue;
        serp(i,11*w,[&](uint32_t b,V3,auto yon,double size) {
            const double v=R(),sk=yum(-22,-40,x),t=(std::fmod(v*61.7,1.)<.18?2.8:1.5)*(v-.5)+.35;
            const bool tall=R()<.25*(1-.4*sk);
            const double l=R(),length=tall?(5+5*l)*(1-.3*sk):1.8+2.2*std::pow(l,1.4);
            const double angle=R(),dia=R(),curl=R(),side=gs2();
            const bool dark=!tall && std::fmod(v*97.31,1.)<.5;
            add(i,b,yon({-std::cos(t),.25,std::sin(t)-.1}),
                tall?.95+.4*angle:dark?.22+.25*angle:.7+.5*angle,length,
                tall?14+11*dia:dark?23+11*dia:9+8*dia,
                tall?.45+1.5*std::pow(curl,1.5):.1+.3*curl,
                tall?.4+.5*side:.85+.4*side,size,dark);
        });
    }
    for(uint32_t i=0;i<U.size()/3;++i) {
        const int a=3*U[3*i];
        const double x=1000*P[a],y=1000*P[a+1],z=1000*P[a+2],X=std::abs(x);
        if(y<14||y>112||X<48||kafa.bolge[U[3*i]]==KULAK) continue;
        const double w=yum(48,60,X)*yum(14,34,y)*yum(-80,-50,z)*yum(26,6,z);
        if(w<=0) continue;
        serp(i,1.5*w,[&](uint32_t b,V3,auto yon,double size) {
            const double length=7+8*R();
            const auto direction=yon({0,-.5+.9*R(),-.5+.7*gs2()});
            const double angle=.7+.5*R(),radius=17+9*R(),bend=.3+.7*R(),side=1.1*gs2();
            add(i,b,direction,angle,length,radius,bend,side,size);
        });
    }
}

Teller Young::generate(bool isScalp) {
    S.reserve(isScalp?110000:80000);
    if(isScalp) scalp();
    const auto nSac=S.size();
    size_t nKas=nSac;
    if(!isScalp) {
        gencKas();
        nKas=S.size();
        // The two landmarks in the random stream preserve all downstream
        // roots after the source split eyebrows and lashes into their own PRNGs.
        for(int i=0;i<93415;++i) R();
        auto lashes=gencKirpik();
        const auto split=lashes.begin()+std::min<size_t>(105,lashes.size());
        S.insert(S.end(),lashes.begin(),split);
        for(int i=0;i<1634;++i) R();
        beard();
        vellus();
        S.insert(S.end(),split,lashes.end());
        senior();
        kasAk(false);
        extraBeard();
        kasAk(true);
    }
    Teller out;
    out.kok=T.kok;
    out.kok.sayi=int(S.size());
    out.tel.reserve(S.size()*KELIME);
    size_t points=0;
    for(const auto& row:S) points+=row.m;
    out.nokta.reserve(points);
    out.parca.reserve(points-S.size());
    for(uint32_t i=0;i<S.size();++i) {
        const auto& [m,k]=S[i];
        const auto offset=out.tel.size();
        out.tel.insert(out.tel.end(),k.begin(),k.end());
        out.tel[offset+8]=uint32_t(out.nokta.size());
        if(i<nKas || (k[7]&255)==uint32_t(TUR.sakal) || k[11]==4)
            out.tel[offset+10]=un(i<nSac||i>=nKas?R():(i-nSac+.5)/(nKas-nSac),0);
        for(int j=0;j<m;++j) {
            if(j<m-1) out.parca.push_back(uint32_t(out.nokta.size()));
            out.nokta.push_back(i|(j<<20)|(m<<26));
        }
    }
    if(!isScalp) {
        for(size_t i=nSac;i<nKas;++i) {
            const auto offset=i*KELIME;
            if((out.tel[offset+7]&255)!=uint32_t(TUR.kas)||out.tel[offset+11]==4) continue;
            const double s=unpackHalf(uint16_t(out.tel[offset+11]));
            const uint32_t a=uint32_t(std::floor(15*yum(.34,.12,s)+.5));
            if(a) out.tel[offset+8]|=(3u|(a<<3))<<21;
        }
        close(out);
    }
    return out;
}
}

namespace nobody::hair {
Teller gencTeller(const Kafa& planted,const Kisi& kisi,const Teller& t,bool scalp) {
    return age::Young(planted,kisi,t).generate(scalp);
}

int gencSac(const Teller& b) {
    int n=0;
    while(n<b.kok.sayi&&(b.tel[n*KELIME+7]&255)==uint32_t(TUR.sac)) ++n;
    return n;
}

Teller sigdir(Teller b,int yer) {
    if(int(b.parca.size())<=yer) return b;
    const int s=gencSac(b);
    int sp=0;
    for(int i=0;i<s;++i) sp+=int((b.tel[i*KELIME+7]>>8)&255)-1;
    const double pay=(double(b.parca.size())-std::max(0,yer))/std::max(1,sp)+.01;
    // Compress only the young scalp prefix, retaining the original order.
    b.nokta.clear(); b.parca.clear();
    int j=0;
    for(int i=0;i<b.kok.sayi;++i) {
        if(i<s&&std::fmod(i*.61803399,1.)<pay) continue;
        const int off=j*KELIME;
        if(j!=i) std::copy_n(b.tel.begin()+i*KELIME,KELIME,b.tel.begin()+off);
        b.tel[off+8]=uint32_t(b.nokta.size())|(b.tel[off+8]&~0x1fffffu);
        const int m=(b.tel[off+7]>>8)&255;
        for(int e=0;e<m;++e) {
            if(e<m-1) b.parca.push_back(uint32_t(b.nokta.size()));
            b.nokta.push_back(j|(e<<20)|(m<<26));
        }
        ++j;
    }
    b.tel.resize(j*KELIME);
    b.kok.sayi=j;
    return b;
}

Teller ardina(const Teller& a,const Teller* b) {
    Teller out=a;
    if(!b) return out;
    const uint32_t nn=uint32_t(a.nokta.size());
    out.tel.insert(out.tel.end(),b->tel.begin(),b->tel.end());
    for(size_t i=a.tel.size()+8;i<out.tel.size();i+=KELIME) {
        out.tel[i]+=nn;
        if(((out.tel[i]>>21)&7)==2&&out.tel[i+2]>>16)
            out.tel[i+2]+=uint32_t(a.yakin.size()/KELIME)<<16;
    }
    out.nokta.reserve(out.nokta.size()+b->nokta.size());
    out.parca.reserve(out.parca.size()+b->parca.size());
    for(auto x:b->nokta) out.nokta.push_back(x+a.kok.sayi);
    for(auto x:b->parca) out.parca.push_back(x+nn);
    out.yakin.insert(out.yakin.end(),b->yakin.begin(),b->yakin.end());
    out.kok.sayi+=b->kok.sayi;
    return out;
}
}
