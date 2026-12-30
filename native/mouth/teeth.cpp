// Tooth-by-tooth construction from src/agiz/dis.ts. In the tooth frame x is
// distal, o is outward, and h grows from the biting edge towards the root.
#include "oral.hpp"

namespace nobody::mouth {
namespace {

Tur posterior(double W,double L,double BL,double Wc,double c,V2 n,double torque,
              double tilt,double slope,std::vector<V3> peaks) {
    V6 oB{0.74,0.92,1,0.97,0.9,0.74},oL{0.7,0.95,1,0.95,0.88,0.72};
    for(auto& d:oB) d=d*BL/2;
    for(auto& d:oL) d=d*BL/2;
    return {W,L,oB,oL,Wc,{0.30,c},{0,0},n,torque,tilt,0,slope,std::move(peaks)};
}

const Tur UST[7]{
    {8.9,9.6, {0.8,1.85,2.6,2.95,2.8,2.2},{0.8,1.25,2.2,3.7,3.8,3.3},
        0.79,{0.24,0.32},{0.6,0.95},{4.6,2.9},11,3},
    {6.8,8.5, {0.7,1.65,2.3,2.6,2.45,1.9},{0.7,1.15,2.0,3.3,3.4,2.9},
        0.77,{0.28,0.4},{0.8,1.3},{3.9,2.5},9,6},
    {8.0,9.7, {1.1,2.5,3.35,3.7,3.5,2.9},{1.1,2.,3.2,4.2,4.2,3.7},
        0.77,{0.32,0.44},{0.9,1.3},{2.5,2.15},2,8,0.92},
    posterior(7.1,7.6,9.2,0.72,0.34,{2.2,2.2},-5,2,0.6,{{0,0.62,0},{-0.1,-0.6,0.9}}),
    posterior(6.8,7.3,9.2,0.74,0.34,{2.2,2.2},-6,1,0.52,{{0,0.6,0.1},{-0.05,-0.6,0.5}}),
    posterior(10.2,7.1,11.2,0.8,0.34,{2.9,2.5},-8,0,0.55,
        {{-0.45,0.6,0},{0.45,0.58,0.25},{-0.4,-0.56,0.1},{0.52,-0.58,0.8}}),
    posterior(9.4,7.2,11.0,0.8,0.34,{2.7,2.4},-9,-3,0.52,
        {{-0.45,0.6,0},{0.42,0.56,0.45},{-0.36,-0.55,0.2},{0.5,-0.6,1.4}})
};
const Tur ALT[7]{
    {5.1,8.,{0.52,1.3,1.85,2.3,2.35,2.0},{0.58,1.2,1.8,2.8,3.,2.7},
        0.77,{0.18,0.2},{0.45,0.55},{4.2,2.5},3,0},
    {5.5,8.2,{0.55,1.4,1.95,2.4,2.45,2.1},{0.6,1.25,1.9,2.95,3.15,2.8},
        0.77,{0.18,0.24},{0.5,0.8},{4.0,2.4},2,1},
    {7.2,9.9,{1.05,2.2,3.,3.55,3.5,2.9},{1.05,1.8,2.8,3.8,3.9,3.5},
        0.79,{0.24,0.38},{0.6,1.1},{2.5,2.1},-2,4,0.95},
    posterior(7.,7.8,7.8,0.72,0.32,{2.2,2.1},-8,2,0.58,{{0,0.42,0},{-0.1,-0.68,1.7}}),
    posterior(7.1,7.5,8.4,0.76,0.32,{2.3,2.2},-12,2,0.52,
        {{0,0.48,0},{-0.3,-0.62,0.8},{0.35,-0.62,1.1}}),
    posterior(11.,7.6,10.4,0.82,0.32,{3.,2.6},-16,3,0.52,
        {{-0.55,0.5,0.1},{0.05,0.54,0.15},{0.66,0.42,0.7},{-0.42,-0.6,0},{0.4,-0.6,0.1}}),
    posterior(10.4,7.0,10.2,0.82,0.32,{3.,2.6},-18,5,0.5,
        {{-0.45,0.52,0.1},{0.45,0.52,0.25},{-0.42,-0.58,0},{0.42,-0.58,0.2}})
};

double sq(double x) { return x*x; }
double fourth(double x) { return sq(sq(x)); }

// Non-uniform Catmull-Rom interpolation along the crown.
double ara(const V6& y,double u) {
    constexpr V6 U{0,0.3,0.6,0.85,1,1.4};
    if(u<=0) return y[0];
    if(u>=1.4) return y[5]-(u-1.4)*1.2;
    int i=0;
    while(i<4 && u>U[i+1]) ++i;
    double h=U[i+1]-U[i],t=(u-U[i])/h,t2=t*t,t3=t2*t;
    auto m=[&](int j) {
        int a=std::max(j-1,0),b=std::min(j+1,5);
        return (y[b]-y[a])/(U[b]-U[a]);
    };
    return (2*t3-3*t2+1)*y[i]+(t3-2*t2+t)*h*m(i)
        +(3*t2-2*t3)*y[i+1]+(t3-t2)*h*m(i+1);
}

std::array<double,5> kesit(const Dis& d,double h) {
    auto& t=d.tur;
    double k=d.olc,L=t.L*k,H=h+d.asin,u=H/L,half=t.W*k/2,c=half*t.Wc;
    bool molar=!t.tepe.empty();
    auto width=[&](int j) {
        double hc=t.hc[j]*L,hs=hc+degme(d)*L,r=t.r[j]*k*d.kose,w=half;
        if(H>hs) w-=(half-c)*std::pow(std::min(1.35,(H-hs)/(L-hs)),molar?1.7:d.ust?1.45:1.15);
        else if(H<=hc) w-=(molar?0.1:0.035)*half*sq(1-H/hc);
        if(h<r) w-=r-std::sqrt(std::max(0.,r*r-sq(r-h)));
        return std::max(0.4,w);
    };
    return {width(0),width(1),std::max(0.35,ara(t.oB,u)*k),std::max(0.35,ara(t.oL,u)*k),
        kar(t.n[0],t.n[1],std::pow(std::clamp(u,0.,1.),0.7))};
}

double ustYuz(const Dis& d,double x,double o,const AgizKisi& k,double* groove=nullptr) {
    const auto& t=d.tur;
    double w=t.W*d.olc/2;
    if(t.tepe.empty()) {
        if(t.sivri) {
            double xx=x+0.06*w,s=0.62*t.sivri*(1-0.45*k.duz);
            return std::sqrt(sq(s*xx)+0.35+0.5*k.duz)-std::sqrt(0.35+0.5*k.duz);
        }
        double chip=d.kirik[2]?d.kirik[1]*std::exp(-fourth((x-d.kirik[0])/d.kirik[2])):0;
        return d.egik*x+chip+0.03*std::sin(1.7*x+d.tohum)
            +k.duz*(0.05*std::sin(1.1*x+3.9*d.tohum)+0.02*std::sin(3.3*x+2.3*d.tohum))
            +0.28*(1-k.duz)*fourth(x/w)*0.6;
    }
    double b=t.oB[2]*d.olc,eg=t.egim*(1-0.35*k.duz),en=9,en2=9;
    for(auto [a,c,h0]:t.tepe) {
        double dd=std::hypot(x-a*w,o-c*b);
        double h=h0*(1-0.5*k.duz)+eg*(std::sqrt(dd*dd+0.5+0.9*k.duz)-std::sqrt(0.5+0.9*k.duz));
        if(h<en) { en2=en; en=h; } else if(h<en2) en2=h;
    }
    double oluk=std::exp(-sq((en2-en)/0.42));
    if(groove) *groove=oluk;
    return std::min(2.6,en+0.2*oluk);
}

double icinde(const Dis& d,double x,double o,double h) {
    if(h<0||h>d.gorunen+1||std::abs(x)>d.tur.W*0.56||
        o>d.tur.oB[3]*1.08+0.3||-o>d.tur.oL[4]*1.15+0.3) return -1;
    auto [a,b,c,e,n]=kesit(d,h);
    double w=x<0?a:b,q=o<0?e:c;
    double F=std::pow(std::pow(std::abs(x/w),n)+std::pow(std::abs(o/q),n),1/n);
    return (1-F)*std::min(w,q);
}

V3 don(const Dis& d,double x,double o,double h) {
    V3 p;
    for(int a=0;a<3;++a) p[a]=d.p[a]+x*d.X[a]+o*d.O[a]+h*d.H[a];
    return p;
}
V3 tersi(const Dis& d,const V3& p) {
    auto dot=[&](const V3& b) {
        return (p[0]-d.p[0])*b[0]+(p[1]-d.p[1])*b[1]+(p[2]-d.p[2])*b[2];
    };
    return {dot(d.X),dot(d.O),dot(d.H)};
}
double signedPower(double v,double n) {
    return std::copysign(std::pow(std::abs(v),2/n),v);
}
std::vector<V3> ornekler(const Dis& d,const AgizKisi& k,int side) {
    std::vector<V3> l;
    int M=side?9:36;
    for(double h=0.4;h<d.gorunen;h+=side?0.9:0.55) {
        auto [a,b,c,e,n]=kesit(d,h);
        for(int i=0;i<M;++i) {
            double f=side?(side>0?0:pi)+(double(i)/(M-1)-0.5)*2.4:double(i)/M*2*pi;
            double cs=std::cos(f),sn=std::sin(f);
            double x=signedPower(cs,n)*(cs<0?a:b),o=signedPower(sn,n)*(sn<0?e:c);
            l.push_back(don(d,x,o,h+(h<3?ustYuz(d,x,o,k)*(1-h/3):0)));
        }
    }
    return l;
}
double derin(const std::vector<V3>& P,const Dis& q) {
    double en=-1;
    for(auto& v:P) {
        auto [x,o,h]=tersi(q,v);
        en=std::max(en,icinde(q,x,o,h));
    }
    return en;
}

void yerlestir(Dis& d,const Yay& y,double turn,double torque,double tilt) {
    auto [cx,cz,tx,tz,nx,nz]=y.yer(d.yan*d.s);
    V3 T{tx*d.yan,0,tz*d.yan},N{nx,0,nz},U{0,d.ust?1.:-1.,0};
    auto kat=[](const V3& a,double g,const V3& b) {
        double p=std::cos(g*pi/180),q=std::sin(g*pi/180);
        return V3{a[0]*p+b[0]*q,a[1]*p+b[1]*q,a[2]*p+b[2]*q};
    };
    V3 X=kat(T,turn,N),O=kat(N,-turn,T),H=kat(U,-torque,O);
    d.O=kat(O,torque,U);
    d.X=kat(X,-tilt,H);
    d.H=kat(H,tilt,X);
    d.p={cx+nx*d.kay,y.occ(cz)+U[1]*d.yuk,cz+nz*d.kay};
}
} // namespace

std::vector<Dis> disler(const AgizKisi& k,const Yay& upper,const Yay& lower) {
    std::vector<Dis> teeth;
    teeth.reserve(28);
    for(bool ust:{true,false}) for(int yan:{1,-1}) for(int i=0;i<7;++i) {
        bool left=yan>0,on=i<3;
        auto r2=zar(k.tohum*57+(ust?0:2000)+(left?0:200)+i*11+3);
        auto r=zar(k.tohum*31+(ust?0:1000)+(left?0:100)+i*7+5);
        const Tur& tur=(ust?UST:ALT)[i];
        auto& y=ust?upper:lower;
        Dis d{};
        d.no=(ust?0:14)+(left?0:7)+i;
        d.ust=ust; d.yan=yan; d.sira=i; d.tur=tur;
        const double olc=d.olc=k.olcek*(1+(on?0.030:0.014)*std::clamp(r.n(),-1.8,1.8));
        d.asin=on?k.asinma*(ust?V3{1,0.85,1}:V3{0.8,0.75,0.95})[i]*(1+0.12*r.n()):0.35*k.asinma;
        d.tac=tur.L*olc-d.asin;
        d.gorunen=d.tac+k.cekilme*(0.55+0.5*r()+(!ust&&on?0.35:0)+(i==2?0.3:0));
        const double levels[2][7]={{left?0.:0.08,left?0.12:0.02,-0.12,0.1,0.1,0,0},
                                   {0,0.62,0.12,0.35,0.45,0.4,0.4}};
        d.yuk=levels[ust][i]+r.n()*(on?kar(0.05,ust&&i==0?0.07:0.10,k.duz):0.08)
             +(ust&&on&&i?0.18*r2():0);
        d.kose=kar(1.65,1.15,k.duz)*(on?1+0.35*(r2()-0.35):1);
        d.tohum=10*r();
        d.egik=kar(0.012,ust?0.022:0.035,k.duz)*r.n();
        d.lob=0.006+0.014*r();
        if(ust&&i==0&&yan==(k.tohum%2?-1:1)&&k.duz>0.4)
            d.kirik={tur.W*olc*0.31,0.07,0.85};

        double cap=0;
        if(i<2) cap=k.capras*(ust?V2{0.12,-0.30}[i]*(left?1.:0.35):
                                        (left?V2{0.34,-0.46}:V2{-0.36,0.20})[i]);
        else if(i==2) cap=(ust?(left?0.28:0.05):-0.62)-0.1*k.capras;
        else if(ust&&i==3) cap=-0.65;
        else if(ust&&i==4) cap=-0.2;
        d.kay=cap+0.12*r.n()+(on&&ust?0.24*(r2()-0.5)+V3{-0.05,0.14,0}[i]:0);

        // Sequence the same random calls as JavaScript, including conditional draws.
        double ang=i<2&&!ust?(left?V2{1.8,-1.5}:V2{-1.2,2.0})[i]
                    :i==0&&ust?(left?-0.7:1.2):i==1&&ust?(left?-1.1:0.5):0.35*r.n();
        double turn=ang*k.donme*(ust?0.62:1)+0.8*r.n()+(on?3.6*(r2()-0.5):0);
        double torque=tur.tork+1.3*r.n()+(on?(ust?-1.5:1.)*r2():0);
        double tilt=tur.yat+1.2*r.n()+(on?(ust?2.0:1.4)*(r2()-0.5):0);
        auto placeAt=[&](double s) { d.s=s; yerlestir(d,y,turn,torque,tilt); };
        const Dis* prev=i?&teeth.back():!left?&teeth[ust?0:14]:nullptr;
        double gap=i==0?(ust?-0.03:k.aralik)
                        :ust||i>2?(ust?-0.03:0.01)+(i>3?0.05:0.02)*r():0.015*r();
        if(!prev) placeAt(tur.W*olc/2+gap/2);
        else {
            double t=i?prev->s+(prev->tur.W+tur.W)/2*olc:tur.W*olc/2;
            double a=t-1.6,b=t+1.;
            auto O=ornekler(*prev,k,i?1:-1);
            for(int j=0;j<8;++j) {
                double m=(a+b)/2;
                placeAt(m);
                if(derin(O,d)>0.02||derin(ornekler(d,k,-1),*prev)>0.02) a=m;
                else b=m;
            }
            placeAt(b+gap+0.01);
        }
        if(i<2) d.egik=-0.92*d.X[1]/d.H[1]+0.35*d.egik;
        teeth.push_back(std::move(d));
    }
    return teeth;
}

void disAg(Yigin& Y,const Dis& d,const AgizKisi& k) {
    bool on=d.tur.tepe.empty();
    int C=on?12:9,N=4*C,side=on?16:10;
    double rr=on?0.2:0.55,last=d.gorunen+1.7;
    struct Ring { double h,offset,s; };
    std::vector<Ring> rings;
    for(int i=side;i>=1;--i) rings.push_back({rr+(last-rr)*std::pow(double(i)/side,1.15),0,1});
    for(double a:{90.,62.,34.,0.})
        rings.push_back({rr*(1-std::cos(a*pi/180)),rr*(1-std::sin(a*pi/180)),1});
    if(on) for(double s:{0.8,0.5,0.2,0.}) rings.push_back({0,rr,s});
    else for(double s:{0.93,0.84,0.74,0.63,0.52,0.41,0.3,0.19,0.09,0.}) rings.push_back({0,rr,s});

    // Equal arc length samples on each quadrant of the superellipse.
    std::vector<V2> H;
    H.reserve(rings.size()*N);
    for(auto [h,ic,s]:rings) {
        auto [a,b,c,e,n]=kesit(d,h);
        for(int q=0;q<4;++q) {
            constexpr int M=24;
            double w=(q==0||q==3?b:a)-ic,o=(q<2?c:e)-ic;
            V2 R[M+1];
            double l[M+1]{};
            for(int i=0;i<=M;++i) {
                double f=(q+double(i)/M)*pi/2;
                R[i]={signedPower(std::cos(f),n)*w,signedPower(std::sin(f),n)*o};
                if(i) l[i]=l[i-1]+std::hypot(R[i][0]-R[i-1][0],R[i][1]-R[i-1][1]);
            }
            int g=0;
            for(int i=0;i<C;++i) {
                double t=double(i)/C*l[M];
                while(g<M-1&&l[g+1]<t) ++g;
                double dl=l[g+1]-l[g],u=(t-l[g])/(dl?dl:1.);
                H.push_back({kar(R[g][0],R[g+1][0],u)*s,kar(R[g][1],R[g+1][1],u)*s});
            }
        }
    }

    double half=d.tur.W*d.olc/2;
    Y.izgara(int(rings.size()),N,true,[&](int i,int j) {
        auto [x,o0]=H[i*N+j];
        double h=rings[i].h,s=rings[i].s;
        double lingual=on&&d.ust?std::min(1.3,(d.sira==2?0.6:0.25)*std::max(0.,0.3*d.tur.oB[0]*d.olc-o0)):0;
        double groove=0;
        double face=ustYuz(d,x,o0,k,&groove)+lingual;
        if(on||s==1) groove=0;
        double xn=x/half,u=(h+d.asin)/(d.tur.L*d.olc),o=o0;
        if(on&&o0>0&&s==1&&h>rr)
            o+=d.lob*(std::cos(xn*9.6)-0.4)*std::max(0.,1-xn*xn)*(1-yum(0.45,0.95,u))
              +0.05*std::sin(5*u+d.tohum)*(1-xn*xn);
        double hy=h+face*(h<4?std::pow(1-h/4,1.5):0)+(on?0.16*k.duz*(1-s*s):0);
        double dc=std::max(0.,half-std::abs(x)),lateral=std::min(1.,std::abs(xn)*1.3)*(1-0.6*std::exp(-h/0.5));
        double occlusion=kar(1,1-(d.ust?0.50:0.38)*std::exp(-dc/0.3),lateral*lateral)
            *kar(0.55,1,yum(-0.6,1.3,d.gorunen-h))*(1-0.12*groove);
        return Sample{don(d,x,o,hy),d.ust?0.:1.,{xn,h-groove,double(d.no),occlusion},{1-s,d.tac,d.gorunen,dc}};
    },Type::dis,(d.yan>0)==d.ust);
}
} // namespace nobody::mouth
