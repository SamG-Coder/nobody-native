// src/kil/yas.ts — young beard density, placement and flow in head millimetres.
namespace nobody::hair::age {

constexpr bool sakalYer(int region) {
    // src/sozlesme/kafa.ts: yanak, oluk, ustdudakderisi, cene, cenealti, boyun
    return (region >= 9 && region <= 11) || (region >= 13 && region <= 15);
}

double ceneHat(double X) {
    return -92 + 8*kis((X-24)/12,0,1) + 8*kis((X-36)/12,0,1)
        + 9*kis((X-48)/6,0,1) + 11*kis((X-54)/6,0,1) + 14*kis((X-60)/6,0,1);
}
double ceneKusak(double X, double y, double z) {
    const double d=y-ceneHat(X);
    return yum(17,4,d)*yum(-32,-16,d)*yum(-12,6,z)*(1-.68*yum(16,48,X));
}

// Returns strands/cm² and the sand-coloured fraction. Overlapping regions use
// the maximum density so there is no double band at the transition to the jaw.
std::array<double,2> sakalSik(double x, double y, double z, int region) {
    if (!sakalYer(region)) return {0,0};
    const double X=std::abs(x), d=y-ceneHat(X), orta=yum(17,6,X);
    const double biyik=150*yum(-57,-51,y)*yum(-25-.55*std::max(0.,X-12),-30-.55*std::max(0.,X-12),y)
        *yum(39,31,X)*(1-.2*yum(6,2,X))*(1+.35*std::sin(.33*X-.12*y+1.1))*(1-.35*yum(-37,-30,y));
    const double kose=120*yum(24,29,X)*yum(42,36,X)*yum(-68,-60,y)*yum(-48,-53,y);
    const double dudakalti=190*yum(17,9,X)*yum(-60,-63,y)*yum(-75,-69,y);
    const double uc=80*yum(-68,-76,y)*yum(26,18,X);
    const double yanlar=78*yum(-66,-76,y)*yum(13,23,X)*yum(50,40,X), yn=yum(26,46,X);
    const double hat=150*yum(9+5*yn,1-3*yn,d)*yum(-15-9*yn,-5,d)*(1-.3*yum(30,62,X))*(1-.68*yn);
    const double ust=105*yum(24+20*yn,7-4*yn,d)*yum(-8,0,d)*(1-.5*orta*yum(5,13,d))
        *(1-.25*yum(34,62,X))*(1-.6*yn);
    const double alt=(3.5+170*yum(-30,-9,d))*(1-.45*yum(26,40,X))*(1-.4*yn)*yum(4,-6,d)
        *std::pow(yum(-136,-108,y+12*(2*gurultu(.055*x,.055*y,.055*z,253)-1)
                                  +6*(2*gurultu(.17*x,.17*y,.17*z,254)-1)),1.2);
    const double yanak=46*yum(-20,-46,y)*yum(28,40,X)+30*yum(10,-18,y)*yum(54,64,X)*yum(38,18,z);
    const double ustte=yum(-14,-3,d);
    const double g=std::max({biyik,kose,dudakalti,uc*ustte,yanlar*ustte,hat,ust,alt,yanak*ustte})*yum(-14,2,z);
    const double soluk=std::max({.2,kose>.6*g?.6:0.,dudakalti>.6*g?.5:0.,
                                 .55*yum(-4,1,d)*yum(16,8,d)*(1-.6*yum(26,44,X))});
    return {.75*g*(1+.42*(2*gurultu(.16*x,.16*y,.16*z,251)-1)
                    +.38*(2*gurultu(.42*x,.42*y,.42*z,252)-1)),soluk};
}

// The older beard shares the same roots. Mark some inactive at age 24 without
// disturbing the order of draws or removing the underlying packed slots.
bool susar(uint32_t i, uint32_t b, double x, double y) {
    const double X=std::abs(x), d=y-ceneHat(X);
    const double h=std::sin(i*12.9898+(b%65521)*.0781+b*3.7e-7)*43758.5453;
    const double agz=yum(-64,-58,y)*yum(42,34,X);
    return h-std::floor(h)<(.3+.75*yum(8,20,d)*yum(44,34,d)+.6*yum(0,4,d)*yum(16,9,d))*(1-agz)
        *(.46-.14*yum(-12,-4,d)*yum(14,4,d)*yum(52,44,X)+.14*yum(44,54,X)+.16*yum(-8,-16,d));
}

std::array<double,2> ekSik(double x, double y) {
    const double X=std::abs(x), d=y-ceneHat(X), g=.45+1.1*gurultu(.22*x,.22*y,7.7,262);
    const double yanda=1-.45*yum(40,62,X), agz=yum(-61,-56,y)*yum(44,37,X);
    const double kenar=62*yum(7,-1,d)*yum(-15,-5,d)*yanda;
    const double on=14*yum(34,16,d)*yum(2,10,d)*(.4+.6*yum(6,18,X))*yanda;
    const double alt=58*yum(-4,-9,d)*yum(-44,-15,d);
    const double biyik=70*yum(-25-.5*std::max(0.,X-12),-30-.5*std::max(0.,X-12),y)
        *yum(-56,-49,y)*yum(38,31,X)*(.1+.9*yum(3,9,X));
    const double dudak=110*yum(14,6,X)*yum(-60,-64,y)*yum(-74,-67,y);
    return {.95*std::max({(1-agz)*std::max({kenar,on,alt}),biyik,dudak})*g,
            34*yum(-10,-18,d)*yum(-62,-30,d)*yum(66,52,X)*g};
}

V3 sakalYon(double x0, double y, double z) {
    constexpr double side[]{-45,-42,-30,-36,-19,-16,-11,14,-6,54,0,76,5,72,12,55,20,32,30,35,45,50};
    constexpr double middle[]{-40,78,-12,84,0,90,60,90};
    const double d=y-ceneHat(std::abs(x0)), x=x0-12*yum(-2,-12,d), X=std::abs(x);
    const double ust=yum(-62,-56,y)*yum(44,36,X), yan=yum(50,60,X)*yum(-10,0,d);
    const double w=yum(2,17+19*yum(1,-7,d),X);
    const double f=(1-ust)*((1-w)*parca(d,middle)+w*parca(d,side))
        +ust*(90-58*yum(2,9,X)+14*yum(22,34,X));
    const double a=((1-yan)*f+yan*100)*RAD+.5*(2*gurultu(.11*x,.11*y,.11*z,253)-1);
    return {(x<0?-1:1)*std::cos(a),-std::sin(a),yan};
}

V3 kenarYon(double x0, double y, double z, double gec, double d) {
    constexpr double edge[]{4,93,9,88,12,70,20,42};
    const V3 o=sakalYon(x0,y,z);
    const double ust=std::max(yum(-64,-58,y)*yum(44,36,std::abs(x0)),yum(14,24,d));
    if (ust>=1) return o;
    const double x=x0-12*yum(4,-8,d), X=std::abs(x), s=x<0?-1:1;
    const double g=gec*yum(32,12,X), alt=yum(-3-3*g,-11-11*g,d);
    const double a=((1-alt)*(parca(d,edge)-std::min(36.,(s<0?1.15:.5)*std::max(0.,std::abs(x0)-4))*yum(14,7,d))
        -alt*std::min(52.,1.25*X))*RAD+.55*(2*gurultu(.13*x0,.13*y,.13*z,256)-1);
    return {(1-ust)*(s*std::cos(a))+ust*o[0],(1-ust)*-std::sin(a)+ust*o[1],ust*o[2]};
}

double kenarYuk(double x, double y, double z) {
    constexpr double edgeZ[]{0,-61,8,-66,14,-70,26,-69,44,-67,50,-69,56,-71,62,-73,68,-76,74,-80,80,-84,90,-92};
    const double X=std::abs(x), c=ceneHat(X), e=c+std::min(0.,parca(z,edgeZ)-c)*yum(34,44,X);
    return y>=c?y-c:y>=e?0:(y-e)*(1-.3*yum(30,40,X));
}

V3 tegetDoldur(V3 h, V3 N) {
    const double z=-(h[0]*N[0]+h[1]*N[1])/std::max(N[2],.12);
    return {h[0],h[1],(1-h[2])*kis(z,-3,3)+.18*h[2]};
}

void Young::beard() {
    for (uint32_t i=0;i<U.size()/3;++i) {
        const auto a=3*U[3*i];
        const double x=1000*P[a], y=1000*P[a+1], z=1000*P[a+2];
        if (y>8 || y<-170 || z<-14) continue;
        const auto [sik,soluk]=sakalSik(x,y,z,kafa.bolge[U[3*i]]);
        if (sik<1) continue;
        const auto h=sakalYon(x,y,z);
        const double X=std::abs(x), d=y-ceneHat(X), kenar=yum(12,3,d)*yum(-16,-6,d);
        serp(i,sik,[&](uint32_t b,V3 N,auto yon,double boyut) {
            const double ta=.31*gs(), tb=.12*gs();
            const auto H=tegetDoldur(h,N);
            const double dik=.4*yum(16,8,X)*yum(10,16,d)*yum(42,32,d);
            const bool sus=susar(i,b,x,y);
            const double c=std::cos(ta), w=std::sin(ta);
            const bool ak=R()<soluk;
            // Order matters for the seed, including both interpolated values
            // when either endpoint weight happens to be zero.
            const double base=.45+1.15*std::pow(R(),1.6), edge=.6+1.5*std::pow(R(),1.6);
            const double L=base*(1-kenar)+kenar*edge+(R()<.07?1.3*R():0);
            const double diameter=46+46*R(), edgeD=54+46*R();
            const double D=diameter*(1-kenar)+kenar*edgeD;
            const double theta=kis(.3+.08*kenar+dik+(ak?.15:0)+.07*gs(),.12,.95);
            const double kn=-150*R(), ks=230*gs();
            const int m=sus?2:3;
            S.push_back({m,{i,b,yon({c*H[0]-w*H[1],w*H[0]+c*H[1],H[2]+tb}),yari(theta,0),
                yari(L*(ak?1.2:1),D*(ak?.9:1)*(1-.25*yum(1.8,3.2,L))/2),
                yari(kn,ks),yari(2,-.4),TUR.sakal|(m<<8)|zar(),0,yari(boyut,.04),0,sus?5u:ak?3u:2u}});
        });
    }
}

void Young::extraBeard() {
    const auto saved=R;
    R=rast(kisi.tohum+3301);
    for (uint32_t i=0;i<U.size()/3;++i) {
        const auto a=3*U[3*i];
        const double x=1000*P[a], y=1000*P[a+1], z=1000*P[a+2], X=std::abs(x);
        const int region=kafa.bolge[U[3*i]];
        if (y>-20 || y<-170 || z<-10 || !sakalYer(region)) continue;
        const auto h=sakalYon(x,y,z);
        const double s=x<0?-1:1;
        const auto density=ekSik(x,y);
        for (int ince=0;ince<2;++ince) if (density[ince]>=1) {
            serp(i,density[ince],[&](uint32_t b,V3 N,auto yon,double boyut) {
                const double t=.31*gs2(), c=std::cos(t), w=std::sin(t);
                const auto H=tegetDoldur(h,N);
                const double L=ince?.8+.9*R():.7+.95*std::pow(R(),1.3);
                const auto direction=yon({c*H[0]-w*H[1],w*H[0]+c*H[1],H[2]+.08*gs2()});
                const double theta=.32+.08*gs2()+(y>-74 && y<-58 && X<14?.25:0);
                const double radius=ince?13+7*R():27+12*R(), kn=-150*R(), ks=130*gs2();
                S.push_back({3,{i,b,direction,yari(theta,0),yari(L,radius),yari(kn,ks),
                    yari(2,-.4),TUR.sakal|(3u<<8)|zar(),0,yari(boyut,.04),0,6}});
            });
        }
        // Longer grey moustache arc, age 90 only (cluster 4).
        const double ys=52*yum(1.5,4,X)*yum(27,18,X)*yum(-23,-27,y)*yum(-52,-42,y)
            *(region==11 || region==10 ? 1:0)*(.3+1.4*gurultu(.35*x,.35*y,5.3,263));
        if (ys>=1) serp(i,ys,[&](uint32_t b,V3,auto yon,double boyut) {
            const double t=.75*gs2(), L=3+5.5*R();
            const auto direction=yon({s*(.4+.02*X)+1.4*t,-.7+.7*gs2(),.1});
            const double theta=.4+.2*R(), radius=22+12*R();
            const double kn=(-300-700*R())/L, ks=1000*1.4*gs2()/L;
            S.push_back({7,{i,b,direction,yari(theta,0),yari(L,radius),yari(kn,ks),
                yari(1.6+1.1*R(),-.02),TUR.sakal|(7u<<8)|zar(),0,yari(boyut,.03),0,4}});
        });
    }
    R=saved;
}

} // namespace nobody::hair::age
