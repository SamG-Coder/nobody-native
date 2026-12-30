// Young scalp roots, corresponding to src/kil/yas.ts. Distances are in mm,
// density is in hairs/cm², and the two edge coordinates travel with each root.
namespace nobody::hair::age {
double gencOnu(double x, double y) {
    return std::max(sacOnu(x,y), y>55 ? parca(y,{55,51, 60,52.6, 70,51.5, 80,49.5, 90,47, 100,44}) : 0.);
}
namespace {
constexpr double youngDensity = 285;
constexpr double singleDensity = 56;
double cizgi24(double x) {
    return parca(x,{0,94.2, 14,94.7, 28,95.7, 38,97.4, 46,97.6, 53,91, 60,73});
}
double cizgi8(double x) {
    return parca(x,{0,88.5, 16,90, 30,89.5, 40,87.5, 48,83, 56,71, 60,63});
}
double ense58(double d) {
    return parca(d,{-10,150, 10,135, 30,110, 50,70, 70,33, 90,8, 100,0});
}
double fav8z(double y) {
    return parca(y,{4,33, 8,37, 13,42.5, 20,50, 26,58, 32,66, 38,70.5, 46,72, 58,69});
}
}
double ic24(double x, double y, double z) {
    constexpr double front[] = {-60,98.5, -50,100.1, -42,101, -34,100.8, -26,97.6,
        -16,96, -6,97.7, 6,98.9, 17,98, 29,99.3, 37,101.4, 43,102, 50,101};
    constexpr double side[] = {72,61, 83,57, 93,54, 104,55};
    constexpr double left[] = {54,53, 72,55, 95,55.5, 104,56};
    const double a=y-parca(x,front), b=(x>0 ? parca(y,side) : parca(y,left))-z;
    const double h=std::max(10-std::abs(a-b),0.);
    return 9+std::max(a,b)+h*h/40;
}
namespace {
double yeni24(double x, double y, double z, double c24) {
    const double w=x<0 ? yum(54,66,y) : yum(66,78,y);
    return w ? (1-w)*c24 + w*(ic24(x,y,z)+2.2*(gurultu(.33*x,.33*y,.33*z,247)-.5)) : c24;
}
double sol8(double x, double y, double z, double c8) {
    if(x>0) return c8;
    const double X=-x, w=yum(48,58,X)*yum(62,52,y)*yum(4,14,z);
    return (1-w)*(c8-3*yum(44,56,X)*yum(62,73,y)*yum(92,82,y)) +
        w*(2.2*(fav8z(y)-z+2.4*(gurultu(.3*x,.3*y,.3*z,251)-.5))-1);
}

// Accumulate the area and already-planted strand weight in 5 mm cells.
// Every write must round to float before reading the next triangle or hair.
class LocalDensity {
    static constexpr int N=64;
    std::vector<float> area, weight;
    static int cell(double x,double y,double z) {
        return (int(std::floor(x/5))+32)+N*(int(std::floor(y/5))+32+N*(int(std::floor(z/5))+32));
    }
public:
    LocalDensity(const std::vector<double>& P, const std::vector<uint32_t>& U, const Teller& T)
        :area(N*N*N),weight(N*N*N) {
        const auto vertex=[&](uint32_t i)->V3 { return {P[3*i],P[3*i+1],P[3*i+2]}; };
        const auto centre=[&](uint32_t i) {
            return (1000./3)*(vertex(U[3*i])+vertex(U[3*i+1])+vertex(U[3*i+2]));
        };
        for(uint32_t i=0;i<U.size()/3;++i) {
            const V3 a=vertex(U[3*i]);
            if(a[1]<.02) continue;
            const V3 v=capraz(vertex(U[3*i+1])-a,vertex(U[3*i+2])-a);
            const auto [x,y,z]=centre(i);
            const int q=cell(x,y,z);
            if(q>=0 && q<N*N*N)
                area[q]=float(area[q]+.5e4*std::hypot(v[0],v[1],v[2]));
        }
        for(int i=0;i<T.kok.sayi;++i) {
            if(T.kok.tur[i]!=TUR.sac) continue;
            const auto [x,y,z]=centre(T.kok.ucgen[i]);
            const int q=cell(x,y,z);
            if(y>20 && q>=0 && q<N*N*N)
                weight[q]=float(weight[q]+std::min(1.,T.kok.cap[i]/48.));
        }
    }
    double operator()(double x,double y,double z) const {
        const int m=cell(x,y,z);
        double a=0,g=0;
        for(int k=-1;k<=1;++k) for(int j=-1;j<=1;++j) for(int i=-1;i<=1;++i) {
            const int q=m+i+N*(j+N*k);
            if(q<0 || q>=N*N*N) return 0;
            const double w=i||j||k ? 1. : 3.;
            a+=w*area[q];
            g+=w*weight[q];
        }
        return a>0 ? g/a : 0;
    }
};
}

double sakakIcJ(double x,double y,double z) {
    constexpr double left[] = {18,20, 23,28, 28,33, 36,35.5, 43,38.5, 48,45, 53,52,
        58,55, 64,56, 70,55.5, 76,52, 83,46.5, 88,45, 95,47};
    constexpr double right[] = {18,51, 24,55, 30,56.5, 37,55, 43,54.5, 48,58, 52,61,
        58,61.5, 64,59, 71,57, 77,54, 83,49, 90,45, 95,43};
    const double X=std::abs(x);
    const double a=((x>0 ? parca(y,right) : parca(y,left))-z)*(1.8-.8*yum(44,56,y))*(1+.35*yum(78,90,y));
    const double b=2*(y-(100.3-3*yum(46,60,X)-.6*std::max(X-58,0.)));
    const double h=std::max(5-std::abs(a-b),0.);
    return std::max(a,b)+h*h/20;
}

std::array<double,2> Young::cizgi(double x, double y, double z, double on) const {
    const double X=std::abs(x), yan=yum(48,60,X), c=yan*(gencOnu(x,y)+3-z);
    const double dl=4.5*(.35*gurultu(.12*x,.12*y,.12*z,246)+.65*gurultu(.33*x,.33*y,.33*z,247)-.5);
    return {(1-yan)*(y-cizgi8(std::min(X,60.))+4+3*yum(4,30,x))+c+
                yan*(11*yum(30,50,y)+(x<0 ? 4.5*yum(4,20,y)*yum(92,74,y)+on*yum(8,24,y)*yum(74,58,y) : 0))+dl,
            (1-yan)*(y-cizgi24(std::min(X,60.))+4+1.5*yum(20,36,X))+c+5*yan*yum(12,28,y)*yum(96,78,y)+dl};
}

void Young::scalp() {
    const LocalDensity yerel(P,U,T);
    const auto ayna8=[&](double x,double y,double z,double c) {
        const double c8=c==40 ? c : c-1.5*yum(62,50,std::abs(x))*yum(72,86,y);
        return x>0 || c8==40 ? c8 : cizgi(-x,y,z,5)[0]+3.2*(gurultu(.3*x,.3*y,.3*z,251)-.5)-(c-c8);
    };
    const auto position=[&](uint32_t i)->V3 {
        const auto a=3*U[3*i];
        return {1000*P[a],1000*P[a+1],1000*P[a+2]};
    };
    // Each random draw is explicit so the source sequence is preserved even
    // when a compiler evaluates the right argument of a function first.
    const auto append=[&](uint32_t i,uint32_t b,int m,uint32_t h,double angle,double length,
                          double size,double edge8,double edge24,bool bell) {
        const double radius=(50+28*R())/2;
        const double kn=-14-22*R();
        const double ks=30*(bell ? gs2() : gs());
        const uint32_t flags=uint32_t(TUR.sac | (m<<8)) | zar();
        S.push_back({m,{i,b,h,yari(angle,0),yari(length,radius),yari(kn,ks),yari(1,0),flags,
                        0,yari(size,.12),0,yari(edge8,edge24)}});
    };

    for(uint32_t i=0;i<U.size()/3;++i) {
        const auto [x,y,z]=position(i);
        if(y<6 || y>150 || (z<6 && y<62)) continue;
        const double X=std::abs(x),yan=yum(48,60,X);
        const auto [c8,c24]=cizgi(x,y,z,5);
        const double edge=std::max(c8,c24),dolu=yum(-9,2,edge)*yum(6,46,y);
        const double sik=dolu*youngDensity*(1-.25*yan)*(1+.4*yum(18,6,edge)*yum(30,60,z))-
                         (dolu>.02 ? .62*yerel(x,y,z) : 0);
        if(sik<4) continue;
        const double kisa=1-.36*yan*(1-yum(70,92,y));
        serp(i,sik,[&](uint32_t b,V3,auto yon,double size) {
            const double s=x<0 ? -1 : 1,w=.16*gs();
            const double L=(7.6+3.2*R())*kisa;
            const auto h=yon({s*(.1+.25*X/50)*(1-yan)+w,-.25*(1-yan)-.9*yan,.95*(1-yan)+.4*yan});
            const double angle=(40*(1-.3*yan)+8*gs())*std::numbers::pi/180;
            append(i,b,4,h,angle,L,size,ayna8(x,y,z,c8),yeni24(x,y,z,c24),false);
        });
    }

    // Nape, distinct long strands, and the age-eight sideburn each have
    // separate seeds so their counts cannot shift the facial hair stream.
    const auto previous=R;
    R=rast(kisi.tohum+2431);
    for(uint32_t i=0;i<U.size()/3;++i) {
        const auto [x,y,z]=position(i);
        if(y>6 || y< -106 || z> -13) continue;
        const double sik=150*yum(-15,-31,z)*yum(-104,-72,y)*yum(8,-14,y)-ense58(-y);
        if(sik<4) continue;
        const double c=3+40*yum(-100,-64,y);
        serp(i,sik,[&](uint32_t b,V3,auto yon,double size) {
            const auto h=yon({.3*gs2()-.004*x,-1,.1});
            const double angle=.35+.1*gs2();
            const double L=4.5+2.5*R();
            append(i,b,4,h,angle,L,size,c,c,true);
        });
    }

    R=rast(kisi.tohum+2811);
    for(uint32_t i=0;i<U.size()/3;++i) {
        const auto [x,y,z]=position(i);
        if(y< -40 || y>150 || kafa.bolge[U[3*i]]==KULAK) continue;
        const double X=std::abs(x),yan=yum(48,60,X);
        const auto [c8,c24]=y<6 && z< -13 ? std::array<double,2>{40,40} : cizgi(x,y,z,5);
        const double w=z<6 && y<62 ? yum(40,140,yerel(x,y,z))*yum(-40,-10,y) :
                                      yum(-13,0,std::max(c8,c24))*yum(6,40,y);
        if(w<=0) continue;
        const double sik=singleDensity*w*(1-.2*yan)*(1+1.2*yum(16,26,X)*yum(56,46,X)*
                         yum(8,24,z)*yum(-8,-2,c8)*yum(20,8,c8));
        serp(i,sik,[&](uint32_t b,V3,auto yon,double size) {
            const double s=x<0 ? -1 : 1;
            const auto h=yon({s*(.1+.25*X/50)*(1-yan)+.4*gs2(),-.25*(1-yan)-.9*yan,.95*(1-yan)+.4*yan});
            const double angle=.6+.15*gs2();
            const double L=7.6+3.2*R();
            append(i,b,6,h,angle,L,size,ayna8(x,y,z,c8),yeni24(x,y,z,c24),true);
        });
    }

    R=rast(kisi.tohum+2532);
    for(uint32_t i=0;i<U.size()/3;++i) {
        const auto [x,y,z]=position(i);
        if(x> -48 || y<6 || y>62 || z<8) continue;
        const double c=sol8(x,y,z,0);
        const auto [e8,e24]=cizgi(x,y,z,5);
        const double density=.75*youngDensity*yum(-9,2,std::max(e8,e24))*yum(6,46,y);
        const double sik=230*yum(-10,2,c)*yum(8,22,y)*yum(62,54,y)*yum(8,18,z)-density;
        if(sik<4) continue;
        serp(i,sik,[&](uint32_t b,V3,auto yon,double size) {
            const auto h=yon({-.16*gs(),-.9,-.25});
            const double L=6+3*R();
            // The original preserves these hidden records for ordering.
            append(i,b,4,h,26*std::numbers::pi/180,L,size,-40,-20,false);
        });
    }
    R=previous;
}
}
