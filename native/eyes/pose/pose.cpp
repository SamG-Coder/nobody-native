#include "internal.hpp"
#include "rounding.hpp"
#include "head/head.hpp"
#include <numbers>
#include <stdexcept>

namespace nobody::eyes::pose {
namespace {
// src/goz/kapak_oynat.ts. The topology and distances belong to the
// undisturbed 58-year-old face. Other ages use the same vertex records.
using Row = std::array<double, SUTUN>;
constexpr auto pi = std::numbers::pi;
inline double sq(double v) { return v*v; }
double tj(const Row& a,double q) {
    const int i=std::min(SUTUN-2,int(std::floor(q)));
    return ara(a[i],a[i+1],q-i);
}
double uzama(double q) {
    static const auto lookup=[] {
        std::array<double,101> A{};
        double t=0;
        for (int i=1;i<=100;++i) {
            const double q=(i-0.5)/4;
            t+=yum(0.2,2,q)*(1-0.75*yum(8,16,q))*(1-yum(18,25,q));
            A[i]=t;
        }
        for (auto& v:A) v=1-v/t;
        return A;
    }();
    const double x=kis(q*4,0,99.999);
    const int i=int(x);
    return ara(lookup[i],lookup[i+1],x-i);
}

// Closed lower arc in the fifth row of the edge table. It determines
// skin travel even when the lids are only slightly lowered.
void kapanmaYayi(std::vector<float>& T,double dy) {
    Row longitude,latitude,radius;
    constexpr int last=SUTUN-1;
    for (int j=0;j<SUTUN;++j) {
        const int q=tb(0,1,j);
        longitude[j]=T[q]-0.2*T[tb(0,0,j)+3]*yum(1+3*dy,11+19*dy,j);
        latitude[j]=T[q+1];
        radius[j]=11.6+T[q+2];
    }
    auto xAt=[&](int j,double b){return radius[j]*std::cos(b)*std::sin(longitude[j]);};
    const double b0=ara(latitude[0],std::max(latitude[0],double(T[1])),0.3);
    const double x0=xAt(0,b0),y0=radius[0]*std::sin(b0);
    const double x1=xAt(last,latitude[last]),y1=y0-1.2;
    const double c=4*0.038/(x1-x0);
    for (int j=0;j<SUTUN;++j) {
        double b=latitude[j];
        for (int i=0;i<6;++i) {
            const double x=xAt(j,b);
            const double chord=y0+((y1-y0)*(x-x0))/(x1-x0);
            b=std::asin(kis((chord+c*((x-x0)*(x-x1)))/radius[j],-0.9,0.9));
        }
        T[YAYT+4*j]=float(b);
    }
}

// Smoothed resting thickness as a function of column and latitude.
// Double accumulation mirrors the JS number operations between typed writes.
struct Thickness {
    static constexpr int YB=44;
    static constexpr double YD=pi/60,Y0=-0.75;
    std::array<double,19*YB> A{};
    Row dudak{};
    Thickness(const Zemin& z,const std::vector<float>& t) {
        decltype(A) B{};
        Row wLip{};
        for (size_t i=0;i<t.size();++i) {
            if (!z.ust[i] || z.icte[i]) continue;
            if (z.s[i]<26 && z.be[i]>Y0) {
                const double c=z.u[i]/4,q=(z.be[i]-Y0)/YD;
                const int a=int(std::round(c)),b=int(std::round(q));
                for (int k=std::max(0,a-1);k<=std::min(18,a+1);++k)
                    for (int h=std::max(0,b-5);h<=std::min(YB-1,b+5);++h) {
                        const double w=std::exp(-sq(c-k)-sq((q-h)/2.1));
                        A[k*YB+h]+=w*t[i];
                        B[k*YB+h]+=w;
                    }
            }
            if (z.s[i]>0.75 && z.s[i]<1.15) {
                const int a=int(std::round(z.u[i]));
                for (int j=std::max(0,a-6);j<=std::min(SUTUN-1,a+6);++j) {
                    const double w=std::exp(-sq((z.u[i]-j)/3));
                    dudak[j]+=w*t[i]; wLip[j]+=w;
                }
            }
        }
        for (int k=0;k<19;++k) {
            double last=1.95;
            for (int h=0;h<YB;++h) {
                const int o=k*YB+h;
                last=A[o]=B[o]>0.02?A[o]/B[o]:last;
            }
        }
        for (int j=0;j<SUTUN;++j)
            dudak[j]=kis((wLip[j]>0.05?dudak[j]/wLip[j]:0)-2.15,0,1.1);
    }
    double operator()(double U,double b) const {
        const double c=kis(U/4,0,17.999),h=kis((b-Y0)/YD,0,YB-1.001);
        const int i=int(c),j=int(h),o=i*YB+j;
        return ara(ara(A[o],A[o+1],h-j),ara(A[o+YB],A[o+YB+1],h-j),c-i);
    }
};

// Fit the wet shelf to the smooth cornea and soften the medial notch.
std::vector<float> fitThickness(Zemin& z,double age,bool left,bool alternate,
                                const std::vector<float>& tum,std::vector<float>& derin) {
    const size_t n=z.s.size();
    const double kd=std::max(0.,z.P[3*z.uo[SUTUN-1]]-12.6);
    std::vector<float> oturan(n),t(n);
    for (size_t i=0;i<n;++i) {
        const double x=z.P[3*i];
        oturan[i]=float(yum(-12.4,-9.6,x)*(1-0.6*yum(12.8+kd,13.6+kd,x)));
    }
    derin=revise(z,age,left,oturan,alternate);
    const auto centre=left?V3{32.4,16.5,74.47}:V3{-31.39,15.22,74.7};
    const bool sekiz=alternate && boy(cik(kat(z.C,1000),centre))>3;
    auto taban=[&](size_t i) {
        return yuzeyR(std::cos(double(z.la[i]))*std::cos(double(z.be[i])));
    };
    std::array<Row,2> dolgu;
    for (int h=0;h<2;++h) {
        const auto& ring=h?z.uo:z.ao;
        Row a;
        for (int j=0;j<SUTUN;++j) a[j]=z.r[ring[j]]-taban(ring[j]);
        for (int j=0;j<SUTUN;++j) {
            double sum=0,w=0;
            for (int q=std::max(0,j-12);q<=std::min(SUTUN-1,j+12);++q) {
                const double g=std::exp(-sq((q-j)/5.5));
                sum+=g*a[q]; w+=g;
            }
            dolgu[h][j]=kis(sum/w-a[j],0,0.5)*yum(9,14,j)*(1-yum(27,34,j));
        }
    }
    for (size_t i=0;i<n;++i) {
        const double d1=tj(dolgu[z.ust[i]],kis(z.u[i],0,SUTUN-1.001));
        const double t0=z.r[i]-11.6-(taban(i)-11.6)*tum[i];
        if (!z.icte[i]) {
            t[i]=float(t0+d1*std::exp(-sq(z.s[i]/2.6)));
        } else {
            const auto f=(z.ust[i]?z.uo:z.ao)[size_t(std::round(z.u[i]))];
            const double front=z.r[f]-taban(f)+d1;
            const double side=sekiz?1:yum(3,7,z.P[3*i]);
            const double depth=alternate?derin[i]:0;
            const double pressed=ara(std::min(0.25,0.05*std::max(0.,-z.s[i]-1.8)),
                                     -0.64,side*yum(0,1.2,depth));
            const double inner=z.k_[i]<1?ara(front,0.04,z.k_[i]):std::min(t0,0.04+pressed);
            t[i]=float(ara(t0,inner,std::max(double(oturan[i]),side*yum(0,0.8,depth))));
        }
        if (age>58 && z.ust[i] && z.s[i]>-3 && z.s[i]<10) {
            const double f=t[i]-(z.icte[i]?ara(1.8,0.3,z.k_[i]):2+0.42*z.s[i]);
            t[i]=float(t[i]-0.5*(f+std::hypot(f,0.25)-0.1)*(f>-0.6?1:0)
                       *yum(28,42,z.u[i])*(1-yum(67,72,z.u[i]))*(1-yum(6,10,z.s[i])));
        }
    }
    return t;
}

// Record support curves and the indices of every UV seam copy.
void mapCopies(Kurgu& k,const Zemin& z) {
    const auto& T=z.T;
    std::vector<int> number(T.id.size(),-1);
    std::array<std::array<std::vector<uint32_t>,SUTUN>,2> bins;
    for (size_t rec=0;rec<k.kal.size();++rec) {
        const auto i=k.kal[rec];
        number[i]=int(rec);
        if (!z.icte[i] && z.s[i]>0.4 && z.s[i]<14)
            bins[1-z.ust[i]][int(std::round(kis(z.u[i],0,SUTUN-1)))].push_back(i);
    }
    for (size_t i=0;i<T.ka.size();++i) {
        const int rec=number[T.kb[i]];
        if (rec>=0) {
            k.kopya.push_back(T.ka[i]);
            k.kopyaBas.push_back(uint32_t(rec));
        }
    }
    auto select=[&](int alt,double target) {
        std::vector<uint32_t> ids(SUTUN);
        for (int j=0;j<SUTUN;++j) {
            double best=1e9;
            auto vertex=(alt?z.ao:z.uo)[j];
            for (int c=std::max(0,j-3);c<=std::min(SUTUN-1,j+3);++c)
                for (auto i:bins[alt][c]) {
                    const double d=std::abs(z.s[i]-target)+0.7*std::abs(z.u[i]-j);
                    if (d<best) {best=d; vertex=i;}
                }
            ids[j]=T.id[vertex];
        }
        return ids;
    };
    for (int a=0;a<2;++a) {
        k.dis[a]=select(a,a?4:1);
        k.capa[a]=select(a,a?11:9);
        for (int j:{0,SUTUN-1}) k.dis[a][j]=T.id[(a?z.ao:z.uo)[j]];
    }
}

Kurgu kurgu(Zemin& z,bool left,const Kurgu* base=nullptr,double age=58,bool closure=false) {
    Kurgu k;
    k.C=z.C;
    k.yon=z.yon;
    const size_t n=z.s.size();
    std::vector<uint8_t> selected(n);
    if (base) for (auto i:base->kal) selected[i]=1;
    std::vector<float> tum(n),derin;
    for (size_t i=0;i<n;++i) tum[i]=float(z.s[i]<0?1:1-0.95*yum(1.5,9,z.s[i]));
    const auto t=fitThickness(z,age,left,base!=nullptr,tum,derin);
    k.tablo.resize(5*4*SUTUN);
    Row wj,bU,bE,es{},kvj=z.kv;
    std::vector<double> sinir(n,1);
    for (int j=0;j<SUTUN;++j) {
        bU[j]=z.be[z.uo[j]];
        const double ac=std::max(0.,bU[j]-z.be[z.ao[j]]);
        wj[j]=std::min(std::sqrt(kis(ac/0.62)),4.5*ac);
        bE[j]=z.be[z.ao[j]]+0.08*wj[j];
        for (int h=0;h<2;++h) for (int a=0;a<2;++a) {
            const auto v=(h?(a?z.aa:z.ua):(a?z.ao:z.uo))[j];
            const auto o=tb(h,a,j);
            k.tablo[o]=z.la[v]; k.tablo[o+1]=z.be[v];
            k.tablo[o+2]=t[v]; k.tablo[o+3]=float(a?0:wj[j]);
        }
    }
    if (base) fitAge(z,t,k.tablo,kvj,es,sinir);
    kapanmaYayi(k.tablo,base?1:0);
    if (base) {
        const auto unshifted=bE;
        for (int j=0;j<SUTUN;++j) {
            bE[j]=tj(unshifted,j+es[j]);
            const auto o=tb(1,0,j)+3;
            k.tablo[o]=float(k.tablo[o]+es[j]);
        }
    }
    const Thickness surface(z,t);
    std::vector<std::array<double,4>> muscle;
    if (closure) muscle.reserve(n);
    for (size_t i=0;i<n;++i) {
        const double q=z.s[i],x=z.P[3*i],y=z.P[3*i+1],depth=z.P[3*i+2];
        const double U=kis(z.u[i],0,SUTUN-1);
        const bool skin=!z.icte[i];
        V3 cev{};
        double kasP=0;
        // Periorbital muscle and brow influence on the outer skin.
        if (skin && q<34 && q>0.3) {
            // Keep the source's rounding here. Sub-ulp changes in the
            // unrounded muscle field propagate through the contact solve.
            const double a=v8::atan2(y+0.9,x+1.5);
            const double side=v8::pow16(std::max(0.,v8::cos(a)))*yum(6,13,x)*(base?0.4:1);
            const double up=std::max(0.,v8::sin(a)),down=std::max(0.,-v8::sin(a));
            const double near=yum(0.4,3.5,q),inside=yum(-23,-13,x);
            const double vertical=(down*1.9*yum(1.5,8,q)*(1-yum(13,33,q))-
                                   up*1.7*yum(3,11,q)*(1-yum(19,33,q)))*near*inside;
            const double horizontal=-(side*2.6*yum(0.6,7,q)*(1-yum(9,31,q))+
                                      (down+up*0.5)*yum(2,9,q)*(1-yum(13,32,q)))*near*inside;
            const double bulge=(down*(0.75*yum(1,3.2,q)*(1-yum(4,8,q))+
                                      0.6*yum(8,13,q)*(1-yum(16,28,q)))+
                                side*0.35*yum(3,8,q)*(1-yum(10,20,q)))*inside*yum(0.5,2,q);
            cev={horizontal+bulge*x/z.r[i],vertical+bulge*y/z.r[i],
                 bulge*depth/z.r[i]-0.25*horizontal*yum(8,16,x)};
            if (z.ust[i]) kasP=yum(3,15,q)*(1-yum(23,34,q))*inside*yum(0.05,0.65,up);
        }
        if (base?!selected[i]:((std::abs(q)>25 && boy(cev)<2e-3 && kasP<2e-3) ||
                              (z.icte[i] && q<-25))) continue;
        const double c=tj(kvj,U),ac=std::max(0.,tj(bU,U)-tj(bE,U));
        double sl=0,hy=0.01,izle=0,pT=0,tK=t[i],g;
        if (!skin) g=yum(13,3,-q);
        else if (!z.ust[i]) g=1-yum(1.5,15,q);
        else {
            g=(1-0.72*yum(1.4,4.6,q))*(1-yum(4,15,q));
            const double v=q/c,KV=base?8:5.4;
            const double H=v<1?ara(1.15*q,KV*v*v*(3-2*v)*0.45+KV*v*0.55,yum(0,0.7,v)):
                KV+(14-KV)*(1-std::pow(1-kis((q-c)/(14-c)),1.5));
            const double bK=ara(tj(bE,U)+ara(q,H,yum(0.22,0.5,ac))/13.4,z.be[i],yum(c+2.5,17,q));
            const double middle=yum(0.2,0.5,ac);
            const double pay=ara(ac>1e-4?std::min(1.,(z.be[i]-bK)/ac):0,uzama(q),0.6*middle);
            izle=std::min(0.95*std::max(0.,pay)+1-middle,0.32*yum(0.6*c,c+2,q)*(1-yum(7,22,q)));
            sl=(ac*(1-pay))/(1-izle)*yum(0,0.7,q);
            hy=0.012+0.09*yum(0.4*c,c+1.2,q);
            const double tam=arti(ac-sl,hy)-arti(-sl,hy)+izle*std::min(ac,sl);
            if (tam>0.01) {
                pT=1/tam;
                const double tz=surface(U,z.be[i]-tam);
                const double tb0=1.95+tj(surface.dudak,U)*(1-0.55*yum(1.5,9,q));
                const double duz=std::max(tb0,tb0+std::sqrt(sq(tz>=tb0?tz-tb0:std::max(0.,1.95-tz))+0.09)-0.3)
                                 -0.2*std::exp(-sq((q-c)/0.5));
                const double kay=t[i]+tz-surface(U,z.be[i]);
                tK=ara(t[i],ara(duz,kay,yum(c+6,c+15,q)),yum(0.4*c,c,q)*yum(0.1,0.45,ac));
            }
        }
        const double scale=1e-3*(1-yum(18,25,std::abs(q)))*
                           (skin?ara(1,yum(-25,-15.5,x),yum(1,5,q))*sinir[i]:1);
        const double thicknessPay=skin?1-yum(0,2,q):base?g*(1-yum(0,0.6,derin[i])):g;
        const int type=(left?0:1)+2*z.ust[i]+(skin?4:0);
        const std::array<double,KAYIT> record{
            z.la[i],z.be[i],t[i],tum[i], U,skin?0.:z.k_[i],g,double(type),
            sl,hy,izle,pT,tK,skin?1-yum(3,9.5,q):1,scale,thicknessPay,
            x,y,depth,kasP,cev[0],cev[1],cev[2],0,0,0,0,0};
        k.kal.push_back(uint32_t(i));
        k.s.push_back(float(q));
        if (closure) muscle.push_back({kasP,cev[0],cev[1],cev[2]});
        for (double value:record) k.on.push_back(float(value));
    }
    if (closure) kapali58(z,k,muscle);
    mapCopies(k,z);
    return k;
}

// src/goz/ek.ts kameraBasta and src/sayfa/sahne_isci.ts. Roots are
// planted while he looks at the initial camera, without the per-eye offsets.
V3 kameraBasta() {
    const double x=5*pi/180,y=-7*pi/180;
    const double cx=std::cos(x),sx=std::sin(x),cy=std::cos(y),sy=std::sin(y);
    return {cy*(-0.004)-sy*1.53,-sy*sx*(-0.004)+cx*0.004-cy*sx*1.53,
            sy*cx*(-0.004)+sx*0.004+cy*cx*1.53};
}
KapakHal openState(double y,bool left,bool planting) {
    KapakHal h{};
    h.ust=-y*0.209*(y<0?0.9:0.8)+(planting?0:left?0.42:-0.50);
    h.alt=y*0.209*(y<0?0.45:0.12)+(-0.3+(planting?0:left?-0.40:-0.30));
    h.kas=y*(y<0?0.075:0.11);
    h.kose=planting?0:1;
    return h;
}
KapakHal plantingState(V3 centre,bool left) {
    const V3 p=cik(kameraBasta(),centre);
    const double x=std::atan2(p[0],p[2])/(pi/180);
    const double y=std::atan2(p[1],std::hypot(p[0],p[2]))/(pi/180);
    auto h=openState(y,left,true);
    h.don=gozDon(x,y);
    return h;
}
} // namespace

KapakHal portreHal(V3 centre,bool left) {
    const V3 p=cik(PORTRE_BAKIS,centre);
    const double y=std::atan2(p[1],std::hypot(p[0],p[2]))*180/pi;
    auto h=openState(y,left,false);
    h.don=portraitGaze(centre,left);
    return h;
}

void poseLids(Kafa& kafa,double age,bool planting) {
    // The source acikKayma open-eye path deliberately leaves out the thin
    // membrane solve. It only supplies the final four record values, weighted
    // by blink phase, which is exactly zero in both poses here.
    const bool aged=age!=58 && !planting;
    Kafa neutral;
    if (aged) neutral=kafaKur(58);
    const auto& rest=aged?neutral:kafa;
    std::array<Zemin,2> sockets{zemin(rest,true),zemin(rest,false)};
    std::array<Kurgu,2> records{kurgu(sockets[0],true),kurgu(sockets[1],false)};
    const auto w=head::agirlik(age);
    std::array<double,2> pay{};
    if (aged) {
        // src/yas/hazir.ts. Positions are summed as float32 at each key.
        const auto field=head::yasAlan();
        const auto base=records;
        constexpr int keys[]{8,24,90};
        Kafa sample;
        sample.konum.resize(rest.konum.size());
        sample.goz=rest.goz;
        for (int a=0;a<3;++a) {
            const int key=a==2?3:a;
            if (!w[key]) continue;
            const auto centres=head::yasGozler(keys[a]);
            sample.goz.at("L").merkez=centres[0];
            sample.goz.at("R").merkez=centres[1];
            for (size_t i=0;i<rest.konum.size();++i)
                sample.konum[i]=rest.konum[i]+field[a*rest.konum.size()+i];
            std::array<Kurgu,2> target;
            for (int g=0;g<2;++g) {
                auto z=zeminForAge(sample,sockets[g]);
                target[g]=kurgu(z,g==0,&base[g],keys[a]);
            }
            const auto p=fitTarget(base,target,key);
            for (int g=0;g<2;++g) {
                pay[g]+=w[key]*p[g];
                auto add=[&](auto& out,const auto& from,const auto& to) {
                    if (out.size()!=to.size()) throw std::runtime_error("Age changed eyelid record count");
                    for (size_t i=0;i<out.size();++i) out[i]=float(out[i]+w[key]*(to[i]-from[i]));
                };
                add(records[g].on,base[g].on,target[g].on);
                add(records[g].tablo,base[g].tablo,target[g].tablo);
            }
        }
    }
    for (int g=0;g<2;++g) {
        const auto& k=records[g];
        const std::string side=g==0?"L":"R";
        const auto centre=kafa.goz.at(side).merkez;
        auto h=planting?plantingState(centre,g==0):portreHal(centre,g==0);
        if (aged) h=yasHal(h,w,pay);
        else if (!planting) h.altGul=1;
        const auto d=tekKayma(k,h);
        for (size_t i=0;i<k.kopya.size();++i) {
            const auto v=3*k.kopya[i], o=3*k.kopyaBas[i];
            for (int j=0;j<3;++j) kafa.konum[v+j]+=d[o+j];
        }
        kafa.egri["kapak_ust_dis_"+side]=k.dis[0];
        kafa.egri["kapak_alt_dis_"+side]=k.dis[1];
    }
}

void poseLids(Kafa& posed,const Kafa& rest,double squint,
              std::array<double,2> closed,double raised) {
    if (&posed==&rest || posed.konum.size()!=rest.konum.size())
        throw std::invalid_argument("Eyelid overlay requires separate matching posed and resting heads");
    const auto positions=posed.konum;
    for (int g=0;g<2;++g) {
        const std::string side=g==0?"L":"R";
        const auto centre=rest.goz.at(side).merkez;
        const auto h=expressionHal(centre,g==0,squint,closed[g],raised);
        auto z=zemin(rest,g==0);
        auto k=kurgu(z,g==0,nullptr,58,h.kirp>0);
        const auto pull=tissuePull(k,positions,rest.konum);
        // As in kapakYari, expand the record for each UV copy so the
        // physics displacement belongs to that particular draw vertex.
        std::vector<float> packed(k.kopya.size()*KAYIT),F(k.kopya.size()*3);
        for (size_t i=0;i<k.kopya.size();++i) {
            const auto v=3*k.kopya[i],o=KAYIT*k.kopyaBas[i];
            std::copy_n(k.on.data()+o,KAYIT,packed.data()+KAYIT*i);
            for (int c=0;c<3;++c) F[3*i+c]=positions[v+c]-rest.konum[v+c];
        }
        k.on.swap(packed);
        const auto d=tekKayma(k,h,&F,&pull);
        for (size_t i=0;i<k.kopya.size();++i) {
            const auto v=3*k.kopya[i];
            for (int j=0;j<3;++j) posed.konum[v+j]=rest.konum[v+j]+d[3*i+j];
        }
        posed.egri["kapak_ust_dis_"+side]=k.dis[0];
        posed.egri["kapak_alt_dis_"+side]=k.dis[1];
        posed.goz.at(side).merkez[2]=centre[2]-1e-3*GERI*h.kirp;
    }
}
}
