// src/kil/yas.ts, YAKIN24 and the alternate high-detail beard at age 24.
namespace nobody::hair::age {
namespace {
struct CloseBeard24 {
    using Range = std::array<double,2>;
    Range boy{.6,1.8}, cap{58,28}, hboy{1.3,2.7}, hcap{66,32};
    Range aboy{1,2.2}, acap{54,28};
    double yay=.42, parlak=.1;
    Range kahve{.03,.3};
    std::array<double,3> dag{.16,.1,.12}, sik{165,60,5};
};

// Beard onset by region, in years. Jaw and neck follow the lip and chin.
std::array<double,4> cikis(double x,double y,double hd) {
    const double X=std::abs(x), bi=yum(-61,-56,y)*yum(44,38,X);
    const double ko=bi*yum(9,21,X), uc=yum(33,25,X)*(1-bi);
    const double fv=yum(52,60,X)*yum(-64,-50,y);
    const auto k=[](double a,double b,double t){return a+(b-a)*t;};
    return {k(k(k(k(16.8,15.2,fv),13.4,uc),12.9-.8*ko,bi),17.6,yum(-1,-7,hd)*(1-bi)),
            k(.62,1.3,bi),bi,ko};
}
}

void Young::close(Teller& out) {
    constexpr CloseBeard24 G{};
    std::vector<int> kat,asil;
    // Row priority matters. Unused older-age slots may carry long curves.
    for(uint32_t q : {2u,3u,5u,6u}) {
        for(int i=0;i<int(S.size());++i) {
            const auto& k=S[i].k;
            if((k[7]&255)!=uint32_t(TUR.sakal)||k[11]!=q) continue;
            kat.push_back(i);
            if(q<4) asil.push_back(i);
        }
    }
    std::vector<Bicim> Y;
    R=rast(kisi.tohum+2424);
    auto CR7=rast(kisi.tohum+7301);
    std::map<std::array<int,3>,std::vector<V3>> yakinKok;
    for(int i=0;i<int(U.size()/3);++i) {
        const int a=3*U[3*i], bl=kafa.bolge[U[3*i]];
        const double x=1000*P[a], y=1000*P[a+1], z=1000*P[a+2];
        if(y>8 || y< -170 || z< -14 || !sakalYer(bl)) continue;
        const auto [sik,soluk]=sakalSik(x,y,z,bl);
        const double hd=kenarYuk(x,y,z), X=std::abs(x);
        const V3 h=kenarYon(x,y,z,0,hd);
        const double kenar=yum(12,1,hd+5*(gurultu(.27*x,.27*y,.27*z,258)-.5))*yum(-11,-6,hd);
        const double alt=yum(-4,-10,hd), agz=yum(-64,-58,y)*yum(42,34,X);
        const double yn=1-.45*yum(34,62,X);
        const double dud=yum(20,12,X)*yum(-57,-61,y)*yum(-76,-70,y);
        const double sikl=std::max(agz,dud), on=(1-std::max(kenar,alt))*sik*(.56+1.05*sikl);
        const auto [s0,us,bi7,ko7]=cikis(x,y,hd);
        const double cok=on+yum(-14,2,z)*yn*(kenar*(1-alt)*G.sik[0]+alt*(
            G.sik[1]*yum(-30,-10,hd)+32*yum(-24,-9,hd)*yum(30,42,X)
            +11*yum(-58,-28,hd)+G.sik[2]*yum(-156,-140,y)));
        if(cok<.6) continue;
        const double maxWeight=std::max({kenar,alt,sikl});
        const double density=(cok/1.04)*(1+.45*(1-maxWeight))*
            kis(-.15+2.3*gurultu(.42*x,.42*y,.42*z,255),.15,1.9);
        serp(i,density,[&](uint32_t b0,V3 N,auto yon,double boyut){
            const bool seyrek=maxWeight<.5;
            if(seyrek) {
                // Keep sparse cheek roots at least 0.6 mm apart.
                const double g1=(b0&0xffff)/65535., g2=(b0>>16)/65535.;
                V3 q{};
                std::array<int,3> cell{};
                for(int j=0;j<3;++j) {
                    q[j]=1000*((1-g1-g2)*P[a+j]+g1*P[3*U[3*i+1]+j]+g2*P[3*U[3*i+2]+j]);
                    cell[j]=int(std::floor(q[j]/.6));
                }
                for(int u=0;u<27;++u) {
                    auto it=yakinKok.find({cell[0]+u%3-1,cell[1]+(u/3)%3-1,cell[2]+u/9-1});
                    if(it==yakinKok.end()) continue;
                    for(const auto& w:it->second)
                        if(std::hypot(w[0]-q[0],w[1]-q[1],w[2]-q[2])<.6) return;
                }
                yakinKok[cell].push_back(q);
            }
            const int adet=R()<(seyrek?.95:.88)?1:R()<.8?2:3;
            const double tb0=.24*gs(), yb=6.2832*R();
            for(int e=0;e<adet;++e) {
                const double kay=e*(.22+.2*R());
                const uint32_t b=kaydir(i,b0,kay*std::cos(yb),kay*std::sin(yb));
                const double tp=R();
                const bool nokta1=tp<G.dag[0]*(1-.5*alt);
                double ta=tb0+(.3+.2*alt)*gs();
                if(R()<G.dag[2]) ta+=.7*gs();
                const double tb=.12*gs();
                const auto H=tegetDoldur(h,N);
                const double dik=.4*yum(16,8,X)*yum(10,16,hd)*yum(42,32,hd);
                const double c=std::cos(ta), w=std::sin(ta);
                const bool ak=R()<std::min(.06,soluk);
                const double u2=R();
                const bool parlak=!ak && R()<G.parlak*kenar;
                const bool kahve=!ak && R()<G.kahve[0]+(G.kahve[1]-G.kahve[0])*std::max(alt,.8*kenar);
                const auto bol=[&](const auto& q,const auto& k,const auto& l,double u) {
                    return (1-alt)*((1-kenar)*(q[0]+q[1]*u)+kenar*(k[0]+k[1]*u))+alt*(l[0]+l[1]*u);
                };
                const double u7=std::pow(R(),1.45);
                const double L0=nokta1?.2+.25*u7:tp>1-G.dag[1]*(1-sikl)?2+1.2*u7:bol(G.boy,G.hboy,G.aboy,u7);
                const double D=bol(G.cap,G.hcap,G.acap,std::pow(R(),1.2))*(kahve?.86:1)*(1-.2*sikl);
                const double L=L0*(1-.2*agz)*(.72+.56*R())*(ak?.8:1);
                const uint32_t direction=yon(V3{c*H[0]-w*H[1],w*H[0]+c*H[1],H[2]+tb});
                const double angle=kis((1-alt)*(.3+.16*kenar+dik+(ak?.1:0))+alt*.17
                                       +(nokta1?.45:0)+(.08+.08*kenar)*gs(),.08,.95);
                // Consume the two curvature draws in source order on all compilers.
                const double kn=(-150*R()*L0)/L, ks=(1000*G.yay*gs())/std::max(L,.8);
                const uint32_t pigment=ak?yari(.07+.08*u2,0):kahve?yari(1.5+.9*u2,.02):yari(2+2.6*u2,-.03);
                const uint32_t type=TUR.sakal|zar();
                const auto byte=[](double f){return uint32_t(std::floor(255*f+.5));};
                const uint32_t onset=byte((s0+(22.5-s0)*std::pow(CR7(),us)-8)/16)
                                    |(byte(bi7)<<8)|(byte(ko7)<<16);
                Y.push_back({0,L>2.6?5:L>1.3?4:3,
                    {uint32_t(i),b,direction,yari(angle,0),yari(L,(D*(ak?.9:1))/2),
                     yari(kn,ks),pigment,type,onset,yari(boyut,.04),0,ak?3u:parlak?7u:2u}});
            }
        });
    }
    const auto& yer=Y.size()<=asil.size()?asil:kat;
    const double cokluk=Y.empty()?1.:std::min(1.,(.9*yer.size())/Y.size());
    if(cokluk<1) {
        size_t n=0;
        for(size_t j=0;j<Y.size();++j)
            if(std::fmod(j*.61803399,1.)<cokluk) Y[n++]=Y[j];
        Y.resize(n);
    }
    std::stable_sort(Y.begin(),Y.end(),[](const Bicim& p,const Bicim& q){return q.m<p.m;});
    for(size_t j=0;j<Y.size();++j) Y[j].yuva=yer[(j*yer.size())/Y.size()];
    out.yakin=yuvala(out.tel,kat,Y,2);
}
}
