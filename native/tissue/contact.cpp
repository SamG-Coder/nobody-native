#include "contact.hpp"
#include "trigonometry.hpp"
#include "ag_impl.hpp"
#include "tables.hpp"

#include <numbers>
#include <utility>

namespace nobody::tissue {

// Radius of the eyeball including its offset corneal cap.
double gozR(double cosf) {
    if(cosf < 0.07) return 0.0116;
    const double s2=4.8*4.8*(1-cosf*cosf);
    return s2<60.84 ? std::max(0.0116,(4.8*cosf+std::sqrt(60.84-s2))/1000) : 0.0116;
}

// Signed distance and outward unit gradient at the elliptical dental arch.
V3 disUzak(double x,double z) {
    constexpr double a=0.036,b=0.0435;
    const double p=x/a,q=(z-0.048)/b,r=std::sqrt(p*p+q*q)+1e-9;
    const double gx=p/a/r,gz=q/b/r,l=std::sqrt(gx*gx+gz*gz)+1e-9;
    return {(r-1)/l,gx/l,gz/l};
}

double dudakW(double d2) {
    constexpr double r=0.0036;
    const double q=1-d2/(r*r);
    return q>0 ? q*q : 0;
}

namespace {
using Curve=std::vector<V3>;
struct Rims { Curve upper,lower; };

double distance(const V3& p,const V3& q) {
    return mesh::hypot3(mesh::cik(p,q));
}

const V3& sameColumn(const Curve& edge,const V3& p) {
    return *std::min_element(edge.begin(),edge.end(),[&](const V3& a,const V3& b) {
        return std::abs(a[0]-p[0])<std::abs(b[0]-p[0]);
    });
}

void eyelid(YuzVeri& out,const YuzAg& ag,int i,const Rims& rims,const V3& x,int g,bool inside) {
    const auto& [upper,lower]=rims;
    double nearDist=1e9;
    bool top=true;
    size_t q=0;
    for(const Curve* edge:{&upper,&lower}) {
        for(size_t j=0;j<edge->size();++j) {
            const double d=distance((*edge)[j],x);
            if(d<nearDist) {
                nearDist=d;
                top=edge==&upper;
                q=j;
            }
        }
    }
    // Index correspondence across the rims is not vertical. Look up the
    // closest point by x to recover the required angular travel.
    const V3& a=top ? upper[q] : sameColumn(upper,lower[q]);
    const V3& z=top ? sameColumn(lower,upper[q]) : lower[q];
    const V3& centre=out.goz[g];
    auto elevation=[&](const V3& p){ return trig::atan2(p[1]-centre[1],p[2]-centre[2]); };
    const double ha=elevation(a),hz=elevation(z);
    const double middle=trig::sin(std::numbers::pi*std::min(1.,double(q)/double(upper.size()-1)));
    const double f=inside ? 1 : 1-yum(0.0025,top ? 0.0105 : 0.006,nearDist);
    const double tip=yum(0.0005,0.005,std::min(distance(upper.front(),x),distance(upper.back(),x)));
    if(f<=0.02 || tip<=0.02) return;
    out.kapak[4*i]=(top ? hz-ha+0.085*middle-0.035 : 0.085*middle)*f;
    out.kapak[4*i+1]=22*f*tip*(ag.kat[i] ? 0.5 : 1);
    out.kapak[4*i+2]=g;
    out.kapak[4*i+3]=top ? 1+tip*(
        0.04*yum(0.0003,0.0018,nearDist)*(1-yum(0.0022,0.0036,nearDist))-
        0.08*yum(0.0026,0.0045,nearDist)*(1-yum(0.007,0.0105,nearDist))) : -1;
}

void opposingLips(YuzVeri& out,const YuzAg& ag,const U32& lips) {
    const auto& X=ag.X;
    std::vector<std::pair<double,uint32_t>> candidates;
    candidates.reserve(lips.size());
    for(int i=0;i<ag.n;++i) {
        if(out.dudakYon[i]) {
            candidates.clear();
            for(auto j:lips) if(out.dudakYon[j]==-out.dudakYon[i]) {
                const double d=mesh::hypot2(X[3*j]-X[3*i],X[3*j+2]-X[3*i+2])
                    +0.3*std::abs(X[3*j+1]-X[3*i+1]);
                candidates.emplace_back(d,j);
            }
            // Equal distances retain node order, just as in the stable JS sort.
            const size_t count=std::min<size_t>(12,candidates.size());
            std::partial_sort(candidates.begin(),candidates.begin()+count,candidates.end());
            double s=0,w=0;
            for(size_t q=0;q<count;++q) {
                const uint32_t j=candidates[q].second;
                out.dudakL.push_back(j);
                const double dx=X[3*j]-X[3*i],dz=X[3*j+2]-X[3*i+2];
                const double k=dudakW(dx*dx+dz*dz);
                s+=k*X[3*j+1];
                w+=k;
            }
            out.dudakPay[i]=w>0 ? out.dudakYon[i]*(X[3*i+1]-s/w) : 0.01;
        }
        out.dudakB[i+1]=uint32_t(out.dudakL.size());
    }
}
}

YuzVeri yuzVeriKur(const YuzAg& ag,const Kafa& kafa) {
    const int n=ag.n;
    YuzVeri out{F64(4*n),U32(n),F64(n),U32(n+1),{},F64(n),std::vector<int8_t>(n),{},{}};
    auto point=[&](uint32_t v) -> V3 {
        return {kafa.konum[3*v],kafa.konum[3*v+1],kafa.konum[3*v+2]};
    };
    std::array<Rims,2> rims;
    for(int g=0;g<2;++g) {
        const std::string side=g ? "R" : "L";
        out.goz[g]=kafa.goz.at(side).merkez;
        out.agizKose[g]=point(kafa.nokta.at("ch_"+side));
        for(auto v:kafa.egri.at("kapak_ust_on_"+side)) rims[g].upper.push_back(point(v));
        for(auto v:kafa.egri.at("kapak_alt_on_"+side)) rims[g].lower.push_back(point(v));
    }
    U32 lips;
    for(int i=0;i<n;++i) {
        const V3 x{ag.X[3*i],ag.X[3*i+1],ag.X[3*i+2]};
        const auto b=tables::sozlesme_kafa_BOLGELER[ag.bolge[ag.kok[i]]];
        const int g=x[0]>0 ? 0 : 1;
        const auto& c=out.goz[g];
        const double d=distance(x,c);
        const bool outside=ag.deriNo[i]>=0;
        const bool lid=b=="kapak" || b=="kapakici";
        const bool orbital=lid || b=="gozalti";
        const bool lip=b=="dudak" || b=="agizici";
        auto& f=out.bayrak[i];
        if(d<0.02 && (outside ? b=="kapakici" : orbital)) {
            f|=g ? 2u : 1u;
            out.pay[i]=std::min(0.0001,d-gozR((x[2]-c[2])/d));
        }
        if(outside && b!="agizici" && b!="burunici" && b!="kapakici") f|=8;
        if(b!="kulak" && !orbital) f|=64;
        if(x[2]>0.06 && x[1]<-0.04 && x[1]>-0.075 && lip) f|=128;
        if(outside && b=="agizici") {
            f|=16;
            if(x[1]<-0.034 && x[1]>-0.074 && x[2]>0.04) {
                f|=4;
                out.pay[i]=std::min(0.,disUzak(x[0],x[2])[0]);
            }
        }
        if(outside && lip && ag.XR[3*i+2]>70 && std::abs(ag.XR[3*i+1]+55)<12) {
            out.dudakYon[i]=ag.cene[i]<0.499 ? 1 : ag.cene[i]>0.501 ? -1 : 0;
            if(out.dudakYon[i]) lips.push_back(uint32_t(i));
        }
        if(lid) eyelid(out,ag,i,rims[g],x,g,b=="kapakici");
    }
    opposingLips(out,ag,lips);
    return out;
}
}
