#include "kas.hpp"
#include "exponential.hpp"
#include "head/head.hpp"
#include <numbers>

namespace nobody::tissue {
// Contractions are reduced once attachment springs take most of the travel.
const std::array<KasTanim,23> KASLAR = [] {
    std::array<KasTanim,23> muscles{{
#include "kas_tablo.inc"
    }};
    for (auto& muscle : muscles) if (muscle.k)
        muscle.c *= muscle.ad == "goz_kapak" ? 0.5 : 0.75;
    return muscles;
}();

int kasNo(std::string_view name, int side) {
    for (int i=0; i<int(KASLAR.size()); ++i)
        if (KASLAR[i].ad == name) return 2*i+side;
    throw std::invalid_argument("Unknown muscle: " + std::string(name));
}

namespace {
constexpr double sq(double x) { return x*x; }
constexpr int sign(double x) { return (x>0)-(x<0); }
constexpr double smooth(double x) { return x*x*(3-2*x); }
constexpr int ear = 16; // BOLGELER.indexOf('kulak')
using Pull = std::array<double,4>;
using head::hypot3;

// A continuous field over the red lip, rather than individual point springs.
Pull yayik(std::string_view name, double x, double y, double z, double upper) {
    if (name=="dudak_kaldiran") {
        const double q=std::max(0.,1-sq(x/31)-sq((y+54.5)/10));
        const double e=std::max(0.,1-sq(x/28));
        const double inner=0.65+0.35*yum(-48.5,-53,y);
        return {0.03*x, upper*15*e*inner+(1-upper)*4*e,
                0.8-2.2*upper*yum(-49,-53,y), z<74 ? 0 : 26*q*q*(3-2*q)};
    }
    if (name=="elmacik_buyuk") {
        const double q=std::max(0.,1-sq(x/33)-sq((y+54.5)/10));
        const double u=std::min(1.05,x/27);
        return {9.4*std::pow(u,1.3), 13.5*std::pow(u,1.9)+(1-upper)*3*yum(0.2,0.75,u),
                -3.5*u, z<74 ? 0 : 22*q*q*(3-2*q)};
    }
    if (name=="agiz_dis" || name=="dudak_huni") {
        const double q=1-sq(x/33)-sq((y+55)/15);
        const double w=(q<=0 || z<74) ? 0 : smooth(q);
        const double a=std::max(0.,1-sq(x/27));
        if (name=="dudak_huni") return {-0.23*x,(upper*2.8-(1-upper)*3.2)*a,6.5-2*sq(x/27),20*w};
        const double lower=std::clamp(3+1.9*(y+54.5),-11.,3.);
        return {-0.42*x,
                (upper*(4*yum(-51,-47,y)-1.5*std::clamp((-51-y)/3.5,0.,1.))+(1-upper)*lower)*a
                    -0.12*(y+55)*(1-a),
                13-5*sq(x/27),22*w};
    }
    return {};
}
} // namespace

void kasKur(YuzAg& ag, const Kafa& kafa) {
    const auto& fk=kafa.fizik.kose;
    std::fill(ag.kasNo.begin(),ag.kasNo.end(),int16_t(-1));
    F64 strength(3*ag.m);
    // Select the closest available skin node in the template, then follow its
    // physical normal inwards to the fibre depth on the measured face.
    auto otur=[&](const Pull& p, int side) {
        const auto [x,y,z,d]=p;
        const double px=side ? -x : x;
        double nearest=1e9;
        size_t s=0;
        for (size_t i=0;i<fk.size();++i) if (ag.deri[i]>=0 && ag.bolge[i]<17) {
            const int v=3*ag.deri[i];
            const double q=sq(ag.XR[v]-px)+sq(ag.XR[v+1]-y)+sq(ag.XR[v+2]-z);
            if (q<nearest) { nearest=q; s=i; }
        }
        V3 out;
        for (int a=0;a<3;++a) out[a]=kafa.konum[3*fk[s]+a]*1000.0-d*ag.normal[3*s+a];
        return out;
    };
    const V3 corner[]={otur({27,-54.8,88,3},0), otur({27,-54.8,88,3},1)};
    std::vector<V3> centre(ag.m);
    for (int t=0;t<ag.m;++t) for (int a=0;a<3;++a)
        centre[t][a]=250*ag.X[3*ag.tet[4*t]+a]+250*ag.X[3*ag.tet[4*t+1]+a]
                    +250*ag.X[3*ag.tet[4*t+2]+a]+250*ag.X[3*ag.tet[4*t+3]+a];

    for (int ki=0;ki<int(KASLAR.size());++ki) {
        const auto& muscle=KASLAR[ki];
        if (muscle.yol.empty()) continue;
        for (int side=0;side<2;++side) {
            std::vector<V3> path;
            for (auto& p:muscle.yol) path.push_back(otur(p,side));
            const bool centred=muscle.halka && muscle.yol.front()[0]==0;
            if (centred) {
                // kas.ts captures both indices before the prepend. Its second
                // index refers to the shifted array on use.
                const size_t last=path.size()-1;
                path[0][0]=0;
                const double across=side ? 8. : -8.;
                path.insert(path.begin(),V3{across,path[0][1],path[0][2]});
                path[last][0]=0;
                path.push_back({across,path[last][1],path[last][2]});
            }
            const double s2=2*sq(muscle.sigma);
            auto lo=path.front(),hi=lo;
            for (const auto& p:path) for (int a=0;a<3;++a) {
                lo[a]=std::min(lo[a],p[a]);
                hi[a]=std::max(hi[a],p[a]);
            }
            for (int a=0;a<3;++a) { lo[a]-=2.2*muscle.sigma; hi[a]+=2.2*muscle.sigma; }
            for (int t=0;t<ag.m;++t) {
                const auto& c=centre[t];
                if (c[0]<lo[0] || c[0]>hi[0] || c[1]<lo[1] || c[1]>hi[1] || c[2]<lo[2] || c[2]>hi[2]) continue;
                const double middle=centred ? yum(-4,4,side ? -c[0] : c[0]) : 1;
                if (middle<=0) continue;
                double nearest=1e9;
                V3 direction{};
                for (size_t i=0;i+1<path.size();++i) {
                    const auto& p=path[i];
                    const auto& r=path[i+1];
                    const double dx=r[0]-p[0],dy=r[1]-p[1],dz=r[2]-p[2];
                    const double len2=sq(dx)+sq(dy)+sq(dz);
                    const double x=c[0]-p[0],y=c[1]-p[1],z=c[2]-p[2];
                    const double q=std::clamp((dx*x+dy*y+dz*z)/len2,0.,1.);
                    const double e=sq(x-q*dx)+sq(y-q*dy)+sq(z-q*dz);
                    const double w=expNegative(-e/s2)/std::sqrt(len2);
                    nearest=std::min(nearest,e);
                    direction[0]+=w*dx; direction[1]+=w*dy; direction[2]+=w*dz;
                }
                double length=hypot3(direction[0],direction[1],direction[2]);
                if (length==0) length=1;
                const auto& k=corner[side];
                const double w=middle*yum(1.5,7,hypot3(k[0]-c[0],k[1]-c[1],k[2]-c[2]))
                               *std::max(0.,(expNegative(-nearest/s2)-0.1)/0.9);
                if (w<=0) continue;
                // The solver supports exactly three fibre slots per tetrahedron.
                int slot=3*t;
                while (slot<3*t+3 && ag.kasNo[slot]>=0) ++slot;
                if (slot==3*t+3) {
                    slot=3*t;
                    for (int j=3*t+1;j<3*t+3;++j) if (strength[j]<strength[slot]) slot=j;
                    if (strength[slot]>=w) continue;
                }
                ag.kasNo[slot]=int16_t(2*ki+side);
                strength[slot]=w;
                ag.kasK[slot]=w*muscle.k;
                for (int a=0;a<3;++a) ag.kasA[3*slot+a]=direction[a]/length;
            }
            if (!muscle.halka) {
                const auto& origin=path.front();
                for (int i=0;i<ag.n;++i) if (ag.kn[i]>0 && hypot3(ag.X[3*i]*1000-origin[0],
                    ag.X[3*i+1]*1000-origin[1],ag.X[3*i+2]*1000-origin[2])<8) ag.kt[i]=std::max(ag.kt[i],260.);
            }
        }
    }
}

void cekKur(const YuzAg& ag, const KasTanim& muscle, F32& out, int i0, int i1) {
    if (i0<0 || i1<i0 || i1>ag.n || out.size()<4*size_t(i1)) throw std::out_of_range("Muscle attachment range");
    for (int i=i0;i<i1;++i) {
        if (ag.bolge[ag.kok[i]]==ear) continue;
        double k=0;
        V3 T{};
        const double x=ag.XR[3*i],y=ag.XR[3*i+1],z=ag.XR[3*i+2];
        for (const auto& [cx,cy,cz,r,dx,dy,dz,kk,ud]:muscle.cek) {
            const double pay=ud ? yum(0.5,0.95,ud<0 ? ag.cene[i] : 1-ag.cene[i]) : 1;
            if (pay<=0) continue;
            for (int s:{1,-1}) {
                const double q=1-(sq(x-s*cx)+sq(y-cy)+sq(z-cz))/sq(r);
                if (q<=0) continue;
                const double w=kk*pay*q*q;
                k+=w; T[0]+=w*s*dx; T[1]+=w*dy; T[2]+=w*dz;
            }
        }
        auto [dx,dy,dz,w]=yayik(muscle.ad,std::abs(x),y,z,1-yum(0.08,0.92,ag.cene[i]));
        if (w>0) { k+=w; T[0]+=w*sign(x)*dx; T[1]+=w*dy; T[2]+=w*dz; }
        if (k>0) {
            for (int a=0;a<3;++a) out[4*i+a]=float(T[a]/k/1000);
            out[4*i+3]=float(k);
        }
    }
}
F32 cekKur(const YuzAg& ag, const KasTanim& muscle) {
    F32 out(4*ag.n);
    cekKur(ag,muscle,out,0,ag.n);
    return out;
}

F32 agizCek(const YuzAg& ag, std::span<const double> R, double der) {
    if (R.size()<12) throw std::invalid_argument("Jaw transform requires three rows of four coefficients");
    F32 out(4*ag.n);
    auto git=[&](double x,double y,double z,double w) {
        const V3 p{x,y,z};
        V3 delta;
        for (int a=0;a<3;++a)
            delta[a]=w*(R[4*a]*x+R[4*a+1]*y+R[4*a+2]*z+1000*R[4*a+3]-p[a]);
        return delta;
    };
    const auto al=git(0,-58,100,1),ko=git(27,-55,88,0.15);
    const double t=der/25,f=std::min(1.,t*1.6);
    for (int i=0;i<ag.n;++i) {
        const double x=ag.XR[3*i],y=ag.XR[3*i+1],z=ag.XR[3*i+2],ax=std::abs(x);
        const double q=1-sq((y+54.5)/9)-sq(std::max(0.,ax-24)/9);
        if (z<40 || ag.kn[i]>1000) continue;
        if (q>0 && z>72) {
            const double a=std::min(1.,ax/27)*std::numbers::pi/2;
            const double yay=(27*std::sin(a)-ax)*0.7*f;
            const double lower=yum(0.08,0.92,ag.cene[i]),kx=-4*t*std::sin(a);
            const double C=std::pow(std::max(0.,1-sq((ax+yay)/(22.5+4.9*std::min(1.,2.2*f)))),0.8-0.38*f);
            const double us=f*(1.3-0.7*expNegative(-sq(ax/7)));
            const double midY=us+(al[1]+3*f-us)*lower,midZ=-0.5*t+(al[2]+0.5*t)*lower;
            out[4*i]=float(sign(x)*(kx+yay)/1000);
            out[4*i+1]=float((ko[1]+(midY-ko[1])*C)/1000);
            out[4*i+2]=float((ko[2]+(midZ-ko[2])*C-1.5*t)/1000);
            out[4*i+3]=float(16*q*q);
            continue;
        }
        const double yp=1-sq((ax-46)/22)-sq((y+68)/30);
        const double gp=1-sq(ax/42)-sq((y+119)/15),p=std::max(yp,gp);
        if (p<=0) continue;
        const auto g=git(ax,y,z,ag.cene[i]*(yp>gp ? 0.25 : 0.7));
        const double hollow=yp>gp ? 2.5*t : 0;
        out[4*i]=float(sign(x)*(g[0]-hollow)/1000);
        out[4*i+1]=float(g[1]/1000);
        out[4*i+2]=float((g[2]-hollow)/1000);
        out[4*i+3]=float((yp>gp ? 18 : 7)*p*p);
    }
    return out;
}
} // namespace nobody::tissue
