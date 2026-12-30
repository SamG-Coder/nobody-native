// Standing, untouched 58-year-old face. Direct FACS controls and their
// substep records follow src/fizik/au.ts and src/fizik/denetim.ts.
#include "denetim.hpp"
#include "equilibrium.hpp"
#include "head/head.hpp"
#include "trigonometry.hpp"

#include <numbers>
#include <set>

namespace nobody::tissue {
namespace {
struct Action {
    std::vector<std::pair<std::string_view,double>> kas;
    std::array<double,2> kapak{};
    double cene=0,yana=0,basinc=0;
};
const std::map<int,Action> AU{
    { 1,{{{"alin_ic",1}}}},
    { 2,{{{"alin_dis",1}}}},
    { 4,{{{"kas_catan",.35},{"inen",.9}}, {.05,0}}},
    { 5,{{}, {-.3,-.1}}},
    { 6,{{{"goz_dis",1},{"goz_kapak",.35}}, {.2,.55}}},
    { 7,{{{"goz_kapak",1}}, {.2,.45}}},
    { 9,{{{"kanat_kaldiran",1},{"inen",.55},{"kas_catan",.2},{"goz_kapak",.3}}, {.08,.2}}},
    {10,{{{"dudak_kaldiran",.6}}}},
    {12,{{{"elmacik_buyuk",1},{"goz_dis",.25}}, {.03,.12}}},
    {14,{{{"gamze",1}}}},
    {15,{{{"kose_indiren",1}}}},
    {16,{{{"altdudak_indiren",1}}}},
    {17,{{{"cene_ucu",1}}}},
    {18,{{{"agiz_dis",1}}}},
    {20,{{{"gulme",1},{"boyun",.2}}}},
    {21,{{{"boyun",1}}}},
    {22,{{{"dudak_huni",1}}}},
    {23,{{{"agiz_ic",1}}}},
    {24,{{{"dudak_bastir",1}}}},
    {25,{{{"altdudak_indiren",.4},{"dudak_kaldiran",.09}}, {},2}},
    {26,{{}, {},11}},
    {27,{{}, {},25}},
    {28,{{{"dudak_ice",1}}, {},2}},
    {30,{{}, {},0,7}},
    {32,{{{"dudak_ice",.85},{"cene_ucu",.3}}, {},3.5}},
    {33,{{{"dudak_huni",.3},{"yanak_sisir",.95}}, {},0,0,1500}},
    {34,{{{"agiz_ic",.5},{"dudak_bastir",.4},{"yanak_sisir",1}}, {},0,0,3000}},
    {38,{{{"kanat_acan",1}}}},
    {43,{{{"goz_kapak",.3}}, {1,1}}},
    {45,{{{"goz_kapak",.3}}, {1,1}}},
    {46,{{{"goz_kapak",.8},{"goz_dis",.7},{"elmacik_buyuk",.12}}, {1,1}}},
    {80,{{{"girtlak",1},{"cene_ucu",.2},{"dudak_bastir",.25}}}},
};
int muscle(std::string_view name) { return kasNo(name,0)/2; }
V3 cenePay(double angle) {
    const auto [a,b,c]=CENE_ALAN;
    if(angle<=a) return {angle/a,0,0};
    if(angle<=b) return {(b-angle)/(b-a),(angle-a)/(b-a),0};
    return {0,(c-angle)/(c-b),(angle-b)/(c-b)};
}
}

std::array<double,12> ceneMat(double der,double yana) {
    const double t=der*std::numbers::pi/180, c=trig::cos(t), s=trig::sin(t);
    const double k=.014*der/34, a=37*std::numbers::pi/180;
    constexpr double ey=-.003, ez=.012;
    return {1,0,0,yana/1000,0,c,-s,ey-k*trig::sin(a)-c*ey+s*ez,
        0,s,c,ez+k*trig::cos(a)-s*ey-c*ez};
}
Denetim::Denetim(const YuzAg& model,const Kafa& kafa) :
    ag(model),veri(yuzVeriKur(ag,kafa)),kare(KARE.boy) {}

double Denetim::kisma() const {
    const auto x=[this](int no) {
        const auto it=kod.find(no);
        return it==kod.end()?0.:std::max(0.,(it->second.x[0]+it->second.x[1])/2);
    };
    return std::min(1.,.5*x(6)+.8*x(7)+.15*x(12));
}
Denetim::LidRequest Denetim::kapakIstek() const {
    const auto x=[this](int no,int y) {
        const auto it=kod.find(no);
        return it==kod.end()?0.:std::clamp(it->second.x[y],0.,1.);
    };
    const auto k=[&](int y){ return std::max({x(43,y),x(45,y),x(46,y)}); };
    return {{k(0),k(1)},(x(5,0)+x(5,1))/2};
}

void Denetim::set(const std::map<int,double>& actionUnits) {
    for(auto& [no,q] : kod) q.a={};
    for(auto [no,p] : actionUnits) {
        if(!AU.contains(no) || !std::isfinite(p)) throw std::invalid_argument("Invalid AU "+std::to_string(no));
        const bool full=no==43 || no==45 || no==46;
        kod[no].a={full?p:p*1.04,full?p:p*.96};
    }
}

void Denetim::prepareFields(const Kafa& kafa) {
    // Every field is a separate rest solve. Dormant channels contribute
    // nothing to the sum, so a static export needs only the active subset.
    std::set<int> ids;
    for(const auto& [no,q]:kod) {
        const Action& a=AU.at(no);
        for(auto [name,weight]:a.kas) ids.insert(muscle(name));
        if(a.cene!=0) for(int j=0;j<3;++j) ids.insert(int(KASLAR.size())+j);
    }
    for(auto [no,weight]:kasEk) ids.insert(no/2);
    alan=alanKur(ag,kafa,std::vector<int>(ids.begin(),ids.end()));
}

const F32& Denetim::adim(double h) {
    std::array<Muscles,2> K{};
    std::array<std::array<double,2>,2> kp{};
    double cene=0,yana=0,basinc=0;
    for(auto& [no,q]:kod) {
        const Action& M=AU.at(no);
        double w=std::min(9.5,.4/h);
        for(int side=0;side<2;++side) {
            const double g=std::clamp(q.a[side],0.,1.);
            const double a=w*w*(g-q.x[side])-2*w*q.v[side];
            q.v[side]+=h*a;
            q.x[side]+=h*q.v[side];
            for(auto [name,weight]:M.kas) K[side][muscle(name)]+=weight*q.x[side];
            for(int j=0;j<2;++j) kp[side][j]+=M.kapak[j]*q.x[side];
        }
        const double u=std::max(q.x[0],q.x[1]);
        cene+=M.cene*u;
        basinc+=M.basinc*u;
        yana+=M.yana*(q.x[0]-q.x[1]);
    }
    gecik.push_back(K[1]);
    if(gecik.size()>size_t(std::round(.025/h)+1)) gecik.pop_front();
    cene=std::clamp(cene,0.,30.);

    auto extra=[&](int j){ auto it=kasEk.find(j); return it==kasEk.end()?0.:it->second; };
    auto sum=[&](std::initializer_list<std::string_view> names) {
        double s=0;
        for(auto name:names) {
            int i=muscle(name);
            s+=std::max({0.,K[0][i]+extra(2*i),K[1][i]+extra(2*i+1)});
        }
        return s;
    };
    // Pressure or a smile without an opening action seals opposing lip nodes.
    const bool sealed=(basinc>150 && cene<1.5 && K[0][muscle("dudak_huni")]<.2)
        || (cene<.6 && sum({"altdudak_indiren","dudak_huni","dudak_ice","yanak_sisir"})<.1
            && sum({"dudak_kaldiran","gulme"})<1
            && sum({"elmacik_buyuk","gamze","kose_indiren","cene_ucu","dudak_kaldiran","gulme"})>.03);

    std::fill(kare.begin(),kare.end(),0.f);
    kare[0]=float(h); kare[1]=float(1/h); kare[2]=float(1/h/h); kare[3]=float(basinc);
    const auto R=ceneMat(cene,yana);
    for(int j=0;j<12;++j) kare[KARE.cene+j]=float(R[j]);
    for(int s=0;s<2;++s) {
        kare[KARE.kapak+2*s]=float(std::clamp(kp[s][0],-.35,1.));
        kare[KARE.kapak+2*s+1]=float(std::clamp(kp[s][1],-.35,.8));
        kare[KARE.bakis+4*s+2]=1.f;
    }
    kare[KARE.ivme+3]=sealed?1.f:0.f;

    auto store=[&](int j,double f) {
        kare[KARE.alan+j]=float(f-pay[j]);
        kare[KARE.yuk+j]=float(f);
        pay[j]=f;
    };
    constexpr int n=int(KASLAR.size());
    for(int i=0;i<n;++i) for(int s=0;s<2;++s) {
        const int j=2*i+s;
        const double e=std::clamp((s?gecik.front():K[0])[i]+extra(j),0.,1.);
        kare[KARE.kas+2*j]=float(e);
        kare[KARE.kas+2*j+1]=float(KASLAR[i].c);
        store(j,KASLAR[i].k?alanPay(e):e);
    }
    const V3 weights=cenePay(cene);
    for(int j=0;j<3;++j) store(2*n+j,weights[j]);
    return kare;
}
void Denetim::step(Basvuru& z,double h) {
    hazirla(z,adim(h));
}

// Apply a frame to the CPU reference solver. Use double precision for all
// arithmetic after loading the original packed Float32 control values.
void Denetim::hazirla(Basvuru& z,const F32& frame) const {
    const auto& X=ag.X;
    const auto& u=z.u;
    const auto& y=veri;
    const double pressure=frame[3];
    std::array<double,12> R;
    for(int i=0;i<12;++i) R[i]=frame[KARE.cene+i];
    for(int j=0;j<2*int(KASLAR.size());++j) {
        z.e[j]=frame[KARE.kas+2*j];
        z.c[j]=frame[KARE.kas+2*j+1];
    }
    z.sonum=frame[KARE.bakis+3];
    for(auto* v:{&z.hedef,&z.tutH,&z.duzlem,&z.kuvvet}) std::fill(v->begin(),v->end(),0.);
    std::array<int,ALAN_N> active;
    int count=0;
    if(!alan.empty()) for(int j=0;j<ALAN_N;++j) {
        if(frame[KARE.alan+j] || frame[KARE.yuk+j]) active[count++]=j;
    }
    for(auto i:z.kn) {
        const int o=3*i, p=4*i;
        const double w=ag.cene[i];
        const auto flags=y.bayrak[i];
        const bool escaped=!(head::hypot3(u[o]-z.bagU[o],u[o+1]-z.bagU[o+1],u[o+2]-z.bagU[o+2])<.045);
        if(escaped) {
            for(int q=o;q<o+3;++q) { z.u[q]=z.bagU[q]; z.v[q]=0; }
            ++z.kacak;
        }
        const double px=X[o]+u[o],py=X[o+1]+u[o+1],pz=X[o+2]+u[o+2];
        // Jaw pose and the moving equilibrium frame.
        V3 target{}, residual{};
        for(int q=0;q<3;++q) {
            const int row=4*q;
            const double delta=w*(R[row]*X[o]+R[row+1]*X[o+1]+R[row+2]*X[o+2]+R[row+3]-X[o+q]);
            z.kay[o+q]=alan.empty()?0:delta-z.bagU[o+q];
            target[q]=z.bagU[o+q]=delta;
        }
        double stiffness=0;
        for(int k=0;k<count;++k) {
            const int j=active[k];
            const int base=ALAN_B*(j*ag.n+i);
            const double delta=frame[KARE.alan+j], level=frame[KARE.yuk+j];
            const double spring=alan[base+3];
            if(spring>0) stiffness+=spring*std::min(1.,3*level);
            for(int q=0;q<3;++q) {
                z.kay[o+q]+=delta*alan[base+q];
                target[q]+=level*alan[base+q];
                if(spring>0) residual[q]+=level*alan[base+4+q];
            }
        }
        if(escaped) for(int q=0;q<3;++q) z.u[o+q]=target[q]-z.kay[o+q];
        if(ag.kn[i]>0) {
            const double* v=ag.yon.data()+o;
            V3 n;
            for(int q=0;q<3;++q)
                n[q]=(1-w)*v[q]+w*(R[4*q]*v[0]+R[4*q+1]*v[1]+R[4*q+2]*v[2]);
            const double l=head::hypot3(n[0],n[1],n[2]);
            for(int q=0;q<3;++q) z.bagN[o+q]=n[q]/l;
        }

        // Eyelid springs turn about the eye, with a radial correction for
        // excess tissue between the margin and the upper crease.
        for(int q=0;q<3;++q) target[q]=stiffness*target[q]+residual[q];
        if(y.kapak[p+1]>0) {
            const int g=int(y.kapak[p+2]);
            const double s=frame[KARE.kapak+2*g+(y.kapak[p+3]>0?0:1)];
            const double angle=y.kapak[p]*s, r=1+(std::abs(y.kapak[p+3])-1)*std::max(0.,s);
            const double ca=r*trig::cos(angle), sa=r*trig::sin(angle);
            const double dy=X[o+1]-y.goz[g][1], dz=X[o+2]-y.goz[g][2], k=y.kapak[p+1];
            stiffness+=k;
            target[1]+=k*(ca*dy+sa*dz-dy);
            target[2]+=k*(ca*dz-sa*dy-dz);
        }
        if(stiffness>0) {
            for(int q=0;q<3;++q) z.hedef[p+q]=target[q]/stiffness;
            z.hedef[p+3]=stiffness;
        }
        int slot=0;
        const auto plane=[&](double nx,double ny,double nz,double distance,double k,double friction) {
            const int index=6*(YER*i+std::min(slot++,YER-1));
            const std::array<double,6> entry{nx,ny,nz,distance,k,friction};
            std::copy(entry.begin(),entry.end(),z.duzlem.begin()+index);
        };
        if(flags&3) {
            const int g=(flags&1)?0:1, gaze=KARE.bakis+4*g;
            const auto& eye=y.goz[g];
            const double dx=px-eye[0],dy=py-eye[1],dz=pz-eye[2];
            const double l=std::sqrt(dx*dx+dy*dy+dz*dz)+1e-9;
            const double r=gozR((dx*frame[gaze]+dy*frame[gaze+1]+dz*frame[gaze+2])/l)+y.pay[i];
            plane(dx/l,dy/l,dz/l,(dx*eye[0]+dy*eye[1]+dz*eye[2])/l+r,150,.03);
        }
        if(flags&4) {
            if(py>-.055) {
                const auto [s,gx,gz]=disUzak(px,pz);
                plane(gx,0,gz,gx*px+gz*pz-s+y.pay[i],150,.05);
            } else {
                const double qx=px-R[3],qy=py-R[7],qz=pz-R[11];
                const auto [s,gx,gz]=disUzak(R[0]*qx+R[4]*qy+R[8]*qz,R[2]*qx+R[6]*qy+R[10]*qz);
                const double nx=R[0]*gx+R[2]*gz,ny=R[4]*gx+R[6]*gz,nz=R[8]*gx+R[10]*gz;
                plane(nx,ny,nz,nx*px+ny*py+nz*pz-s+y.pay[i],150,.05);
            }
        }
        if(y.dudakYon[i]) {
            double s=0,mass=0;
            for(auto q=y.dudakB[i];q<y.dudakB[i+1];++q) {
                const int j=3*y.dudakL[q];
                const double dx=X[j]+u[j]-px,dz=X[j+2]+u[j+2]-pz;
                const double k=dudakW(dx*dx+dz*dz);
                s+=k*(X[j+1]+u[j+1]); mass+=k;
            }
            if(mass>.05) {
                const double v=y.dudakYon[i],p0=y.dudakPay[i];
                const bool seal=frame[KARE.ivme+3]>0 && p0<.002;
                plane(0,v,0,v*s/mass+(seal?p0:std::min(0.,p0)),seal?-150:150,.3);
            }
        }
        if((flags&16) && pressure>0 && X[o+2]>.045) {
            const double force=pressure*ag.alan[ag.deriNo[i]]*yum(.014,.026,std::abs(X[o]));
            for(int q=0;q<3;++q) z.kuvvet[o+q]=-force*ag.yon[o+q];
        }
        for(int q=0;q<3;++q) z.kuvvet[o+q]+=ag.kutle[i]*frame[KARE.ivme+q];
    }
}
} // namespace nobody::tissue
