// Oral age parameters and static vertex placement, following src/agiz/kur.ts,
// agiz/{hazir,yas,agiz}.wgsl and yas/{yas,hazir,dudak90}.ts.
#include "lip_shader.hpp"
#include <stdexcept>

namespace nobody::mouth {

V4 ageWeights(double age) {
    constexpr double keys[]{8,24,58,90}, bias[]{0.12,0,0.28}, a=0.16;
    age=std::clamp(age,8.,90.);
    int i=0;
    while (i<2 && age>keys[i+1]) ++i;
    const double u=(age-keys[i])/(keys[i+1]-keys[i]);
    const double s=std::clamp(u+bias[i]*u*(1-u),0.,1.);
    const double t=s<0.5?s:1-s;
    const double y=(t<a?t*t/(2*a):t-a/2)/(1-a);
    V4 w{};
    w[i+1]=s<0.5?y:1-y;
    w[i]=1-w[i+1];
    return w;
}

// Keep the shader's 66 vec4 layout, including the f32 rounding of the
// vertical offsets before the central incisor heights are evaluated.
std::array<float,264> agizYas(const std::vector<Dis>& teeth,double age) {
    if (teeth.size()!=28) throw std::invalid_argument("Expected 28 teeth");
    const auto w=ageWeights(age);
    const auto blend=[&](V3 d){ return w[0]*d[0]+w[1]*d[1]+w[3]*d[2]; };
    constexpr V3 height[]{
        {-0.9,-1.4,0.6}, {0,-1.25,0.8}, {0.45,-1.15,1.1}, {0.45,-0.7,0.8},
        {0.7,-0.2,0.6}, {0.2,-0.2,0.5}, {0,-0.2,0.5}
    };
    constexpr double width8[]{0.021,-0.02,0.016,0.025,0,0.01,-1};
    constexpr double width24[]{0.004,0.012,-0.012,0,0,0,0};
    constexpr double narrow90[]{0.022,0.012,0.010,0.012,0.014,0.02,0.02};
    std::array<float,264> Y{};
    Y[0]=float(blend({-3,-0.1,-0.4}));
    Y[1]=float(blend({-1.8,-2.2,0.5}));
    Y[2]=float(blend({-1.1,-0.9,1.9}));
    Y[3]=float(std::abs(age-58));
    Y[228]=float(w[0]); Y[229]=float(w[1]); Y[230]=float(w[3]);
    Y[231]=float(2*w[0]+2.2*w[1]+0.9*w[2]+1.4*w[3]);
    Y[232]=float(teeth[0].p[1]+Y[0]+blend(height[0]));
    Y[233]=float(teeth[14].p[1]+Y[1]-blend(height[0]));
    Y[234]=float(0.5*(teeth[0].p[2]+teeth[14].p[2]));
    Y[235]=float(2*w[0]+2*w[1]+2.4*w[2]+2.8*w[3]);
    const double dz=w[0]+w[1];
    for (const auto& d:teeth) {
        const int n=d.no, i=d.sira, j=4+8*n;
        const auto& mirror=teeth[n+(d.yan>0?7:-7)];
        const double y=d.H[1], straight=dz*0.5*(mirror.p[1]-d.p[1])/y;
        const double slope=i<4?-dz*0.5*d.tur.W*d.olc*(d.X[1]+(i<2?d.egik*y:0))/y:0;
        const double gap=n==0?0.055:n==1?0.075:n==7?0.045:0;
        const double wear=d.ust && i<4?w[3]*0.7*(std::fmod(d.tohum*3.7,1.)-0.5):0;
        for (int c=0;c<3;++c) {
            Y[j+c]=float(d.p[c]);
            Y[j+4+c]=float(d.H[c]);
        }
        Y[j+3]=float(1+w[0]*width8[i]+w[1]*width24[i]
            -w[3]*(narrow90[i]*(0.7+0.6*std::fmod(d.tohum*7.3,1.))+gap));
        Y[j+7]=float(blend(height[i])+straight+wear);
        Y[236+n]=float(slope);
    }
    return Y;
}

// The 90-year difference field is corrected before fitting. Between ages
// 58 and 90 this is a linear operation, with the small offsets scaled by w90.
void dudakIc(Kafa& atAge,const Kafa& base,double age) {
    const double w90=ageWeights(age)[3];
    if (!w90) return;
    const auto& U=base.egri.at("dudak_ust_ic");
    const auto& A=base.egri.at("dudak_alt_ic");
    const auto d=dudakKur(base);
    const int S=int(U.size())-1;
    const auto old=atAge.konum;
    const auto diff=[&](size_t i){ return double(old[i])-base.konum[i]; };
    for (size_t r=0;r<d.BK.size();r+=8) {
        const double o=d.BK[r+2], kk=d.BK[r+1];
        if (o>=-0.02) continue;
        const double w=yum(11,7,-o);
        if (w<=0) continue;
        const bool lower=kk>=256;
        const double k=std::min(double(S),lower?kk-256:kk);
        const int i=std::min(S-1,int(std::floor(k)));
        const double f=k-i, g=yum(0,0.8,-o)*yum(0,2,std::min(k,S-k));
        const auto& L=lower?A:U;
        for (int e=0;e<3;++e) {
            const size_t v=3*size_t(d.BK[r])+e;
            const double off=e==1?(lower?-0.0004:0.0004):e==2?-0.002:0;
            const double t=diff(3*L[i]+e)*(1-f)+diff(3*L[i+1]+e)*f+w90*off*g;
            atAge.konum[v]=float(base.konum[v]+diff(v)*(1-w)+t*w);
        }
    }
}

namespace {
using Params=std::array<float,264>;
using Fit=std::array<double,12>;
using Vec=std::array<float,3>;
constexpr double lift=2.5; // YUKARI, in mm

// Least-squares 3x4 transform fitted to the same patch of the neutral
// head as yasKok. Fitting the blended offsets is linear in the age weights.
Fit mouthFit(const Kafa& atAge,const Kafa& base,double age) {
    Fit E{1,0,0,0,0,1,0,0,0,0,1,0};
    if (age==58) return E;
    if (base.konum.size()!=atAge.konum.size())
        throw std::invalid_argument("Mouth fit requires matching head topology");
    double A[4][4]{}, B[4][3]{};
    for (size_t i=0;i<base.konum.size();i+=3) {
        const double p[]{base.konum[i],base.konum[i+1],base.konum[i+2],0.1};
        if (!(p[1]>-0.08 && p[1]<-0.032 && std::abs(p[0])<0.034 && p[2]>0.05)) continue;
        for (int r=0;r<4;++r) {
            for (int c=0;c<4;++c) A[r][c]+=p[r]*p[c];
            for (int a=0;a<3;++a) B[r][a]+=p[r]*(atAge.konum[i+a]-p[a]);
        }
    }
    for (int c=0;c<4;++c) {
        if (std::abs(A[c][c])<1e-15) throw std::invalid_argument("Singular mouth fit");
        for (int r=0;r<4;++r) if (r!=c) {
            const double f=A[r][c]/A[c][c];
            for (int k=0;k<4;++k) A[r][k]-=f*A[c][k];
            for (int a=0;a<3;++a) B[r][a]-=f*B[c][a];
        }
    }
    for (int a=0;a<3;++a) for (int c=0;c<4;++c)
        E[4*a+c]+=B[c][a]/A[c][c]*(c==3?0.1:1.);
    return E;
}

float sat(float t) { return std::clamp(t,0.f,1.f); }
float smooth(float a,float b,float x) {
    const float t=sat((x-a)/(b-a));
    return t*t*(3-2*t);
}
float dot(const Vec& a,const Vec& b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}
Vec sub(const Vec& a,const Vec& b) {
    return {a[0]-b[0],a[1]-b[1],a[2]-b[2]};
}
Vec unit(Vec a) {
    const float l=std::sqrt(dot(a,a));
    if (l==0) return {0,0,1};
    for (auto& x:a) x/=l;
    return a;
}
struct Matrix {
    Vec row[3], offset;
    explicit Matrix(const Fit& E) {
        for (int i=0;i<3;++i) {
            for (int j=0;j<3;++j) row[i][j]=float(E[4*i+j])*0.001f;
            offset[i]=float(E[4*i+3]+(i==1?lift/1000.:0.));
        }
    }
    Vec direction(const Vec& p) const { return {dot(row[0],p),dot(row[1],p),dot(row[2],p)}; }
    Vec point(const Vec& p) const {
        auto v=direction(p);
        for (int i=0;i<3;++i) v[i]+=offset[i];
        return v;
    }
};

struct Opening {
    float gap, upper, lower, smile, wideSmile;
};

// hazir.wgsl uses 32 cross sections of the inner lip curves. The two
// central cuts determine tooth visibility. Even at rest a closed mouth
// can lower the incisors relative to their original positions.
} // namespace
LipFrame lipFrame(const Kafa& K) {
    LipFrame frame{};
    const auto& U=K.egri.at("dudak_ust_ic");
    const auto& A=K.egri.at("dudak_alt_ic");
    const auto pos=[&](uint32_t i)->Vec {
        return {K.konum[3*i],K.konum[3*i+1],K.konum[3*i+2]};
    };
    Vec center{};
    size_t count=0;
    for (const auto* loop:{&U,&A}) for (size_t i=0;i<loop->size();i+=4) {
        const auto p=pos((*loop)[i]);
        for (int k=0;k<3;++k) center[k]+=p[k];
        ++count;
    }
    for (auto& v:center) v/=float(count);
    const auto span=sub(pos(U.back()),pos(U.front())), X=unit(span);
    const auto Yaxis=unit({-X[0]*X[1],1-X[1]*X[1],-X[2]*X[1]});
    const float hw=0.5f*std::sqrt(dot(span,span));
    frame.center=center; frame.xAxis=X; frame.yAxis=Yaxis;
    frame.zAxis={X[1]*Yaxis[2]-X[2]*Yaxis[1],X[2]*Yaxis[0]-X[0]*Yaxis[2],X[0]*Yaxis[1]-X[1]*Yaxis[0]};
    frame.halfWidth=hw;
    for (int j=0;j<32;++j) {
        const float xs=hw*(2*(float(j)+0.5f)/32-1);
        float hi=1,lo=-1;
        for (const auto* loop:{&U,&A}) {
            Vec e=sub(pos(loop->front()),center);
            for (size_t i=1;i<loop->size();++i) {
                const auto q=sub(pos((*loop)[i]),center);
                const float a=dot(e,X), b=dot(q,X);
                if ((a-xs)*(b-xs)<=0 && a!=b) {
                    const float t=(xs-a)/(b-a);
                    Vec p{};
                    for (int k=0;k<3;++k) p[k]=e[k]*(1-t)+q[k]*t;
                    if (loop==&U) hi=std::min(hi,dot(p,Yaxis));
                    else lo=std::max(lo,dot(p,Yaxis));
                }
                e=q;
            }
        }
        if (hi>0.5f || lo<-0.5f) hi=lo=0;
        frame.gap=std::max(frame.gap,hi-lo);
        frame.cuts[j]={hi,lo};
    }
    return frame;
}
namespace {
Opening aperture(const Kafa& K,const Matrix& E,const Matrix& L,const Params& Y,double age) {
    const auto frame=lipFrame(K);
    const auto center=frame.center,Yaxis=frame.yAxis;
    const float gap=frame.gap, top=frame.cuts[15][0]+frame.cuts[16][0],bottom=frame.cuts[15][1]+frame.cuts[16][1];
    const auto incisor=[&](float y){ return 1000*dot(sub(E.point({0,y,Y[234]}),center),Yaxis); };
    const float gU=500*top-incisor(Y[232]);
    const float gA=1000*dot(sub(L.point({0,Y[233],Y[234]}),center),Yaxis)-500*bottom;
    const float m=smooth(0.026f,0.014f,gap)*smooth(Y[231]+2.5f,Y[231]+0.5f,gU);
    const float hA=Y[235]-3.4f*Y[230]*smooth(0.016f,0.009f,gap)*smooth(11,8,gA);
    const float other=smooth(0.04f,0.30f,std::abs(float((age-25)/50)-0.66f));
    const float up=-m*std::clamp(Y[231]-gU,0.f,3+Y[230]);
    const float down=-m*std::clamp(gA-hA,0.f,4+3*Y[230])
        -(1-other)*(1-m)*smooth(0.009f,0.012f,gap)*smooth(0.030f,0.020f,gap)
        *std::clamp(gA-1.3f,0.f,1.8f);
    const float visible=500*top-incisor(Y[232]+up);
    return {gap,up,down,smooth(Y[231]+1.2f,Y[231]+2.8f,visible),smooth(3,4.2f,visible)};
}

float edge(const Params& Y,int no,float xn,float h) {
    const int i=no%7;
    const float a=Y[228], b=Y[229], d=Y[230], c=1-a-b-d;
    const float g=0.5f-0.5f*std::cos(10.13f*xn);
    float k=0;
    if (no<14 && i<2) {
        const float t=sat((std::abs(xn)-0.30f)/0.70f);
        const float r=i==1?(xn>=0?1.35f:1.05f):(xn>=0?1.15f:0.80f);
        k=r*(1.35f*a+0.80f*b+0.55f*c+0.65f*d)*(1-std::sqrt(1-0.98f*t*t))*sat(1-h/2.8f);
    } else if (no<14 && i<4) {
        const float r=i==2?1.8f*a+2*b+1.1f*c+0.8f*d:0.9f*a+0.95f*b+0.6f*c+0.4f*d;
        const float x=xn+(i==2?0.25f:0.15f);
        k=(r*(x>=0?0.8f:1.f)*(std::sqrt(x*x+0.012f)-0.110f)-0.35f*b-0.22f*c)*sat(1-h/4);
    }
    if (i<2) k+=a*0.15f*g*std::sqrt(g)*std::pow(sat(1-h/2.2f),1.5f);
    if (i<3) k+=d*(no<14?1.f:0.55f)*(0.22f*std::sin(1.5f*xn+2.3f*no)
        +0.07f*std::sin(4.6f*xn+1.7f*no)+0.035f*std::sin(8.3f*xn+2.9f*no))*sat(1-h/3);
    return k;
}

Vec yasYer(const float* v,const Params& Y,const Opening& o) {
    Vec q{v[0],v[1],v[2]};
    const float w=v[3], *e=v+8, *f=v+12;
    const auto kind=Type(int(v[7]));
    const int no=kind==dis?int(e[2]+0.5f):0;
    const float* C=Y.data()+4+8*no;
    const float* H=C+4;
    if ((kind==dis || kind==et) && Y[228]+Y[229]>0) {
        const float x=kind==dis?C[0]:q[0];
        q[0]-=(1-w)*(1.3f*Y[229]*smooth(10,24,-x)*o.smile+
            (1.5f*Y[229]*smooth(18,24.5f,-x)+1.2f*Y[228]*smooth(17,24,-x))*o.wideSmile);
    }
    if (kind==et) {
        const float wave=0.13f*std::sin(1.9f*v[0]+0.7f)+0.09f*std::sin(4.3f*v[0]+2+std::sin(0.8f*v[0]));
        q[1]+=(w>0.5f?-wave:wave)*(1-smooth(0.8f,3.5f,e[1]));
    }
    if (kind==dis) {
        if (C[3]<0.05f) return {C[0]+9*H[0],C[1]+9*H[1],C[2]+9*H[2]};
        const auto d=sub(q,{C[0],C[1],C[2]});
        const float h=dot(d,{H[0],H[1],H[2]});
        const float adjusted=h+(H[3]+Y[236+no]*e[0])*sat(1-h/f[1])+edge(Y,no,e[0],std::max(0.f,h));
        for (int a=0;a<3;++a) q[a]=C[a]+(d[a]-H[a]*h)*C[3]+H[a]*adjusted;
    } else if (Y[3]!=0) {
        if (kind==et) q[1]+=(w>0.5f?-Y[2]:Y[2])*(1-smooth(2,9,e[1]));
        if (q[1]<-60) q[1]=-60+(q[1]+60)*(1-0.40f*Y[228]*w);
        if (kind==dil) {
            const float g=Y[230]*smooth(0.020f,0.010f,o.gap)*smooth(0.25f,0.75f,e[1]);
            q[1]-=2.6f*g;
            q[2]-=3.2f*g;
        }
    }
    q[1]+=(Y[0]+o.upper)*(1-w)+(Y[1]+o.lower)*w;
    return q;
}

// ortak.wgsl dilDolu and agiz.wgsl vs. The tongue dorsum rises and
// spreads over the molars while the articulated jaw lowers.
Vec dilDolu(float x,float t,float z,float s) {
    const float k=smooth(.01f,.08f,s)*smooth(.28f,.60f,t)*(1-.25f*smooth(.90f,1,t));
    const float p=smooth(.25f,.62f,t)*(1-.82f*smooth(.66f,.98f,t));
    x=std::abs(x);
    return {1+.36f*k,smooth(0,.10f,s)*p*9.5f*(.30f*(1-z)+(1-.52f*x*x*x)*z),
            smooth(0,.22f,s)*3*smooth(.35f,.75f,t)*(1-.8f*x*x)};
}

void tongueLift(Vec& q,Vec& bn,const float* e,float s) {
    auto f=[&](float dx,float dt){ return dilDolu(e[0]+dx,e[1]+dt,e[2],s); };
    const auto d=f(0,0);
    q[1]+=d[1]; q[2]+=d[2];
    q[0]*=1+(d[0]-1)*smooth(-56,-51,q[1]);
    bn[0]=bn[0]/d[0]-bn[1]*(f(.05f,0)[1]-f(-.05f,0)[1])/(1.7f*d[0]);
    bn[2]-=bn[1]*(f(0,.02f)[1]-f(0,-.02f)[1])/2.32f;
}

Matrix jawTransform(const Matrix& upper,const Fit& jaw) {
    auto lower=upper;
    for(int i=0;i<3;++i) {
        lower.row[i]={}; lower.offset[i]=0;
        for(int j=0;j<3;++j) {
            const float f=float(jaw[4*i+j]);
            for(int c=0;c<3;++c) lower.row[i][c]+=f*upper.row[j][c];
            lower.offset[i]+=f*upper.offset[j];
        }
        lower.offset[i]+=float(jaw[4*i+3]);
    }
    return lower;
}
} // namespace

double ustSinir(double age,const Kafa& atAge,const Kafa& base) {
    const auto w=ageWeights(age);
    const double g=w[0]+w[1];
    if (g<0.01) return 0;
    const auto E=mouthFit(atAge,base,age);
    const auto k=agizKisi(58);
    const auto Y=agizYas(disler(k,Yay(true,k),Yay(false,k)),age);
    const double y=1000*E[7]+lift+E[5]*Y[232]+E[6]*Y[234];
    return y+6.9+0.4*w[0]+0.6*w[1]+9*(1-g);
}

void place(Yigin& raw,const std::array<float,264>& Y,double age,const Kafa& atAge,const Kafa& base,
           const std::array<double,12>* jaw) {
    const Matrix E(mouthFit(atAge,base,age));
    const Matrix L=jaw?jawTransform(E,*jaw):E;
    const auto o=aperture(atAge,E,L,Y,age);
    const auto u=unit(E.direction({0,1,0})),l=unit(L.direction({0,1,0}));
    const float s=std::hypot(u[1]*l[2]-u[2]*l[1],u[2]*l[0]-u[0]*l[2],u[0]*l[1]-u[1]*l[0]);
    for (int i=0;i<raw.n;++i) {
        float* v=raw.v.data()+16*i;
        auto q=yasYer(v,Y,o);
        Vec bn{v[4],v[5],v[6]};
        if(s>0 && v[7]==float(Type::dil)) tongueLift(q,bn,v+8,s);
        auto blend=[w=v[3]](Vec a,const Vec& b) {
            for(int j=0;j<3;++j) a[j]+=(b[j]-a[j])*w;
            return a;
        };
        const auto p=blend(E.point(q),L.point(q));
        const auto n=unit(blend(E.direction(bn),L.direction(bn)));
        for (int a=0;a<3;++a) {
            v[a]=p[a];
            v[4+a]=n[a];
        }
    }
}

} // namespace nobody::mouth
