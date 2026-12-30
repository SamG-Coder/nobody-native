// giysi.wgsl, resting dry cloth. Evaluate the pattern in material space using
// one local mesh cell as the footprint. The village provides all illumination.
#include "textile.hpp"
#include "kalip.hpp"
#include "knit.hpp"
#include <algorithm>
#include <cmath>
#include <numbers>

namespace nobody::body {
namespace {
using std::abs;
using std::clamp;
using std::cos;
using std::exp;
using std::floor;
using std::max;
using std::min;
using std::sin;
using std::sqrt;

constexpr float tau = 6.2832f;
constexpr const auto& K = TISORT;
constexpr float band = float(K.yaka.bant);

float sq(float x) { return x*x; }
float sat(float x) { return clamp(x,0.f,1.f); }
float mix(float x, float y, float t) { return x*(1-t) + y*t; }
float fract(float x) { return x-floor(x); }
float sign(float x) { return x > 0 ? 1.f : x < 0 ? -1.f : 0.f; }
float smooth(float a, float b, float x) {
    const float t = sat((x-a)/(b-a));
    return t*t*(3-2*t);
}
float pay(float size, float f) { return 1-smooth(.45f*size,1.5f*size,f); }

struct Pair {
    float x,y;
    Pair operator+(Pair v) const { return {x+v.x, y+v.y}; }
    Pair operator-(Pair v) const { return {x-v.x, y-v.y}; }
    Pair operator*(float f) const { return {x*f, y*f}; }
    Pair operator/(float f) const { return {x/f, y/f}; }
    Pair& operator+=(Pair p) { x += p.x; y += p.y; return *this; }
    Pair perp() const { return {-y,x}; }
    float dot(Pair v) const { return x*v.x+y*v.y; }
    float length() const { return sqrt(dot(*this)); }
};
struct Field {
    float h;
    Pair slope;
};

// cizici/temel.wgsl karma and giysi/ek.ts zarT, including R16Float storage.
Pair hs(uint32_t x, uint32_t y, uint32_t seed) {
    uint32_t h = x*0x9E3779B1u ^ (y*0x85EBCA77u + 0x27D4EB2Fu);
    h = (h ^ (h >> 15))*0x2C1B3C6Du ^ seed*0xC2B2AE3Du;
    h = (h ^ (h >> 13))*0x297A2D39u;
    return Pair{float(h&0xffffu),float(h>>16)}/65536.f;
}
Field gur(Pair p, int seed) {
    static const auto noise = [] {
        std::vector<float> values(256*256);
        Zar random{4177};
        for (float& v : values) {
            double n = random();
            int exponent;
            std::frexp(n, &exponent);
            int shift = min(24, 11-exponent);
            v = float(std::ldexp(std::nearbyint(std::ldexp(n,shift)), -shift));
        }
        return values;
    }();
    const int i = int(floor(p.x)), j = int(floor(p.y));
    auto read = [seed](int x, int y) {
        return noise[((y + seed*101) & 255)*256 + ((x + seed*37) & 255)];
    };
    const float x = p.x-float(i), y = p.y-float(j);
    const float u = x*x*(3-2*x), v = y*y*(3-2*y);
    const float a=read(i,j), b=read(i+1,j), c=read(i,j+1), d=read(i+1,j+1);
    const float uv = a-b-c+d;
    return {a + u*(b-a) + v*(c-a) + u*v*uv - .5f,
            {6*x*(1-x)*(b-a+v*uv),6*y*(1-y)*(c-a+u*uv)}};
}

float benek(Pair t, float height, float fp) {
    float L = std::log2(max(1.f,1.6f*fp/height)), out=0;
    for (int k=0; k<2; ++k) {
        float l=floor(L)+float(k), s=std::exp2(l)*height;
        float w=k ? fract(L) : 1-fract(L);
        out += w*std::exp2(-.5f*l)*(
            gur({t.x/max(1.1f,1.2f*s),t.y/s},21).h
            + .7f*gur({t.x/max(3.4f,1.5f*s)+3.7f,t.y/s},22).h
            + .3f*gur({t.x/max(14.f,1.5f*s)+1.7f,t.y/s},24).h);
    }
    return 1.5f*out;
}

// Collar gathering, vertical chest folds, and the capsule of a single stitch.
Field katlar(float s, float d) {
    Field out{};
    int k0 = int(floor(s/14));
    for (int k=k0-1; k<=k0+1; ++k) {
        Pair r=hs(k,9,87), q=hs(k,9,88);
        float w=mix(1.5f,3.3f,r.y)*(.8f+d/50), L=mix(20,80,q.x*q.x), eg=.7f*(q.y-.5f);
        float x=(s-(float(k)+.2f+.6f*r.x)*14 - eg*d - .004f*(r.x-.5f)*d*d)/w;
        float z=fract(7.3f*r.x+q.y);
        float amplitude=z>.5f ? mix(.4f,1.2f,2*z-1) : -mix(.35f,.8f,2*z);
        float h=amplitude*exp(-x*x-d/L);
        out.h += h;
        out.slope += Pair{-2*x/w, 2*x*(eg+.008f*(r.x-.5f)*d)/w-1/L}*h;
    }
    return out;
}
Field kivrim(Pair t, float d, uint32_t seed) {
    Field out{};
    int k0=int(floor(t.x/38));
    for (int k=k0-1; k<=k0+1; ++k) {
        Pair r=hs(k,3,seed), q=hs(k,4,seed);
        float w=mix(3.6f,6.4f,r.y), eg=.5f*(q.x-.5f);
        float x=(t.x-(float(k)+.2f+.6f*r.x)*38-eg*d-5*(q.y-.5f)*sin(2.2f*(d/90)+6*r.x))/w;
        float start=18*fract(5.3f*r.x+q.x);
        float amplitude=w*mix(.45f,1,fract(3.1f*q.y+r.y))*(fract(7.7f*q.x)>.72f ? -.6f : 1.f)
            *smooth(start,start+18,d);
        float h=amplitude*exp(-x*x);
        out.h += h;
        out.slope += Pair{-2*x/w*h,2*x*eg/w*h};
    }
    return out;
}
struct Stitch { Pair slope; float coverage; };
Stitch dikis(float s, float d, int seed) {
    float k=floor(s/2.9f);
    Pair r=hs(int(k),5,seed);
    float x=s-(k+.5f)*2.9f, y=d-.12f*(r.x-.5f)-x*.05f*(r.y-.5f);
    float a=max(0.f,abs(x)-.95f), u=Pair{a,y}.length()/.2f;
    if (u>=1) return {};
    float e=min(1/max(sqrt(1-u*u),.35f),2.5f);
    return {{-sign(x)*a/.2f*e,-y/.2f*e},smooth(1,.8f,u)};
}
} // namespace

void shadeTextile(Vertex& v, const TextileSample& s) {
    const float fp=s.fp, fk=s.fk, fm=sqrt(fp*fk);
    float fx=s.fx>=0 ? s.fx : fk, fy=s.fy>=0 ? s.fy : fp;
    const bool collar=s.row<YK+.02f;
    const float yn=1-smooth(.06f,.16f,fm), dk=mix(.8f,1,yn);
    const auto& knit=collar ? K.ribana : K.govde;
    float width=float(knit.en), height=float(knit.boy);
    Pair t0{v.uv[0],v.uv[1]};
    float w1=gur(t0/7,31).h, w2=gur(t0/2.3f+Pair{9,9},32).h;
    float w3=gur({t0.x/3+17,t0.y/5+17},33).h;
    Pair t=t0+Pair{.7f*w1+.35f*mix(.3f,1,yn)*w2,.8f*w3+.3f*w1}*width;
    auto [g,b]=sampleKnit(collar,t.x,t.y,fx,fy);
    Pair h0=hs(int(floor(t.x/(collar ? 2*width : width))),int(floor(t.y/height)),41);
    float yak=1-smooth(.15f,.5f,fp/height);
    Pair e=Pair{g[0],g[1]}*.85f*(1+.5f*yak*(h0.x-.5f));
    float ac=g[3], pur=max(b[0]-sq(g[0]),0.f)+max(b[1]-sq(g[1]),0.f);

    // Fine twist and larger ripples in the knit.
    float lif=0, cok=1-smooth(.012f,.05f,fp);
    if (cok>0) {
        float a2=.5f*std::atan2(b[3],abs(b[2])+abs(b[3])<1e-5f ? 1e-4f : b[2])+.35f;
        Pair L{cos(a2),sin(a2)}, L2{cos(a2+.5f),sin(a2+.5f)}, q=t+h0*3;
        auto f1=gur({q.dot(L)/.16f,q.dot(L.perp())/.018f},51);
        auto f2=gur({q.dot(L)/.3f+5,q.dot(L.perp())/.035f},52);
        auto f3=gur({q.dot(L2)/.22f+11,q.dot(L2.perp())/.024f+11},53);
        e += L.perp()*(cok*(.75f*f1.slope.y+.65f*f2.slope.y)) + L2.perp()*(cok*.45f*f3.slope.y);
        ac *= max(.25f,1+cok*(1.1f*f1.h+.9f*f2.h+.6f*f3.h));
        lif=cok*(f1.h+.8f*f3.h);
    }
    auto k1=gur(t0/17+Pair{3,3},61), k2=gur({t0.x/7,t0.y/9},62), k3=gur(t0/3.4f,63);
    e += (k1.slope*.075f+k2.slope*.05f+k3.slope*.03f)*(float(K.kiris)*(collar ? .35f : 1.f));

    const float oy=s.scale, d=oy*(s.d[3]-band), sz=oy*s.d[2];
    const bool front=s.u<=NF;
    const float ys=front ? -1.f : 1.f, kes=smooth(.9f,.25f,fp);
    float coverage=0, ipk=1, kb=0, sol=0;
    if (!collar) {
        Pair seam{0, -.55f*dk*exp(-d*d/.5f)+.10f*sin(tau*sz/2.9f)*exp(-d/6)};
        ac *= 1-.6f*dk*exp(-d*d/.35f);
        float D=float(K.kat)*(1-.6f*s.child);
        float amount=D*mix(.4f,1,smooth(15,70,abs(s.d[0])));
        Field k=katlar(sz,d);
        Field bz=gur({sz/4.2f+5,d/9+5},65);
        float bs2=D*exp(-d/8);
        kb=k.h*amount+.8f*bs2*bz.h;
        seam += Pair{ys*(k.slope.x*amount+bs2*.8f*bz.slope.x/4.2f),k.slope.y*amount};
        float gather=kes*smooth(.1f,.7f,d)*smooth(3.4f,2.5f,d);
        float phase=tau*sz/1.9f+5*bz.h;
        seam.x += ys*.7f*dk*gather*cos(phase);
        kb += gather*dk*(.5f*sin(phase)-.05f);
        for (int i=0; i<2; ++i) {
            float y=d-float(K.igne[i]);
            Stitch q=dikis(sz,y,71+i);
            float o=q.coverage*kes, bk=tau*(sz+1.5f*y)/.46f, ba=smooth(.14f,.05f,fp);
            e=e*(1-o);
            seam += (q.slope*.8f-Pair{.55f,.83f}*(.42f*ba*sin(bk)))*o;
            float il=cok>0 ? gur({(.83f*sz-.55f*y)/.3f,(.55f*sz+.83f*y)/.022f},55+i).h : 0;
            ipk=mix(ipk,(1+.9f*cok*il)*(1-ba*(.34f-.34f*cos(bk)+.25f*sat(q.slope.length()-.8f))),o);
            coverage=max(coverage,o);
            seam.y += 1.15f*y*exp(-y*y/.55f)*(.8f+.5f*cos(tau*sz/2.9f));
            float xk=sz-2.9f*std::nearbyint(sz/2.9f);
            float de=kes*exp(-(xk*xk+y*y)/.13f);
            seam += Pair{ys*xk,y}*(1.6f*de);
            ac *= 1-.45f*de;
            ac=mix(ac*(1-.45f*exp(-y*y/.2f)),.95f,o);
        }
        Pair ey{s.ey[0],s.ey[1]};
        seam=Pair{ey.y,-ey.x}*seam.x+ey*seam.y;
        constexpr float angle=float(K.omuzEgim*std::numbers::pi/180);
        float ce=cos(angle), se=sin(angle), ax=abs(s.d[0])-float(K.yaka.yari);
        float od=oy*(s.d[1]*ce-ax*se), ob=oy*(ax*ce+s.d[1]*se-132);
        float side=sign(s.d[0]);
        Pair arm{s.d[0]-side*158,s.d[1]-250};
        float r=max(arm.length(),20.f);
        Field n1=gur({6.5f*std::atan2(arm.x,-arm.y)+9*side,r/95+(front ? 0 : 3)},66);
        float en=3.2f*float(K.kat)*(1-s.child)*smooth(175,70,r);
        kb += en*(n1.h-.4f*max(n1.h,0.f));
        e += (arm.perp()*(n1.slope.x*6.5f)/(r*r)+arm*(n1.slope.y/95)/r)*(en/oy);
        float x=max(od,0.f), shoulder=exp(-x*x/.6f), sleeve=exp(-ob*ob/.6f);
        seam += Pair{-side*se,ce}*(-.5f*dk*shoulder+(front ? 0 : .16f*exp(-sq(x-6)/1.2f)));
        ac *= 1-.5f*dk*shoulder;
        sol += .35f*exp(-sq(x-1.2f)/1.5f);
        seam += Pair{side*ce,se}*(.9f*dk*ob*sleeve+.14f*exp(-sq(ob+5)/1.2f));
        ac *= 1-.45f*dk*sleeve;
        sol += .3f*exp(-sq(ob+1.2f)/1.5f);
        if (d>0 && ob<0 && od>4) {
            Field fold=kivrim(t0,d,front ? 94 : 93);
            float strength=smooth(0,-25,ob)*smooth(4,30,od)*.3f;
            e += fold.slope*strength;
            kb += .1f*fold.h*strength;
        }
        sol += .35f*exp(-sq(d-1)/1.2f);
        e += seam;
    } else {
        float ke=oy*s.d[3], kk=smooth(0,1.3f,ke);
        e=e*mix(.65f,1,kk);
        ac=mix(max(ac,.55f),ac,kk);
        sol += .85f*exp(-ke*ke/2.2f)+.12f;
        ac *= 1-.55f*dk*exp(-sq(oy*band-ke)/.3f);
        if (s.angle>2) ac *= mix(1,.75f,kk);
    }
    sol += .25f*sat(kb);

    // Heather yarn, uneven dye, thin raised fibres and local pilling.
    float kir=exp(clamp(kb*(kb<0 ? 1.3f : .85f),-1.1f,.42f));
    float kk0=float(K.kircil)*(collar ? .9f : 1.f);
    float f=mix(mix(fm,fp,.6f),fm,.7f*s.yd);
    float p2=1-smooth(.25f,.58f,f), p1=pay(.95f,f), pf=1-smooth(.3f,.75f,fx);
    float p3=1-smooth(.36f,.95f,mix(fx,fm,yn));
    float sx=1-smooth(.3f,.65f,fx/width), sy=1-smooth(.3f,.65f,fy/height);
    float x=t0.x, y=t0.y;
    auto q1=gur({x/1.15f+2*w1,y/.8f+2*w1},34), q2=gur({(.8f*x+.6f*y)/.46f,(.8f*y-.6f*x)/.46f},35);
    auto q3=gur({x/5.5f,y/.62f+1.5f*w1},36), q4=gur(t0/2.4f,37);
    float l1=gur({(.94f*x+.34f*y)/1.9f,(.94f*y-.34f*x)/.27f},38).h;
    float l2=gur({(.5f*x-.87f*y)/1.5f,(.5f*y+.87f*x)/.27f},39).h;
    float column=gur({t.x/width,y/1.7f},40).h, faded=gur({t.x/(2*width),y/2.6f},42).h;
    kir *= (collar ? 1.18f : 1.f)*exp(kk0*(
        .24f*mix(.9f,1,yn)*p3*q1.h + mix(.8f*pf,1.65f*p2,yn)*q2.h
        + .26f*mix(.6f,1,yn)*p3*q3.h + .08f*p3*q4.h
        + mix(3*pay(.4f,fx),3.8f*pay(.4f,f),yn)*(max(l1-.26f,0.f)+max(l2-.26f,0.f))
        + (mix(.3f*(1+2.2f*faded),.24f,yn)+.5f*yn*w1)*sx*cos(tau*t.x/width)
        + (1-yn)*.45f*sx*column + yn*(collar ? 0.f : .1f)*sy*cos(tau*t.y/height)));
    e += (q1.slope*(.1f*mix(.5f,1,yn)*p1)+q2.slope*(.1f*yn*p2))*kk0;
    if (fp<1.2f) {
        int i=int(floor(x/14)), j=int(floor(y/14));
        Pair r=hs(i,j,81), r2=hs(i,j,82);
        if (r2.x<float(K.boncuk)*1.96f) {
            Pair q=t0-(Pair{float(i)+.2f,float(j)+.2f}+r*.6f)*14;
            float rb=.28f+.3f*r2.y, u=q.length()/rb;
            float m=smooth(1,.7f,u)*smooth(1.2f,.5f,fp);
            Pair pill=q/(-rb)/sqrt(max(1-u*u,.12f));
            e=e*(1-.5f*m)+Pair{clamp(pill.x,-2.f,2.f),clamp(pill.y,-2.f,2.f)}*(.7f*m);
            ac=mix(ac,.9f,m)*(u>=1 ? 1-.35f*exp(-sq(u-1.1f)*12) : 1);
            sol += .25f*m;
        }
    }

    auto n = v.normal;
    float length2=0;
    for (int i=0; i<3; ++i) {
        n[i] = n[i]-e.x*s.X[i]-e.y*s.Y[i];
        length2 += sq(n[i]);
    }
    if (length2>1e-16f) for (int i=0; i<3; ++i) v.normal[i]=n[i]/sqrt(length2);
    float wear=gur(t0/11,91).h+.6f*gur(t0/4,92).h;
    float tone=max(.25f,1+float(K.benek)*benek(t,height,fp)
        + .05f*gur({t.x/60,t.y/max(1.1f,2*fp)},23).h*smooth(3,.8f,fp))
        * (1+.22f*yak*(h0.y-.5f))*max(.4f,1+.9f*lif);
    tone *= 1+(float(K.solma)-1)*sat(sol*(.75f+1.1f*wear));
    tone=mix(tone,1.3f*ipk,coverage);
    float cavity=mix(1,ac,.9f);
    for (int i=0; i<3; ++i) v.colour[i]=float(K.renk[i])*tone*kir*mix(cavity,1,.45f);

    // Convert giysi.wgsl's GGX alpha to EnglandRPG's perceptual roughness.
    // The renderer has a single dielectric lobe. Retain the GGX strength at F0.
    v.roughness=sat(sqrt(sqrt(.42f*.42f+.25f*pur)));
    float kr=mix(.055f,.9f*sqrt(float(K.renk[1])*tone)*.25f,.45f);
    v.specular=kr*.5f*.045f/.075f*mix(cavity,1,.3f);
}
} // namespace nobody::body
