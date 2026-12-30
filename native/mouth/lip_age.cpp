// Multiplicative colour of the age-dependent lip pass. See the second
// fragment entry point in src/agiz/dudakboya.wgsl. Linear RGB is used here,
// while the source correction tables themselves hold logarithmic gains.
#include "lip_shader.hpp"

namespace nobody::mouth {
namespace {
constexpr F3 white{1,1,1};
float sq(float x) { return x*x; }
float sat(float x) { return std::clamp(x,0.f,1.f); }
float smooth(float a,float b,float x) {
    const float q=sat((x-a)/(b-a));
    return q*q*(3-2*q);
}
float mix(float a,float b,float t) { return a*(1-t)+b*t; }
float fract(float x) { return x-std::floor(x); }
float hash1(float x) { return fract(std::sin(x*127.1f+3.7f)*43758.547f); }
F3 splat(float x) { return {x,x,x}; }
F3 operator+(F3 a,F3 b) { return {a[0]+b[0],a[1]+b[1],a[2]+b[2]}; }
F3 operator-(F3 a,F3 b) { return {a[0]-b[0],a[1]-b[1],a[2]-b[2]}; }
F3 operator*(F3 a,F3 b) { return {a[0]*b[0],a[1]*b[1],a[2]*b[2]}; }
F3 operator*(F3 a,float b) { return {a[0]*b,a[1]*b,a[2]*b}; }
F3& operator*=(F3& a,F3 b) { return a=a*b; }
F3 mix(F3 a,F3 b,float t) { return a*(1-t)+b*t; }
F3 exp3(F3 x) { return {std::exp(x[0]),std::exp(x[1]),std::exp(x[2])}; }
F3 min3(F3 a,F3 b) {
    return {std::min(a[0],b[0]),std::min(a[1],b[1]),std::min(a[2],b[2])};
}

F3 rgb(const LipColour& A,int i) {
    const auto& c=A.gains[i];
    return {c[0],c[1],c[2]};
}
F3 table(const LipColour& A,int start,int width,int i,int j,float fx,float fy) {
    const int b=start+width*j+i;
    return mix(mix(rgb(A,b),rgb(A,b+1),fx),mix(rgb(A,b+width),rgb(A,b+width+1),fx),fy);
}
F3 kosTab(const LipColour& A,float dx,float e) {
    const float x=std::clamp((dx+14)/1.25f,0.f,15.999f);
    const float y=std::clamp((e+5)/0.5f,0.f,19.999f);
    return table(A,575,17,int(x),int(y),fract(x),fract(y));
}
F3 yuzTab(const LipColour& A,float x,float e) {
    const float a=std::clamp((x+1.16f)/0.08f,0.f,28.999f);
    const float c=std::clamp((e+13)/0.6f,0.f,39.999f);
    return table(A,932,30,int(a),int(c),fract(a),fract(c));
}
F3 kaz(const LipColour& A,float y,float c,float r) {
    const int i=int(std::clamp(c,0.f,23.999f)), j=int(std::clamp(r,0.f,9.999f));
    return table(A,int(y)*11*25,25,i,j,std::clamp(c,0.f,24.f)-i,std::clamp(r,0.f,10.f)-j);
}

// Vertical displacement of the corners relative to the middle in mm.
float smileHeight(const LipFrame& frame) {
    const auto a=frame.kes3(0), b=frame.kes3(-0.9f), c=frame.kes3(0.9f);
    return 1000*(0.25f*(b[0]+b[1]+c[0]+c[1])-0.5f*(a[0]+a[1]));
}
float gulPay(const LipFrame& frame) { return smooth(-0.5f,0.6f,smileHeight(frame)); }

// Colour measured along each lip. The reference includes a contact shadow
// which needs to vanish as soon as its corresponding cross section opens.
F3 lipGain(const LipPoint& v,const LipFrame& frame,const LipColour& A,
           float c,float r,float yk,float kap,float ks,float gz) {
    if (ks>=0.995f) return white;
    const float k=v.k, alt=v.alt, old=A.yakin[1], base=A.yakin[2];
    F3 open{};
    if (kap<1) {
        open=kaz(A,alt,c,std::max(r,mix(5.4f,4.6f,alt)));
        const float grey=std::min(0.f,0.55f*(0.35f*open[0]+0.4f*open[1]+0.25f*open[2]));
        const float ko=smooth(8.25f,11.25f,std::abs(c-12));
        open=mix(open,splat(grey)-F3{0.22f,0.06f,0},ko*(1-0.6f*A.ic[2]*alt));
    }
    const float shade=mix(smooth(-0.25f,-0.70f,v.ny),1,std::max({alt,base,smooth(3,4.2f,r)}));
    const float wave=1+0.13f*std::sin(0.21f*k+0.9f*std::sin(0.09f*k)+1.4f*alt)
                       +0.05f*std::sin(0.55f*k+2);
    F3 closed=kaz(A,alt,c,r*mix(wave,1,smooth(1,3.6f,r))*(1+0.7f*yk*smooth(3.6f,1.2f,r)));
    closed=mix(min3(closed,{})+F3{-0.28f,-0.08f,-0.06f},closed,shade);
    if (r<5.2f) {
        const float smile=(1-base)*smooth(-0.8f,1.2f,smileHeight(frame));
        const float x=std::abs(v.x);
        closed=closed+(
            F3{-0.52f,-0.22f,-0.20f}*smile*(1-alt)*smooth(5.2f,3.6f,r)*smooth(0.85f,0.60f,x)
           +F3{-0.75f,-0.55f,-0.45f}*smile*(1-alt)*smooth(1,0.5f,v.o)*smooth(0.70f,0.85f,x)
           +F3{-0.14f,0.16f,0.20f}*old*smile*alt*smooth(5.2f,3,r));
    }
    const float exposed=old*smooth(0.1f,0.8f,gz);
    open=mix(open,min3(open,splat(0.12f)),exposed);
    closed=mix(closed,min3(closed,splat(0.12f)),exposed);
    const float fade=smooth(0.03f,0.35f,gz)*smooth(3.6f,1.6f,r)*(1-base);
    F3 gain=exp3(mix(open,mix(closed,min3(closed,{-0.10f,-0.35f,-0.30f}),fade),kap));
    gain[2]=std::min(gain[2],gain[1]*mix(9,1.10f,smooth(0.1f,0.8f,gz)));
    return gain;
}

float grooves(const LipPoint& v,const LipFrame& frame,const LipColour& A,
              float ob,float t,float gp,float ks) {
    const float k=v.k, u=k*0.43f, alt=v.alt, fp=v.fp, old=A.yakin[1];
    if (fp<=0.055f || t>=2.2f || ks>=0.995f) return 0;
    float z=0;
    if (gp<1) z=cizgi(u,ob,alt,A.ciz[1],A.ciz[2],fp,A);
    if (gp>0) {
        const float cracks=catlak(u,ob,alt,A.ciz[1],mix(1.2f,1.7f,alt)*A.ciz[2],fp,A);
        const float curl=std::sin(0.53f*u+1.3f+0.25f*ob)+0.7f*std::sin(1.17f*u+2-0.4f*ob);
        z=mix(z,cracks*mix(1,0.05f+0.52f*smooth(-0.45f,0.85f,curl),gulPay(frame)),gp);
    }
    const float wave=std::sin(0.21f*k+1)+0.6f*std::sin(0.47f*k+4*alt);
    z*=A.ciz[0]*std::max(smooth(1.15f,0.8f,t),old*smooth(2.2f,1.3f,t))*smooth(0.055f,0.115f,fp)
        *mix(0.80f,0.45f+0.55f*smooth(-0.5f,0.7f,wave),old)
        *mix(mix(mix(0.42f,0.74f,gp),1,alt)*(0.72f+0.28f*std::exp(-sq((u-27)/14))),
            mix(0.95f,1.6f,alt),old);
    return z;
}

// Long vertical wrinkles that extend beyond the vermilion at 90.
float buz(float u0,float o,float alt,float fp) {
    const float u=u0+0.5f*std::sin(0.45f*u0+2*alt)+0.12f*std::sin(0.9f*o+0.8f*u0)
        +0.055f*o*(u0-27.5f)/9;
    const float i0=std::floor(u/3.1f-0.5f);
    float g=0;
    for (float j=0;j<=1;++j) {
        const float k=i0+j+37*alt+3, h=hash1(k+0.41f), hb=hash1(k+0.11f);
        const float en=std::max(mix(0.11f,0.22f,h),0.75f*fp);
        const float x=(u-(i0+j+0.5f+0.7f*(hb-0.5f))*3.1f)/en;
        const float length=5+5*fract(hb*57.3f), start=mix(1.8f,0.2f,fract(h*41.7f));
        g+=(std::exp(-x*x)-0.30f*std::exp(-0.5f*(x-2.2f)*(x-2.2f)))
            *(0.25f+0.75f*h)*smooth(length,0.45f*length,o)
            *smooth(start-0.6f,start+1.2f,o)*std::min(1.f,0.16f/en+0.25f);
    }
    return g;
}

// At each corner replace the surface-based colours with a section measured
// from the mouth line, rather than doubling the shadow where the folds meet.
F3 corner(const LipPoint& v,const LipFrame& frame,const LipColour& A,
          float e,float dx,float ob,float gp,float k90) {
    const float ys=A.yakin[1]/std::max(1-A.yakin[2],0.001f);
    F3 correction{};
    if (ys<1) {
        correction=kosTab(A,dx,e)*(1-0.5f*smooth(0.45f,0.08f,ob)*smooth(-10,-6,dx))
            *(1-0.80f*gp*smooth(0.004f,0.008f,frame.gap));
        if (dx>-1.5f) correction=correction*(1-0.9f*gulPay(frame)*smooth(-1.5f,0.8f,dx));
    }
    if (ys>0) {
        const auto widths=mix({1.35f,1.21f,1.12f},F3{1.9f,1.6f,1.6f}*0.78f,smooth(-0.3f,0.3f,e));
        F3 falloff{};
        for (int i=0;i<3;++i) {
            const float u=std::sqrt(e*e+0.04f)/widths[i];
            falloff[i]=std::exp(-std::pow(u,e>0?1.2f:1.65f));
        }
        const F3 crease=F3{0.42f,0.62f,0.62f}*(0.65f-0.6f*smooth(-19,-12,dx))
            *std::max((1-v.alt)*smooth(0.05f,-0.60f,v.ny),0.6f*smooth(0.40f,0.05f,ob))
            *smooth(1.2f,0.3f,std::abs(e))*smooth(0,-1.5f,dx);
        const F3 lower=F3{0.12f,0.20f,0.26f}*std::exp(-sq((e+2.6f)/1.1f));
        const F3 shadow=F3{0.86f,1.36f,1.30f}*(1+0.10f*smooth(-7,-0.5f,dx))
            *falloff*std::exp(-std::pow(std::max(0.f,dx)/3.6f,1.3f));
        correction=mix(correction,crease+lower-shadow,ys);
    }
    return exp3(correction*(1-0.85f*k90));
}

// Young lips when parted. The highlight density depends on the direction
// of the key light. This branch contributes nothing in the neutral pose.
void openRim(F3& M,const LipPoint& v,const LipFrame& frame,F2 cut,float dx,float acg) {
    const float kx=1000*v.y;
    const float di=std::max(kx-1000*cut[0],1000*cut[1]-kx);
    const float kn=std::sqrt(sq(std::max(di,0.f))+sq(std::max(dx+0.6f,0.f)));
    const float kos=smooth(-13,-6,dx);
    M*=exp3(F3{-0.80f,-1.22f,-1.14f}*acg*mix(0.30f,1,kos)
        *std::exp(-std::pow(kn/mix(0.55f,0.95f,kos),1.4f)));
    M*=exp3(F3{-0.46f,-0.13f,0}*acg*(1-v.alt)*smooth(-15,-9,dx)
        *smooth(1,-1.5f,dx)*smooth(3.6f,1.6f,v.o));
    if (v.alt>0.5f && v.o>-1.2f && v.o<3) {
        const float u=0.43f*v.k/0.85f, j=std::floor(u), a=hash1(j+5.3f), b=hash1(j+71.9f);
        const float sx=0.11f+0.20f*b, sy=0.085f;
        const float ex=std::max(sx,0.65f*v.fp), ey=std::max(sy,0.65f*v.fp);
        const float x=(u-j-0.25f-0.5f*a)*0.85f/ex, y=(v.o-0.35f-0.75f*fract(b*23.7f))/ey;
        const float spot=(a>=0.25f?1.f:0.f)*(0.35f+0.65f*fract(a*37.7f))
            *std::exp(-(x*x+y*y))*(sx*sy)/(ex*ey);
        const float wet=acg*smooth(0.92f,0.60f,std::abs(v.x))
            *mix(0.35f,1,smooth(-0.5f,0.5f,v.x*std::clamp(frame.lightX/0.15f,-1.f,1.f)));
        M*=white+F3{0.75f,1.20f,1.10f}*(wet*(1.80f*spot+0.34f*std::exp(-sq((v.o-0.75f)/0.42f))
            *(0.6f+0.4f*std::sin(1.7f*u+2*std::sin(0.6f*u)))));
    }
}
} // namespace

F3 lipAge(const LipPoint& v,const LipFrame& frame,const LipColour& A) {
    const float k=v.k, o=v.o, x=v.x, alt=v.alt, fp=v.fp, old=A.yakin[1], base=A.yakin[2];
    const float dx=1000*frame.halfWidth*(std::abs(x)-1), uz=old*(1-alt);
    const float w=smooth(9+3.4f*uz,6+4.2f*uz,o)*std::max(smooth(-4.5f,-3,o),smooth(-4,-2,dx));
    const float wy=old+base<0.99f?(alt>0.5f?smooth(9.9f,8,o):smooth(12.8f,10,o)):0;
    if (std::max(w,wy)<0.004f || (frame.gap<0.0006f && o<-2.2f && dx<-3)) return white;

    const float ob=std::max(o,0.f), t=std::max(v.t,0.f), d=ob-ob/std::max(t,0.02f);
    const float s0=t>1?1+0.2f*d:t, sd=smooth(-0.55f,0.55f,d);
    const float s=s0+A.kos[2]*(1-alt)*smooth(0.02f,0.10f,t)
        *(mix(std::min(s0,0.86f),std::max(s0,1.38f),sd)-s0);
    const float q=k/64-1;
    const float c=12+12*(q>0?1:q<0?-1:0)*(1-std::pow(std::max(0.f,1-std::abs(q)),0.7f));
    const float r=10*std::pow(sat(0.5f*s),0.6f);
    const auto kk=frame.kes3(x);
    const float yk=1-smooth(0.07f,0.20f,fp), gz=1000*std::max(0.f,kk[0]-kk[1]);
    const float kap=1-smooth(0.4f,4.5f,gz), ks=(1-base)*kap*smooth(-4,2,dx+A.kos[3]);
    const float gp=sat(1-old-base);
    const F3 gain=lipGain(v,frame,A,c,r,yk,kap,ks,gz);
    const float z=grooves(v,frame,A,ob,t,gp,ks);
    float bz=0;
    if (old>0.01f && t<mix(1.7f,2.8f,alt) && dx<-5 && ks<0.995f)
        bz=mix(0.55f,0.56f,alt)*old*buz(k*0.43f,ob,alt,fp)
            *smooth(mix(1.7f,2.8f,alt),mix(1.1f,1.6f,alt),t)*smooth(-5,-11,dx);

    // Soft shadow around the ends of the horizontal crease.
    const float dy=1000*(v.y-0.5f*(kk[0]+kk[1])), uc=smooth(-5,0,dx), dk=std::max(dx,0.f);
    const float uk=smooth(-8,-2,dx)*smooth(6,1,dx), parted=smooth(0.004f,0.008f,frame.gap);
    const float darkness=A.kos[0]*(1-0.65f*gp*parted)*uc*std::exp(-sq(dk/2.4f)-sq(dy/1.7f))
        +A.kos[1]*(1-0.80f*gp*parted)*uk*std::exp(-std::pow(std::abs(dy+0.12f*dk)/(0.50f+0.10f*dk),1.5f))
        +0.25f*uc*smooth(-0.6f,-1.6f,o)
        +0.45f*A.kos[1]*smooth(-1.5f,-0.4f,dx)*smooth(1.6f,0.4f,dx)*std::exp(-sq((dy-0.2f)/0.55f));
    const float k90=old*smooth(0.010f,0.016f,frame.gap);
    const float cuk=1-std::clamp(darkness,0.f,0.84f)*mix(0.5f,1,kap)*(1-0.85f*k90);
    const F3 kor=mix(white,{0.24f,0.33f,0.46f},(1-0.45f*A.ic[2]*parted)*(1-base)
        *smooth(-13,-5,dx)*smooth(1,-0.3f,o)*smooth(0.3f,1.5f,gz+1.5f*smooth(-6,-1,dx)*(1-kap)));
    const float yar=kap*(1-base)*smooth(-19,-9,dx)*smooth(5,1.5f,dx)*smooth(0.9f,0.1f,o);
    const float asa=(1-alt)*(1-base)*kap*smooth(-0.35f,-0.85f,v.ny)
        *smooth(-17,-8,dx)*smooth(1.5f,0,dx)*smooth(1.3f,0.7f,o);
    const F3 isik=mix(white,{1.35f,1.30f,1.28f},asa);
    const F3 ac=mix(white,mix(mix({0.80f,0.70f,0.74f},{0.48f,0.36f,0.38f},
        smooth(0.55f,0.2f,o)*smooth(-9,-5,dx)),{0.48f,0.60f,0.70f},old),yar*(1-asa));
    const float yan=smooth(0.62f,0.22f,v.facing)*(1-base)*kap*smooth(-15,-7,dx)
        *smooth(4,1.5f,dx)*smooth(1.8f,0.4f,o);
    const F3 kiy=mix(white,mix({0.52f,0.38f,0.38f},{0.34f,0.27f,0.27f},old),yan*(1-asa));
    const float alti=(1-alt)*(1-base)*smooth(0.03f,0.40f,gz)*smooth(5,2,gz)*smooth(0.45f,0.10f,t);
    const F3 alk=mix(white,{0.42f,0.62f,0.62f},alti);
    F3 te=white, yuz=white;
    if (base>0) {
        te=mix(te,temas(v,frame,A),base);
        yuz=mix(yuzey(k*0.43f,o,t,alt,fp,A),splat(ince(k*0.43f,o,v.t,alt,fp,A)),base);
    } else if (ks<0.995f) yuz=yuzey(k*0.43f,o,t,alt,fp,A);
    const float crease=yk*kap*(0.75f*std::exp(-sq(ob/0.18f))+0.30f*alt*std::exp(-sq(ob/0.65f)))
        *smooth(1,-2,dx)*(1-old*(0.45f+0.45f*smooth(-0.2f,0.8f,std::sin(0.31f*k+0.8f)+0.6f*std::sin(0.73f*k+2))));
    F3 M=gain*F3{1-0.62f*bz,1-bz,1-0.96f*bz}*mix(white,{0.42f,0.24f,0.26f},crease)
        *F3{1-0.75f*z,std::pow(1-z,1.2f),std::pow(1-z,1.15f)}
        *yuz*te*kor*ac*isik*kiy*alk*F3{cuk,std::pow(cuk,1.12f),std::pow(cuk,1.22f)};

    const auto ca=frame.kes3(x-0.055f), cb=frame.kes3(x+0.055f);
    const float average=ca[0]+ca[1]+cb[0]+cb[1]+2*(kk[0]+kk[1]);
    if (ks>0) {
        const float e=dy+0.5f*(kk[0]+kk[1])*1000-125*average+0.32f;
        M=mix(M,corner(v,frame,A,e,dx,ob,gp,k90),ks);
    }
    if (alt>0.5f) {
        const float bq=std::clamp((k-16)/4,0.f,23.999f);
        const int bi=550+int(bq);
        M*=exp3(mix(rgb(A,bi),rgb(A,bi+1),fract(bq))*smooth(0.02f,0.20f,t)*smooth(1.25f,0.85f,t));
    }
    M*=mix(white,{1.42f,0.93f,1.02f},old*kap*std::exp(-sq(ob/0.9f))*smooth(-7,-14,dx));
    M*=exp3(F3{-0.42f,-0.68f,-0.58f}*(1-base)*(1-0.6f*old)*smooth(0.2f,1.3f,gz)
        *smooth(-10,-4,dx)*smooth(3.2f,1.2f,o));
    if (k90*alt>0)
        M*=exp3(F3{0.04f,-0.34f,-0.16f}*k90*smooth(1.9f,1,1000*(kk[1]-v.y))
            *smooth(0.25f,0.50f,std::abs(x))*smooth(1,-1.5f,dx));
    if (gp*parted>0) openRim(M,v,frame,kk,dx,gp*parted);
    if (A.ic[2]*alt>0 && dx>-17) {
        const float gs=gulPay(frame), sag=smooth(-0.1f,0.1f,x)*kap;
        const float gul=std::max(1-kap,mix(mix(0.70f,0.55f,sag),1,gs));
        const float d0=-dx-1.5f*sag;
        const float dist=-dx+kap*mix(mix(1.3f,2,gs),mix(4.5f,6,gs),sag);
        const float h=mix(0.58f,mix(mix(0.55f,0.48f,sag),mix(0.52f,0.45f,sag),gs),kap)*dist-0.1f;
        const float end=mix(smooth(12,6,d0),mix(smooth(7,3.2f,d0),smooth(14,6.5f,d0),sag),kap);
        const float b=A.ic[2]*alt*gul*smooth(0,2,dist)*end*(1+0.3f*sag)
            *smooth(h+0.9f,h-0.9f,ob)*smooth(-1.4f,-0.3f,o);
        M*=exp3(mix({-0.03f,-0.16f,-0.10f},{-0.03f,-0.29f,-0.18f},kap)*b);
    }
    M*=mix(white,{0.90f,0.68f,0.71f},(1-base)*(1-kap)*mix(0.55f,1,alt)
        *smooth(0.022f,0.012f,frame.gap)*smooth(2.4f,0.2f,o)*smooth(-2,-7,dx));
    F3 surrounding=white;
    if (wy*kap>0.004f) {
        const float e=1000*(v.y-0.125f*average-((alt>0.5f?kk[1]:kk[0])-0.5f*(kk[0]+kk[1])));
        surrounding=exp3(yuzTab(A,x,e)*(1-gulPay(frame)*mix(0.35f,1,smooth(0.35f,0.75f,std::abs(x))))*wy*kap);
    }
    // iceri and pembe, which depend on the viewer and mouth opening, are
    // common to both lip passes and equal one at rest.
    return mix(white,M,w)*surrounding;
}

} // namespace nobody::mouth
