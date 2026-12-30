#include "colour.hpp"
#include "curve.hpp"
#include "hair.hpp"

namespace nobody::hair {
namespace optics {
using namespace curve;
using curve::operator+;
using curve::operator-;
using curve::operator*;
using curve::operator/;
constexpr float pi=std::numbers::pi_v<float>, eta=1.55f;
constexpr F3 luma{0.2126f,0.7152f,0.0722f};
constexpr F3 white{1,1,1};
inline F3 blend(F3 a,F3 b,float w) { return a*(1-w) + b*w; }
inline F3 tint(F3 a,F3 b) { return {a[0]*b[0],a[1]*b[1],a[2]*b[2]}; }
inline float sq(float v) { return v*v; }
inline float f16(float x) { return float(unpackHalf(packHalf(x))); }

// src/kil/kil.wgsl: sLog, logistik, fresnel, NpH, tabloKur, albumKur.
// One section across a cylinder at projected coordinate h. Its outgoing
// azimuth is integrated below for each of the 32*32 album texels.
float logistic(float angle,float width) {
    const float x=std::abs(angle - 2*pi*std::round(angle/(2*pi)));
    const float e=std::exp(-x/width), p=1/(1+std::exp(-pi/width));
    return e/(width*sq(1+e))/(2*p-1);
}
float fresnel(float c) {
    const float g=std::sqrt(std::max(0.f,1-(1-c*c)/(eta*eta)));
    return 0.5f*(sq((eta*c-g)/(eta*c+g))+sq((c-eta*g)/(c+eta*g)));
}
struct Section { float go,gt,r,tt,trt,rest; };
Section section(float h,float so,float sa,bool grey) {
    const float co=std::sqrt(std::max(1.e-4f,1-so*so));
    const float sg=h/(std::sqrt(eta*eta-so*so)/co);
    const float cg=std::sqrt(1-sg*sg), ct=std::sqrt(1-sq(so/eta));
    const float T=std::exp(-sa*2*cg/ct);
    const float f=fresnel(co*std::sqrt(1-h*h));
    const float a1=sq(1-f)*T, a2=a1*T*f;
    const float oz=grey ? 0.42f*(1-smooth(0.5f,0.9f,std::abs(h))) : 0.f;
    const float a3=a2*f*T/std::max(1-f*T,1.e-4f);
    return {std::asin(h),std::asin(sg),f,(1-oz)*a1,a2,(a3+oz*a1)/(2*pi)};
}
float album(float theta,float sa,bool grey) {
    const float b=grey ? 0.55f : 0.3f;
    const float width=std::sqrt(sq(0.6267f*(0.265f*b+1.194f*b*b+5.372f*std::pow(b,22.f)))+0.0091f);
    std::array<Section,64> sections;
    for (int j=0; j<64; ++j) sections[j]=section((j+0.5f)/32-1,std::sin(theta),sa,grey);
    float total=0,mirror=0;
    for (int i=0; i<64; ++i) {
        const float phi=pi*i/63;
        float r=0,tt=0,trt=0,rest=0;
        for (const auto& h:sections) {
            r   += h.r   * logistic(phi+2*h.go,width);
            tt  += h.tt  * logistic(phi-(2*h.gt-2*h.go+pi),width);
            trt += h.trt * logistic(phi-(4*h.gt-2*h.go+2*pi),width);
            rest+= h.rest;
        }
        // Both texture writes in the source use rgba16float.
        const float w=(i==0 || i==63 ? 0.5f : 1.f)*pi/63*2;
        const float reflection=f16(r/64);
        total+=w*(reflection+f16(tt/64)+f16(trt/64)+f16(rest/64));
        mirror+=w*reflection;
    }
    // The engine supplies a separate dielectric scale reflection. Keep
    // the absorption-dependent fraction to avoid charging for it twice.
    return saturate((f16(total)-mirror)/std::max(1.f-mirror,1.e-4f));
}
struct PigmentTable {
    float values[2][16]{};
    PigmentTable() {
        // A vertex has one reflectance for every camera. Average albumOku
        // over outgoing inclinations with the projected area of a strand
        // (cos theta) and the solid angle element (another cos theta).
        for (int g=0; g<2; ++g) for (int z=0; z<16; ++z) {
            float norm=0;
            for (int y=0; y<32; ++y) {
                const float theta=0.5f*pi*y/31*0.99f;
                const float w=sq(std::cos(theta))*((y==0||y==31)?0.5f:1.f);
                values[g][z]+=w*album(theta,8*sq(z/15.f),g!=0);
                norm+=w;
            }
            values[g][z]/=norm;
        }
    }
    float sample(float sa,bool grey) const {
        const float z=15*std::sqrt(std::clamp(sa/8,0.f,1.f));
        const int i=std::min(14,int(z));
        return mix(values[grey][i],values[grey][i+1],z-i);
    }
};

// White beard glints, averaged at the same offsets as donustur().
float parilti(uint32_t seed,float t,float akKis) {
    const float q=(t-0.25f-0.6f*random01(seed+10))/0.32f;
    const float u=sq(random01(seed+9))*std::exp(-q*q);
    const float r=random01(seed+21);
    const float shade=r<0.17f?0.4f:0.8f+0.55f*(r-0.17f)/0.83f;
    const float gain=mix(1.45f+3*u,0.86f*(0.75f+0.95f*random01(seed+12))+0.748f*u,
                         akKis);
    return gain*shade*mix(0.6f,1.3f,t);
}
// Grey hair calibration (kirTon). The shadowed side, top and tips each
// have their own neutral/coloured balance in the source portrait.
F3 kirTon(F3 c,F3 p,float k,float t,float z,float age) {
    const float end=smooth(0.45f,0.9f,t)*smooth(0.55f,0.95f,z);
    const float y=smooth(42,58,age)*smooth(68,95,p[1])*smooth(-16,-38,p[0]);
    const float sg=smooth(-10,20,p[0]);
    const F3 side=blend({1.16f,0.968f,0.86f},{1.2f,0.96f,0.8f},sg);
    const F3 grey=blend(side,{1.45f,0.9f,0.66f},y*(1-end))*dot(c,luma);
    return blend(c,grey,k*mix(0.95f,0.6f,sg))*mix(1,mix(0.2f,0.85f,end),k*y);
}
// telTonu expresses luminance as pi * radiance / irradiance. In material
// space this ratio is the diffuse reflectance under unit white illumination.
F3 telTonu(F3 c,float x,bool senior) {
    const float y=dot(c,luma), side=smooth(-30,10,x);
    const float p=senior ? smooth(0.07f,0.34f,y)*mix(0.2f,1,side)
                         : smooth(0.06f,0.35f,y)*mix(0.3f,1,side);
    const F3 tone=senior ? blend({1.2f,0.95f,0.88f},{1.05f,0.99f,0.95f},p)
                         : blend({1.5f,0.885f,0.66f},{1.04f,0.99f,0.97f},p);
    return blend(c,tone*y,senior ? mix(0.4f,0.65f,p) : mix(0.2f,0.5f,p));
}
F3 limitBrightness(F3 c,float start,float knee,float weight) {
    const float y=dot(c,luma);
    if (y<=start) return c;
    const float v=start+knee*(1-std::exp(-(y-start)/knee));
    return c*mix(1,v/y,weight);
}
F3 yanRenk(F3 c,float sk) {
    const F3 tone=F3{1.2f,0.96f,0.8f}*dot(c,luma);
    return blend(c,tone,std::clamp(0.55f*(sk-1),0.f,0.7f))*sk;
}
// Kil's packed uy24 layer: weight, depth in fifths of a millimetre,
// relative intensity. Use the facing-side calibration of yanSik. The fibre
// shader supplies the angle-dependent glints and forward peak at run time.
F3 derin24(F3 c,uint32_t code,float heightMm,float x,float ny,float nearWeight) {
    const float weight=(code&31)/31.f;
    if (!weight) return c;
    const float depth=float((code>>5)&31);
    const float height=heightMm/(0.2f*std::max(depth,1.f));
    const float top=smooth(7,13,depth);
    const float d=mix(mix(0.34f,0.05f,top),1,smooth(0.22f,1.05f,height))*(code>>10)/20.f;
    const F3 g=c*d;
    const float y=dot(g,luma);
    const F3 tone=blend({1.5f,0.89f,0.62f},{1.33f,0.928f,0.72f},smooth(0.015f,0.09f,y));
    F3 dyed=blend(blend(g,white*y,mix(0.05f,0.3f,top)),tone*y,
                  0.85f*top*(1-0.6f*smooth(-0.008f,0.014f,x)));
    const float sk=std::pow(std::max(dot(dyed,luma),0.016f)/(0.11f*0.55f),-0.35f);
    dyed=yanRenk(dyed,mix(sk,1,smooth(0.1f,0.75f,ny)));
    const float scale=mix(0.68f,1,top)*mix(1,4,nearWeight);
    return blend(c,limitBrightness(dyed,0.11f*scale,0.17f*scale,1),weight);
}
F3 scalp(F3 c,F3 p,float t,float density,float lengthMm,uint32_t code,
         uint32_t seed,uint32_t triangle,float age,float young,float gencSac,
         float px,float py,float sigmaG,float heightMm,float x,float ny,float nearWeight) {
    const float old=smooth(68,80,age), mid=smooth(58,64,age);
    const float k=smooth(0.6f,0.f,young)*(1-old);
    const float cover=saturate(density*lengthMm/0.45f);
    const float z=random01(seed+33);
    const float u=1-0.45f*cover*mix(random01(seed+11),random01(triangle/16+77),0.55f);
    const float light=mix(1,0.42f+1.16f*mix(random01(seed+12),random01(triangle/16+131),0.4f),cover);
    F3 clump=white*light;
    float sideWeight=0;
    if (code>=0x8000 && young==0) {
        // 58 and 90 side tufts. The packed tuft holds its brightness,
        // distance to the centreline and contribution to this strand.
        const float back=mix(2,1.18f,smooth(-30,0,p[2]));
        const float edge=old*smooth(-20,-45,p[0]), grey=k*smooth(-20,-45,p[0]);
        float gain=mix(mix(mix(2.4f,3.1f,mid),2.1f*back,old),1,edge);
        gain*=mix(1,0.72f*mix(1,0.95f,mid*(1-old)),grey)*(1-0.22f*smooth(58,66,age)*(1-old));
        const float variation=mix(mix(mix(0.65f,0.3f,mid),0.9f,old),0.25f,edge)*mix(1,0.3f,grey);
        const float single=mix(mix(mix(mix(0.1f,1.5f,mid),1.4f,old),0.9f,edge),0.35f,grey);
        const float border=mix(mix(mix(0.6f,0.3f,mid),0.28f,old),0.08f,edge)*mix(1,0.3f,grey);
        const float base=mix(mix(mix(mix(0.07f,0.4f,mid),0.35f,old),0.5f,edge),0.35f,grey);
        const float f=(1+variation*(2.f*(code&15)/15-1))*(1+single*(1.2f*random01(seed+12)-0.6f))
                     *(1-border*smooth(0.35f,1,((code>>8)&15)/15.f))
                     *mix(base,1,std::pow(saturate((t-0.1f)/0.9f),mix(0.7f,1.3f,old)));
        const F3 warm=blend({1.05f,1,0.94f},{1.32f,0.96f,0.7f},old);
        sideWeight=((code>>12)&7)/7.f*mix(smooth(0.35f,0.8f,cover),smooth(0.03f,0.15f,cover),old)*(1-gencSac);
        clump=blend(clump,blend(warm,white,smooth(0,0.8f,f))*(gain*f),sideWeight);
    }
    if (gencSac>0) {
        const float dark=smooth(0.45f,0.8f,sigmaG);
        const F3 base=blend({1.36f,0.928f,0.64f},{1.28f,0.943f,0.72f},dark);
        const F3 tip=blend({1.18f,0.959f,0.785f},{1.15f,0.965f,0.82f},dark);
        const float d=mix(1,0.68f,smooth(0.95f,1.4f,sigmaG))
                     *mix(2.15f,0.8f,smooth(0.01f,0.12f,dot(c,luma)));
        const F3 tone=blend(white,blend(base,tip,smooth(0.1f,0.85f,t)),d);
        c=blend(c,tone*dot(c,luma),0.9f*gencSac);
        c=c*mix(1,std::exp(-1.1f*sq(1-t)),gencSac); // gencDip
    }
    // Keep the chromatic part of dipGolge. EnglandRPG traces occlusion
    // between these strands, so its scalar attenuation is already included.
    const float loss=-0.95f*(1-t*u);
    const F3 shift=blend(white,{std::exp(loss*0.9f),std::exp(loss*1.04f),std::exp(loss*1.08f)},cover);
    c=tint(c,tint(clump,shift/dot(shift,luma)));
    if (code>0xfff && code<0x8000 && young==0) {
        const float weight=(code>>12)/7.f*(1-gencSac), front=((code>>10)&3)/3.f;
        const float v=smooth(0.05f,0.6f,t);
        c=blend(c,white*dot(c,luma),0.55f*weight);
        const float gain=mix(0.2f,1,v)*mix(0.5f,0.35f,front);
        c=tint(c,blend(white,F3{1.12f,0.98f,0.86f}*gain,weight));
        c=c+F3{1.05f,1,0.91f}*(weight*(1-0.9f*front)*v*0.26f*2*smooth(0.55f,1,z));
    }
    if (sideWeight>0) {
        const float q=dot(c,luma)/mix(mix(1,1.6f,mid),2.2f,old);
        const float cap=0.24f+0.16f*(1-std::exp(-std::max(q-0.24f,0.f)/0.16f));
        c=c*mix(1,std::min(1.f,cap/std::max(q,1.e-6f)),sideWeight);
    }
    c=kirTon(c,p,k,t,z,age);
    if (code && young>0) c=derin24(c,code,heightMm,x,ny,nearWeight);
    if (gencSac>0) {
        // Complement of derin24, including the younger crown and edge tufts.
        const float w=gencSac*(1-(young>0 ? (code&31)/31.f : 0.f));
        const float sk=std::pow(std::max(dot(c,luma),0.016f)/(0.165f*0.21f),-0.3f);
        c=yanRenk(c,mix(1,sk,w*smooth(0.75f,0.1f,ny)));
        const float scale=mix(1,2.2f,nearWeight)*(1+mix(0.35f,1.3f,nearWeight)
            *smooth(0.9f,0.5f,ny)*smooth(0.178f,0.167f,px));
        c=limitBrightness(c,0.058f*scale,0.1f*scale,w);
        if (young>0 && (code>>10)>0) {
            c=c*mix(1,(code>>10)/20.f,w);
            c=tint(c,blend(white,{1.17f,0.955f,0.77f},
                           gencSac*smooth(0,0.12f,py)*smooth(0.7f,0.5f,px)));
        }
    }
    if (px<0.16f && old>0) c=blend(c,telTonu(c,p[0],true),old);
    if (sideWeight>0 && mid>0) c=blend(c,telTonu(c,p[0],false),sideWeight*mid*(1-old));
    return c;
}
F3 sakalTon(uint32_t kume,float youngBeard,bool grey,bool nearForm,float nearWeight) {
    if (kume==1) return {1.38f,1.2f,0.93f};
    if (kume==8) return {0.98f,1.02f,1.1f};
    if (kume==0 && nearForm && grey) return blend({0.6f,0.58f,0.55f},white,nearWeight);
    if (kume==3) return nearForm ?
        blend({0.4f,0.36f,0.29f},{1.12f,1.06f,0.93f},nearWeight) :
        F3{1.22f,1.08f,0.72f}*mix(0.4f,1,nearWeight);
    const F3 dark=nearForm ? blend({0.21f,0.175f,0.135f},{0.5f,0.28f,0.15f},nearWeight)
                           : F3{0.72f,0.34f,0.14f};
    return blend(white,dark,grey?0:youngBeard);
}
F3 brow(F3 c,float px,float py,float t,float rootX,uint32_t kume,float first,float second) {
    const float warm=px<0.55f ?
        (0.8f+0.1f*smooth(0.15f,0.24f,px))*smooth(0.09f,0.15f,py) : 0.f;
    c=tint(c,white+F3{0.1f,-0.06f,0}*warm);
    if (second>0) { // kasK, light brown brow hairs
        c=blend(c,F3{1.62f,0.845f,0.52f}*dot(c,luma),std::min(1.2f*second,0.95f));
    } else if (warm>0) {
        const F3 tone=blend({1.56f,0.85f,0.6f},{1.25f,0.94f,0.81f},saturate(9-10*warm));
        const float gain=mix(1,mix(0.6f,1.6f,smooth(0,0.55f,t)),std::min(1.25f*warm,1.f));
        c=blend(c,tone*dot(c,luma),std::min(1.15f*warm,1.f))*gain;
    }
    if (px<0.16f && first< -0.2f && second==0)
        c=tint(c,first< -0.5f ? F3{1.7f,1.6f,1.46f} : F3{1.35f,1.28f,1.15f});
    if (!kume && px<0.18f && rootX>0) c=tint(c,{1.3f,1.2f,1.08f});
    return c;
}
} // namespace optics

std::array<float,3> hairReflectance(float pigmentX,float pigmentY,uint32_t type,
    uint32_t seed,uint32_t triangle,float t,float age,std::array<float,3> root,
    float density,float lengthMm,uint32_t groupCode,uint32_t segments,
    uint32_t kume,float area,bool nearForm,float nearWeight,float heightMm,float positionX,
    float normalY) {
    using namespace optics;
    using curve::operator*;
    using curve::operator+;
    static const PigmentTable albumLut;
    t=saturate(t);
    const bool grey=type!=6 && pigmentX<0.16f;
    const float young=std::ceil(255*saturate((46-age)/22))/255;
    // Lashes pack a signed axis in kume, never decode it as half floats.
    const float first=type<3 ? float(unpackHalf(uint16_t(kume))) : 0;
    const float second=type<3 ? float(unpackHalf(uint16_t(kume>>16))) : 0;
    const bool lash=type==3 || type==4;
    const float gkk=lash ? std::min(std::floor(-0.5f*std::min(area,0.f)),8.f)/8 : 0.f;
    const float tone=type==0 ? mix(1.35f,0.5f,t) :
        lash ? mix(mix(1.15f,0.2f,t),type==4 ? 1.8f : 1.15f,gkk) : 1.f;
    // Eumelanin, pheomelanin and neutral absorption, in inverse radii.
    F3 c=type==6 ? F3{0.01f,0.015f,0.025f} :
        F3{0.419f,0.697f,1.37f}*pigmentX +
        F3{0.187f,0.4f,1.05f}*std::max(pigmentY,0.f) +
        F3{1,1.04f,1.12f}*std::max(-pigmentY,0.f);
    const float sigmaG=c[1];
    for (auto& a:c) a=albumLut.sample(a*tone,grey);
    if (type==0) {
        c=scalp(c,root*1000,t,density,lengthMm,groupCode,seed,triangle,age,young,
                saturate(-8*first),pigmentX,pigmentY,sigmaG,heightMm,positionX,normalY,nearWeight);
    } else if (type==1 || type==2) {
        // kilAgzi: attenuation inside a follicle, below mesh resolution.
        const float gs=type==1 ?
            ((kume==2 || kume==3 || kume==7) ? 1.f : std::max(second,0.f)) : 0.f;
        const float end=type==1 ? (nearForm ? 0.42f : 0.9f) : 0.8f;
        const float rootShade=mix(type==1 ? 0.3f:0.5f,1,smooth(-0.1f,end,t*lengthMm));
        c=c*mix(rootShade,grey?1.f:mix(0.7f,1.9f,t),gs);
        if (type==1 && grey) {
            const float pd=((t==0 || t==1)?0.67f:0.41f)/std::max(1u,segments);
            const float akKis=saturate(-second);
            c=tint(c,{1.07f,0.97f,0.95f})*(0.5f*(parilti(seed,std::max(t-pd,0.f),akKis)
                                                     +parilti(seed,std::min(t+pd,1.f),akKis)));
        }
        if (type==1) c=tint(c,sakalTon(kume,gs,grey,nearForm,nearWeight));
        else c=brow(c,pigmentX,pigmentY,t,root[0],kume,first,second);
    } else if (lash && gkk>0) {
        if (type==3) c=tint(c,blend(white,{1.02f,0.76f,0.62f},gkk));
        else c=blend(c,F3{1.42f,0.92f,0.62f}*(0.6f*dot(c,luma)),0.85f*gkk);
    } else if (type==6) {
        c=tint(c,blend(white,{1.38f,1.2f,0.93f},young));
    }
    // Clamp the common gain rather than clipping individual channels.
    return c*(1/std::max({1.f,c[0],c[1],c[2]}));
}
}
