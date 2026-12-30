// src/kil/kil.wgsl: donustur and ayvaUret, evaluated in head space.
// The engine traces real tubes. Keep all knots, independent of the camera,
// instead of applying the screen-space pass's visibility, coverage or LOD.
#include "hair.hpp"
#include "age_shader/age.hpp"
#include "curve.hpp"
#include "colour.hpp"
#include <stdexcept>

namespace nobody::hair::curve {
namespace {
using Word = uint32_t;
using F2 = std::array<float,2>;
F2 unpack(Word word) {
    return {static_cast<float>(unpackHalf(uint16_t(word))),
            static_cast<float>(unpackHalf(uint16_t(word>>16)))};
}
float snorm16(Word w) { return std::max(-1.f, float(int16_t(w & 65535))/32767.f); }
float snorm8(Word w) { return std::max(-1.f, float(int8_t(w & 255))/127.f); }
float square(float x) { return x*x; }

float fuzzScale(double age) {
    // kil.ts siluetTuyu uploads the offset from full coverage.
    // ayvaUret adds one after reading that float uniform.
    const auto segment=[age](double a, double p, double b, double q) {
        return p+(q-p)*std::clamp((age-a)/(b-a),0.,1.);
    };
    const double amount=age<24 ? segment(8,0,24,.45) :
                        age<58 ? segment(24,.45,58,1) : segment(58,1,90,.7);
    return 1.f+std::min(float(amount-1.),0.f);
}

struct Surface {
    const Kafa& head;
    const std::vector<double> normals;
    std::vector<uint8_t> visible;
    // The source uploads yakinPay once per frame, rounding to f32 only
    // after evaluating the age curves as doubles. Rounding inside smoothstep
    // can change which binary16 length the close-up beard stores.
    const std::array<double,6> weights;
    const float age, young, old, fuzzWeight, nearWeight, cheekWeight;
    explicit Surface(const Kafa& k, double years, float height)
        : head(k), normals(normaller(k)), weights(yakinPay(years)), age(float(years)),
          young(float(std::ceil(255.*std::clamp((46.-years)/22.,0.,1.))/255.)),
          old(float(weights[3])), fuzzWeight(fuzzScale(years)),
          nearWeight(1.f-smooth(std::log(88.f),std::log(196.f),std::log(height))),
          cheekWeight(1.f-smooth(std::log(225.f),std::log(350.f),std::log(height))) {}

    // The body and mouth remove occluded source triangles from the exported
    // head. Keep original triangle IDs for seeded placement and deformation,
    // but draw fibres only where the skin that carries them is drawn.
    void restrictTo(const Mesh& mappedHead) {
        const auto& kept=mappedHead.indices;
        const auto& source=head.ucgen;
        if(kept==source) return;
        if(kept.size()%3) throw std::runtime_error("Incomplete head triangle list");
        visible.resize(source.size()/3);
        size_t j=0;
        for(size_t i=0;i+2<source.size() && j<kept.size();i+=3) {
            if(source[i]==kept[j] && source[i+1]==kept[j+1] && source[i+2]==kept[j+2]) {
                visible[i/3]=1;
                j+=3;
            }
        }
        if(j!=kept.size()) throw std::runtime_error("Exported head lost source triangle order");
    }
    bool drawn(Word i) const {return visible.empty() || visible.at(i)!=0;}

    F3 p(Word i) const {
        const auto& x=head.konum;
        return {x[i*3],x[i*3+1],x[i*3+2]};
    }
    F3 n(Word i) const {
        return {float(normals[i*3]),float(normals[i*3+1]),float(normals[i*3+2])};
    }
    float lidClosure(bool left) const {
        // KAPAKORTA in kil.wgsl, upper and lower midpoint of each lid.
        const auto& lines=head.egri;
        const auto u=lines.find(left ? "kapak_ust_on_L" : "kapak_ust_on_R");
        const auto v=lines.find(left ? "kapak_alt_on_L" : "kapak_alt_on_R");
        if(u==lines.end() || v==lines.end()) return 0.f;
        const F3 a=p(u->second.at(36)), b=p(v->second.at(36));
        return 1.f-smooth(1.f,6.f,1e3f*length(a-b));
    }
};

Word pack(float x,float y) { return Word(packHalf(x)) | (Word(packHalf(y))<<16); }

// telAl: a row of the alternative beard may span several original slots.
// The first slot emits the entire continuous tube. Continuations make no
// new rings, keeping a single vertex at the common endpoint as required
// for the engine's swept-sphere chains.
struct Selected {
    std::array<Word,KELIME> q;
    float share=1.f;
    bool alternative=false;

    void youth(float years) {
        const Word profile=q[8];
        const float x=float(profile&255)/255.f, y=float((profile>>8)&255)/255.f;
        const float z=float((profile>>16)&255)/255.f;
        const float g=smooth(0.f,1.5f,years-8.f-16.f*x), mature=smooth(13.5f,23.5f,years);
        const float u=random01(q[7]>>16);
        share*=g;
        const auto [L,r]=unpack(q[4]);
        const float factor=(.3f+.7f*g)*mix(mix(1.1f,1.5f,y),1.f,mature);
        q[4]=pack(L*factor,r*std::sqrt(g)*mix(.52f+.1f*z,1.f,mature));
        const auto [kn,ks]=unpack(q[5]);
        q[5]=pack(kn/factor,ks/factor);
        const auto [tilt,lift]=unpack(q[3]);
        q[3]=pack(tilt*mix(.7f,1.f,mature),lift);
        const auto [ce,cp]=unpack(q[6]);
        q[6]=pack(mix(ce<.16f ? .4f+.3f*u : .75f+.4f*u+.5f*z,ce,mature),
                  mix(.15f,cp,mature));
        if(q[11]==7 && u>mature) q[11]=2;
    }

    void oldBeard(Word i,Word category,float weight) {
        const float x=weight*(2.f-weight);
        const float u=random01(i*7+5),v=random01(i*7+6),c=.1f+.8f*u;
        if(category==1) share=1.f-smooth(c-.1f,c,x);
        const auto [L,r]=unpack(q[4]);
        const auto [ce,cp]=unpack(q[6]);
        if(ce>=.16f) {
            q[4]=pack(mix(L,.09f*(.7f+.6f*v),x),mix(r,48.f*(.8f+.4f*u),x));
            q[6]=pack(mix(ce,.5f,x),mix(cp,.05f,x));
            const auto [tilt,lift]=unpack(q[3]);
            q[3]=pack(mix(tilt,1.2f,x),lift);
        } else {
            const float longer=mix(L,category==3 ? 1.f+v:.5f+.7f*v,x);
            q[4]=pack(longer,mix(r,std::min(r,30.f),x));
            const float factor=std::min(1.f,L/std::max(longer,1e-3f));
            const auto [kn,ks]=unpack(q[5]);
            q[5]=pack(kn*factor,ks*factor);
        }
    }

    Selected(const Teller& packed,Word i,const Surface& s) {
        std::copy_n(packed.tel.data()+i*KELIME,KELIME,q.data());
        const Word w=q[8]>>21, row=q[10]>>16, kind=w&7;
        q[8]&=0x1fffff;
        const bool beard=(q[7]&255)==1;
        if(beard && s.old>0.f) {
            q[10]&=65535;
            if(s.nearWeight>0.f) oldBeard(i,row,s.old*s.nearWeight);
            return;
        }
        if(!w) return;
        q[10]&=65535;
        const float nearShare=kind==2 ? 1.f : s.nearWeight;
        if(nearShare<=0.f) return;
        const float x=nearShare*float(s.weights[kind==1 ? (beard?4:0) : (kind==2?1:2)]);
        if(kind==3) {
            const float thin=x*float((w>>3)&15)/15.f;
            const auto [L,r]=unpack(q[4]);
            q[4]=pack(L,r*(1.f-.42f*thin));
            const auto [ce,cp]=unpack(q[6]);
            q[6]=pack(mix(ce,.42f+.25f*random01(q[7]>>16),thin),mix(cp,0.f,thin));
            const auto [ku,kv]=unpack(q[11]);
            q[11]=pack(ku,std::max(kv,.75f*thin));
            return;
        }
        const float c=.1f+.8f*random01(row ? row*7+3+(kind<<20) : i*7+5);
        if(x<=c) {
            share=1.f-smooth(c-.1f,c,x);
            return;
        }
        if(!row || ((w>>3)&15)) { share=0.f; return; }
        if(row>packed.yakin.size()/KELIME) throw std::out_of_range("hair alternative row");
        const Word knots=1+((w>>7)&15),first=q[8],rank=q[10];
        std::copy_n(packed.yakin.data()+(row-1)*KELIME,KELIME,q.data());
        alternative=true;
        share=smooth(c,c+.1f,x);
        if(unpack(q[6])[0]<.16f) share*=mix(.45f,1.f,smooth(.25f,1.f,x));
        if(kind==2 && s.age<24.f) youth(s.age);
        q[7]=(q[7]&0xffff00ffu)|(knots<<8);
        q[8]=first;
        q[10]=rank;
    }
};

struct Triangle {
    F3 p0, e1, e2, na, nb, nc;
    Triangle(const Surface& s, Word index) {
        const auto& u=s.head.ucgen;
        const size_t i=size_t(index)*3;
        if(i+2>=u.size()) throw std::out_of_range("hair root triangle");
        p0=s.p(u[i]); e1=s.p(u[i+1])-p0; e2=s.p(u[i+2])-p0;
        na=s.n(u[i]); nb=s.n(u[i+1]); nc=s.n(u[i+2]);
    }
    F3 root(float a,float b) const { return p0+a*e1+b*e2; }
    F3 normal(float a,float b) const { return unit((1.f-a-b)*na+a*nb+b*nc); }
    F3 tangent(float a,float b,F3 n) const {
        const F3 h=a*e1+b*e2;
        return unit(h-dot(h,n)*n);
    }
};

// EnglandRPG src/scene/hair.rs and src/accel/hair.rs. A triangular ring
// becomes a linear swept sphere with 0.827 times the mean corner radius.
// The triangle path uses the same geometry on hardware without that feature.
struct Tube {
    Mesh& mesh;
    F2 pigment; // optical coefficients for native fibre shading; EnglandRPG uses the linear RGB.
    F3 frame{};
    void ring(F3 center, F3 tangent, float radius, F3 colour, bool first) {
        const Word index=static_cast<Word>(mesh.vertices.size());
        if(!first) {
            constexpr Word faces[]={0,1,3, 3,1,4, 1,2,4, 4,2,5, 2,0,5, 5,0,3};
            for(Word corner:faces) mesh.indices.push_back(index-3+corner);
        }
        // Project the last radial direction onto the next normal plane to
        // keep the sides of the fallback triangle strip continuous.
        F3 u=frame-dot(frame,tangent)*tangent;
        if(dot(u,u)<1e-10f)
            u=cross(tangent, std::abs(tangent[0])<.7f ? F3{1,0,0}:F3{0,1,0});
        frame=unit(u);
        const F3 v=.8660254037844386f*unit(cross(tangent,frame));
        for(F3 normal:{frame,-.5f*frame+v,-.5f*frame-v}) {
            // fibre.glsl squares perceptual roughness for its longitudinal
            // width. 0.3962^2 = 0.726 BM + 0.812 BM^2 + 3.7 BM^20, BM=.18.
            mesh.vertices.push_back({center+(radius/.827f)*normal,normal,pigment,colour,.396206f,.046521f});
        }
    }
};

// Grouped hair codes are written by onKod / tutamKod and consumed by
// donustur. The changes below are in millimetres and micrometres.
void comb(const Surface& surface, Word code, Word seed, F3 root, F3 n, float tilt,
          float density, float group, F2& br, F2& bend, F3& h) {
    const float old=surface.old;
    const float silver=smooth(.6f,0.f,surface.young)*(1.f-old);
    const float side=silver*smooth(-34.f,-48.f,1e3f*root[0])*smooth(0.f,25.f,1e3f*root[1]);
    br[0]*=mix(1.f,1.3f,side);
    br[1]*=mix(1.f,.86f,side);
    if(surface.young>0.f) return;
    const float weight=1.f-saturate(-8.f*group);
    if(code>0x0fff && code<0x8000) {
        const float ow=float(code>>12)/7.f*weight, front=float((code>>10)&3)/3.f;
        const Word bk=(code>>6)&15;
        if(!bk) br[1]*=1.f-ow;
        else br[0]=mix(br[0],1.2f+.3f*float(bk)*mix(1.f,2.2f,old),ow);
        br[1]*=mix(1.f,mix(1.05f,1.f,front),ow);
        bend[0]=mix(bend[0],mix(.5f,.15f,old)*bend[0],ow);
        bend[1]=mix(bend[1],(180.f+260.f*random01(seed+41))*mix(mix(.4f,.3f,old),1.f,front),ow);
        const float azimuth=ow*(float(int(code&63)-64*int((code&63)>>5))*.0981748f
                                 -.0005f*bend[1]*br[0]);
        h=std::cos(azimuth)*h+std::sin(azimuth)*cross(n,h);
    } else if(code>=0x8000) {
        const float sk=saturate(density*br[0]/.45f);
        const float tw=float((code>>12)&7)/7.f*mix(smooth(.35f,.8f,sk),smooth(.03f,.15f,sk),old)*weight;
        const float du=tw*mix(.5f,1.3f,old)*1.6f*(float((code>>4)&15)/7.5f-1.f)
                       /std::max(br[0]*std::cos(tilt),1.f);
        h=unit(h+du*cross(n,h));
    }
}

float taper(Word type, float t, float lengthMm, bool white, float density,
            float beardYouth, float scalpYouth, float old, float middle, bool alternate) {
    if(type==0)
        return 1.f-mix(std::max(.6f*old,.45f*middle*(1.f-old)),.7f,scalpYouth)*t*t*t;
    if(type==1) {
        if(white) {
            const float w=beardYouth>=1.f || density<=0.f ? 1.f :
                mix(.4f,1.f,smooth(0.f,alternate?.35f:.5f,t*lengthMm));
            return (1.f-.72f*t*t)*w;
        }
        const float end=alternate ? 1.f-.55f*std::pow(t,7.f):1.12f*(1.f-.88f*std::pow(t,1.5f));
        const float start=alternate && beardYouth<=0.f ? mix(.72f,1.f,smooth(0.f,.3f,t*lengthMm)):1.f;
        return start*mix(1.f-.45f*t*t,end,beardYouth);
    }
    if(type==2 || type==5) return std::max(1.f-std::pow(t,2.5f),.08f);
    return 1.f-.92f*std::pow(t,1.25f);
}

// The age pass can lengthen a tiny follicle and scale k almost to zero.
// donustur divides both sin(k*s) and (1-cos(k*s)) by k. A 2e-7 difference
// between the CPU and Vulkan sin intrinsics can move the knot by 0.2 mm
// at the shader's k floor. Batch those shallow arcs through the same GPU
// intrinsics. At k >= 1/m a 2e-7 difference moves a knot by at most 0.2 µm.
struct ArcAngles {
    std::vector<float> angles;
    std::vector<F2> samples;
    size_t next{};
    bool collecting=false;

    F2 evaluate(float angle,bool onDevice) {
        return onDevice ? samples.at(next++) : F2{std::sin(angle),std::cos(angle)};
    }
};

void strand(Mesh& mesh, const Surface& s, const Teller& packed, Word id, ArcAngles& arcs) {
    const Selected chosen(packed,id,s);
    if(chosen.share<=0.f) return;
    const auto& q=chosen.q;
    if(!s.drawn(q[0])) return;
    const Word type=q[7]&255, m=(q[7]>>8)&255, seed=q[7]>>16;
    F2 br=unpack(q[4]), bend=unpack(q[5]);
    if(br[1]<=0.f || m<2) return; // zero-diameter slots, including invisible brow padding
    const auto [angle,lift]=unpack(q[3]);
    const auto [area,density]=unpack(q[9]);
    const auto [ce,cp]=unpack(q[6]);
    const Word code=type==0 ? q[10]>>16 : 0;
    const F2 group=(type==0 || type==1) ? unpack(q[11]) : F2{};
    const float youngScalp=type==0 ? saturate(-8.f*group[0]) : 0.f;
    const float youngBeard=type==1 ? ((q[11]==2 || q[11]==3 || q[11]==7) ? 1.f:std::max(group[1],0.f)) : 0.f;
    const float middle=smooth(58.f,64.f,s.age);
    const Triangle face(s,q[0]);
    const float a=float(q[1]&65535)/65535.f, b=float(q[1]>>16)/65535.f;
    const F3 n=face.normal(a,b), skin=face.root(a,b);
    F3 h=face.tangent(snorm16(q[2]),snorm16(q[2]>>16),n);
    if(type==0) comb(s,code,seed,skin,n,angle,density,group[0],br,bend,h);
    if(br[1]<=0.f) return;
    const float L=br[0]*1e-3f;
    float radius=br[1]*1e-6f;
    if(type==1 && density<=0.f && lift>0.f) {
        const float b8=lift/.002f;
        radius*=mix(1.f/((1.f+2.3f*b8)*(1.f+.8f*b8)),1.f,s.cheekWeight);
    }
    F3 root=skin+n*lift*1e-3f;
    if(type==3 && area<0.f) {
        const float level=std::floor(-.5f*area);
        root=root+(F3{0,1,0}-n[1]*n)*mix(7e-4f,4e-4f,std::fmod(level,9.f)/8.f)*(-area-2.f*level);
    }
    const bool lash=type==3 || type==4;
    const float stretch=lash || area==0.f ? 0.f :
        .436f*std::clamp(1.f-std::sqrt(length(cross(face.e1,face.e2)))*1e3f/area,-.3f,.5f);
    const float te=angle+stretch;
    F3 tangent=std::cos(te)*h+std::sin(te)*n;
    const F3 bn=-std::sin(te)*h+std::cos(te)*n;
    const bool reverse=type==2 && bend[0]>0.f;
    F3 curvature=(reverse ? -bend[0] : bend[0])*bn+bend[1]*cross(n,h);
    if(lash)
        orientLashes(area,density,skin,type==4,id,std::max(L,1e-3f),s.lidClosure(skin[0]>0.f),
                     tangent,curvature,radius);
    const float k=std::max(length(curvature),1e-3f);
    const bool onDevice=s.age!=58.f && k<1.f;
    if(arcs.collecting && !onDevice) return;
    const F3 axis=curvature/k;
    const float psi0=6.2832f*random01(seed);
    Tube tube{mesh,{ce,cp}};
    for(Word j=0;j<m;++j) {
        const float t=float(j)/float(m-1), distance=j==0 ? -.0003f:L*t;
        F3 p,d;
        if(reverse && t>.45f) {
            // Brow hairs turn back across the initial normal after 45 percent.
            const float a1=k*.45f*L, a2=1.25f*k*(t-.45f)*L, k2=1.25f*k;
            if(arcs.collecting) {
                arcs.angles.push_back(a1);
                arcs.angles.push_back(a2);
                continue;
            }
            const auto [s1,c1]=arcs.evaluate(a1,onDevice);
            const auto [s2,c2]=arcs.evaluate(a2,onDevice);
            const F3 t1=c1*tangent+s1*axis;
            const F3 u1=s1*tangent-c1*axis;
            p=root+s1/k*tangent+(1.f-c1)/k*axis+s2/k2*t1+(1.f-c2)/k2*u1;
            d=unit(c2*t1+s2*u1);
        } else {
            if(arcs.collecting) {
                arcs.angles.push_back(k*distance);
                continue;
            }
            const auto [sinA,cosA]=arcs.evaluate(k*distance,onDevice);
            p=root+sinA/k*tangent+(1.f-cosA)/k*axis;
            d=unit(cosA*tangent+sinA*axis);
        }
        float r=radius*taper(type,t,br[0],ce<.16f,density,youngBeard,youngScalp,s.old,middle,
                             chosen.alternative);
        if(type<2) {
            const float psi=psi0+distance*1e3f*(type==1 ? .7f:.4f);
            const float aspect=type==1 ? 1.31f:1.2f;
            r*=std::sqrt(square(aspect*std::sin(psi))+square(std::cos(psi)/aspect));
        }
        const F3 colour=hairReflectance(ce,cp,type,seed,q[0],t,s.age,skin,density,br[0],code,m-1,
                                        q[11],area,chosen.alternative,s.nearWeight,
                                        1e3f*dot(p-skin,n),p[0],n[1]);
        // Native viewer uses boyTonu before applying sigma. Preserve the
        // strand's pre-tint grey flag in the first channel, even at the tips.
        // -2 tags a grey adult beard for akS. -1 tags other grey strands.
        const float lashYouth=lash ? std::min(std::floor(-.5f*std::min(area,0.f)),8.f)/8.f : 0.f;
        const float tone=type==0 ? mix(1.35f,.5f,t) :
            lash ? mix(mix(1.15f,.2f,t),type==4 ? 1.8f:1.15f,lashYouth) : 1.f;
        const float greyTag=type==1 && density>0.f && youngBeard<1.f ? 2.f:1.f;
        tube.pigment={ce<.16f ? -(greyTag+ce*tone) : ce*tone,cp*tone};
        tube.ring(p,d,r*chosen.share,colour,j==0);
    }
}

// ayvaUret. In a framebuffer the compute pass drops off-screen hairs and
// limits the visible work queue to 24k. Generate the whole field in object
// space for the ray tracer, including hair seen by secondary rays.
Word fuzzCount(const Triangle& face, Word i, Word w) {
    const float density=float((w>>16)&255)/255.f;
    const float expected=.5f*length(cross(face.e1,face.e2))*1e4f*density*500.f;
    return std::min(Word(expected+random01(i*13+5)),12u);
}
void fuzz(Mesh& mesh,const Surface& s,Word i,Word w,Word count) {
    const Triangle f(s,i);
    const F3 n0=unit(f.na+f.nb+f.nc);
    const F3 h0=f.tangent(snorm8(w),snorm8(w>>8),n0);
    const float density=float((w>>16)&255)/255.f, lengthWeight=float(w>>24)/255.f;
    const bool ear=density>.9f;
    const float gy=s.young;
    const F3 mm=1e3f*f.p0;
    const float nose=1.f-gy*smooth(26.f,18.f,std::abs(mm[0])-8.f*smooth(-34.f,-42.f,mm[1]))
                           *smooth(34.f,24.f,mm[1])*smooth(-66.f,-58.f,mm[1]);
    if(nose<=0.f || s.fuzzWeight<=0.f || lengthWeight==0.f) return;
    for(Word j=0;j<count;++j) {
        const Word seed=i*97+j*11;
        const auto r=[seed](Word offset) { return random01(seed+offset); };
        float a=r(0),b=r(1);
        if(a+b>1.f) { a=1.f-a; b=1.f-b; }
        const F3 p0=f.root(a,b), n=f.normal(a,b);
        const float azimuth=(r(2)+r(3)-1.f)*(ear?1.5f:.8f)+gy*.8f*(random01((i>>5)*7+3)-.5f);
        const F3 h1=unit(h0-dot(h0,n)*n);
        const F3 h=std::cos(azimuth)*h1+std::sin(azimuth)*cross(n,h1);
        const float phase=r(5);
        const float L=lengthWeight*3e-3f*(.55f+.9f*r(4))*(phase>.94f?1.8f:phase<.45f?.35f:1.f)
                      *(1.f-.38f*gy)*(ear?.78f:1.f);
        const float te=ear ? .18f+.62f*r(6) : .35f+.35f*r(6);
        const float radius=.5e-6f*(12.f+11.f*r(7))*(ear?.66f:1.f);
        const F3 tangent=std::cos(te)*h+std::sin(te)*n;
        const F3 curvature=unit(-std::sin(te)*h+std::cos(te)*n+(1.f+1.6f*gy)*(r(8)-.5f)*cross(n,h))
                           *-(60.f+240.f*r(9))*(1.f+.9f*gy);
        // Distinguish vellus from pigmented terminal fibres in the native shader.
        Tube tube{mesh,{-1.f,0.f}};
        for(Word k=0;k<3;++k) {
            const float t=float(k)*.5f,c=L*t;
            const F3 p=p0+c*tangent+.5f*c*c*curvature, d=unit(tangent+c*curvature);
            const F3 colour=hairReflectance(0.f,0.f,6,seed,i,t,s.age,p0,density,L*1e3f,0,2);
            tube.ring(p,d,radius*(1.f-.45f*float(k))*nose*s.fuzzWeight,colour,k==0);
        }
    }
}

Mesh build(const Kafa& head,const Teller& packed,double age,std::span<const Word> table,float height,
           const Mesh* mappedHead) {
    Surface field(head,age,height);
    if(mappedHead) field.restrictTo(*mappedHead);
    if(table.size()!=head.ucgen.size()/3) throw std::runtime_error("vellus field topology mismatch");
    std::vector<uint8_t> count(table.size());
    size_t vellus=0;
    for(Word i=0;i<table.size();++i) if(table[i] && field.drawn(i)) {
        count[i]=static_cast<uint8_t>(fuzzCount(Triangle(field,i),i,table[i]));
        vellus+=count[i];
    }
    Mesh mesh{Hair,{},{}};
    mesh.vertices.reserve(3*(packed.nokta.size()+3*vellus));
    mesh.indices.reserve(18*(packed.parca.size()+2*vellus));
    if(packed.tel.size()%KELIME) throw std::runtime_error("incomplete packed hair row");
    ArcAngles arcs;
    const auto draw=[&] {
        for(Word i=0;i<packed.tel.size()/KELIME;++i)
            strand(mesh,field,packed,i,arcs);
    };
    if(field.age!=58.f) {
        arcs.collecting=true;
        draw();
        if(!arcs.angles.empty()) arcs.samples=arcSinCos(arcs.angles);
        arcs.collecting=false;
    }
    draw();
    if(arcs.next!=arcs.samples.size()) throw std::runtime_error("Unused hair arc samples");
    for(Word i=0;i<table.size();++i) if(count[i])
        fuzz(mesh,field,i,table[i],count[i]);
    return mesh;
}
}
}

namespace nobody::hair {
void makeTubes(Scene& scene,const Kafa& head,const Teller& packed,double age,
               std::span<const uint32_t> table,float frameHeightMm) {
    if(!(frameHeightMm>0.f)) throw std::invalid_argument("hair frame height must be positive");
    std::vector<uint32_t> generated;
    if(table.empty()) {
        generated=ayvaTablo(head);
        table=generated;
    }
    const auto* mapped=!scene.empty() && scene.front().material==MappedSkin ? &scene.front() : nullptr;
    scene.push_back(curve::build(head,packed,age,table,frameHeightMm,mapped));
}
}
