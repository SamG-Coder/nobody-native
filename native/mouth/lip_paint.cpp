// Apply the multiplicative lip pass from src/agiz/dudakboya.wgsl in head UV
// space. The atlas stores sRGB and the shader works in linear light. Preserve
// the roughness byte, normal map, wetness and F0 for the engine's light pass.
#include "lips.hpp"
#include "lip_shader.hpp"
#include <stdexcept>

namespace nobody::mouth {
bool ridge(const Kafa& base,uint32_t i) {
    return base.bolge[i]==20 && std::hypot(base.konum[3*i]/.031,
        std::max(0.,base.konum[3*i+2]-.0505)/.041)<1.;
}

namespace {
float mix(float a,float b,float t) { return a+t*(b-a); }
float smooth(float a,float b,float x) {
    const float t=std::clamp((x-a)/(b-a),0.f,1.f);
    return t*t*(3-2*t);
}
float dot3(const F3& a,const F3& b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}
}

F2 LipFrame::kes3(float x) const {
    float k=std::clamp((x*0.5f+0.5f)*32-0.5f,0.f,31.f);
    int i=int(k),j=std::min(i+1,31);
    return {mix(cuts[i][0],cuts[j][0],k-i),mix(cuts[i][1],cuts[j][1],k-i)};
}

F3 temas(const LipPoint& p,const LipFrame& frame,const LipColour& a) {
    const float x=p.x,ax=std::abs(x),alt=p.alt;
    auto left=frame.kes3(x-0.055f),right=frame.kes3(x+0.055f),c=frame.kes3(x);
    for(int i=0;i<2;++i) c[i]=0.25f*(left[i]+right[i])+0.5f*c[i];
    const float kap=1-smooth(.4f,4.5f,1000*std::max(0.f,c[0]-c[1]));
    const float m=x*26,n=0.60f*std::sin(0.36f*m+1.1f)+0.40f*std::sin(0.83f*m+0.4f*std::sin(0.5f*m));
    const float kos=smooth(1.02f,0.80f,ax);
    const float d=1000*std::max(0.f,alt>0.5f?c[1]-p.y:p.y-std::max(c[0],c[1]));
    const float w=(alt>0.5f?a.dis[1]:std::max(a.ust2[0],0.45f))*(1+0.2f*n)
        *mix(0.45f,1,kap)*(1+0.9f*a.k0[3]*smooth(0.62f,0.95f,ax));
    const float g=std::exp(-std::pow(d/w,1.6f));
    const float koyu=mix(1-a.dis[0]-0.05f*smooth(-0.4f,1,n),
        mix(0.30f,0.90f,std::clamp(a.dis[2],0.f,1.f)),1-alt)
        *mix(0.35f,1,kap)*mix(0.45f,1,kos)*mix(1,smooth(1,0.70f,ax),0.8f*a.k0[3]);
    const float sonu=1-smooth(11,16,1000*frame.halfWidth*(ax-1));
    const float r=1-koyu*g*sonu;
    const float ac=1+a.ust2[2]*(1-alt)*kap*smooth(0.97f,0.62f,ax)*smooth(0.02f,0.45f,d)
        *std::exp(-(d/0.8f)*(d/0.8f))*(1-0.18f*n);
    const float gb=std::pow(r,1.6f)*ac;
    return {r*ac,gb,gb};
}

namespace {
F3 rest58(const LipPoint& p,const LipFrame& frame,const LipColour& a) {
    if(frame.gap<0.0006f && p.o<-2.2f) return {1,1,1};
    const float mor=a.ust2[3]*p.alt*smooth(1.15f,0.75f,p.t);
    const float fine=ince(p.k*0.43f,p.o,p.t,p.alt,p.fp,a);
    auto rgb=temas(p,frame,a);
    constexpr F3 tint{0.88f,1.10f,1.07f};
    for(int i=0;i<3;++i) rgb[i]*=mix(1,tint[i],mor)*fine;
    return rgb;
}

// At rest pembe and iceri are identically one. In an open-mouth pose,
// project toward the front of the mouth in the local head frame.
void innerEdge(F3& gain,const LipPoint& p,const LipFrame& frame,const LipColour& a) {
    if(frame.gap<=0.0006f) return;
    const float ax=std::abs(p.x);
    const float pink=a.yakin[2]*p.alt*smooth(.004f,.009f,frame.gap)*smooth(1,.72f,ax)
        *smooth(2.4f,1.15f,p.t)*smooth(9,5,p.o);
    constexpr F3 t0{1.52f,1.20f,1.36f},t1{1.55f,1.50f,1.52f};
    for(int i=0;i<3;++i) gain[i]*=mix(1,mix(t0[i],t1[i],smooth(.80f,1.15f,p.t)),pink);
    const auto c=frame.kes3(p.x);
    const float ac=smooth(.6f,3,1000*(c[0]-c[1]))*smooth(1,.88f,ax);
    if(ac<=0) return;
    const float d=1000*(p.alt>.5f?c[1]-p.y:p.y-c[0]),di=std::max(d,0.f)/.45f;
    const float g=mix(smooth(3,.9f,d)*a.ic[0],smooth(1.5f,0,d)*a.ic[1],p.alt);
    const float ac2=1.5f*(1-p.alt)*mix(.30f,1,std::clamp(a.yakin[1]+a.yakin[2],0.f,1.f))
        *std::exp(-di*std::sqrt(di));
    constexpr F3 mf{1,1.12f,1.10f},mf2{.86f,1.02f,.98f};
    for(int i=0;i<3;++i) gain[i]*=mix(1,(1-mf[i]*g)*(1+ac2*mf2[i]),ac);
}

float linear(uint8_t byte) {
    const float s=byte/255.f;
    return s<=.04045f?s/12.92f:std::pow((s+.055f)/1.055f,2.4f);
}
uint8_t srgb(float x) {
    if(!std::isfinite(x)) throw std::runtime_error("Non-finite lip colour");
    x=std::clamp(x,0.f,1.f);
    const float s=x<=.0031308f?x*12.92f:1.055f*std::pow(x,1/2.4f)-.055f;
    return uint8_t(std::round(s*255.f));
}

struct Corner {
    F2 uv,d;
    F3 normal;
    float x,y,k,o,t,alt;
};

void raster(SkinMap& skin,const Kafa& head,const Mesh& mesh,const Dudak& d,double age) {
    const auto a=dudakBoya(age);
    const auto frame=lipFrame(head);
    std::vector<Corner> corners(d.BK.size()/8);
    for(size_t i=0;i<corners.size();++i) {
        auto& c=corners[i];
        auto b=d.BK.data()+i*8;
        const uint32_t j=uint32_t(b[0]);
        const auto& v=mesh.vertices.at(j);
        c.uv={head.uv[2*j]*skin.width-.5f,head.uv[2*j+1]*skin.height-.5f};
        c.d={b[4],b[5]};
        c.alt=b[1]>=256?1.f:0.f;
        c.k=b[1]-256*c.alt;
        c.o=b[2]; c.t=b[3];
        F3 q{};
        for(int e=0;e<3;++e) q[e]=head.konum[3*j+e]-frame.center[e];
        c.x=dot3(q,frame.xAxis)/frame.halfWidth;
        c.y=dot3(q,frame.yAxis);
        c.normal=v.normal;
    }
    std::vector<bool> painted(size_t(skin.width)*skin.height);
    // Gather first so the Vulkan compute pass sees one contiguous work list
    // regardless of UV seams or packing of the outer/inner lip charts.
    std::vector<LipPoint> points;
    std::vector<size_t> offsets;
    const size_t count=age==58?size_t(d.BU58):d.BU.size();
    for(size_t i=0;i<count;i+=3) {
        const auto& A=corners[d.BU[i]];
        const auto& B=corners[d.BU[i+1]];
        const auto& C=corners[d.BU[i+2]];
        const auto [x0,y0]=A.uv;
        const float bx=B.uv[0]-x0,by=B.uv[1]-y0,cx=C.uv[0]-x0,cy=C.uv[1]-y0,area=bx*cy-by*cx;
        if(std::abs(area)<1.e-10f) continue;
        const float dudx=cy/area,dudy=-cx/area,dvdx=-by/area,dvdy=bx/area;
        auto footprint=[&](int axis) {
            const float db=B.d[axis]-A.d[axis],dc=C.d[axis]-A.d[axis];
            return std::abs(dudx*db+dvdx*dc)+std::abs(dudy*db+dvdy*dc);
        };
        const float fp=std::max(footprint(0),footprint(1));
        const auto lastX=std::min(int(skin.width)-1,int(std::floor(std::max({x0,B.uv[0],C.uv[0]}))));
        const auto lastY=std::min(int(skin.height)-1,int(std::floor(std::max({y0,B.uv[1],C.uv[1]}))));
        const auto firstX=std::max(0,int(std::ceil(std::min({x0,B.uv[0],C.uv[0]}))));
        const auto firstY=std::max(0,int(std::ceil(std::min({y0,B.uv[1],C.uv[1]}))));
        for(int y=firstY;y<=lastY;++y) for(int x=firstX;x<=lastX;++x) {
            const float u=(x-x0)*dudx+(y-y0)*dudy, v=(x-x0)*dvdx+(y-y0)*dvdy;
            if(u<-1.e-5f||v<-1.e-5f||u+v>1.00001f) continue;
            const size_t px=size_t(y)*skin.width+x;
            if(painted[px]) continue;
            painted[px]=true;
            auto interp=[&](float a0,float b,float c) { return a0+(b-a0)*u+(c-a0)*v; };
            F3 n{};
            for(int j=0;j<3;++j) n[j]=interp(A.normal[j],B.normal[j],C.normal[j]);
            const float inv=1/std::sqrt(std::max(1.e-20f,dot3(n,n)));
            const LipPoint p{interp(A.x,B.x,C.x),interp(A.y,B.y,C.y),dot3(n,frame.yAxis)*inv,fp,
                interp(A.k,B.k,C.k),interp(A.o,B.o,C.o),interp(A.t,B.t,C.t),A.alt,
                dot3(n,frame.zAxis)*inv};
            points.push_back(p);
            offsets.push_back(px*4);
        }
    }
    if(points.empty()) throw std::runtime_error("No covered lip texels");
#ifdef NOBODY_MOUTH_VULKAN
    const auto gains=lipVulkan(points,frame,a,age);
    if(gains.size()!=points.size()) throw std::runtime_error("Incomplete lip pass");
#endif
    for(size_t i=0;i<points.size();++i) {
#ifdef NOBODY_MOUTH_VULKAN
        const auto& gain=gains[i];
#else
        const auto& p=points[i];
        auto gain=age==58?rest58(p,frame,a):lipAge(p,frame,a);
        innerEdge(gain,p,frame,a);
#endif
        for(int j=0;j<3;++j) {
            auto& channel=skin.albedo[offsets[i]+j];
            channel=srgb(linear(channel)*gain[j]);
        }
    }
}
} // namespace
// agiz/sirt.ts and agiz.wgsl zarVs. The membrane belongs to the original
// inner cheek surface. Paint those texels in place so the ray tracer sees
// one surface without a coincident alpha-blended copy.
void paintMembrane(SkinMap& skin,const Kafa& head,const Kafa& base,const LipFrame& frame,double age) {
    if(frame.gap<=.00025f) return;
    const auto& upper=base.egri.at("dudak_ust_ic");
    const auto& lower=base.egri.at("dudak_alt_ic");
    const auto k=agizKisi(age);
    const auto weights=ageWeights(age);
    struct Coat { float x,y,alpha,distance; };
    std::vector<Coat> coat(base.bolge.size());
    std::vector<bool> done(coat.size()),painted(size_t(skin.width)*skin.height);
    auto sample=[&](uint32_t i) {
        if(done[i]) return coat[i];
        done[i]=true;
        double nearest=1e9;
        for(size_t j=0;j<upper.size()+lower.size();j+=2) {
            const auto other=j<upper.size()?upper[j]:lower[j-upper.size()];
            double dd=0;
            for(int a=0;a<3;++a) {
                double delta=double(base.konum[3*i+a])-base.konum[3*other+a];
                dd+=delta*delta;
            }
            nearest=std::min(nearest,dd);
        }
        const float d=float(1000*std::sqrt(nearest));
        const bool inside=base.bolge[i]==20;
        const float t=inside?std::min(1.f,.55f+d/6):std::max(0.f,.55f-d/6.4f);
        F3 p{};
        for(int j=0;j<3;++j) p[j]=head.konum[3*i+j]-frame.center[j];
        const float x=std::abs(dot3(p,frame.xAxis))/frame.halfWidth;
        const float edge=mix(smooth(1,4.2f,d),smooth(0,1.4f,d),smooth(.66f,.90f,x));
        const float dark=float(weights[3])*smooth(.010f,.016f,frame.gap)*smooth(.80f,.94f,x);
        const float alpha=t*t*(3-2*t)*(inside?1:smooth(.001f,.007f,frame.gap))*std::max(edge,dark);
        coat[i]={base.uv[2*i]*skin.width-.5f,base.uv[2*i+1]*skin.height-.5f,alpha,d};
        return coat[i];
    };
    for(size_t i=0;i<base.ucgen.size();i+=3) {
        const auto a=base.ucgen[i],b=base.ucgen[i+1],c=base.ucgen[i+2];
        if(base.bolge[a]!=20 && base.bolge[b]!=20 && base.bolge[c]!=20 &&
           (base.bolge[a]!=12 || base.bolge[b]!=12 || base.bolge[c]!=12)) continue;
        if(int(ridge(base,a))+int(ridge(base,b))+int(ridge(base,c))>=2) continue;
        const auto A=sample(a),B=sample(b),C=sample(c);
        if(!(A.alpha+B.alpha+C.alpha>0)) continue;
        const float bx=B.x-A.x,by=B.y-A.y,cx=C.x-A.x,cy=C.y-A.y,area=bx*cy-cx*by;
        if(std::abs(area)<1.e-10f) continue;
        const int x0=std::max(0,int(std::ceil(std::min({A.x,B.x,C.x}))));
        const int x1=std::min(int(skin.width)-1,int(std::floor(std::max({A.x,B.x,C.x}))));
        const int y0=std::max(0,int(std::ceil(std::min({A.y,B.y,C.y}))));
        const int y1=std::min(int(skin.height)-1,int(std::floor(std::max({A.y,B.y,C.y}))));
        for(int y=y0;y<=y1;++y) for(int x=x0;x<=x1;++x) {
            const float u=((x-A.x)*cy-(y-A.y)*cx)/area,v=((y-A.y)*bx-(x-A.x)*by)/area,w=1-u-v;
            if(u<-1.e-5f || v<-1.e-5f || w<-1.e-5f) continue;
            const size_t px=size_t(y)*skin.width+x;
            if(painted[px]) continue;
            painted[px]=true;
            std::array<float,16> raw{};
            for(int j=0;j<3;++j)
                raw[j]=1000*(w*base.konum[3*a+j]+u*base.konum[3*b+j]+v*base.konum[3*c+j]);
            raw[7]=float(Type::membrane);
            raw[8]=w*A.distance+u*B.distance+v*C.distance;
            Vertex m;
            m.normal={0,0,1};
            setMaterial(m,raw,k,age);
            const float alpha=std::clamp(w*A.alpha+u*B.alpha+v*C.alpha,0.f,1.f);
            auto* dst=skin.albedo.data()+px*4;
            for(int j=0;j<3;++j) dst[j]=srgb(mix(linear(dst[j]),m.colour[j],alpha));
            dst[3]=uint8_t(std::round(mix(float(dst[3]),255*m.roughness,alpha)));
        }
    }
}
} // namespace nobody::mouth

namespace nobody {
void paintLips(SkinMap& skin,const Kafa& atAge,const Mesh& mappedHead,double age) {
    if(!skin.width || !skin.height || skin.albedo.size()!=size_t(skin.width)*skin.height*4)
        throw std::invalid_argument("Lip shading requires a complete RGBA8 skin map");
    // The lip chart is anchored to the unmorphed head.
    const auto base=kafaKur(58);
    const auto chart=mouth::dudakKur(base);
    mouth::raster(skin,atAge,mappedHead,chart,age);
    mouth::paintMembrane(skin,atAge,base,mouth::lipFrame(atAge),age);
}
}
