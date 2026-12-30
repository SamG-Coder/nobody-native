// The neutral 58 year old is the common basis for all ages, as in agiz/ek.ts.
#include "lip_shader.hpp"
#include "lips.hpp"
#include <stdexcept>

namespace nobody {
namespace {
using namespace mouth;

void appendMesh(Scene& scene,Yigin& raw,const std::array<float,264>& params,
                double age,const Kafa& head,const Kafa& base,const AgizKisi& k,
                const std::array<double,12>* jaw) {
    const auto attributes=raw.v;
    place(raw,params,age,head,base,jaw);
    Mesh mesh{Mouth,{},{}};
    mesh.vertices.reserve(raw.n);
    for(int i=0;i<raw.n;++i) {
        const auto* p=raw.v.data()+i*16;
        std::span<const float,16> src(attributes.data()+i*16,16);
        Vertex v;
        std::copy_n(p,3,v.position.begin());
        std::copy_n(p+4,3,v.normal.begin());
        v.uv={src[8],src[9]};
        setMaterial(v,src,k,age);
        mesh.vertices.push_back(v);
    }
    // The original last tongue ring contracts to its centre after triangulation.
    // Also keep the exact index stream when child molars contract into the gum.
    mesh.indices=std::move(raw.u);
    scene.push_back(std::move(mesh));
}

void build(Scene& scene,const Kafa& atAge,double age,const std::array<double,12>* jaw) {
    const auto k=agizKisi(58);
    const Yay upper(true,k),lower(false,k);
    const auto teeth=disler(k,upper,lower);
    Yigin mouthInterior;
    for(const auto& tooth:teeth) disAg(mouthInterior,tooth,k);
    addSoft(mouthInterior,teeth,upper,lower,k);
    auto tongue=dilAg({},k);
    const auto params=agizYas(teeth,age);
    auto pigment=agizKisi(age);
    const double u=std::min(0.,age-25)+std::max(0.,age-75);
    pigment.sari+=0.013*u+0.004*std::max(0.,age-75);
    pigment.tas=std::max(0.,pigment.tas+0.003*u);
    pigment.dentin=std::max(0.,pigment.dentin+0.02*u);
    pigment.kizar=std::max(0.,pigment.kizar+0.006*u);

    auto draw=[&](const Kafa& head,const Kafa& base) {
        appendMesh(scene,mouthInterior,params,age,head,base,pigment,jaw);
        appendMesh(scene,tongue,params,age,head,base,pigment,jaw);
    };
    if(age==58) draw(atAge,atAge);
    else {
        const auto base=kafaKur(58);
        if(age>58) {
            Kafa head=atAge;
            dudakIc(head,base,age);
            draw(head,base);
        } else draw(atAge,base);
    }
}
}

void addMouth(Scene& scene,const Kafa& head,double age) {
    build(scene,head,age,nullptr);
}

void addMouth(Scene& scene,const Kafa& head,double age,const std::array<double,12>& jaw) {
    if(age!=58) throw std::invalid_argument("Posed jaw requires the 58-year-old tissue rest frame");
    build(scene,head,age,&jaw);
}

// The coarse inner ridge is a collision proxy. The original filters it in a
// depth mask at draw time (agiz/sirt.ts). The game needs the same holes in
// the ray-traced triangles, so filter just the render mesh before building BLAS.
void removeMouthRidge(Mesh& mappedHead,const Kafa& rest58) {
    std::vector<uint8_t> inside(rest58.bolge.size());
    for(size_t i=0;i<inside.size();++i) inside[i]=mouth::ridge(rest58,uint32_t(i));
    auto& u=mappedHead.indices;
    size_t next=0;
    for(size_t i=0;i<u.size();i+=3) {
        auto a=u[i],b=u[i+1],c=u[i+2];
        if(inside.at(a)+inside.at(b)+inside.at(c)>=2) continue;
        u[next++]=a; u[next++]=b; u[next++]=c;
    }
    u.resize(next);
}

void adaptLips(Kafa& head,double age) {
    const auto base=kafaKur(58);
    if(age>58) dudakIc(head,base,age);
    const double limit=ustSinir(age,head,base);
    placeLips(head,base,age,limit);
}
} // namespace nobody
