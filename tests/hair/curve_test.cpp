#include "oracle.hpp"
#include "hair/age_shader/age.hpp"
#include "hair/curve.hpp"
#include <iostream>

namespace {
using namespace nobody;
using namespace nobody::hair::curve;
void require(bool value, const char* what) {
    if(!value) throw std::runtime_error(what);
}
F3 middle(const Mesh& mesh,size_t base) {
    return (mesh.vertices[base].position+mesh.vertices[base+1].position+mesh.vertices[base+2].position)/3.f;
}

// An isolated, circularly bent fibre on an XY triangle with a known root.
// Compare centre, radius and tangent frame against the analytic arc.
void analytic() {
    Kafa k;
    k.konum={0,0,0, .001f,0,0, 0,.001f,0};
    k.ucgen={0,1,2};
    k.asil={0,1,2};
    k.bolge={12,12,12}; // inside lip exclusion for the vellus field
    k.maske["sac"]={0,0,0};
    hair::Teller packed;
    auto pair=[](double x,double y){return uint32_t(hair::packHalf(x)) | (uint32_t(hair::packHalf(y))<<16);};
    packed.tel={0,0,32767,pair(0,0),pair(8,40),pair(0,125),pair(.8,.05),5|(8u<<8),
                0,pair(1,0),0,0};
    Scene scene;
    hair::makeTubes(scene,k,packed,58);
    const Mesh& m=scene.at(0);
    require(m.vertices.size()==24 && m.indices.size()==126,"analytic tube topology");
    {
        // The body hides shoulder skin after source seeding. Neither the
        // terminal row nor the vellus field may remain on a removed triangle.
        auto cropped=k;
        cropped.konum.insert(cropped.konum.end(),{.2f,0,0,.21f,0,0,.2f,.01f,0});
        cropped.ucgen.insert(cropped.ucgen.end(),{3,4,5});
        cropped.asil.insert(cropped.asil.end(),{3,4,5});
        cropped.bolge.resize(6,22);
        auto row=packed;
        row.tel[0]=1;
        row.tel.insert(row.tel.end(),packed.tel.begin(),packed.tel.end());
        const std::array<uint32_t,2> fuzz{0,0xffff007fu};
        Scene visible;
        hair::makeTubes(visible,cropped,row,58,fuzz);
        require(visible.back().vertices.size()>48,"uncropped fuzz and strands");
        Scene filtered{Mesh{MappedSkin,{},k.ucgen}};
        hair::makeTubes(filtered,cropped,row,58,fuzz);
        require(filtered.back().vertices.size()==24,"strands on a removed triangle");
        for(const auto& v:filtered.back().vertices)
            require(v.position[0]<.02f,"detached shoulder fibre");
    }
    for(size_t i=0;i<8;++i) {
        const float t=float(i)/7.f, a=(i==0 ? -.0003f : .008f*t)*125.f;
        const F3 expected={std::sin(a)/125.f,(1.f-std::cos(a))/125.f,0.f};
        const F3 c=middle(m,i*3);
        require(length(c-expected)<5.e-9f,"analytic fibre arc");
        const float radius=40.e-6f*std::max(1.f-std::pow(t,2.5f),.08f);
        for(size_t j=i*3;j<i*3+3;++j) {
            const auto& v=m.vertices[j];
            require(std::abs(.827f*length(v.position-c)-radius)<3.e-9f,"swept sphere radius");
            require(std::abs(dot(v.normal,F3{std::cos(a),std::sin(a),0.f}))<1.e-5f,"tube frame");
        }
    }
    // Two source slots share one long, curved beard fibre at close range.
    // A young beard uses that same representation even at portrait distance.
    for(uint32_t kind:{1u,2u}) {
        packed.tel.clear();
        packed.yakin={0,0,32767,pair(0,0),pair(8,40),pair(0,125),pair(.8,.05),1,0,pair(1,0),0,0};
        for(uint32_t part=0;part<2;++part) {
            auto slot=packed.yakin;
            slot[7]=1u|(4u<<8);
            slot[8]=(kind | ((3u*part)<<3) | (6u<<7))<<21;
            slot[10]=1u<<16;
            packed.tel.insert(packed.tel.end(),slot.begin(),slot.end());
        }
        Scene merged;
        hair::makeTubes(merged,k,packed,kind==1?58:24,{},kind==1?88.f:350.f);
        const auto& beard=merged.at(0);
        require(beard.vertices.size()==21 && beard.indices.size()==108,"continuous alternative beard");
        const F3 tip={std::sin(1.f)/125.f,(1.f-std::cos(1.f))/125.f,0.f};
        require(length(middle(beard,18)-tip)<5.e-9f,"alternative beard endpoint");
        if(kind==2) {
            Scene absent;
            hair::makeTubes(absent,k,packed,8);
            require(absent.at(0).vertices.empty(),"immature beard should not be visible");
        }
    }
    // At 90 a dark beard hair seen up close is a short dark point in its
    // follicle. Check both its 90-year-old width and the extension below skin.
    packed.tel={0,0,32767,pair(0,0),pair(8,40),pair(0,125),pair(.8,.05),1|(3u<<8),
                0,pair(1,.1),2u<<16,0};
    Scene old;
    hair::makeTubes(old,k,packed,90,{},80.f);
    const auto& near=old.at(0);
    require(near.vertices.size()==9,"old beard ring count");
    const auto root=middle(near,0),tip=middle(near,6);
    const float expectedLength=static_cast<float>(hair::unpackHalf(hair::packHalf(
        .09f*(.7f+.6f*random01(6))))) * 1.e-3f;
    const float expectedRadius=static_cast<float>(hair::unpackHalf(hair::packHalf(
        48.f*(.8f+.4f*random01(5))))) * 1.e-6f;
    const float rotation=6.2832f*random01(0)-.3f*.7f;
    const float elliptic=std::hypot(1.31f*std::sin(rotation),std::cos(rotation)/1.31f);
    const auto chord=[](float arc){return 2.f*std::sin(arc*62.5f)/125.f;};
    require(std::abs(length(tip)-chord(expectedLength))<5.e-9f,"old beard point length");
    require(std::abs(length(root)-chord(.0003f))<5.e-9f,"terminal root extension");
    require(std::abs(length(root-near.vertices[0].position)*.827f-expectedRadius*elliptic)<5.e-9f,
            "old beard width");
    // The shader clamps k to 0.001 even for zero curvature. Its sine
    // intrinsic is implementation-dependent at those very small angles.
    // Check every knot, including the subterranean root, against that GPU.
    packed.tel[5]=0;
    Scene straight;
    hair::makeTubes(straight,k,packed,90,{},80.f);
    const std::array angles{-.0003f*.001f,expectedLength*.5f*.001f,expectedLength*.001f};
    const auto samples=hair::arcSinCos(angles);
    const float tilt=float(hair::unpackHalf(hair::packHalf(1.2f)));
    const F3 tangent{std::cos(tilt),0.f,std::sin(tilt)};
    for(size_t i=0;i<angles.size();++i) {
        const F3 point=middle(straight.at(0),3*i);
        require(length(point-samples.at(i)[0]/.001f*tangent)<5.e-9f,"straight age-90 arc");
    }
}

void oracleMesh() {
    auto k=hair::oracle::head(true);
    auto packed=hair::oracle::strands();
    Scene scene;
    hair::makeTubes(scene,k,packed,58);
    require(scene.size()==1 && scene[0].material==Hair,"hair material");
    const auto& m=scene.front();
    require(m.indices.size()%18==0 && m.vertices.size()%3==0,"tube topology");
    size_t strands=0, fuzz=0, previous=0;
    constexpr uint32_t tube[]={0,1,3,3,1,4,1,2,4,4,2,5,2,0,5,5,0,3};
    for(size_t i=0;i<m.indices.size();i+=18) {
        const size_t first=m.indices[i];
        require(first+5<m.vertices.size(),"invalid ring index");
        require(first==previous || first+3==previous,"noncontiguous rings");
        if(first==previous) {
            ++strands;
            if(m.vertices[first].uv[0]==-1.f && m.vertices[first].uv[1]==0.f) ++fuzz;
        }
        for(int k=0;k<18;++k) require(m.indices[i+k]==first+tube[k],"engine tube recognition");
        previous=first+6;
    }
    require(previous==m.vertices.size(),"unreferenced vertices");
    require(strands>fuzz && fuzz>0 && strands-fuzz==191623,"terminal strand counts");
    std::cout<<"Visible of "<<packed.kok.sayi<<" = "<<strands-fuzz<<", vellus "<<fuzz
             <<", "<<m.vertices.size()<<" vertices, "<<m.indices.size()/3<<" triangles\n";
    for(const auto& v:m.vertices) {
        require(std::abs(length(v.normal)-1.f)<1.e-4f,"invalid ring normal");
        require(length(v.position)<1.f,"invalid ring position");
        require(std::isfinite(v.uv[0]) && std::isfinite(v.uv[1]),"invalid fibre pigment");
        for(float c:v.colour) require(c>=0.f && c<=1.00001f,"invalid fibre reflectance");
    }
}
}
int main(int argc,char** argv) {
    if(argc>1) nobody::hair::oracle::dir=argv[1];
    analytic();
    oracleMesh();
}
