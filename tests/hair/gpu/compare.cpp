// Test the conversion into the three-corner rings that EnglandRPG consumes.
// The CPU has no access to any output of the WGSL kernels.
#include "../oracle.hpp"
#include "hair/age_shader/age.hpp"
#include "hair/curve.hpp"
#include "skin/gpu.hpp"
#include "skin_shaders.hpp"
#include <bit>
#include <iostream>

namespace {
using namespace nobody;
using namespace nobody::hair::curve;
using Knot=std::array<float,4>;
struct Error {
    double sum2=0, worst=0;
    size_t samples=0, worstAt=0;
    void add(double metres,size_t id) {
        if(!std::isfinite(metres)) throw std::runtime_error("Non-finite hair geometry");
        double um=metres*1e6;
        sum2+=um*um;
        ++samples;
        if(um>worst) {worst=um; worstAt=id;}
    }
    void print(const char* channel) const {
        std::cout<<"  "<<channel<<" RMS "<<std::sqrt(sum2/samples)
                 <<" um, max "<<worst<<" um at input "<<worstAt<<'\n';
    }
};
struct Check {
    Error center,radius;
    size_t count=0;
    void ring(const Mesh& mesh,size_t offset,const Knot& probe,size_t id) {
        const F3 a=mesh.vertices.at(offset).position,b=mesh.vertices.at(offset+1).position,
                 c=mesh.vertices.at(offset+2).position;
        const F3 mean=(a+b+c)/3.f;
        // The game converts these three corners to a swept sphere of this radius.
        const float r=.827f*((length(a-mean)+length(b-mean)+length(c-mean))/3.f);
        center.add(length(mean-F3{probe[0],probe[1],probe[2]}),id);
        radius.add(std::abs(r-probe[3]),id);
    }
    bool report(const char* kind,bool expectEmpty=false) const {
        std::cout<<kind<<": "<<count<<" fibres, "<<center.samples<<" knots\n";
        if(!count || expectEmpty) return !count && expectEmpty;
        center.print("center"); radius.print("radius");
        return center.worst<=1.0 && radius.worst<=.05;
    }
};
hair::Teller input(int age,std::vector<uint32_t>& packed) {
    auto strands=hair::oracle::strands();
    if(age==58) {
        packed=skin::words("teller.bin");
        return strands;
    }
    // The TS worker writes a compact table of close-up beard alternatives
    // after the actual rows. Only the latter go through yasUygula. As in the
    // runtime, keep the alternatives in source order for the C++ path.
    const int base=strands.kok.sayi;
    strands.kok.sayi+=int(hair::oracle::read<uint32_t>("young-fitted.tel").size()/hair::KELIME);
    packed=hair::oracle::read<uint32_t>("young-all.tel");
    const auto extra=hair::oracle::read<uint32_t>("young-fitted.yakin");
    strands.yakin.insert(strands.yakin.end(),extra.begin(),extra.end());
    const size_t rows=size_t(strands.kok.sayi)*hair::KELIME;
    if(packed.size()!=rows+strands.yakin.size()+hair::KELIME)
        throw std::runtime_error("Invalid combined hair fixture");
    strands.tel.assign(packed.begin(),packed.begin()+rows);
    strands.nokta=hair::oracle::read<uint32_t>("young-all.nokta");
    strands.parca=hair::oracle::read<uint32_t>("young-all.parca");
    strands.tel=hair::yasTeller(hair::oracle::head(),strands,base,age);
    // Keep the TS-packed alternatives. Update only the age-pass output
    // and the six weights from the source yakinPay, as the renderer does.
    const auto weights=skin::words("age-pay.bin");
    if(weights.size()!=91*6) throw std::runtime_error("Incomplete age table");
    std::copy(strands.tel.begin(),strands.tel.end(),packed.begin());
    std::copy_n(weights.begin()+age*6,6,packed.end()-hair::KELIME);
    return strands;
}
// src/kil/kil.ts siluetTuyu. The shader reads the offset from full density.
double silhouette(double age) {
    if(age<24) return .45*(age-8)/16;
    if(age<58) return .45+.55*(age-24)/34;
    return 1.-.30*(age-58)/32;
}
bool run(float height,int age) {
    if(age<8 || age>90) throw std::invalid_argument("Probe age outside 8 to 90");
    const auto head=hair::oracle::head(true);
    std::vector<uint32_t> packed;
    const auto original=input(age,packed);
    const auto fuzz=hair::oracle::read<uint32_t>("ayva");
    Scene scene;
    hair::makeTubes(scene,head,original,age,fuzz,height);
    const Mesh& mesh=scene.at(0);
    skin::Gpu gpu;
    std::cout<<gpu.deviceName()<<", age "<<age<<", "<<height<<" mm frame, no camera culling\n";
    std::array<uint32_t,96> params{};
    params[11]=std::bit_cast<uint32_t>(height/.05f); // K.h, such that K.h*K.mm is the requested frame
    params[16]=uint32_t(original.kok.sayi);           // K.tel
    params[23]=std::bit_cast<uint32_t>(.05f);        // K.mm, full 0.3 mm root extension
    params[26]=std::bit_cast<uint32_t>(float(silhouette(age)-1));
    params[91]=std::bit_cast<uint32_t>(float(std::ceil(255*std::clamp((46-age)/22.,0.,1.))/255.));
    const auto uniform=gpu.uniform(params);
    const auto p=gpu.storage(head.konum), n=gpu.storage(skin::words("normal.bin")),
               u=gpu.storage(head.ucgen), out=gpu.buffer(original.nokta.size()*sizeof(Knot));
    using Interval=std::array<uint32_t,2>;
    const auto intervals=gpu.buffer(params[16]*sizeof(Interval));
    gpu.compute("donustur",{{0,uniform},{1,gpu.storage(packed)},
                             {4,p},{5,n},{6,u},{7,out},{11,intervals}},(params[16]+63)/64);
    const auto knots=gpu.read<Knot>(out);
    const auto selected=gpu.read<Interval>(intervals);
    // The close view fills a long fibre over several packed source slots.
    // Take the intervals reported by telAl, retaining their physical order.
    std::vector<std::array<size_t,16>> merged(original.yakin.size()/hair::KELIME+1);
    for(size_t i=0;i<params[16];++i) {
        const auto [offset,end]=selected[i];
        if(!end) continue;
        const auto* row=original.tel.data()+i*hair::KELIME;
        const size_t m=(row[7]>>8)&255, base=row[8]&0x1fffff;
        auto& map=merged.at(row[10]>>16);
        for(size_t j=0;j<m;++j) {
            auto& old=map.at(offset+j);
            if(old && knots.at(old-1)!=knots.at(base+j))
                throw std::runtime_error("Discontinuous near-beard shader interval");
            old=1+base+j;
        }
    }
    size_t vertex=0;
    Check main;
    for(size_t i=0;i<params[16];++i) {
        const auto* row=original.tel.data()+i*hair::KELIME;
        const size_t m=(row[7]>>8)&255, base=row[8]&0x1fffff;
        const auto [offset,end]=selected[i];
        if(offset || m<2 || knots.at(base)[3]<=0) continue;
        ++main.count;
        if(end) {
            const auto& map=merged.at(row[10]>>16);
            for(size_t j=0;j<=end;++j,vertex+=3) main.ring(mesh,vertex,knots.at(map.at(j)-1),i);
        } else {
            for(size_t j=0;j<m;++j,vertex+=3) main.ring(mesh,vertex,knots.at(base+j),i);
        }
    }
    bool ok=main.report("Terminal");
    // The shader writes up to 12 fibres per triangle. Batch the buffer to
    // fit the standard Vulkan storage range without dropping any follicles.
    constexpr uint32_t batch=65536, slots=12*3;
    const auto field=gpu.storage(fuzz), output=gpu.buffer(batch*slots*sizeof(Knot));
    Check vellus;
    for(uint32_t start=0;start<fuzz.size();start+=batch) {
        const uint32_t total=std::min(batch,uint32_t(fuzz.size())-start);
        const auto first=gpu.uniform(std::array<uint32_t,4>{start,0,0,0});
        gpu.compute("ayvaUret",{{0,uniform},{4,p},{5,n},{6,u},{8,field},{9,output},{10,first}},(total+63)/64);
        const auto knots=gpu.read<Knot>(output);
        for(size_t j=0;j<total*slots;j+=3) {
            if(knots[j][3]==0) continue;
            ++vellus.count;
            for(size_t k=0;k<3;++k,vertex+=3) vellus.ring(mesh,vertex,knots[j+k],start+j/slots);
        }
    }
    ok=vellus.report("Vellus",age==8) && ok;
    if(vertex!=mesh.vertices.size()) throw std::runtime_error("Native ring count differs from shader");
    return ok;
}
}
bool compareAgeMaps();
int main(int argc,char** argv) {
    try {
        if(argc<3) throw std::runtime_error("Missing probe or reference directory");
        nobody::skin::probeDir=argv[1];
        nobody::hair::oracle::dir=argv[2];
        if(argc==4 && std::string_view(argv[3])=="--maps") return compareAgeMaps() ? 0:1;
        return run(argc>3 ? std::stof(argv[3]):350.f,argc>4 ? std::stoi(argv[4]):58) ? 0:1;
    } catch(const std::exception& e) {std::cerr<<e.what()<<'\n'; return 2;}
}
