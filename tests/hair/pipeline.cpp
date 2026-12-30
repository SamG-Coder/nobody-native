#include "oracle.hpp"
#include "eyes/pose/pose.hpp"
#include <iostream>
#include <iomanip>

// This exercises all preceding geometry and rest-pose calculations. Even
// small differences in those inputs can change the subsequent seed stream.
using namespace nobody;
using namespace nobody::hair;
namespace {
template<class T> bool compare(const char* name,const std::vector<T>& a,const std::vector<T>& b) {
    size_t diff=0;
    double maxErr=0;
    for(size_t i=0;i<std::min(a.size(),b.size());++i) if(a[i]!=b[i]) {
        ++diff;
        maxErr=std::max(maxErr,std::abs(double(a[i])-b[i]));
    }
    std::cout<<name<<" "<<a.size()<<" native, "<<b.size()<<" reference, "<<diff
             <<" different in shared range, maximum error "<<std::setprecision(9)<<maxErr<<'\n';
    return diff==0&&a.size()==b.size();
}
}
int main(int argc,char** argv) {
    if(argc>1) oracle::dir=argv[1];
    auto raw=kafaKur(58);
    bool ok=compare("raw",raw.konum,oracle::read<float>("konum"));
    auto posed=raw;
    eyes::pose::poseLids(posed,58,true);
    ok &= compare("planted",posed.konum,oracle::read<float>("planted"));
    auto roots=kokler(raw);
    ok &= compare("triangles",roots.ucgen,oracle::read<uint32_t>("all.ucgen"));
    ok &= compare("barycentrics",roots.agirlik,oracle::read<float>("all.agirlik"));
    ok &= compare("uv",roots.uv,oracle::read<float>("all.uv"));
    ok &= compare("type",roots.tur,oracle::read<uint8_t>("all.tur"));
    ok &= compare("diameter",roots.cap,oracle::read<uint8_t>("all.cap"));
    ok &= compare("greys",roots.ak,oracle::read<uint8_t>("all.ak"));
    ok &= compare("display pigment",kokHaritasi(raw),oracle::read<uint8_t>("kok58"));
    if(argc>2&&std::string_view(argv[2])=="--ages") {
        std::vector<uint8_t> last;
        size_t previous=0;
        for(double age:{8.,24.,43.,58.,90.}) {
            auto map=kokHaritasi(raw,age);
            if(map.size()!=1024*1024*4 || map==last)
                throw std::runtime_error("Unexpected hair-root tint map");
            last=std::move(map);
            auto live=kafaKur(age);
            eyes::pose::poseLids(live,age);
            Scene scene;
            addHair(scene,live,age);
            if(scene.size()!=1||scene.front().material!=Hair)
                throw std::runtime_error("Missing strand mesh");
            const auto& mesh=scene.front();
            if(mesh.vertices.empty()||mesh.vertices.size()==previous||mesh.indices.size()%18)
                throw std::runtime_error("Unexpected strand counts");
            for(auto i:mesh.indices) if(i>=mesh.vertices.size())
                throw std::runtime_error("Invalid strand vertex index");
            for(const auto& v:mesh.vertices) {
                for(float f:v.position) if(!(std::abs(f)<.5f))
                    throw std::runtime_error("Invalid strand centre");
                double length=0;
                for(float f:v.normal) length+=f*f;
                if(!(std::abs(length-1)<.001)) throw std::runtime_error("Invalid strand normal");
                for(float f:v.colour) if(!(f>=0&&f<=1.00001f))
                    throw std::runtime_error("Invalid strand pigment");
            }
            previous=mesh.vertices.size();
            std::cout<<"Age "<<age<<" -> "<<previous<<" vertices and "<<mesh.indices.size()/3
                     <<" triangles across "<<previous/3-mesh.indices.size()/18<<" strands\n";
        }
    }
    return ok?0:1;
}
