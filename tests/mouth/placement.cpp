#include "mouth/lips.hpp"
#include "mouth/lip_shader.hpp"
#include "interchange.hpp"
#include <iostream>
#include <stdexcept>

using namespace nobody;

namespace {
void check(bool ok,const char* reason) {
    if(!ok) throw std::runtime_error(reason);
}

void exercise(Kafa head,double age,bool open) {
    const auto base=kafaKur(58);
    const auto original=head.konum;
    Scene scene;
    if(open) {
        // ceneMat / ceneAc at 15 degrees, from src/agiz/cene.ts
        constexpr double pi=std::numbers::pi;
        const double t=15*pi/180, c=std::cos(t),s=std::sin(t),travel=.014*15/34,a=37*pi/180;
        const std::array<double,12> jaw{
             1,0,0,0, 0,c,-s,-.003-travel*std::sin(a)+.003*c+.012*s,
             0,s,c,.012+travel*std::cos(a)+.003*s-.012*c
        };
        for(size_t j=0;j<head.cene.size();++j) for(int k=0;k<3;++k) {
            double v=jaw[4*k+3];
            for(int i=0;i<3;++i) v+=jaw[4*k+i]*original[j*3+i];
            head.konum[3*j+k]=float(original[3*j+k]+head.cene[j]*(v-original[3*j+k]));
        }
        adaptLips(head,age);
        addMouth(scene,head,age,jaw);
    } else {
        addMouth(scene,head,age);
        adaptLips(head,age);
    }
    validateScene(scene,{});
    check(scene.size()==2,"Missing oral component");
    check(scene[0].vertices.size()==51266 && scene[0].indices.size()==287628,"Mouth topology changed");
    check(scene[1].vertices.size()==2478 && scene[1].indices.size()==14616,"Tongue topology changed");
    for(const auto& mesh:scene) for(const auto& v:mesh.vertices) {
        const auto [x,y,z]=v.position;
        check(std::abs(x)<.060 && y<0 && y>-.15 && z<.14 && z>-.025,"Oral vertex out of bounds");
    }
    if(age==58 && !open) check(head.konum==original,"Rest pose altered the source");
    Mesh mapped{MappedSkin,{},head.ucgen};
    mapped.vertices.resize(head.bolge.size());
    for(size_t i=0;i<mapped.vertices.size();++i) {
        std::copy_n(head.konum.data()+3*i,3,mapped.vertices[i].position.begin());
    }
    recalculateNormals(mapped,head.asil);
    if(open) {
        removeMouthRidge(mapped,base);
        check(mapped.indices.size()<head.ucgen.size(),"Expected open-jaw proxy mask");
        check(mouth::lipFrame(head).gap>0.005f,"Expected separated lips");
    }
    // A uniform input reveals the support of the lip pass and alpha leakage.
    SkinMap skin;
    skin.width=skin.height=2048;
    skin.albedo.resize(4*skin.width*skin.height,128);
    paintLips(skin,head,mapped,age);
    size_t touched=0, wet=0;
    for(size_t j=0;j<skin.albedo.size();j+=4) {
        const auto* p=skin.albedo.data()+j;
        if(p[3]!=128) ++wet;
        if(p[0]!=128 || p[1]!=128 || p[2]!=128) ++touched;
    }
    check(touched>100 && touched<skin.width*skin.height/20,"Lip shading support incorrect");
    check(open?wet>100:wet==0,"Wet membrane coverage incorrect");
    std::cout<<"age "<<age<<" jaw "<<(open?15:0)<<" deg, "
             <<mouth::lipFrame(head).gap*1000<<" mm opening, "<<touched<<" lip texels changed, "<<wet<<" wet\n";
}
}

int main() try {
    for(double age:{58.,8.,24.,90.}) exercise(kafaKur(age),age,false);
    exercise(kafaKur(58),58,true);
    return 0;
} catch(const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
