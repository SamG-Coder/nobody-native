#include "eyes/eyeball.hpp"
#include "eyes/pose/pose.hpp"
#include "interchange.hpp"
#include <iostream>
#include <stdexcept>
#include <unordered_map>

namespace {
using namespace nobody;
using namespace nobody::eyes;
V3 unpack(std::array<float,3> p) {return {p[0],p[1],p[2]};}
void require(bool ok,const char* msg) {if (!ok) throw std::runtime_error(msg);}

// A closed, consistently wound substrate, and a front-facing open shell.
// The cap rim must coincide with the limbus with no positional tolerance.
void check(const Mesh& s, const Mesh& c,V3 centre,const Don& rotation) {
    require(s.material==Eyes && c.material==Cornea,"Wrong material pairing");
    std::unordered_map<uint64_t,int> edges;
    for (const Mesh* m:{&s,&c}) {
        edges.clear();
        for(const auto& v:m->vertices) {
            const double r=boy(cik(unpack(v.position),centre));
            require(r>0.008 && r<0.01261,"Invalid eye vertex location");
            require(std::abs(boy(unpack(v.normal))-1)<1e-6,"Non-unit eye normal");
            for(double x:v.colour) require(x>=0 && x<=1,"Invalid eye colour");
            if(m==&c) {
                const auto p=kat(cik(unpack(v.position),centre),1000);
                const V3 q{nok(rotation[0],p),nok(rotation[1],p),nok(rotation[2],p)};
                require(std::abs(yuzey(q).f)<1e-5,"Eye vertex off source surface");
            }
        }
        for (size_t i=0;i<m->indices.size();i+=3) {
            const auto* t=&m->indices[i];
            const V3 a=unpack(m->vertices.at(t[0]).position);
            const V3 b=unpack(m->vertices.at(t[1]).position);
            const V3 d=unpack(m->vertices.at(t[2]).position);
            const V3 cross=vek(cik(b,a),cik(d,a));
            require(boy(cross)>1e-13,"Collapsed eye triangle");
            if(m==&c) require(nok(cross,cik(a,centre))>0,"Inward clear cap winding");
            for (int k=0;k<3;++k) {
                const auto x=t[k],y=t[(k+1)%3];
                auto& n=edges[(uint64_t(std::min(x,y))<<32)|std::max(x,y)];
                n+=(x<y?1:-1);
            }
        }
        size_t open=0;
        for(auto [edge,n] : edges) if(n!=0) {require(std::abs(n)==1,"Inconsistent winding");++open;}
        if(m==&s) require(open==0,"Gap in opaque eye");
        else {
            require(open>0,"Missing cap opening");
            const auto first=c.vertices.size()-open;
            auto it=std::find_if(s.vertices.begin(),s.vertices.end(),[&](auto& v){return v.position==c.vertices[first].position;});
            require(size_t(s.vertices.end()-it)>=open,"Missing limbus");
            for(size_t i=0;i<open;++i)
                require((it+i)->position==c.vertices[first+i].position,"Gap at corneal rim");
        }
    }
}

void checkAge(int age) {
    auto face=kafaKur(age);
    pose::poseLids(face,age);
    Scene scene;
    addEyes(scene,face,age);
    validateScene(scene,{});
    require(scene.size()==10,"Missing eye parts");
    for(bool left : {true,false}) {
        const V3 centre=face.goz.at(left?"L":"R").merkez;
        const auto rotation=portraitGaze(centre,left);
        const auto& s=scene[left?0:2];
        const auto& c=scene[left?1:3];
        check(s,c,centre,rotation);
        std::cout<<"Age "<<age<<" eye "<<(left?'L':'R')<<", "<<s.vertices.size()+c.vertices.size()
                 <<" vertices, "<<(s.indices.size()+c.indices.size())/3<<" triangles\n";
    }
}
}

int main() {
    for (int age : {8,24,58,90}) checkAge(age);
}
