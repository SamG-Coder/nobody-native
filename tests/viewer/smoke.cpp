#include "interchange.hpp"
#include "renderer.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace nobody;
using namespace nobody::viewer;

int main() try {
    const auto k=kafaKur(58);
    Mesh head{MappedSkin};
    head.vertices.resize(k.uv.size()/2);
    head.indices=k.ucgen;
    for(size_t i=0;i<head.vertices.size();++i) {
        auto& v=head.vertices[i];
        std::copy_n(k.konum.data()+3*i,3,v.position.begin());
        std::copy_n(k.uv.data()+2*i,2,v.uv.begin());
        v.colour={1,1,1};
        v.roughness=1.f;
    }
    recalculateNormals(head,k.asil);
    // Calibration texture. Warm skin tint and flat normals with packed oil/film.
    SkinMap skin{1,1,{199,135,113,132},{128,128,255,6}};
    Scene scene;
    scene.push_back(std::move(head));
    validateScene(scene,skin);
    Renderer renderer(std::move(scene),std::move(skin));
    Camera camera;
    camera.yaw=0;
    camera.pitch=0;
    constexpr unsigned w=161,h=179;
    auto first=renderer.render(camera,w,h,0,8);
    std::vector<uint8_t> original(first.begin(),first.end());
    const auto pixel=[&](int x,int y,int channel){return int(original[4*(x+w*y)+channel]);};
    int r=0,b=0,n=0;
    for(unsigned y=h/4;y<h*3/4;y++) for(unsigned x=w*2/5;x<w*3/5;x++) {
        r+=pixel(x,y,0); b+=pixel(x,y,2); n++;
    }
    if(first.size()!=4*w*h || r/n<75 || (r-b)/n<18 || pixel(0,0,0)>90 || pixel(0,0,3)!=255)
        throw std::runtime_error("Studio failed to light and resolve the reference head");
    auto side=camera;
    side.yaw=-65;
    renderer.render(side,128,145,0,2);
    renderer.render(camera,w,h,0,3);
    auto progressive=renderer.render(camera,w,h,3,5);
    for(size_t i=0;i<progressive.size();++i)
        if(std::abs(int(original[i])-int(progressive[i]))>1)
            throw std::runtime_error("Rendering after a resize and splitting samples changed the resolved image");
    try {
        renderer.render(side,w,h,8,1);
        throw std::runtime_error("Stale samples were reused after moving the camera");
    } catch(const std::invalid_argument&) {}
    std::cout<<"Vulkan studio passed. Mean red "<<r/n<<" and blue "<<b/n<<".\n";
    return 0;
} catch(const std::exception& e) {
    std::cerr<<"Studio test: "<<e.what()<<'\n';
    return 1;
}
