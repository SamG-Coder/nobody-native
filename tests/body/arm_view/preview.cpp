// Orthographic sculpt check. Output rows are the subject's left and right.
// Columns show the full arm, front, knuckles, palm, then the back.
#include "common.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <unordered_map>

namespace nobody::body { void addArms(Scene&); }

using Vec = std::array<float,3>;
static Vec operator+(Vec a, Vec b) { return {a[0]+b[0],a[1]+b[1],a[2]+b[2]}; }
static Vec operator-(Vec a, Vec b) { return {a[0]-b[0],a[1]-b[1],a[2]-b[2]}; }
static Vec operator*(Vec a, float b) { return {a[0]*b,a[1]*b,a[2]*b}; }
static Vec cross(Vec a, Vec b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
static float dot(Vec a, Vec b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
static Vec unit(Vec a) { return a*(1/std::sqrt(std::max(1e-30f,dot(a,a)))); }

#include "contact.hpp"
static void check(const nobody::Mesh& m) {
    struct Edge { int count = 0, direction = 0; };
    std::unordered_map<uint64_t,Edge> edges;
    size_t degenerate=0, reversed=0, nonunit=0;
    float volume = 0;
    for (auto& v : m.vertices) {
        for (auto a : {v.position,v.normal,v.colour})
            for (float f : a) if (!std::isfinite(f)) throw std::runtime_error("Nonfinite mesh");
        nonunit += std::abs(dot(v.normal,v.normal)-1)>0.001f;
    }
    for (size_t i=0; i<m.indices.size(); i+=3) {
        const auto& a = m.vertices.at(m.indices.at(i));
        const auto& b = m.vertices.at(m.indices.at(i+1));
        const auto& c = m.vertices.at(m.indices.at(i+2));
        Vec n = cross(b.position-a.position,c.position-a.position);
        degenerate += dot(n,n) < 1e-22f;
        if (dot(n,a.normal+b.normal+c.normal) < 0) {
            if (reversed<8) std::cout << "Reversal at " << a.position[0] << ' ' << a.position[1] << ' ' << a.position[2] << " cage " << i/384 << '\n';
            ++reversed;
        }
        volume += dot(n,a.position)/6;
        for (int j=0; j<3; ++j) {
            auto x=m.indices[i+j], y=m.indices[i+(j+1)%3];
            auto& e=edges[(uint64_t(std::min(x,y))<<32) | std::max(x,y)];
            ++e.count;
            e.direction += x < y ? 1 : -1;
        }
    }
    int boundary=0, nonmanifold=0, orientation=0;
    for (const auto& [_,e] : edges) {
        boundary += e.count==1;
        nonmanifold += e.count>2;
        orientation += e.count==2 && e.direction!=0;
    }
    int64_t chi = int64_t(m.vertices.size()) - int64_t(edges.size()) + int64_t(m.indices.size()/3);
    std::cout << "V " << m.vertices.size() << " F " << m.indices.size()/3
              << " degenerate " << degenerate << " reversed " << reversed
              << " nonunit " << nonunit << " boundary " << boundary
              << " nonmanifold " << nonmanifold << " winding " << orientation
              << " signed litres " << volume*1000 << " Euler " << chi << '\n';
    if (degenerate || reversed || nonunit || boundary || nonmanifold ||
        orientation || volume<=0 || chi!=2) throw std::runtime_error("Invalid arm mesh");
}

// Two samples along each axis before downsampling.
constexpr int W=672, H=1200, columns=5;
struct Pixel { float depth=-1e9f; Vec normal{}, colour{}; };
using RGB=std::array<unsigned char,3>;
using Image=std::vector<RGB>;

static void tile(const nobody::Scene& scene, Image& image, int row, int col, float wrist) {
    const float side = row==0 ? 1.f : -1.f;
    const float angle = side * std::array{0.33f,0.f,1.571f,-1.571f,3.142f}[col];
    const Vec right{std::cos(angle),0,-std::sin(angle)}, front{std::sin(angle),0,std::cos(angle)};
    auto rotate = [&](Vec p) -> Vec { return {dot(p,right),-p[1],dot(p,front)}; };
    auto use = [&](Vec p) { return p[0]*side>0 && (col==0 || p[1]<wrist); };
    float x0=1e9f,y0=1e9f,x1=-1e9f,y1=-1e9f;
    for (const auto& m : scene) for (const auto& v : m.vertices) if (use(v.position)) {
        auto [x,y,z]=rotate(v.position);
        x0=std::min(x0,x); y0=std::min(y0,y); x1=std::max(x1,x); y1=std::max(y1,y);
    }
    if (x1<=x0 || y1<=y0) return;
    const float scale=.91f*std::min(W/(x1-x0),H/(y1-y0));
    const Vec offset{W*.5f-(x1+x0)*.5f*scale,H*.5f-(y1+y0)*.5f*scale,0};
    std::vector<Pixel> buf(W*H);
    for (const auto& m : scene) for (size_t i=0; i<m.indices.size(); i+=3) {
        const auto& a=m.vertices[m.indices[i]];
        const auto& b=m.vertices[m.indices[i+1]];
        const auto& c=m.vertices[m.indices[i+2]];
        if (!use(a.position) && !use(b.position) && !use(c.position)) continue;
        Vec p=rotate(a.position)*scale+offset, q=rotate(b.position)*scale+offset, r=rotate(c.position)*scale+offset;
        Vec s=q-p, t=r-p;
        const float d=s[0]*t[1]-s[1]*t[0];
        if (std::abs(d)<1e-7f) continue;
        int l=std::max(0,int(std::min({p[0],q[0],r[0]}))), u=std::min(W-1,int(std::max({p[0],q[0],r[0]})));
        int j=std::max(0,int(std::min({p[1],q[1],r[1]}))), k=std::min(H-1,int(std::max({p[1],q[1],r[1]})));
        for (int y=j; y<=k; ++y) for (int x=l; x<=u; ++x) {
            const float xx=x-p[0], yy=y-p[1], v=(xx*t[1]-yy*t[0])/d, w=(yy*s[0]-xx*s[1])/d, h=1-v-w;
            if (std::min({h,v,w})<-.00001f) continue;
            auto& out=buf[y*W+x];
            const float z=p[2]+s[2]*v+t[2]*w;
            if (z<=out.depth) continue;
            out.depth=z;
            out.normal=rotate(unit(a.normal*h+b.normal*v+c.normal*w));
            out.colour=a.colour*h+b.colour*v+c.colour*w;
        }
    }
    const Vec key=unit({-.68f,-.8f,.82f}), half=unit(key+Vec{0,0,1}), rim=unit({.81f,-.15f,-.32f});
    for (int y=0; y<H; ++y) for (int x=0; x<W; ++x) {
        const Pixel& p=buf[y*W+x];
        if (p.depth<-1e8f) continue;
        // Short-range occlusion under curled fingers and between knuckles.
        float occ=0;
        for (int i=0; i<24; ++i) {
            const float a=i*2.4f, rad=(.0006f+.00002f*i*i)*scale;
            int xx=x+int(rad*std::cos(a)), yy=y+int(rad*std::sin(a));
            if (xx<0 || xx>=W || yy<0 || yy>=H) continue;
            Vec delta{float(xx-x),float(yy-y),buf[yy*W+xx].depth-p.depth};
            if (std::abs(delta[2])<.038f*scale) occ+=std::max(0.f,dot(unit(delta),p.normal)-.05f);
        }
        float lit=.26f+1.02f*std::max(0.f,dot(p.normal,key))+.58f*std::max(0.f,dot(p.normal,rim));
        float spec=.075f*std::pow(std::max(0.f,dot(p.normal,half)),35.f);
        auto& dst=image[(row*H+y)*columns*W+col*W+x];
        for (int ch=0; ch<3; ++ch) {
            float linear=(lit*p.colour[ch]+spec)*std::exp(-occ*.087f);
            dst[ch]=static_cast<unsigned char>(255*std::pow(std::clamp(linear,0.f,1.f),1/2.2f));
        }
    }
}

int main(int argc, char** argv) {
    if (argc!=3) return 2;
    nobody::Scene scene;
    nobody::body::addArms(scene);
    if (scene.empty()) return 1;
    size_t intersections=0;
    for (auto& mesh : scene) {
        check(mesh);
        intersections+=contact(mesh);
    }
    Image out(columns*W*2*H,RGB{32,37,45});
    for (int r=0; r<2; ++r) for (int c=0; c<columns; ++c) tile(scene,out,r,c,std::stof(argv[2]));
    std::ofstream f(argv[1],std::ios::binary);
    f << "P6\n" << W*columns << ' ' << H*2 << "\n255\n";
    f.write(reinterpret_cast<const char*>(out.data()),out.size()*sizeof(RGB));
    return f && !intersections ? 0 : 1;
}
