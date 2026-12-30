// src/giysi/yuzey.ts and the resting, dry state of yuzey.wgsl. Coordinates
// are in metres after upload to the shader. Retain float intermediates here.
#include "yuzey.hpp"
#include "kalip.hpp"
#include "textile.hpp"
#include "head/head.hpp"
#include "tables.hpp"

#include <numbers>

namespace nobody::body {

BodyFrame bodyFrame(double age) {
    // src/yas/yas.ts, BEDEN
    constexpr V3 scale[] = {{.73,.8,.77},{.95,.95,.95},{1,1,1},{1,1,1}};
    constexpr V3 shift[] = {{0,.013,-.005},{0,.007,-.002},{0,0,0},{0,.016,0}};
    const auto weights = head::agirlik(age);
    BodyFrame result{};
    for (int j = 0; j < 4; ++j) for (int c = 0; c < 3; ++c) {
        result.scale[c] += weights[j]*scale[j][c];
        result.shift[c] += weights[j]*shift[j][c];
    }
    return result;
}

std::vector<Row> shirtRows() {
    const double t = TISORT.yaka.kalin * .5, pi = std::numbers::pi;
    std::vector<Row> rows;
    for (double v : {3.6,2.7,1.8,1.,.4,0.}) rows.push_back({v,-t,0,pi});
    for (int i = 5; i > 0; --i) {
        double a = i/6. * pi;
        rows.push_back({0,t*std::cos(a),t*std::sin(a),a});
    }
    for (int i = 0; i <= 12; ++i) rows.push_back({i/3.,t,0,0});
    rows.push_back({4.04,.5*t,0,0});
    rows.push_back({4.12,.1,0,0});
    for (double v = 4.4; v < 5; v += .3) rows.push_back({v,0,0,0});
    for (int i = 0; i <= 3*(R-1-YK-1); ++i) rows.push_back({YK+1+i/3.,0,0,0});
    if (rows.size() != SHIRT_ROWS) throw std::logic_error("Shirt row count");
    // The liner has a separate index strip. It closes the space between
    // the cut skin proxy and inside of the collar.
    for (V3 p : {V3{.7,0,0},V3{.8,3,1},V3{1,7,2.5},V3{1.4,13,3.5},
                 V3{2.2,22,3},V3{3.2,34,2},V3{3.8,46,0}})
        rows.push_back({p[0],-t-p[1],p[2],4.5*pi});
    return rows;
}

namespace {
using F3 = std::array<float,3>;
using F4 = std::array<float,4>;
F3 f3(const V3& v) { return {float(v[0]),float(v[1]),float(v[2])}; }
F3 operator+(F3 a, F3 b) { return {a[0]+b[0],a[1]+b[1],a[2]+b[2]}; }
F3 operator-(F3 a, F3 b) { return {a[0]-b[0],a[1]-b[1],a[2]-b[2]}; }
F3 operator*(float s, F3 a) { return {s*a[0],s*a[1],s*a[2]}; }
F3 operator*(F3 a, F3 b) { return {a[0]*b[0],a[1]*b[1],a[2]*b[2]}; }
F3 operator/(F3 a, F3 b) { return {a[0]/b[0],a[1]/b[1],a[2]/b[2]}; }
float dot(F3 a, F3 b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
F3 cross(F3 a, F3 b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
F3 unit(F3 v) { return (1.f/std::sqrt(std::max(dot(v,v),1e-30f)))*v; }
template<typename T> T mix(T a,T b,float t) { return (1-t)*a+t*b; }
float smooth(float a,float b,float v) {
    const float t = std::clamp((v-a)/(b-a),0.f,1.f);
    return t*t*(3-2*t);
}

struct Age {
    F3 scale, shift;
    float uz, stretch, cw, kw, yd, oy;
    explicit Age(double age) {
        auto [o,y] = bodyFrame(age);
        scale = f3(o);
        shift = f3(y);
        // src/giysi/ek.ts yasla and kolYaz. Head-on view uses kolBak=1.
        double ext = (1-o[1])*.474+y[1];
        double child = std::clamp((.95-o[0])/(.95-.73),0.,1.);
        uz = float(ext);
        stretch = float(ext*head::yum(.032,.057,ext));
        cw = float(child);
        yd = float(head::yum(0.,1.,4*std::max(std::abs(1-o[0])/.05,std::abs(y[1])/.016)));
        kw = float(1-child);
        oy = dot(scale,{1.f/3,1.f/3,1.f/3});
    }
};

// cocukFark(): base-91, channel-major residuals from the child's separately
// tailored shirt. Each residual predicts against upper and left neighbours.
std::vector<F3> childOffsets() {
    std::array<int,256> digits;
    digits.fill(-1);
    int index = 0;
    for (int c=32; c<127; ++c)
        if (c!=92 && c!=39 && c!=96 && c!=126) digits[c]=index++;
    auto data = tables::giysi_cocuk_VERI;
    size_t cursor = 0;
    auto read = [&] {
        int val = digits[static_cast<unsigned char>(data.at(cursor++))];
        if (val<0) throw std::runtime_error("Invalid child shirt digit");
        return val;
    };
    std::vector<F3> offsets(N);
    std::vector<int> field(N);
    for (int axis = 0; axis < 3; ++axis) for (int v = 0; v < N; ++v) {
        int residual;
        if (data.at(cursor)=='~') {
            ++cursor;
            int hi = read();
            residual = hi*91+read()-4140;
        } else residual = read()-45;
        const bool left = v%A != 0, above = v>=A;
        field[v] = residual + (left?field[v-1]:0) + (above?field[v-A]:0)
                   - (left && above?field[v-A-1]:0);
        offsets[v][axis] = float(field[v]/10000.);
    }
    if (cursor != data.size()) throw std::runtime_error("Child shirt table length");
    return offsets;
}

// Project against the same 384 x 192 spherical distance field as the drape
// solver, converted to the GPU's float metre representation.
struct Contact { float distance; F3 normal; };
Contact contact(const Beden& field,F3 q) {
    const F3 p = q-F3{0,-.230f,-.025f};
    float r = std::sqrt(dot(p,p));
    float x = (std::atan2(p[0],p[2])/6.2831853f+.5f)*NP-.5f;
    float y = std::clamp(std::acos(std::clamp(p[1]/r,-1.f,1.f))/3.14159265f*NT-.5f,0.f,NT-1.001f);
    int i = int(std::floor(x)), j = int(std::floor(y));
    float a = x-std::floor(x), b = y-std::floor(y);
    F4 h;
    for (int c=0;c<4;++c) {
        auto at = [&](int col,int row) {
            float v = field.h[4*(row*NP+(col+NP)%NP)+c];
            return c ? v : v/1000.f;
        };
        h[c]=mix(mix(at(i,j),at(i+1,j),a),mix(at(i,j+1),at(i+1,j+1),a),b);
    }
    F3 normal = unit({h[1],h[2],h[3]});
    return {(r-h[0])*dot(normal,p)/r,normal};
}

struct Basis {
    F4 w,d;
    explicit Basis(float a) :
        w{(1-a)*(1-a)*(1-a)/6, (4-6*a*a+3*a*a*a)/6,
          (1+3*a+3*a*a-3*a*a*a)/6, a*a*a/6},
        d{-(1-a)*(1-a)*.5f,(3*a*a-4*a)*.5f,(1+2*a-3*a*a)*.5f,a*a*.5f} {}
};
struct Patch { F3 p{},u{},t{}; };
Patch sample(const std::vector<F3>& grid,float u,float v) {
    int i = int(u), j = std::min(int(v),R-2);
    Basis a(u-i), b(v-j);
    Patch result;
    for (int y=0;y<4;++y) for (int x=0;x<4;++x) {
        int c = (i+x-1+A)%A, r = j+y-1;
        auto at = [&](int row) { return grid[row*A+c]; };
        F3 k = r<0 ? 2.f*at(0)-at(1) : r>=R ? 2.f*at(R-1)-at(R-2) : at(r);
        result.p = result.p + (a.w[x]*b.w[y])*k;
        result.u = result.u + (a.d[x]*b.w[y])*k;
        result.t = result.t + (a.w[x]*b.d[y])*k;
    }
    return result;
}

void surfacePoint(Vertex& v, const std::vector<F3>& grid, const std::vector<F3>& delta,
                  const Beden& field, const Age& age, float u, Row row, bool portrait) {
    float r=float(row[0]), out=float(row[1]), lift=float(row[2]), angle=float(row[3]);
    Patch a = sample(grid,u,r);
    F3 n = unit(cross(a.u,a.t)), up = -1.f*unit(a.t);
    auto e = contact(field,a.p);
    float gap = mix(.0008f,.00058f,smooth(YK-.3f,YK+1.f,r));
    float excess = gap-e.distance;
    float it = std::max(0.f,excess+.00025f);
    float push = excess>.00025f ? excess : it*it/.001f;
    F3 base = a.p + push*e.normal;
    if (push>.0001f) for(int pass=0;pass<2;++pass) {
        auto f = contact(field,base);
        base = base + std::max(0.f,gap-f.distance)*f.normal;
    }
    F3 q = base + .001f*(out*n+lift*up);
    float f = u*6.2831853f/A;
    float w = portrait ? .6f*std::sin(4*f+1.3f)+.25f*std::sin(7*f+4.f)+.07f*std::sin(13*f+.7f) : 0.f;
    float edge = std::clamp(1-r/YK,0.f,1.f);
    q = q + (.001f*edge)*((.2f+.2f*w)*n+(.55f*w)*up);
    auto stretch = [&](F3 point) {
        float k = std::max(0.f,-.24f-point[1])/.234f;
        return point*age.scale + age.shift - F3{0,age.uz*2*k*k/(k+.15f),0};
    };
    v.position = stretch(q);
    v.normal = unit((std::cos(angle)*n+std::sin(angle)*up)/age.scale);
    if (age.cw > 0) {
        const auto d = sample(delta,u,r);
        float kt = std::max(0.f,-.24f-base[1])/.234f;
        float uzT = age.uz*2*kt*(kt+.3f)/((kt+.15f)*(kt+.15f))/.234f*age.cw;
        F3 u8 = a.u*age.scale + F3{0,uzT*a.u[1],0} + age.cw*d.u;
        F3 t8 = a.t*age.scale + F3{0,uzT*a.t[1],0} + age.cw*d.t;
        F3 n8 = unit(cross(u8,t8)), y8 = -1.f*unit(t8);
        F3 b8 = stretch(base) + age.cw*d.p;
        float yk = 1-smooth(YK,YK+3,r);
        if (yk>0) {
            auto h = contact(field,(b8-age.shift)/age.scale);
            constexpr float bo = .0008f+.0005f;
            if (h.distance<bo && h.distance>-.007f)
                b8=b8+(age.cw*yk*(bo-h.distance))*h.normal*age.scale;
        }
        float asn = angle>9 ? age.cw*.0006f*std::max(0.f,-out-.75f) : 0;
        F3 dis = q-base;
        v.position = b8 + mix(age.oy,1.f,age.cw)*(dot(dis,n)*n8+(dot(dis,up)-asn)*y8);
        v.normal = unit(std::cos(angle)*n8+std::sin(angle)*y8);
    }
    // Bend overhanging fabric around the shoulder, transforming the normal
    // by the inverse transpose of the same deformation.
    float xs = .195f*age.scale[0], dx = std::abs(v.position[0])-xs;
    if (age.kw>0 && dx>0) {
        float kb=.055f*age.scale[0], sg=std::copysign(1.f,v.position[0]);
        float fall=std::exp(-dx/kb), distance=kb*(1-fall);
        float ax=mix(1.f,fall,age.kw), cx=-age.kw*2.3f*(1-fall)*sg;
        v.position[0]=sg*(xs+mix(dx,distance,age.kw));
        v.position[1]-=age.kw*2.3f*(dx-distance);
        F3 normal=v.normal;
        v.normal=unit({normal[0]-cx*normal[1],ax*normal[1],ax*normal[2]});
    }
}

float columnU(int c) { return float(c>4*NF ? c-1 : c)/4; }

// Vertex material baking has no screen derivatives. Use local mesh
// derivatives within the current pattern piece, one-sided at cut edges.
void shadePoint(Mesh& mesh,const UVField& field,const Age& age,
                const std::vector<Row>& rows,int c,int r) {
    int id=r*FS+c;
    auto& vertex=mesh.vertices[id];
    bool collar=rows[r][0]<YK+.02;
    int x0=id-(c!=0 && c!=4*NF+1), x1=id+(c!=FS-1 && c!=4*NF);
    int y0=id-FS*(r!=0 && r!=SHIRT_ROWS && (rows[r-1][0]<YK+.02)==collar);
    int y1=id+FS*(r!=SHIRT_ROWS-1 && r!=SHIRT_ROWS+LINER_ROWS-1 && (rows[r+1][0]<YK+.02)==collar);
    auto component=[&](int a,int b,int channel) {
        return (mesh.vertices[b].uv[channel]-mesh.vertices[a].uv[channel])/
               float(b-a>=FS ? (b-a)/FS : b-a);
    };
    float tx=component(x0,x1,0), ty=component(x0,x1,1);
    float sx=component(y0,y1,0), sy=component(y0,y1,1);
    F3 px=(1.f/(x1-x0))*(mesh.vertices[x1].position-mesh.vertices[x0].position);
    F3 py=(float(FS)/(y1-y0))*(mesh.vertices[y1].position-mesh.vertices[y0].position);
    float det=tx*sy-ty*sx;
    float inv=std::abs(det)<1e-12f ? 0.f : 1.f/det;
    F3 X=inv*(sy*px-ty*py), Y=inv*(tx*py-sx*px);
    F3 n=vertex.normal;
    X=unit(X-dot(n,X)*n+F3{1e-9f,0,0});
    Y=unit(Y-dot(n,Y)*n+F3{0,-1e-9f,0});
    float dx=(field.duz[x1][3]-field.duz[x0][3])/(x1-x0);
    float dy=(field.duz[y1][3]-field.duz[y0][3])*FS/(y1-y0);
    float ex=inv*(dx*sy-dy*ty), ey=inv*(dy*tx-dx*sx);
    float len=std::hypot(ex,ey);
    if (len<1e-9f) {ex=0;ey=1;len=1;}
    float width=std::hypot(tx,ty),height=std::hypot(sx,sy);
    shadeTextile(vertex,{field.duz[id],columnU(c),float(rows[r][0]),float(rows[r][3]),
                 age.oy,age.cw,age.yd,X,Y,{ex/len,ey/len},
                 std::max(width,height),std::min(width,height),std::hypot(tx,sx),std::hypot(ty,sy)});
}
} // namespace

void shirtSurface(Scene& scene, const Dikilmis& D58, double age, bool portrait) {
    if (D58.P.size()!=3*N || D58.beden.h.size()!=4*NP*NT)
        throw std::invalid_argument("Shirt control grid or field size");
    auto rows=shirtRows();
    std::vector<F3> grid(N);
    for(int i=0;i<N;++i) for(int k=0;k<3;++k) grid[i][k]=D58.P[3*i+k]/1000.f;
    const Age frame(age);
    const auto delta = frame.cw>0 ? childOffsets() : std::vector<F3>{};
    const auto uv=shirtUV(D58.P,rows,frame.stretch,frame.cw,frame.kw);
    Mesh mesh{Cloth,{},{}};
    mesh.vertices.resize(FS*rows.size());
    mesh.indices.reserve(6*(FS-2)*(rows.size()-2));
    for (int r=0;r<int(rows.size());++r) for (int c=0;c<FS;++c) {
        const uint32_t id=r*FS+c;
        auto& v=mesh.vertices[id];
        surfacePoint(v,grid,delta,D58.beden,frame,columnU(c),rows[r],portrait);
        auto d=uv.duz[id];
        if (rows[r][0]<YK+.02) v.uv={frame.oy*(.9f*d[2]),frame.oy*d[3]};
        else v.uv={frame.oy*d[0]+uv.offset[id][0],frame.oy*d[1]+uv.offset[id][1]};
        // inceUcgen: both shoulder seams have duplicated vertices for UVs.
        if (r!=SHIRT_ROWS-1 && r!=int(rows.size())-1 && c!=4*NF && c!=FS-1)
            mesh.indices.insert(mesh.indices.end(),{id,id+1,id+FS,id+1,id+FS+1,id+FS});
    }
    if (portrait) for (int r=0;r<int(rows.size());++r)
        for (int c=0;c<FS;++c) shadePoint(mesh,uv,frame,rows,c,r);
    scene.push_back(std::move(mesh));
}
} // namespace nobody::body
