// Nobody's shoulder map ends in the upper-arm capsule of giysi/beden.ts.
// Continue that form with a second bilateral quad cage. Each hand, including
// the skin between the fingers, shares vertices with its entire arm. Dimensions
// below are design measurements in mm. Only the upper-arm anchor is original.
#include "giysi.hpp"
#include "head/head.hpp"
#include "skin/spectrum.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace nobody::body {
namespace {
using head::yum;
constexpr double rad = std::numbers::pi / 180;
double sq(double x) { return x*x; }
double bell(double x, double width) { return std::exp(-sq(x/width)); }
V3 add(V3 p, V3 q) { return {p[0]+q[0],p[1]+q[1],p[2]+q[2]}; }
V3 mul(V3 p, double a) { return {a*p[0],a*p[1],a*p[2]}; }
V3 mix(V3 p, V3 q, double a) { return add(mul(p,1-a),mul(q,a)); }
V3 cross(V3 p,V3 q) {
    return {p[1]*q[2]-p[2]*q[1], p[2]*q[0]-p[0]*q[2], p[0]*q[1]-p[1]*q[0]};
}
V3 unit(V3 p) { return mul(p,1/std::sqrt(sq(p[0])+sq(p[1])+sq(p[2]))); }

// At the wrist, local X is dorsal, +Z is towards the thumb. Pose parameters
// are mirrored only after carving tendon, skin and nail relief.
struct Pose {
    V3 wrist;
    double twist, sway, curl;
    V3 transform(V3 p) const {
        double x = p[0]*std::cos(twist)-p[2]*std::sin(twist);
        double z = p[0]*std::sin(twist)+p[2]*std::cos(twist);
        return add(wrist, {x-0.035*p[1],p[1],z-sway*p[1]});
    }
};
struct Digit {
    double x, drop, z;             // metacarpal head in the hand frame
    double length, breadth, splay;
    double mcp, pip, dip;          // relaxed phalanx angles, degrees
};
// Ulnar to radial. The knuckles step back towards the little finger.
constexpr Digit fingers[] = {
    {-3,88,-31,75,8.8,-0.023,20,51,69},
    {1,97,-10.5,88,10,-0.013,17,45,60},
    {3,99,10.5,94,10.4,0.002,14,40,54},
    {2,95,32,87,10.4,0.014,11,34,45},
};
using Id = uint32_t;
using Ring = std::array<Id,20>;
using Joint = std::array<Id,8>;
struct Arm {
    head::Ag4 cage;
    head::F64 pos, attr;
    // Longitudinal position, cross section coordinates and one-hot digit
    // weights pass through the very same Catmull-Clark stencils as position.
    static constexpr int dims = 8;
    Id point(V3 p,int finger = -1,double s = 0,double x = 0,double z = 0) {
        pos.insert(pos.end(),p.begin(),p.end());
        attr.insert(attr.end(),{s,x,z});
        for (int i=0;i<5;++i) attr.push_back(i==finger ? 1.0 : 0.0);
        return cage.n++;
    }
    void face(Id a, Id b, Id c, Id d) { cage.q.insert(cage.q.end(),{a,b,c,d}); }
    template<size_t N>
    void band(const std::array<Id,N>& a, const std::array<Id,N>& b, bool thumb = false) {
        for (size_t i=0;i<N;++i) {
            if (thumb && (i==8 || i==9)) continue;
            size_t j = (i+1)%N;
            face(a[i],a[j],b[j],b[i]);
        }
    }
    template<size_t N>
    void cap(const std::array<Id,N>& a, Id center, bool top) {
        for (size_t i=0;i<N;i+=2) {
            Id b=a[i+1], c=a[(i+2)%N];
            if (top) face(c,b,a[i],center);
            else face(a[i],b,c,center);
        }
    }
    void refine() {
        for (int i=0;i<3;++i) {
            auto b = head::bolum(cage);
            pos = b.tasi(pos);
            attr = b.tasi(attr,dims);
            cage = std::move(b);
        }
    }
};

// Skin envelope through the upper arm, epicondyles, forearm and styloids.
// The first four sections follow the 193,-236,-32 to 226,-470,-20 line
// used for clothing contact. Girth changes below the short sleeve.
Ring forearm(Arm& arm, const Pose& pose) {
    struct Section { double d,x,z,rx,rz; };
    constexpr Section shape[] = {
        {340,208,-27,41,45}, {365,211,-25,45,49},
        {393,215,-24,46,50}, {420,219,-22,47,51},
        {440,222,-22,46,50}, {463,226,-23,43,46},
        {482,229,-25,39,43}, {498,231,-27,37,39},
        {509,233,-28,38,38}, {521,234,-28,39,38},
        {534,235,-26,38,39}, {552,237,-23,40,43},
        {577,239,-18,42,45}, {599,241,-13,41,44},
        {626,244,-6,38,41}, {654,247,1,35,38},
        {681,250,8,31,35}, {705,252,14,28,33},
        {729,254,20,25.5,32}, {745,255,24,24,31.5},
        {756,256,26,23.5,31.5}, {766,257,28,24,32.5},
        {774,257,29,23,32}, {780,257,30,22.5,31.5}
    };
    Ring prev{};
    for (const auto& s : shape) {
        Ring row{};
        double r = yum(427,780,s.d);
        double twist = pose.twist*yum(560,775,s.d);
        V3 p = {s.x+(pose.wrist[0]-257)*r, -s.d+(pose.wrist[1]+780)*r,
                s.z+(pose.wrist[2]-30)*r};
        for (int i=0;i<20;++i) {
            double a = rad*(18*i-72);
            // Broad brachioradialis, supinator and flexor groups; separate
            // hard olecranon at the back and the depression at the elbow.
            auto lobe = [&](double deg, double depth, double width, double span) {
                return bell(2*std::sin((a-deg*rad)*0.5),width)*bell(s.d-depth,span);
            };
            double relief = 2.8*lobe(100,451,.64,45) - 4.0*lobe(88,508,.66,13)
                + 4.7*lobe(-90,520,.4,15) + 2.8*lobe(178,517,.44,13)
                + 2.5*lobe(2,524,.44,16) + 2.2*lobe(-66,764,.39,9);
            // Offset muscle bellies rather than widening all of the rings
            // equally. The thumb-side mass wraps forward and the two flexors
            // diverge along the inner forearm, leaving the ulna palpable.
            double d=s.d-535;
            relief += 6.4*lobe(44+.20*d,568,.49,73)
                    + 4.1*lobe(150-.14*d,576,.6,64)
                    + 3.5*lobe(196+.15*d,607,.40,72)
                    + 4.0*lobe(-7+.12*d,596,.47,82)
                    + 3.1*lobe(-48+.10*d,607,.38,75)
                    - 1.1*lobe(-101,625,.27,74)
                    + 1.7*lobe(8+.27*d,703,.25,44)
                    + 1.5*lobe(144+.22*d,719,.22,44);
            double x=(s.rx+relief)*std::cos(a), z=(s.rz+relief)*std::sin(a);
            row[i]=arm.point(add(p, {x*std::cos(twist)-z*std::sin(twist),0,
                                      z*std::cos(twist)+x*std::sin(twist)}));
        }
        if (s.d==340) arm.cap(row,arm.point(add(p,{0,6,0})),true);
        else arm.band(prev,row);
        prev=row;
    }
    return prev;
}

// The end of the palm shares each of its three middle column edges with
// two fingers. The thumb is a loop cut out of the radial side of the palm.
struct Web {
    std::array<Joint,4> roots;
    Joint thumb;
};
Web palm(Arm& arm, const Pose& pose, Ring wrist) {
    struct Row { double d, width, dorsal, pad; };
    constexpr Row rows[] = {
        {7,33,21.5,23}, {17,34,20.5,24}, {29,37,19,24},
        {45,38,18,24}, {61,40,17,21}, {73,41,17,18},
        {84,42,16,16}, {94,42,16,15}, {101,42,14,13}
    };
    std::array<Ring,9> grid{};
    Ring last=wrist;
    for (int j=0;j<9;++j) {
        auto [d,w,back,pad] = rows[j];
        auto& row=grid[j];
        for (int i=0;i<20;++i) {
            if (j==3 && i==9) continue; // inside thumb opening
            double a=(i*18-72)*rad, alpha=yum(0,72,d);
            double u = std::clamp((i<=9 ? i-4 : 14-i)/4.0,-1.,1.);
            double z = std::lerp(std::sin(a),u,alpha)*w;
            double c = (i==9 || i==19) ? 0 : std::copysign(1-.20*sq(u),std::cos(a));
            double x = std::lerp(std::cos(a),c,alpha)*(c>0 ? back : pad);
            x += alpha*(2.8-6.5*sq(u)+3.4*u);
            if (i>=10 && i<=18) { // thenar and hypothenar pads
                x -= 5*bell(u-.65,.37)*bell(d-47,28)+3*bell(u+.7,.42)*bell(d-53,31);
                x += 5*bell(u,.5)*bell(d-52,34);
            }
            if (i==9 || i==19) z += (i==9 ? 1 : -1)*(2+2*alpha);
            double h = d + alpha*(4.5-8.7*u*u+4.2*u);
            if (j>=6 && (i%2)==1) {
                x += (i<9 ? 2 : -1.5)*bell(d-95,8);
                h += 2.1;
            }
            row[i]=arm.point(pose.transform({x,-h,z}));
        }
        arm.band(last,row,j==3 || j==4);
        last=row;
    }
    Web result{};
    Id valley[5] = {last[19],0,0,0,last[9]};
    for (int k=1;k<4;++k) {
        double u = (k-2)*.5;
        valley[k]=arm.point(pose.transform({1-6*u*u,-99+8*u*u-4*u,42*u}));
    }
    for (int k=0;k<4;++k) {
        int i=2*k;
        result.roots[k]={last[i],last[i+1],last[i+2],valley[k+1],
                         last[16-i],last[17-i],last[18-i],valley[k]};
    }
    result.thumb={grid[2][8],grid[2][9],grid[2][10],grid[3][10],
                  grid[4][10],grid[4][9],grid[4][8],grid[3][8]};
    return result;
}

Joint digitRow(Arm& arm, const Pose& pose, const Joint& prev, int id, double s,
               V3 p, V3 dorsal, V3 lateral, double depth, double width) {
    Joint ring{};
    for (int i=0;i<8;++i) {
        double a = (45*i-45)*rad, x=std::cos(a), z=std::sin(a);
        // Broader, flatter nail surface and a rounded pad on the opposite side.
        double nail=yum(.76,.86,s)*yum(.95,.82,s)*std::max(0.,x);
        V3 t = add(mul(dorsal,depth*(x+.37*nail*z*z)),mul(lateral,width*z));
        ring[i]=arm.point(pose.transform(add(p,t)),id,s,x,z);
    }
    arm.band(prev,ring);
    return ring;
}

void finger(Arm& arm, const Pose& pose, int id, Joint prev) {
    auto f=fingers[id];
    auto tangent = [&](double s) -> V3 {
        double angle = rad*(f.mcp + (f.pip-f.mcp)*yum(.34,.51,s)
                                + (f.dip-f.pip)*yum(.64,.78,s))*pose.curl;
        return unit({-std::sin(angle),-std::cos(angle),f.splay});
    };
    V3 p={f.x,-f.drop,f.z};
    double before=0;
    for (double s : {.22,.26,.30,.35,.393,.43,.47,.515,.58,.65,.70,.736,
                     .78,.826,.89,.933,.966,.986}) {
        p=add(p,mul(tangent(.5*(s+before)),f.length*(s-before)));
        before=s;
        V3 n=tangent(s), dorsal=unit(cross({0,0,1},n)), lateral=cross(n,dorsal);
        double radius = f.breadth*(1.13-.36*s+.105*bell(s-.43,.058)
                            +.11*bell(s-.706,.052)+.063*bell(s-.879,.065));
        if (s>.917) radius *= std::sqrt(1-sq((s-.917)/.085));
        prev=digitRow(arm,pose,prev,id,s,p,dorsal,lateral,
                      radius*(1.04-.16*yum(.71,.93,s)),radius);
    }
    arm.cap(prev,arm.point(pose.transform(add(p,mul(tangent(1),.017*f.length))),id,1),false);
}

void thumb(Arm& arm, const Pose& pose, Joint prev) {
    struct Bone { double s,x,d,z,depth,width; };
    constexpr Bone path[] = {
        {.105,-7,45,48,17,16}, {.19,-11,47,54,15,14},
        {.28,-16,52,60,13.5,13}, {.34,-19,56,64,13.5,13.25},
        {.405,-23,62,66,13,12.5}, {.525,-28,70,67,11.6,11.7},
        {.585,-31,74,67,11.5,11.9}, {.635,-34,78,66.8,11.8,12.2},
        {.69,-36,82,66.4,11.2,11.6}, {.755,-38,87,65.7,10,11},
        {.83,-40,93,64.7,9.7,11.1}, {.888,-41,97,63.9,9.1,10.7},
        {.938,-42,100,63.3,8,9.4}, {.978,-43,103,62.5,5,6}
    };
    auto center = [&](int i) {
        auto [s,x,d,z,depth,width] = path[i];
        return V3{x+(1-pose.curl)*18*s,-d,z+(1-pose.curl)*14*s};
    };
    for (int i=0;i<14;++i) {
        auto b=path[i];
        V3 t=unit(add(center(std::min(13,i+1)),mul(center(std::max(0,i-1)),-1)));
        // Rotate out of the saddle joint gradually. Applying the tangent
        // frame immediately folds the web under the proximal phalanx.
        double turn=yum(.08,.51,b.s);
        t=unit(mix({0,0,1},t,turn));
        V3 dorsal=unit(cross({-1,.3*turn,-.19*turn},t));
        prev=digitRow(arm,pose,prev,4,b.s,center(i),dorsal,cross(t,dorsal),b.depth,b.width);
    }
    arm.cap(prev,arm.point(pose.transform(add(center(13),{-1,-2,0})),4,1),false);
}

struct Relief {
    double height=0, blood=0, palm=0, vein=0, crease=0, nail=0, keratin=0;
};
void jointDetail(Relief& r, const double* a, int id) {
    double s=a[0], x=a[1], z=a[2], tip=yum(.67,.98,s);
    double outer=yum(.22,.84,x), inner=yum(-.2,-.8,x);
    r.palm=inner;
    // Each interphalangeal crease meets the side of a digit obliquely.
    for (double joint : {id==4 ? .334 : .43, id==4 ? .635 : .705}) {
        double q = 83*(s-joint) + .52*z+.91*z*z;
        r.blood+=.76*bell(q,5.2);
        r.crease+=outer*(.7*bell(q,.67)+.38*bell(q-2,.63)+.4*bell(q+2.5,.61));
        r.crease+=inner*(.77*bell(q-.62,.8)+.44*bell(q+1.5,.66));
        r.height+=outer*.42*bell(q,3.7);
    }
    r.blood+=.61*tip;
    // Inset a rounded nail bed into the dorsal surface. A thin raised plate
    // follows its curvature with a lighter free edge and a pale lunula.
    double base=id==4 ? .749 : .798, end=.954-.035*z*z;
    double bed=(s-base-.042*z*z)*85, edge=(end-s)*85;
    double profile=std::min({bed,edge,(.69-std::abs(z))*8});
    r.nail=outer*yum(-.48,.22,profile);
    r.height+=outer*(.32*yum(-.44,.64,profile)-.18*bell(profile+.35,.48));
    r.keratin=.72*yum(1.28,.26,edge)+.23*yum(2.9,.4,bed);
}
void armDetail(Relief& r, const Pose& pose, V3 p, V3 n, int side) {
    double d=-p[1], u=d+pose.wrist[1];
    double dorsal=yum(.15,.86,n[0]), inner=yum(-.13,-.84,n[0]);
    double z0=u>0 ? pose.wrist[2]+pose.sway*u
                  : -25+.211*(d-517)+(pose.wrist[2]-30)*yum(427,780,d);
    double z=(p[2]-z0)*std::cos(pose.twist)-(p[0]-pose.wrist[0])*std::sin(pose.twist);
    r.blood=.53*bell(d-521,22)+.31*bell(u-96,13);
    r.palm=inner*yum(-30,38,u);
    r.crease=.68*bell(d-505-.18*z,1.98)*yum(.38,.94,n[2]);
    r.crease+=inner*(.60*bell(u+.11*z,1.1)+.54*bell(u-6+.05*z,.97)+.38*bell(u+8,.97));
    // Dorsal extensor tendons fan out into the metacarpal heads.
    for (const Digit& f : fingers) {
        double track=f.z*std::clamp(.36+.0066*u,.23,1.);
        r.height+=dorsal*.81*bell(z-track,3.2)*bell(u-43,71);
        r.height+=dorsal*.83*bell(z-f.z,6.7)*bell(u-f.drop,6.7);
    }
    double drain=yum(-181,-86,u)*yum(92,66,u);
    for (int k : {-1,1}) {
        double path=k*(13+.06*u)+2.4*std::sin(.095*u+side)
             +3.9*std::cos(.052*u+k+side)+.8*std::sin(.23*u+2*k);
        r.vein+=dorsal*drain*bell(z-path,1.71);
    }
    r.vein+=dorsal*drain*bell(z-.41*(u-15)-std::sin(.21*u),1.6)*bell(u-15,30);
    r.height+=.55*r.vein;
    double life=z-5+.50*(u-36)-.018*sq(u-47);
    r.crease+=r.palm*(.92*bell(life,1.14)*bell(u-42,32)
               +.78*bell(u-67+.19*z-.002*z*z,1.25)*bell(z-8,32)
               +.72*bell(u-82+.13*z+.008*z*z,1.29)*bell(z+21,33));
}

// The same 3-D lattice and cubic interpolation as kil/kok.ts. Sample in
// millimetres so the fleck spacing doesn't change at the finger webbing.
double pigment(V3 p,double scale,uint32_t seed) {
    int xyz[3];
    V3 f;
    for (int i=0;i<3;++i) {
        double v=p[i]/scale;
        xyz[i]=static_cast<int>(std::floor(v));
        f[i]=yum(0,1,v-xyz[i]);
    }
    double values[8];
    for(int i=0;i<8;++i) {
        uint32_t h=uint32_t(xyz[0]+(i&1))*374761393u
                  ^uint32_t(xyz[1]+((i>>1)&1))*668265263u
                  ^uint32_t(xyz[2]+(i>>2))*2147483647u ^ seed*1274126177u;
        h=(h^(h>>13))*1103515245u;
        values[i]=double(h^(h>>16))/2147483648.-1;
    }
    for(int axis=0;axis<3;++axis)
        for(int i=0;i<(4>>axis);++i)
            values[i]=std::lerp(values[2*i],values[2*i+1],f[axis]);
    return values[0];
}
Mesh surface(const Arm& arm,const Pose& pose,int side) {
    // As with the face, colour is evaluated in linear light from two-layer
    // spectral skin reflectances. More blood at joints, less melanin inside.
    auto base=skin::deriRengi(.030,.025,.70);
    auto warm=skin::deriRengi(.028,.042,.71);
    auto light=skin::deriRengi(.016,.031,.71);
    auto nail=skin::deriRengi(.011,.038,.76);
    Mesh mesh{Skin,{},{}};
    const auto& q=arm.cage.q;
    const auto nor=head::normaller(arm.cage.n,q,arm.pos);
    mesh.vertices.reserve(arm.cage.n);
    mesh.indices.reserve(q.size()*3/2);
    for (int i=0;i<arm.cage.n;++i) {
        V3 p={arm.pos[3*i],arm.pos[3*i+1],arm.pos[3*i+2]};
        V3 n={nor[3*i],nor[3*i+1],nor[3*i+2]};
        auto a=arm.attr.data()+i*Arm::dims;
        auto w=std::max_element(a+3,a+8);
        Relief r;
        if (*w>.5) jointDetail(r,a,static_cast<int>(w-a)-3);
        else armDetail(r,pose,p,n,side);
        double fine=pigment(p,1.8,1967+side), spots=pigment(p,9.8,472+side);
        double freckles=yum(.50,.94,pigment(p,3.2,713+side))*(1-r.palm)*(1-r.nail);
        auto rgb=mix(mix(base,light,r.palm),warm,std::min(1.,r.blood*.81));
        rgb=mix(rgb,mix(nail,{.69,.56,.43},r.keratin),r.nail);
        rgb=mul(rgb,(1+.052*fine+.089*spots)*(1-.16*r.crease-.28*freckles));
        rgb[0]*=1-.13*r.vein; rgb[2]*=1+.036*r.vein;
        p=add(p,mul(n,r.height-.39*r.crease+.046*fine));
        Vertex v;
        v.position={float(p[0]*side*.001),float(p[1]*.001),float(p[2]*.001)};
        v.colour={float(rgb[0]),float(rgb[1]),float(rgb[2])};
        v.uv={float(.5+p[2]*.003),float((-p[1]-300)/720)};
        v.specular=float(.023+.012*r.nail);
        v.roughness=float(.60+.038*spots-.24*r.nail);
        mesh.vertices.push_back(v);
    }
    for (size_t i=0;i<q.size();i+=4) {
        auto a=q[i], b=q[i+1], c=q[i+2], d=q[i+3];
        if (side<0) std::swap(b,d);
        mesh.indices.insert(mesh.indices.end(),{a,b,c,a,c,d});
    }
    recalculateNormals(mesh);
    return mesh;
}
} // namespace

void addArms(Scene& scene) {
    for (int side : {1,-1}) {
        Pose pose = side>0 ? Pose{{261,-781,38},12*rad,.125,1.04}
                           : Pose{{256,-778,22},7*rad,.063,.91};
        Arm arm;
        auto web=palm(arm,pose,forearm(arm,pose));
        for (int i=0;i<4;++i) finger(arm,pose,i,web.roots[i]);
        thumb(arm,pose,web.thumb);
        arm.refine();
        scene.push_back(surface(arm,pose,side));
    }
}
} // namespace nobody::body
