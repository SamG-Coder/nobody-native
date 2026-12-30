// The original ends at the shoulders. These are new lower-body measurements,
// in the same mm frame and with the same subdivision operator as the head.
#include "body/legs.hpp"
#include "head/head.hpp"

#include <array>
#include <cmath>
#include <numbers>

namespace nobody::body {
namespace {
using head::yum;
constexpr double pi = std::numbers::pi;
constexpr double sq(double t) { return t*t; }
double bell(double d, double w) { return std::exp(-sq(d/w)); }

// Approximate signed distance to an ellipsoid as in giysi/beden.ts. Directions
// are relative to each leg's weight-bearing axis, not the world vertical.
double muscle(double x, double y, double z, double a, double b, double c) {
    x /= a; y /= b; z /= c;
    const double k = std::sqrt(x*x + y*y + z*z);
    const double g = std::sqrt(sq(x/a) + sq(y/b) + sq(z/c));
    return g > 0 ? k*(k-1)/g : -std::min({a,b,c});
}

double join(double a, double b, double width) {
    const double t = std::max(0., width - std::abs(a-b))/width;
    return std::min(a,b) - width*t*t*.25;
}

struct Leg {
    int side;
    double kneeX, kneeZ;
    V3 foot;

    explicit Leg(int sign) : side(sign), kneeX(sign==1 ? 114. : 109.),
        kneeZ(sign==1 ? 0. : 30.), foot(ankle(sign)) {}

    // Height below the ear plane. Femur and tibia pivot at the knee.
    double axisX(double h) const {
        return h < 1140 ? std::lerp(89.,kneeX,(h-788)/352)
                        : std::lerp(kneeX,foot[0]*side,(h-1140)/400);
    }
    double axisZ(double h) const {
        return h < 1140 ? std::lerp(-24.,kneeZ,(h-788)/352)
                        : std::lerp(kneeZ,foot[2],(h-1140)/400);
    }

    // Collision surface under the cloth. Keep the skin as a field as the
    // original shirt fitter does, so no hidden coincident shells are drawn.
    double distance(double px, double py, double pz) const {
        const double h=-py, x=side*px-axisX(h), z=pz-axisZ(h);
        double d = muscle(side*px-70,h-730,pz+28,93,106,109);       // pelvis
        d = join(d,muscle(side*px-77,h-760,pz+84,85,88,58),28);    // seat
        d = join(d,muscle(x,h-864,z+4,79,177,89),30);
        d = join(d,muscle(x-12,h-937,z-28,58,158,56),24);          // quadriceps
        d = join(d,muscle(x+24,h-1010,z-28,38,107,45),15);
        d = join(d,muscle(x,h-981,z+31,54,147,43),22);             // hamstrings
        d = join(d,muscle(x,h-1140,z,51,137,53),34);
        d = join(d,muscle(x,h-1132,z-46,33,49,21),14);             // patella
        d = join(d,muscle(x,h-1274,z+24,52,134,46),26);
        d = join(d,muscle(x+20,h-1253,z+34,35,100,40),16);         // medial calf
        d = join(d,muscle(x-6,h-1334,z-11,41,194,32),25);          // shin
        d = join(d,muscle(x,h-1465,z+2,32,125,42),21);
        return d;
    }
};

// One pattern piece per side, centre front to outseam to centre back.
// "split" moves from a half waist ellipse to a full leg ellipse. The
// gusset point at the fork is shared by all four panels.
struct Section {
    double h;
    double rx, front, back;
    double split, z;
};
constexpr Section pattern[] = {
    {595,156,106,106,0,-16}, {600,158,107,107,0,-16},
    {630,159,108,108,0,-16}, {658,164,111,113,0,-16},
    {681,164,112,112,0,-16}, {705,178,119,137,.10,-17},
    {740,185,124,143,.27,-18}, {775,187,126,142,.45,-21},
    {802,188,118,132,.72,-23},
    {820, 94,118,126,1,-24}, {838,93,113,120,1,0},
    {875, 91,109,114,1,0}, {915,88,102,106,1,0},
    {962, 83, 95, 98,1,0}, {1010,78,89,92,1,0},
    {1050,75, 82, 87,1,0}, {1085,72,80,84,1,0},
    {1120,70, 78, 81,1,0}, {1150,69,77,81,1,0},
    {1180,68, 74, 82,1,0}, {1210,68,71,86,1,0},
    {1245,70, 68, 91,1,0}, {1280,70,67,92,1,0},
    {1320,68, 70, 88,1,0}, {1360,67,75,84,1,0},
    {1390,65, 78, 80,1,0}, {1410,64,80,79,1,0},
    {1440,62, 82, 78,1,0}, {1470,61,84,77,1,0},
    {1500,60, 86, 77,1,0}, {1530,60,89,77,1,0},
    // Turn back the bottom hem to expose the inside of the cuff.
    {1544,60, 91, 77,1,0}, {1546,59,90,76,1,0},
    {1544,58, 89, 75,1,0}, {1530,58,87,75,1,0},
};
constexpr int columns = 20;
constexpr int forkRow = 9;
constexpr int rows = int(std::size(pattern));
struct Trousers {
    head::Ag4 cage;
    head::F64 position, circle;
    uint32_t centre[forkRow+1][2]{};

    void panel(int side) {
        const Leg leg(side);
        uint32_t grid[rows][columns+1]{};
        for (int j=0; j<rows; ++j) {
            const auto& r=pattern[j];
            for (int i=0; i<=columns; ++i) {
                const bool end = i==columns;
                auto& index = grid[j][i];
                if (end && j>=forkRow) { index=grid[j][0]; continue; }
                if ((i==0 || end) && j<=forkRow) {
                    if (side<0) { index=centre[j][end]; continue; }
                    centre[j][end]=cage.n;
                }
                const double t = 2*pi*i/columns, s = std::sin(t), c = std::cos(t);
                const double a = std::sin(.5*t), b = std::cos(.5*t);
                // The fly and seat stay closed beyond the point where the
                // cloth has started to wrap around the individual thighs.
                const double crotch = bell(a,.45)*yum(691,738,r.h);
                const double cut = std::lerp(r.split, sq(r.split)*r.split, crotch);
                const double zProfile = std::lerp(b,s,cut);
                const double radius = zProfile >= 0 ? r.front : r.back;
                double x,z,h=r.h;
                if (j<=forkRow) {
                    const double width = j==forkRow ? 2*r.rx : r.rx;
                    x=width*std::lerp(a,.5*(1-c),r.split);
                    if (i==0 || end) x=0;
                    z=r.z + radius*zProfile;
                    h += 4*b*(1-r.split); // waist rises behind
                } else {
                    const double calf=yum(1280,1450,h);
                    const auto shoe=bootPosition(side,-side*r.rx*c,0,radius*zProfile);
                    x=std::lerp(leg.axisX(h)-r.rx*c,side*shoe[0],calf);
                    z=std::lerp(leg.axisZ(h)+radius*zProfile,shoe[2],calf);
                    // The front of the hem rides up over the laced instep.
                    h-=yum(1410,1544,h)*((41+side*2)*sq(std::max(0.,s))+3*c);
                }
                index=uint32_t(cage.n++);
                position.insert(position.end(),{side*x,-h,z});
                circle.insert(circle.end(),{c,s});
            }
        }
        for (int j=0;j<rows-1;++j) for (int i=0;i<columns;++i) {
            auto a=grid[j][i], b=grid[j+1][i], c=grid[j+1][i+1], d=grid[j][i+1];
            if (side<0) std::swap(b,d);
            cage.q.insert(cage.q.end(),{a,b,c,d});
        }
    }
    void refine() {
        auto next=head::bolum(cage);
        position=next.tasi(position);
        circle=next.tasi(circle,2);
        cage=std::move(next);
    }
};

struct Finish { double relief, albedo; };
Finish weave(const V3& p, double angle, int side) {
    const double h=-p[1], s=std::sin(angle), c=std::cos(angle);
    const double x=std::abs(p[0]);
    // Placket, slant pockets and the pair of welt pockets on the seat.
    // Sample in garment coordinates to follow strain across the outseam.
    const double placket = yum(32,70,p[2])*yum(788,770,h);
    const double fly=bell(p[0]-4,3.1)*placket;
    const double curved=std::max(0.,h-741);
    const double zipStitch=bell(p[0]+25-.019*sq(curved),2.7)*placket;
    const double pocket = (pi-angle)*81 - (777-h)*.73 - 7;
    const double opening = bell(pocket,4.3)*yum(668,685,h)*yum(789,769,h);
    const double facing = bell(pocket+7,10)*yum(674,690,h)*yum(789,772,h);
    const double weltBand = h-707-.175*(x-36)+2*side;
    const double weltMask = yum(29,39,x)*yum(155,145,x)*yum(-61,-86,p[2]);
    const double welt = bell(weltBand,3.8)*weltMask;
    const double edging = bell(std::abs(weltBand)-7.5,4.1)*weltMask;
    // The engine owns the cloth response. Only construction seams and
    // pocket openings have relief on the rest garment.
    const double edge=1544-h-((41+side*2)*sq(std::max(0.,s))+3*c);
    const double seamDist=82*(pi-std::abs(angle));
    const double seam=bell(seamDist,3);
    const double stitch=bell(seamDist-6,1.5)+bell(edge-15,1.6);
    const double d= -.75*fly-.35*zipStitch-1.0*opening+.7*facing
        -.9*welt+.7*edging+.5*seam;
    const double dye=1-.17*seam+.15*stitch-.4*opening-.33*fly
        -.12*zipStitch-.55*welt+.12*edging+.07*facing;
    return {d,dye};
}

Mesh makeTrousers() {
    Trousers t;
    t.panel(1);
    t.panel(-1);
    for (int i=0;i<3;++i) t.refine();
    const auto n=head::normaller(t.cage.n,t.cage.q,t.position);
    Mesh mesh{Cloth};
    mesh.vertices.reserve(t.cage.n);
    for (int v=0;v<t.cage.n;++v) {
        V3 p={t.position[3*v],t.position[3*v+1],t.position[3*v+2]};
        const Leg leg(p[0]>=0 ? 1:-1);
        const double h=-p[1], a=std::atan2(t.circle[2*v+1],t.circle[2*v]);
        auto dye=weave(p,a,leg.side);
        const double clearance=leg.distance(p[0],p[1],p[2]);
        const double pressure=yum(700,741,h)*yum(804,782,h)+yum(862,930,h);
        dye.relief+=pressure*std::clamp(3-clearance-dye.relief,0.,9.);
        // Both layers of the folded hem follow the *same* displacement.
        // Their geometric normals are opposite as the lining turns inward.
        const V3 radial{-leg.side*std::cos(a),0.,std::sin(a)};
        const double cuff=yum(1330,1450,h);
        Vertex vert;
        for (int k=0;k<3;++k) {
            const double direction=std::lerp(n[3*v+k],radial[k],cuff);
            vert.position[k]=float((p[k]+direction*dye.relief)*.001);
        }
        vert.uv={float(a/(2*pi)+.5),float((h-595)/960)};
        vert.colour={float(.058*dye.albedo),float(.065*dye.albedo),float(.073*dye.albedo)};
        vert.roughness=.82f;
        vert.specular=.028f;
        mesh.vertices.push_back(vert);
    }
    const auto& q=t.cage.q;
    mesh.indices.reserve(q.size()*3/2);
    for (size_t i=0;i<q.size();i+=4) {
        mesh.indices.insert(mesh.indices.end(),{q[i],q[i+1],q[i+2],q[i],q[i+2],q[i+3]});
    }
    recalculateNormals(mesh);
    return mesh;
}
}

void addLegs(Scene& scene) {
    scene.push_back(makeTrousers());
    addBoots(scene);
}
}
