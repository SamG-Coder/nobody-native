// The upstream pattern ends in one open loop around both arms and the
// chest. Split it at the two underarm seams for a full-length garment.
// All design dimensions here are in the adult body's millimetre space.
#include "yuzey.hpp"
#include "kalip.hpp"
#include "head/head.hpp"
#include <numbers>

namespace nobody::body {
namespace {
using head::yum;
using std::numbers::pi;
constexpr int endRow=SHIRT_ROWS-1, spans=4*A, seam=4*NF, inset=40;
constexpr int fl=88, fr=seam-fl, br=seam+48, bl=spans-48;
constexpr double opening=.44, sleeveArc=2.25;
constexpr double sq(double v) { return v*v; }

V3 mix(V3 p,V3 q,double w) {
    for (int i=0;i<3;++i) p[i]+=w*(q[i]-p[i]);
    return p;
}
struct Pattern {
    Mesh& m;
    const BodyFrame& frame;
    V3 mm(uint32_t id) const {
        V3 p;
        for(int i=0;i<3;++i)
            p[i]=1000*(m.vertices[id].position[i]-frame.shift[i])/frame.scale[i];
        return p;
    }
    void place(Vertex& v, V3 p) const {
        for(int i=0;i<3;++i) v.position[i]=float(frame.scale[i]*p[i]/1000+frame.shift[i]);
    }
    uint32_t append(V3 p, float u, float v) {
        Vertex a{};
        place(a,p);
        a.uv={u,v};
        m.vertices.push_back(a);
        return uint32_t(m.vertices.size()-1);
    }
};

// The yoke follows the source shirt's neutral fit. Past the deltoid,
// blend the free end of the PBD drape to the three new cut lines.
// The front is longer because the reference neckline dips 100 mm there.
double front(int c) { return opening+(pi-2*opening)*(c-fl)/(fr-fl); }
double back(int c) { return pi+opening+(pi-2*opening)*(c-br)/(bl-br); }
double drop(double t) {
    const double s=std::sin(t), k=(std::abs(s)-std::sin(opening))/(1-std::sin(opening));
    return 342 + (s>0 ? 124 : 44)*yum(0,1,k);
}
V3 underarm(int side,double u) {
    return {side*(162+4*(1-u*u)),-342+2.5*(1-u*u),-20+51*u};
}
V3 armhole(int side, double phi) {
    const double a=std::abs(phi);
    const double x=214+54*std::cos(phi)-(214+54*std::cos(sleeveArc)-162)*yum(1,sleeveArc,a);
    return {side*x,-342-6*sq(std::cos(phi*.7)), -20+51*std::sin(phi)/std::sin(sleeveArc)};
}
V3 chest(double t) {
    const double s=std::sin(t), c=std::cos(t);
    const double z=(51/std::sin(opening))*s;
    return {162/std::cos(opening)*c, -drop(t), -20+z};
}
V3 cut(int c) {
    if(c<fl) return armhole(1, sleeveArc*c/fl);
    if(c<=fr) return chest(front(c));
    if(c<=seam) return armhole(-1,sleeveArc*(seam-c)/(seam-fr));
    if(c<br) return armhole(-1,-sleeveArc*(c-seam)/(br-seam));
    if(c<=bl) return chest(back(c));
    return armhole(1,-sleeveArc*(spans-c)/(spans-bl));
}
constexpr int grownStart=endRow-3*12, youngStart=endRow-3*15;
void tailor(Pattern& pat,double child) {
    for(int col=0;col<FS;++col) {
        int c=col-(col>seam);
        const auto end=cut(c), adult=pat.mm(grownStart*FS+col), young=pat.mm(youngStart*FS+col);
        for(int r=youngStart+1;r<=endRow;++r) {
            if(r<=grownStart && !child) continue;
            const auto id=r*FS+col;
            const V3 raw=pat.mm(id);
            auto fit=[&](int start,V3 initial,double blend) {
                if(r<=start) return raw;
                const double t=double(r-start)/(endRow-start);
                V3 path=mix(initial,end,1-sq(1-t));
                path[1]=std::lerp(initial[1],end[1],t);
                return mix(raw,path,yum(0,blend,t));
            };
            // The child's original pattern deliberately extends below a
            // cropped portrait. Unfold that extra length sooner at the arms.
            auto p=mix(fit(grownStart,adult,1.),fit(youngStart,young,.56),child);
            pat.place(pat.m.vertices[id],p);
        }
    }
}
struct Pin { uint32_t id; double angle; };
using Edge=std::vector<Pin>;
uint32_t pin(int c) {
    return uint32_t(endRow*FS+c+(c>seam));
}
// Along each seam both pattern pieces share the same edge, with opposite
// winding. The original split UV columns at the shoulders remain intact.
std::array<Edge,3> join(Pattern& pat) {
    std::array<Edge,3> loops;
    auto& [torso,left,right]=loops;
    auto insert=[&](int side, Edge& arm) {
        for(int i=1;i<inset;++i) {
            const double f=double(i)/inset;
            auto p=underarm(side,side*(2*f-1));
            auto id=pat.append(p,float(side*260),float(300+p[2]));
            torso.push_back({id,(side==1 ? 2*pi : pi)+opening*(2*f-1)});
            arm.push_back({id,pi+(pi-sleeveArc)*(2*f-1)});
        }
        std::reverse(arm.end()-(inset-1),arm.end());
    };
    for(int c=fl;c<=fr;++c) torso.push_back({pin(c),front(c)});
    for(int c=fr;c<=seam;++c) right.push_back({pin(c),sleeveArc*(seam-c)/(seam-fr)});
    for(int c=seam+1;c<=br;++c) right.push_back({pin(c),-sleeveArc*(c-seam)/(br-seam)});
    insert(-1,right);
    for(int c=br;c<=bl;++c) torso.push_back({pin(c),back(c)});
    for(int c=bl;c<spans;++c) left.push_back({pin(c),-sleeveArc*(spans-c)/(spans-bl)});
    for(int c=0;c<=fl;++c) left.push_back({pin(c),sleeveArc*c/fl});
    insert(1,left);
    // Left and right sleeves wind in opposite local directions.
    for(size_t i=left.size()-(inset-1);i<left.size();++i)
        left[i].angle=2*pi-left[i].angle;
    return loops;
}

// Neutral rest shape. Fabric deformation is applied by the host engine.
V3 trunk(double a,double h,double edge) {
    const double w=yum(375,525,h);
    const double seat=yum(508,630,h);
    const double belly=std::exp(-sq((h-535)/96));
    // The sleeve and torso meet on a line at the underside of the arm.
    // As soon as that seam ends the material must separate on either side.
    const double xRadius=154+15*yum(406,538,h)+4*w+11*seat;
    const double zRadius=118+8*w+11*seat+7*belly;
    const double z0=-19+6*belly;
    V3 p=chest(a);
    if (std::abs(std::sin(a))<std::sin(opening))
        p=underarm(std::cos(a)>0 ? 1 : -1,std::sin(a)/std::sin(opening));
    const double s=std::sin(a), c=std::cos(a);
    const double since=h+p[1];
    const double drape=yum(0,85,since);
    p[0]=std::lerp(p[0],xRadius*c,yum(0,52,since))+c*edge;
    p[2]=std::lerp(p[2],z0+zRadius*s,drape)+s*edge;
    p[1]=-h;
    return p;
}
V3 sleeve(int side, double a, double h, double edge) {
    const double b=std::remainder(a,2*pi);
    V3 p=std::abs(b)<=sleeveArc ? armhole(side,b) :
         underarm(side,(pi-std::abs(b))/(pi-sleeveArc)*std::copysign(1.,b));
    double drape=yum(0,62,h+p[1]);
    p[0]=side*(std::lerp(std::abs(p[0]),218+54*std::cos(a),drape)+edge*std::cos(a));
    p[2]=std::lerp(p[2],-22+65*std::sin(a),drape)+edge*std::sin(a);
    p[1]=-h;
    return p;
}

struct Band { double fraction, rise, extra; };
std::vector<Band> pattern(bool cuff) {
    const int n=cuff ? 24 : 88;
    std::vector<Band> rows;
    for(int i=1;i<=n;++i) rows.push_back({double(i)/n,16,0});
    // Double-needle hem, rounded bottom fold and return on the inside.
    for(const auto& b:std::array<Band,16>{{
        {1,14.0,.4},{1,13.3,-.1},{1,12.5,.45},{1,10,.5},{1,9.3,-.08},{1,8.5,.48},
        {1,5,.52},{1,2,.6},{1,.6,.6},{1,.18,.42},{1,0,0},{1,.18,-.42},
        {1,.6,-.6},{1,2,-.6},{1,8,-.7},{1,14,-.76}
    }}) rows.push_back(b);
    return rows;
}
void extend(Pattern& pat, const Edge& pins, int side, std::vector<double>& free) {
    const size_t n=pins.size();
    std::vector<uint32_t> prev(n),cur(n);
    std::vector<double> h0(n),h1(n);
    for(size_t i=0;i<n;++i) {
        auto [id,a]=pins[i];
        prev[i]=id;
        h0[i]=-pat.mm(id)[1];
        h1[i]=side ? 421+side*2+4*std::sin(a) : 661;
    }
    for(auto b:pattern(side!=0)) {
        for(size_t i=0;i<n;++i) {
            const double a=pins[i].angle;
            const double h=std::lerp(h0[i],h1[i]-b.rise,b.fraction);
            auto p=side ? sleeve(side,a,h,b.extra) : trunk(a,h,b.extra);
            const double arc=side ? side*(250+60*std::remainder(a,2*pi))
                                  : 160*std::asin(std::cos(a));
            cur[i]=pat.append(p,float(arc),float(h-27));
            free.push_back(1-yum(.12,.94,b.fraction));
        }
        for(size_t i=0;i<n;++i) {
            const size_t j=(i+1)%n;
            pat.m.indices.insert(pat.m.indices.end(),{prev[i],prev[j],cur[i],prev[j],cur[j],cur[i]});
        }
        cur.swap(prev);
    }
}

// Relieve concentrated strain where three pieces meet. The collar and
// returned hems are pinned. Share neighbourhoods
// across the two duplicated UV columns to avoid splitting the surface.
void relax(Pattern& pat,const std::vector<double>& free) {
    const auto& index=pat.m.indices;
    const auto n=pat.m.vertices.size();
    auto weld=[](uint32_t i) {
        if(i>=SHIRT_ROWS*FS) return i;
        if(i%FS==seam+1) return i-1;
        if(i%FS==FS-1) return i-(FS-1);
        return i;
    };
    std::vector<std::array<uint32_t,2>> edges;
    std::vector<int> degree(n);
    std::vector<V3> pos(n), sum(n);
    std::vector<uint32_t> active;
    for(uint32_t i=0;i<n;++i) {
        pos[i]=pat.mm(i);
        if(free[i]>0 && weld(i)==i) active.push_back(i);
    }
    for(size_t t=0;t<index.size();t+=3) {
        for(int c=0;c<3;++c) {
            const uint32_t v=weld(index[t+c]),u=weld(index[t+(c+1)%3]);
            if(free[v]>0) { ++degree[v]; edges.push_back({v,u}); }
            if(free[u]>0) { ++degree[u]; edges.push_back({u,v}); }
        }
    }
    for(int iteration=0;iteration<58;++iteration) {
        for(auto i:active) sum[i]={};
        for(auto [i,j]:edges)
            for(int c=0;c<3;++c) sum[i][c]+=pos[j][c];
        for(auto i:active)
            for(int c=0;c<3;++c)
                pos[i][c]+=.56*free[i]*(sum[i][c]/degree[i]-pos[i][c]);
    }
    for(uint32_t i=0;i<n;++i)
        if(free[i]>0) pat.place(pat.m.vertices[i],pos[weld(i)]);
}
}

void completeShirt(Mesh& m, const BodyFrame& frame) {
    if(m.vertices.size()!=FS*(SHIRT_ROWS+LINER_ROWS)) throw std::logic_error("Incorrect shirt grid");
    const auto count=m.vertices.size();
    Pattern pat{m,frame};
    const double child=std::clamp((.95-frame.scale[0])/.22,0.,1.);
    std::vector<double> free(count,0);
    for(int i=24*FS;i<SHIRT_ROWS*FS;++i)
        free[i]=yum(25,46,i/FS);
    tailor(pat,child);
    auto [torso,left,right]=join(pat);
    free.resize(m.vertices.size(),1.);
    extend(pat,torso,0,free);
    extend(pat,left,1,free);
    extend(pat,right,-1,free);
    relax(pat,free);
    recalculateNormals(m);
    // The original face study uses a baked-in wrinkle and light field.
    // EnglandRPG needs a neutral rest material and geometric normals.
    for(auto& v:m.vertices) {
        for(int c=0;c<3;++c) v.colour[c]=float(TISORT.renk[c]);
        v.roughness=.68f;
        v.specular=.015f;
    }
}
}
