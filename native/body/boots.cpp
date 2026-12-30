#include "legs.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace nobody::body {
namespace {
// A shoe last in ankle space (mm). The vamp, quarters and eyelets all use the
// same two coordinates, so changing the last also moves the seams and laces.
constexpr double tau = 2 * std::numbers::pi;
V3 operator+(V3 p, V3 q) { return {p[0]+q[0],p[1]+q[1],p[2]+q[2]}; }
V3 operator-(V3 p, V3 q) { return {p[0]-q[0],p[1]-q[1],p[2]-q[2]}; }
V3 operator*(V3 p, double a) { return {p[0]*a,p[1]*a,p[2]*a}; }
V3 cross(V3 p, V3 q) {
    return {p[1]*q[2]-p[2]*q[1],p[2]*q[0]-p[0]*q[2],p[0]*q[1]-p[1]*q[0]};
}
double length(V3 v) { return std::sqrt(v[0]*v[0]+v[1]*v[1]+v[2]*v[2]); }
V3 unit(V3 v) { return v*(1/length(v)); }
double sq(double x) { return x*x; }
double ramp(double a, double b, double x) {
    const double t = std::clamp((x-a)/(b-a),0.,1.);
    return t*t*(3-2*t);
}

// Height, heel, toe, half-width. The early slices wrap over the toes, then
// rise up the instep. The final four roll back into the lined collar.
constexpr std::array<std::array<double,4>,20> last{{
    {17,-74,195,48}, {22,-76,198,50}, {32,-77,198,51},
    {43,-76,194,51}, {52,-74,184,50}, {58,-72,164,49},
    {62,-70,132,48}, {68,-68,109,48}, {80,-66,91,47},
    {96,-63,76,46}, {113,-61,67,46}, {132,-61,64,47},
    {152,-63,64,49}, {169,-65,65,52}, {181,-66,67,54},
    {189,-67,68,55}, {192,-64,65,52}, {190,-61,62,49},
    {179,-60,61,48}, {163,-58,59,46}
}};
std::array<double,4> section(double s) {
    const int n = int(last.size())-1;
    const int i = std::clamp(int(s),0,n-1);
    const double t = std::clamp(s-i,0.,1.);
    auto out = last[i];
    for(int j=0;j<4;++j) {
        const double a=last[std::max(i-1,0)][j], b=last[i][j],
                     c=last[i+1][j], d=last[std::min(i+2,n)][j];
        out[j]=b+0.5*t*((c-a)+t*((2*a-5*b+4*c-d)+t*(3*(b-c)+d-a)));
    }
    return out;
}

// Elliptical heel, narrow arch, asymmetric ball. The tip sweeps toward
// the big toe. Blend to an oval above the malleoli.
V3 outline(double a, double h, double heel, double toe, double width, double taper) {
    const double c=std::cos(a), s=std::sin(a);
    const double z=heel+0.5*(toe-heel)*(1+c);
    const double arch=std::exp(-sq((z-24)/43));
    const double ball=std::exp(-sq((z-136)/42));
    const double dx=taper*(3.6*arch-6*ramp(98,200,z));
    const double f=1+taper*(0.36*c*c+0.26*sq(c*c)-0.19*arch+0.045*ball);
    return {dx+width*s*f,h,z};
}
double spring(double z) { return 12*sq(std::max(0.,(z-110)/93)); }

struct Boot {
    Mesh mesh{Leather,{},{}};
    int side;
    static constexpr V3 hide{0.071,0.030,0.015};
    static constexpr V3 piping{0.028,0.012,0.007};
    static constexpr V3 thread{0.17,0.098,0.046};
    static constexpr V3 cord{0.032,0.019,0.011};

    explicit Boot(int foot) : side(foot) {}

    uint32_t vertex(V3 p, V3 rgb, double rough, double u, double v, double f0=0.038) {
        const auto world=bootPosition(side,side*p[0],p[1],p[2]);
        Vertex q{};
        for (int k=0;k<3;++k) {
            q.position[k]=float(world[k]*0.001);
            q.colour[k]=float(rgb[k]);
        }
        q.uv={float(u),float(v)};
        q.roughness=float(rough);
        q.specular=float(f0);
        mesh.vertices.push_back(q);
        return uint32_t(mesh.vertices.size()-1);
    }
    void tri(uint32_t a,uint32_t b,uint32_t c) {
        if (side<0) std::swap(b,c);
        mesh.indices.insert(mesh.indices.end(),{a,b,c});
    }
    // u goes around the last starting at the toe, v goes up.
    void grid(uint32_t start, int cols, int rows, bool wrapU=true, bool wrapV=false) {
        for(int j=0;j<rows-int(!wrapV);++j) {
            const auto p=start+j*cols, q=start+(j+1)%rows*cols;
            for(int i=0;i<cols-int(!wrapU);++i) {
                const int k=(i+1)%cols;
                tri(p+i,p+k,q+i);
                tri(q+i,p+k,q+k);
            }
        }
    }
    // Join opposite points at equal depth, preserving toe spring underfoot.
    void cap(uint32_t start,int cols,bool top) {
        auto put=[&](int i,int j,int k) {
            if(!top) std::swap(j,k);
            tri(start+i,start+j,start+k);
        };
        put(0,1,cols-1);
        for(int i=1;i<cols/2-1;++i) {
            put(i,i+1,cols-i);
            put(cols-i,i+1,cols-i-1);
        }
        put(cols/2-1,cols/2,cols/2+1);
    }
    template<class Curve>
    void cordAlong(Curve path,int steps,int cols,double radius,V3 rgb,double rough) {
        const auto start=uint32_t(mesh.vertices.size());
        V3 axis{};
        for(int i=0;i<=steps;++i) {
            const double v=double(i)/steps;
            const auto p=path(v);
            // Use the secant through the adjacent rings. At the eyelet the
            // analytic tangent can turn sharply within the first segment.
            const auto t=unit(path(std::min(1.,v+1./steps))-path(std::max(0.,v-1./steps)));
            if (i==0) axis=std::abs(t[1])<0.85 ? V3{0,1,0} : V3{1,0,0};
            const auto b=unit(cross(t,axis));
            axis=cross(b,t);
            for(int k=0;k<cols;++k) {
                const double u=double(k)/cols;
                vertex(p+(axis*std::cos(tau*u)+b*std::sin(tau*u))*radius,rgb,rough,u,v);
            }
        }
        grid(start,cols,steps+1);
        const auto end=start+steps*cols;
        if(steps==1) {
            for(int k=1;k<cols-1;++k) {
                tri(start,start+k+1,start+k);
                tri(end,end+k,end+k+1);
            }
        } else {
            // Radial fans keep the tips of curved laces from inheriting
            // the side normals of a tightly bent end segment.
            const auto a=vertex(path(0.),rgb,rough,0.5,0.);
            const auto b=vertex(path(1.),rgb,rough,0.5,1.);
            for(int k=0;k<cols;++k) {
                const int next=(k+1)%cols;
                tri(a,start+next,start+k);
                tri(b,end+k,end+next);
            }
        }
    }
    template<class Curve>
    void sew(Curve path,int count,double radius=0.43) {
        for(int k=0;k<count;++k) {
            const auto a=path((k+0.1)/count), b=path((k+0.9)/count);
            cordAlong([&](double t){return a+(b-a)*t;},1,4,radius,thread,0.67);
        }
    }
    V3 leather(double a,double s) const {
        const auto [h,heel,toe,r]=section(s);
        auto p=outline(a,h,heel,toe,r,1-ramp(45,107,h));
        auto& [x,y,z]=p;
        y+=spring(z)*(1-ramp(23,61,h));
        // The instep bends at the ball. Shallow, nonparallel troughs keep
        // the break of the vamp different between the two feet.
        const double line=z+0.10*x+side*2.1*std::cos(0.06*x);
        const double flex=1.25*std::exp(-sq((line-107)/5))
                         +0.86*std::exp(-sq((line-121-0.13*x)/4));
        y-=ramp(27,58,h)*flex;
        const double ankle=ramp(65,95,h)*(1-ramp(120,151,h));
        const double wrinkle=ankle*std::sin(h*0.35+3*std::sin(2*a+side)+1.6*std::cos(3*a));
        x+=1.45*wrinkle*std::sin(a);
        z+=wrinkle*std::cos(a);
        return p;
    }
    V3 normal(double a,double s) const {
        return unit(cross(leather(a+0.001,s)-leather(a-0.001,s),
                          leather(a,s+0.001)-leather(a,s-0.001)));
    }
    static constexpr int upperCols=64, density=3;
    V3 above(double a,double s,double offset) const {
        // Match the same diagonal as grid(). A stitch placed directly on
        // the smooth limit surface can float over the tessellated leather.
        const double u=a*upperCols/tau, v=s*density;
        const double i=std::floor(u), j=std::floor(v);
        const double x=u-i, y=v-j;
        const auto p=leather((i+1)*tau/upperCols,j/density);
        const auto q=leather(i*tau/upperCols,(j+1)/density);
        V3 surface;
        if(x+y<=1)
            surface=leather(i*tau/upperCols,j/density)*(1-x-y)+p*x+q*y;
        else
            surface=leather((i+1)*tau/upperCols,(j+1)/density)*(x+y-1)+p*(1-y)+q*(1-x);
        return surface+normal(a,s)*offset;
    }
    V3 dye(V3 p) const {
        const auto [x,y,z]=p;
        const double rub=0.24*ramp(140,200,z)+0.11*ramp(-40,-80,z);
        const double mottle=0.045*std::cos(0.17*x+0.16*y)*std::sin(0.1*z-0.22*y)
                           +0.033*std::cos(0.49*z+0.42*y+side*0.23*x);
        return hide*(0.91+rub+mottle+0.065*std::sin(x*0.13+0.065*z));
    }
    void upper() {
        constexpr int cols=upperCols, rows=(int(last.size())-1)*density+1;
        const auto start=uint32_t(mesh.vertices.size());
        for (int j=0;j<rows;++j) for(int i=0;i<cols;++i) {
            const double s=double(j)/density, a=tau*i/cols;
            const auto p=leather(a,s);
            const double toe=ramp(136,147,p[2]);
            const double lining=1-0.78*ramp(16,18,s);
            vertex(p,dye(p)*((1-0.12*toe)*lining),0.46-0.09*toe,a/tau,s/19);
        }
        grid(start,cols,rows);
        cap(start,cols,false);
        cap(start+cols*(rows-1),cols,true);
        // The toe cap follows a plane with a slight rake across the last.
        for(int j=0;j<3;++j) {
            const double crown=5.57+0.13*j;
            auto toeSeam=[&](double u) {
                const double t=2*u-1, s=crown-(crown-1.15)*t*t;
                const auto [h,heel,toe,r]=section(s);
                const double z=section(crown)[2];
                const double a=std::copysign(std::acos(std::clamp(2*(z-heel)/(toe-heel)-1,-1.,1.)),t);
                return above(a,s,0.32);
            };
            if(j==0) cordAlong(toeSeam,40,5,0.87,piping,0.58);
            else sew(toeSeam,39);
        }
    }
    // Layered heel, midsole and leather welt. The tread surface rises at
    // the waist and toe. The raised welt carries a real row of stitches.
    V3 bottom(double a,double height,double extra) const {
        auto p=outline(a,height,-81-extra,203+extra,55+extra,1);
        p[1]+=spring(p[2])+8*ramp(-21,2,p[2])*ramp(66,15,p[2])*(1-ramp(0,18,height));
        return p;
    }
    void sole() {
        constexpr int cols=96;
        constexpr V3 tread{0.018,0.014,0.012}, walnut{0.052,0.025,0.012}, welt{0.093,0.043,0.019};
        struct Edge { double y, inset; V3 colour; };
        constexpr Edge layers[]={{0,-3,tread},{0,-1,tread},{1.6,0,tread},{7,0,tread},
            {8,-0.7,tread},{8.5,-0.8,walnut},{10,-0.3,walnut},{12,-0.3,walnut},
            {12.4,-1.1,piping},{14,-1,piping},{15,0,welt},{19,0,welt},{20,-0.9,welt},
            {20,-4,walnut},{19.5,-8,piping}};
        const auto start=uint32_t(mesh.vertices.size());
        for(auto layer:layers) for(int i=0;i<cols;++i) {
            const auto p=bottom(tau*i/cols,layer.y,layer.inset);
            const double wear=1+0.085*std::cos(p[2]*0.3+p[0]*0.14+side)*std::sin(p[1]*0.9);
            vertex(p,layer.colour*wear,0.64,double(i)/cols,layer.y/20);
        }
        grid(start,cols,int(std::size(layers)));
        cap(start,cols,false);
        cap(start+cols*(uint32_t(std::size(layers))-1),cols,true);
        sew([&](double u){return bottom(tau*u,20.25,-2.3);},144,0.54);
    }
    static double opening(double s) { return 0.18+0.09*ramp(7,14,s); }
    // Small leather pieces with a closed, turned edge.
    template<class Shape>
    void patch(int cols,int rows,double shade,Shape shape) {
        const int panel=rows*cols;
        const auto start=uint32_t(mesh.vertices.size());
        for(int inside=0;inside<=1;++inside)
        for(int j=0;j<rows;++j) for(int i=0;i<cols;++i) {
            const double u=double(i)/(cols-1), v=double(j)/(rows-1);
            const auto p=shape(u,v,bool(inside));
            vertex(p,dye(p)*(inside?0.5:shade),0.48,u,v);
        }
        grid(start,cols,rows,false);
        for(int j=0;j<rows-1;++j) for(int i=0;i<cols-1;++i) {
            const auto v=start+panel+i+j*cols;
            tri(v,v+cols,v+1);
            tri(v+cols,v+cols+1,v+1);
        }
        auto fold=[&](uint32_t a,uint32_t b){
            tri(a,a+panel,b);
            tri(b,a+panel,b+panel);
        };
        for(int i=0;i<cols-1;++i) {
            fold(start+i,start+i+1);
            fold(start+panel-1-i,start+panel-2-i);
        }
        for(int j=0;j<rows-1;++j) {
            fold(start+(j+1)*cols,start+j*cols);
            fold(start+(j+1)*cols-1,start+(j+2)*cols-1);
        }
    }
    void quarters() {
        // The tongue rolls underneath both quarters. The latter share a
        // single centre-back line to avoid a split at the heel.
        patch(11,24,0.77,[&](double u,double v,bool inside){
            const double s=6.94+7.08*v;
            const double a=(2*u-1)*(opening(s)+0.1);
            return above(a,s,inside?-0.88:1.11);
        });
        patch(51,27,0.88,[&](double t,double v,bool inside){
            const double u=2*std::min(t,1-t);
            const double base=1.2+5.8*(1-ramp(0,0.50,u));
            const double s=base+(14.5-base)*v;
            const double a=(t<=0.5?1:-1)*(opening(s)*(1-u)+0.5*tau*u);
            return above(a,s,inside?-1.25:1.55);
        });
        for(int flank:{-1,1}) quarterStitches(flank);
        auto counter=[&](double t,double v,double lift) {
            const double x=2*t-1;
            const double s=1.0+(6.65-5.45*sq(x))*v;
            return above(0.5*tau+1.33*x,s,lift);
        };
        patch(25,10,0.81,[&](double u,double v,bool inside) {
            return counter(u,v,inside?0.2:3.1);
        });
        sew([&](double u){return counter(u,0.94,3.37);},45);
        for(int f:{-1,1})
            sew([&](double v) {return above(tau*0.5+0.054*f,7.83+6.6*v,1.86);},25);
    }
    void quarterStitches(int flank) {
        sew([&](double t) {
            const double s=7.17+7.05*t;
            return above(flank*(opening(s)+0.055),s,1.85);
        },26);
        sew([&](double t) {
            const double u=0.46*t, s=1.42+5.8*(1-ramp(0,0.50,u));
            const double a=flank*(opening(s)*(1-u)+0.5*tau*u);
            return above(a,s,1.95);
        },28);
    }
    static double laceAngle(int f,double s) { return f*(opening(s)+0.21); }
    void eyelet(int flank,double s) {
        const double a=laceAngle(flank,s);
        const auto n=normal(a,s), p=above(a,s,2.25);
        const auto x=unit(leather(a+0.01,s)-leather(a-0.01,s)), y=cross(n,x);
        constexpr int cols=12, rows=6;
        const auto start=uint32_t(mesh.vertices.size());
        for(int j=0;j<rows;++j) for(int i=0;i<cols;++i) {
            const double u=tau*i/cols,v=tau*j/rows;
            const auto r=x*std::cos(u)+y*std::sin(u);
            const auto q=p+r*(3.6+1.05*std::cos(v))+n*(1.05*std::sin(v));
            vertex(q,{0.135,0.078,0.028},0.31,u/tau,v/tau,0.28);
        }
        grid(start,cols,rows,true,true);
    }
    void lacing() {
        constexpr int rows=6;
        const auto row=[](int i){return 7.68+i*1.08;};
        for(int f:{-1,1}) {
            for(int i=0;i<rows;++i) eyelet(f,row(i));
            for(int i=0;i<rows-1;++i) {
                cordAlong([&](double t) {
                    const double s=row(i)+t*(row(i+1)-row(i));
                    const double a=laceAngle(f,s)*(1-2*t);
                    const double lift=(f==side?6.40:2.98)*std::pow(std::sin(0.5*tau*t),0.40);
                    return above(a,s,1.25+lift);
                },14,6,1.62,cord,0.71);
            }
        }
        cordAlong([&](double t){
            return above(laceAngle(1,row(0))*(1-2*t),row(0),0.75+1.9*std::sin(t*0.5*tau));
        },14,6,1.62,cord,0.71);
    }
};
} // namespace

void addBoots(Scene& scene) {
    for(int side : {-1,1}) {
        Boot b(side);
        b.upper();
        b.sole();
        b.quarters();
        b.lacing();
        recalculateNormals(b.mesh);
        scene.push_back(std::move(b.mesh));
    }
}
} // namespace nobody::body
