#include "eyes/eyeball.hpp"

namespace nobody::eyes {
namespace {
constexpr double tau = 2*std::numbers::pi;
constexpr double vertical = 0.9576; // GZ_DIK in goz.wgsl
constexpr double rim = 6.65;        // well inside the opaque part of the limbus
constexpr uint32_t sectors=512, corneaRings=80, irisRings=256, whiteRings=146;

V3 mix3(V3 a, V3 b, double x) {
    return {ara(a[0],b[0],x),ara(a[1],b[1],x),ara(a[2],b[2],x)};
}
double luma(V3 c) {return nok(c,{0.2126,0.7152,0.0722});}
V3 grey3(double x) {return {x,x,x};}
V3 multiply(V3 a, V3 b) {return {a[0]*b[0],a[1]*b[1],a[2]*b[2]};}
std::array<float,3> packed(V3 v) {return {float(v[0]),float(v[1]),float(v[2])};}

// The original samples sRGB reflectance, linear AO and signed r16float height
// with repeat in angle and clamp in radius. Decode before interpolating.
struct Sample {V3 rgb{};double ao=0,h=0;};
const auto srgb=[](){
    std::array<double,256> v{};
    for (int i=0;i<256;++i) {
        const double c=i/255.0;
        v[i]=c<=0.04045?c/12.92:std::pow((c+0.055)/1.055,2.4);
    }
    return v;
}();
Sample sample(const IrisLevel& map, double u,double v) {
    const double x=u*map.w-0.5, y=v*map.h-0.5;
    const int i=int(std::floor(x)),j=int(std::floor(y));
    Sample s;
    for(int b=0;b<2;++b) for(int a=0;a<2;++a) {
        const double w=(a?x-i:1-(x-i))*(b?y-j:1-(y-j));
        const size_t o=std::clamp(j+b,0,map.h-1)*map.w+((i+a+map.w)%map.w);
        for (int k=0;k<3;++k) s.rgb[k]+=w*srgb[map.renk[o*4+k]];
        s.ao+=w*map.renk[o*4+3]/255;
        s.h+=w*map.yukseklik[o];
    }
    return s;
}

// gzIrisUV inverted for the polar tessellation. A round pupil changes to
// an elliptical root. The three harmonics keep the original asymmetry.
V3 irisXY(double u,double r,double rp) {
    const double a=u*tau, x=std::cos(a), y=std::sin(a);
    const double scale=r/(1+0.014*std::cos(2*a+0.7)+0.009*std::cos(3*a+2.1)+0.006*std::cos(7*a));
    V3 p{x*scale,y*scale,0};
    for(int i=0;i<9;++i)
        p[1]=y*scale*ara(1,vertical,yum(rp,5.4,std::hypot(p[0],p[1])));
    return p;
}

double groove(double u,double v,double rp) {
    const double g=gzGur(u*9,3)+0.5*gzGur(u*31,7), f=v*7.2+0.35*g;
    const double w=0.5+0.5*std::cos(f*tau);
    return -(0.012+0.022*std::max(0.0,rp-1))*yum(0.42,0.55,v)*yum(1,0.85,v)*
        w*w*(0.6+0.4*gzGur(u*14,std::floor(f+0.5)*5));
}

// gzIrisHalka, three radial stops per eye at the non-reference ages.
constexpr std::array<V3,18> rings{{
    {0.98,1.06,1.08},{0.95,0.91,0.93},{1.23,1.04,1.02},
    {0.75,0.81,0.82},{0.91,0.79,0.72},{0.93,0.94,1.00},
    {0.87,0.95,0.85},{0.96,0.91,0.92},{1.24,1.09,1.11},
    {0.72,0.80,0.82},{0.99,0.93,0.92},{0.98,0.87,0.86},
    {1.49,1.56,1.53},{0.91,0.82,0.85},{1.27,0.92,0.83},
    {1.11,1.16,1.11},{1.10,0.92,0.86},{1.73,1.31,1.18}
}};
struct Pigment {
    bool left;
    std::array<double,4> w;
    std::array<double,20> p;
    const Iris& map;

    V3 halo(double ro) const {
        V3 c=grey3(w[2]);
        for(int j=0;j<3;++j) {
            const int k=6*j+(left?3:0);
            const auto m=mix3(mix3(rings[k],rings[k+1],yum(0.50,0.68,ro)),rings[k+2],yum(0.68,0.84,ro));
            c=top(c,kat(m,w[j==2?3:j]));
        }
        return mix3(grey3(luma(c)),c,0.45);
    }

    // Albedo terms of gzIris. Only the material carries cavity occlusion.
    // EnglandRPG supplies the light, lid shadows and caustics.
    V3 colour(double u, double v, double r, V3 ur, double outerRadius) const {
        const double x=ur[0], y=ur[1];
        const double du=p[19]*(0.0050*gzGur(x*6+1.7*r,y*6+3)+0.0022*gzGur(x*17+3.1*r,y*17+9));
        const auto s=sample(map.mips[0],u+du,v);
        const double lum=luma(s.rgb);
        const double dark=p[12]*(1+0.22*(w[2]+w[3]))*(1-0.28*w[0])*yum(4.2,5.45,r-0.18*w[1]);
        V3 ir=multiply(mix3(grey3(lum),s.rgb,p[11]),{p[8],p[9],p[10]});
        ir=kat(multiply(ir,cik(grey3(1),kat({0.92,1,1.06},dark))),1+0.40*w[2]*w[3]);
        if(p[19]>0) {
            V3 c=ir;
            const auto o=sample(map.mips[5],u,v).rgb;
            const double ol=std::max(0.001,luma(o));
            for(int k=0;k<3;++k)
                c[k]*=ara(1,(o[k]/ol)/(std::max(s.rgb[k],0.001)/std::max(lum,0.001)),0.20);
            c=kat(c,std::pow(kis(lum/ol,0.45,2),0.10)*(1+0.16*gzGur(x*3+0.5*r,y*3+31)));
            const double bn=gzGur(x*4.6+0.45*r,y*4.6+7)+0.6*gzGur(x*11+3,y*11+0.8*r);
            const double be=yum(0.25,0.75,bn)*yum(0.08,0.30,v)*yum(0.85,0.50,v);
            const double kr=yum(0.42,0.72,gzGur(x*8.5+20,y*8.5+1.1*r)-0.25*bn)*yum(0.12,0.28,v)*yum(0.80,0.55,v);
            c=multiply(c,mix3(grey3(1),{1.22,1.10,0.86},0.34*be*(1-0.45*p[16])));
            c=multiply(kat(c,1-0.30*kr),mix3(grey3(1),mix3({1.04,1.06,1.05},{1.02,1.05,0.94},w[3]),yum(0.45,0.80,v)));
            c=multiply(c,mix3({0.90,0.93,1.04},grey3(1),yum(0.08,0.42,v)));
            c=kat(c,1+w[0]*(left?0.45:-0.10)+w[1]*(left?0.20:0.14)+w[3]*(left?-0.09:0.12));
            c=multiply(c,mix3(grey3(1),{0.62,0.42,0.34},w[3]*yum(0.60,0.88,v+0.03*gzGur(x*2+77,y*2+77))));
            c=kat(c,1-0.24*w[1]*yum(4.4,5.4,r));
            ir=mix3(ir,multiply(c,halo(outerRadius/5.9)),p[19]);
        }
        const double edge=left?0.70*w[0]+0.70*w[1]+0.60*w[2]:0.28*w[0]+0.72*w[1]+0.55*w[2];
        return kat(ir,(1+edge*0.35*yum(5.10,5.60,outerRadius))*ara(1,s.ao*s.ao,0.45));
    }
};

V3 front(double x,double y) {
    return {x,y,20-carp({x,y,20},{0,0,-1})};
}
// Locate the anterior point seen over a given iris point along the optical
// axis. This attaches the soft, cloudy limbus to the material. The actual
// refracted visibility and light paths are computed by the Vulkan renderer.
V3 entrance(V3 q) {
    V3 p=q;
    for(int i=0;i<5;++i) {
        const V3 g=front(p[0],p[1]);
        const auto d=kir({0,0,-1},bir(yuzey(g).g),1/OLCU.n).value();
        p=top(q,kat(d,(g[2]-q[2])/d[2]));
    }
    return p;
}

struct Frame {
    V3 centre;
    const Don& rotation;
    Vertex vertex(V3 p,V3 n,V3 c,double rough,double spec,double u,double v) const {
        // gzAkRenk extrapolates its vessel tint at older ages (weight 1.38
        // at 90). Retain that result through all optical blends, then
        // bound absorption at black when storing physical reflectance.
        for (double& channel : c) channel=std::max(channel,0.0);
        return {packed(top(centre,kat(toSocket(rotation,p),1e-3))),packed(bir(toSocket(rotation,n))),
                {float(u),float(v)},packed(c),float(rough),float(spec)};
    }
};

// Build strips from +Z outwards with periodic angular indexing. The poles
// use fans so there are no duplicate zero-area triangles.
struct Lathe {
    Mesh& mesh;
    uint32_t previous=0;
    bool first=true;
    explicit Lathe(Mesh& m,uint32_t count):mesh(m) {
        m.vertices.reserve(2+sectors*count);
        m.indices.reserve(6*sectors*count);
    }
    void pole(Vertex p) {
        const auto idx=uint32_t(mesh.vertices.size());
        if(!first) for(uint32_t i=0;i<sectors;++i)
            mesh.indices.insert(mesh.indices.end(),{previous+i,idx,previous+(i+1)%sectors});
        mesh.vertices.push_back(p);
        previous=idx;
    }
    template<class Build> void ring(Build make) {
        const auto base=uint32_t(mesh.vertices.size());
        for(uint32_t i=0;i<sectors;++i) {
            const uint32_t j=(i+1)%sectors;
            mesh.vertices.push_back(make(double(i)/sectors));
            if(first) mesh.indices.insert(mesh.indices.end(),{previous,base+i,base+j});
            else mesh.indices.insert(mesh.indices.end(),{previous+i,base+i,base+j,previous+i,base+j,previous+j});
        }
        first=false;
        previous=base;
    }
};
}

Globe makeGlobe(V3 centre,const Don& rotation,bool left,double age,const Iris& iris,const Sclera& white) {
    Globe eye;
    const Frame frame{centre,rotation};
    const double rp=gozBebegi(SAHNE_F,age)/2, span=OLCU.iris-rp, F=fresnel(1);
    const Pigment pigment{left,weights(age),yasSayi(age),iris};
    const V3 pupil{0.0058,0.0052,0.0050};
    const auto wet=[&](V3 p,V3 c,double u,double v) {
        const V3 n=white.normal(p,bir(yuzey(p).g));
        return frame.vertex(p,n,c,std::sqrt(white.roughness(p)),F,u,v);
    };

    Lathe cap(eye.shell,corneaRings);
    cap.pole(wet({0,0,OLCU.tepe},grey3(1),0,0));
    for(uint32_t j=1;j<=corneaRings;++j) cap.ring([&](double u) {
        const double v=double(j)/corneaRings, r=rim*v;
        return wet(front(r*std::cos(tau*u),r*std::sin(tau*u)*vertical),grey3(1),u,v);
    });

    Lathe globe(eye.substrate,irisRings+whiteRings+4);
    globe.pole(frame.vertex({0,0,OLCU.tepe-3.48},{0,0,1},pupil,0.60,0.001,0,0));
    globe.ring([&](double u) {
        auto p=irisXY(u,rp,rp);
        p[2]=OLCU.tepe-3.48;
        return frame.vertex(p,{0,0,1},pupil,0.60,0.001,u,0);
    });
    for(uint32_t j=0;j<=irisRings;++j) globe.ring([&](double u) {
        const double r=ara(rp,6.30,double(j)/irisRings), v=(r-rp)/span;
        V3 q=irisXY(u,r,rp);
        const V3 ur=bir(q),ut{-ur[1],ur[0],0};
        const auto height=[&](double x,double y){return sample(iris.mips[0],x,y).h;};
        q[2]=irisZ(r,rp)+height(u,v);
        // Central differences of the sampled relief, including contraction folds.
        constexpr double h=0.012;
        const double ha=h/(tau*r), hr=h/span;
        const double ft=(height(u+ha,v)-height(u-ha,v))/(2*h);
        const double fr=(height(u,v+hr)+groove(u,v+hr,rp)-height(u,v-hr)-groove(u,v-hr,rp))/(2*h)-0.25/span;
        V3 n=bir(top(kat(top(kat(ur,fr),kat(ut,ft)),-0.62),{0,0,1}));
        const V3 p=entrance(q);
        const double a=white.coverage(p), arc=white.arcus(p);
        V3 c=pigment.colour(u,v,r,ur,std::hypot(p[0],p[1]));
        c=mix3(c,{0.42,0.43,0.42},arc);
        if(a>0) {
            c=mix3(c,white.albedo(p,0.02),a);
            n=bir(mix3(n,bir(yuzey(p).g),a));
        }
        return frame.vertex(q,n,c,0.60,0.001,u,v);
    });
    // Close the anterior chamber at the outer, opaque edge of the limbus.
    // The first white ring exactly matches the final corneal ring.
    for(uint32_t j=0;j<whiteRings;++j) globe.ring([&](double u) {
        const double a=tau*u,x=std::cos(a),y=vertical*std::sin(a),r=std::hypot(x,y);
        const double v=double(j)/whiteRings;
        V3 p;
        if(j==0) p=front(rim*x,rim*std::sin(a)*vertical);
        else {
            const V3 start=front(rim*x,rim*std::sin(a)*vertical);
            const double theta=ara(std::atan2(rim*r,start[2]),std::numbers::pi,0.3*v+0.7*v*v*v*v);
            const V3 dir{x/r*std::sin(theta),y/r*std::sin(theta),std::cos(theta)};
            p=kat(dir,dir[2]>0?yaricap(dir):OLCU.R);
        }
        if(p[2]<0) return frame.vertex(p,bir(p),white.albedo(p,0.20),std::sqrt(0.08),F,u,v);
        return wet(p,white.albedo(p,0.06),u,v);
    });
    const V3 back{0,0,-OLCU.R};
    globe.pole(frame.vertex(back,{0,0,-1},white.albedo(back,0.2),std::sqrt(0.08),F,0,1));
    return eye;
}
}
