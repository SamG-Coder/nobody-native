// Arc-length resampling and branching in src/doku/kirisik.ts::kirisikKur.
#include "kirisik_internal.hpp"

namespace nobody::skin {
namespace {
using namespace wrinkles;
using Points = std::vector<N2>;

N2 catmullRom(const Points& p, double t) {
    const int n=int(p.size())-1, i=std::min(n-1,int(std::floor(t)));
    const double f=t-i;
    const auto q=[&](int j) -> N2 {
        if (j<0) return {2*p[0][0]-p[1][0],2*p[0][1]-p[1][1]};
        if (j>n) return {2*p[n][0]-p[n-1][0],2*p[n][1]-p[n-1][1]};
        return p[j];
    };
    const auto a=q(i-1), b=q(i), c=q(i+1), d=q(i+2);
    N2 result{};
    for (int m=0; m<2; ++m)
        result[m]=0.5*(2*b[m]+(c[m]-a[m])*f+(2*a[m]-5*b[m]+4*c[m]-d[m])*f*f
                     +(3*b[m]-a[m]-3*c[m]+d[m])*f*f*f);
    return result;
}

struct Wave {
    std::array<V3,3> a;
    explicit Wave(Random& r) {
        for (int i=0; i<3; ++i)
            a[i]={r()*6.28, 6.28/((6+9*r())*(1+i)), 0.5+0.5*r()};
    }
    double operator()(double s) const {
        double total=0;
        for (auto [f,w,g] : a) total+=g*std::sin(f+w*s);
        return total/1.6;
    }
};

struct Sampler {
    const BasYuz& face;
    Kr output{};
    Random r{ADAM.tohum^0x9e3};
    int id=0;
    static constexpr double mm=BasYuz::mm;

    // The input polyline has 0.2 mm spacing. Sample at most 0.4 mm apart
    // and taper the ends. Hidden grooves consume the same IDs and RNG draws.
    void draw(const Points& p, const Curve& e, double total, double D0, double D1,
              double start, double end, double offset, double branches) {
        const double length=end-start, step=std::min(0.4,length/4);
        const int m=length>0 ? std::max(4,int(std::ceil(length/step))) : 0;
        const double taper=std::min(e.extra.uc,length*0.45);
        const Wave depthNoise(r), positionNoise(r);
        const int kim=id++;
        if (!m) return;
        Points path;
        path.reserve(m+1);
        V3 previous{};
        for (int i=0; i<=m; ++i) {
            const double s=start+(length*i)/m;
            const double j=std::clamp(s/0.2,0.,double(p.size()-2));
            const auto a=size_t(j);
            const double f=j-a;
            const N2 t={p[a+1][0]-p[a][0], p[a+1][1]-p[a][1]};
            const N2 q={p[a][0]+t[0]*f,p[a][1]+t[1]*f};
            double l=length2(t[0],t[1]);
            if (!l) l=1;
            const double u=s-start;
            const double h=offset+e.extra.gez*std::min(0.38,length*0.018)*positionNoise(s)*std::min(1.,u/3);
            const double x=q[0]-(t[1]/l)*h, y=q[1]+(t[0]/l)*h;
            const double edge=std::min({1.,u/taper,(length-u)/taper});
            const double fade=edge*edge*(3-2*edge);
            const double depth=D1*fade*(1+(e.extra.surek ? 0.08 : 0.27)*depthNoise(s))
                              *(e.extra.pay ? e.extra.pay(s/total) : 1.);
            // Match the shader input rounding after the UV round-trip.
            const double X=(x/mm)*mm, Y=(y/mm)*mm;
            path.push_back({x,y});
            if (i && !e.extra.bos && std::max(X,previous[0])>-5 && std::min(X,previous[0])<mm+5
                                 && std::max(Y,previous[1])>-5 && std::min(Y,previous[1])<mm+5) {
                output.parca.push_back({previous[0],previous[1],X,Y,previous[2],depth,
                    e.w*(0.75+0.25*fade),e.p,double(kim),double(e.extra.surek),
                    e.extra.surek ? fade : 0.,double(e.extra.ag)});
                if (D1>0) output.ornek.push_back({X,Y,e.w,D0,e.fl,D1});
            }
            previous={X,Y,depth};
        }
        if (branches<=0) return;
        for (int i=0,n=int((length/100)*branches*2+r()); i<n; ++i) {
            const auto a=size_t(path.size()*(0.3+0.45*r()));
            const auto b=path[std::min(a+1,path.size()-1)], c=path[a];
            const double sign=r()<0.5 ? -1 : 1;
            const double angle=std::atan2(b[1]-c[1],b[0]-c[0])+sign*(0.22+0.25*r());
            const double l=4+6*r();
            Points n2;
            for (double t : {0.,0.5,1.})
                n2.push_back({c[0]+l*t*std::cos(angle-0.25*t),c[1]+l*t*std::sin(angle-0.25*t)});
            const auto [x0,y0]=face.konum(n2[0][0]/mm,n2[0][1]/mm);
            const auto [x1,y1]=face.konum(n2[2][0]/mm,n2[2][1]/mm);
            if (std::abs(x0)<20 && y0>40 && std::abs(y1-y0)>0.7*std::abs(x1-x0)) continue;
            auto extra=e.extra;
            extra.uc=4;
            extra.pay={};
            sample({std::move(n2),e.w*0.7,e.D0,e.D1,e.fl,e.p,std::move(extra)},
                   D0*0.4,D1*0.4,0,false);
        }
    }

    void sample(const Curve& e, double D0, double D1, double branches, bool breakUp) {
        Points p;
        double length=0;
        auto previous=e.n.front();
        p.push_back(previous);
        int index=0;
        for (int i=1; i<=400; ++i) {
            const auto q=catmullRom(e.n,((e.n.size()-1)*i)/400.);
            const double l=uz(q,previous);
            while (length+l>=(index+1)*0.2) {
                const double f=(++index*0.2-length)/l;
                p.push_back({previous[0]+(q[0]-previous[0])*f,previous[1]+(q[1]-previous[1])*f});
            }
            length+=l;
            previous=q;
        }
        p.push_back(previous);
        if (!breakUp) return draw(p,e,length,D0,D1,0,length,0,branches);
        double start=0, offset=0;
        while (start<length) {
            const double b=25+28*r(), end=length-start-b<14 ? length : start+b;
            draw(p,e,length,D0,D1*(0.85+0.3*r()),start,end,offset,branches);
            if (end>=length) break;
            start=end-(4+4*r());
            offset=(offset>0 ? -1 : 1)*(0.7+1.2*r());
        }
    }
};
} // namespace

Kr kirisikKur(const BasYuz& face) {
    const auto yc=yasCarpan(75);
    Sampler sampler{face};
    const auto paths=wrinkles::basEgrileri(face);
    for (const auto& e : paths.curves) {
        if (e.D0<0) sampler.sample(e,-e.D0*yc.D0,-e.D1*yc.D0,0,false);
        else sampler.sample(e,e.D0*yc.D0,std::max(e.D0*yc.D0,e.D1*yc.D1),e.extra.dal,e.extra.kir);
    }
    return std::move(sampler.output);
}
} // namespace nobody::skin
