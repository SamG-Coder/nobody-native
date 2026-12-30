// Port of src/doku/kirisik.ts for ADAM on the full head. All distances
// use millimetres on the same UV square as the field and the shader.
#include "kirisik_internal.hpp"

namespace nobody::skin::wrinkles {
struct Measurement {
    std::string_view tur;
    double en, D;
    std::vector<double> xy;
};
#include "nobody_curves.inc"

std::vector<std::vector<double>> paintCurves() {
    std::vector<std::vector<double>> out;
    for (const auto& m : EGRI_ADAM) if (m.tur!="boyun") out.push_back(m.xy);
    for (const auto& m : BOYUN_EGRI) out.push_back(m.xy);
    return out;
}

namespace {
using Points = std::vector<N2>;
constexpr double mm = BasYuz::mm;
constexpr double square(double x) { return x*x; }

Points scale(const Measurement& m) {
    Points q;
    for (size_t i=0; i<m.xy.size(); i+=2)
        q.push_back({m.xy[i]*mm/400, m.xy[i+1]*mm/400});
    return q;
}

// Full contraction depth, wavelength, profile exponent, rest depth multiplier.
constexpr std::array<double,4> profile(std::string_view name) {
    if (name == "alin") return {1.4, 5.4, 1.6, 1.9};
    if (name == "kasarasi") return {1.6, 6, 1.7, 0.8};
    if (name == "gozalti") return {0.7, 2, 1.5, 1.9};
    if (name == "kazayagi") return {1.3, 3.4, 1.4, 1.6};
    if (name == "sakak") return {0.6, 2, 1.4, 0.8};
    if (name == "burun") return {0.5, 3, 1.4, 1.6};
    return {0.8, 4, 1.4, 1.8};
}

void measured(Random& r, Curves& out) {
    auto groove = [&](const Measurement& m) {
        const auto name = m.tur;
        const auto q = scale(m);
        const auto t = name=="boyun" ? std::array<double,4>{1.1, 9, 1.6, 1} : profile(name);
        const double f = r()*6.28;
        double end = name=="alin" ? 14 : 6;
        if (name=="boyun") {
            double length = 0;
            for (size_t i=1; i<q.size(); ++i) length += uz(q[i], q[i-1])*400/mm;
            end = std::min(9.0, 0.25*length);
        }
        out.add(q, m.en, m.D, t[0], t[1], 1.6, {
            .uc=end, .gez=0, .dal=name=="alin" ? 3.2 : name=="gozalti" ? 1.5 : 0,
            .surek=true, .pay=[f](double s) {
                return 0.88 + 0.2*std::sin(7*s+f) + 0.16*std::sin(17*s+2.3*f) + 0.08*std::sin(41*s+f);
            }
        });
        if (name!="alin" || q.size()<=9) return;
        for (int side : {1,-1}) {
            const auto a = size_t(q.size()*((side>0 ? 0.12 : 0.5) + 0.2*r()));
            Points p(q.begin()+a, q.begin()+std::min(q.size(),a+5+size_t(3*r())));
            const double h = side*(0.9+0.7*r());
            if (p.size()<=3) continue;
            for (size_t i=0; i<p.size(); ++i) p[i][1] += h*(1-0.8*square(double(i)/(p.size()-1)));
            out.add(std::move(p), 0.55, 0.06+0.05*r(), t[0]*0.4, t[1], 1.6, {.uc=5, .gez=0.4, .surek=true});
        }
    };
    for (const auto& m : EGRI_ADAM) if (m.tur!="boyun") groove(m);
    for (const auto& m : BOYUN_EGRI) groove(m);

    // Secondary forehead lines and directly measured cheek and eye lines.
    for (int i=0; i<46; ++i) {
        const double x0=146+100*r(), y0=311+31*std::pow(r(),0.9), length=9+24*r();
        double slope=0.34*(r()-0.5);
        if (i%4==0) slope += 0.35*(r()<0.5 ? 1 : -1);
        const double f=r()*6.28;
        if (x0+length>256) continue;
        Points q;
        for (double t : {0.,0.2,0.4,0.6,0.8,1.}) {
            const double x = x0+length*t;
            q.push_back({x*mm/400, (y0+slope*length*(t-0.5)-0.0009*square(x-200)*0.6
                +0.5*std::sin(5*t+f)+0.25*std::sin(13*t+2*f))*mm/400});
        }
        const double width=0.4+0.2*r(), depth=0.035+0.075*std::pow(r(),1.8);
        out.add(std::move(q),width,depth,0.35,4,1.5,{.uc=7,.gez=0.5,.dal=2,.surek=true});
    }
    for (const auto& m : CIZGI_ADAM) {
        if (m.tur!="yanak" && m.tur!="sakak" && m.tur!="gozalti") continue;
        auto q=scale(m);
        if (q.size()<3) continue;
        const auto t=profile(m.tur);
        const double f0=r()*6.28, f1=r()*6.28, k0=0.42+0.16*r();
        double length=0;
        for (size_t i=1; i<q.size(); ++i) length += uz(q[i],q[i-1]);
        const bool eye = m.tur=="gozalti";
        out.add(std::move(q), (m.tur=="yanak" ? 0.95 : 1.15)*m.en, m.D*t[3], t[0], t[1], t[2],
            {.uc=eye ? 8.0 : 14.0, .gez=0.25, .dal=2.2, .surek=eye, .pay=[=](double s) {
                const double gap=length>50 ? 1-0.96*std::exp(-square(((s-k0)*length)/3.2)) : 1;
                return gap*(0.92+0.2*std::sin(7*s+f0)+0.12*std::sin(17*s+f1));
            }});
    }
}

// The measured neck, brow and outer-eye data replace their mesh valleys.
// These four regions still seed creases directly from the generated head.
void valleys(const BasYuz& face, Random& r, Curves& out) {
    for (const auto& v : face.vadi) {
        std::array<double,6> t;
        if (v.bolge=="elmacik") t={0.7,0.1,0.5,3,1.3,0.8};
        else if (v.bolge=="yanak") t={0.8,0.12,0.6,4,1.3,0.8};
        else if (v.bolge=="oluk") t={0.95,0.24,0.85,6,1.3,1};
        else if (v.bolge=="cene") t={0.9,0.07,0.5,4,1.3,0.5};
        else continue;
        const int N=int(v.n.size());
        const auto [mx,mz]=face.konum(v.n[N/2][0]/mm, v.n[N/2][1]/mm);
        if ((std::abs(mx)<25 && mz<2 && mz>-36) || (std::abs(mx)<34 && mz>-30 && mz<45)) continue;
        const double en=*std::max_element(v.k.begin(), v.k.end());
        const double g0=r()*6.28, g1=r()*6.28, asymmetry=0.35+1.25*r();
        double k0=r(), k1=r();
        if (k0>k1) std::swap(k0,k1);
        const auto pay=[=,&v](double s) {
            const double curvature=v.k[std::min(N-1,int(std::round(s*(N-1))))]/en;
            return asymmetry*(1-0.65*std::exp(-square((s-k0)/0.07))-0.5*std::exp(-square((s-k1)/0.05)))
                *(0.25+0.75*curvature)*(1+0.3*std::sin(9*s+g0)+0.2*std::sin(23*s+g1));
        };
        const double gen=std::min(1.7,0.065/en), f0=r()*6.28, f1=r()*6.28;
        const int b0=int(N*0.3*r()), b1=N-1-int(N*0.3*r());
        const auto offset=[&](int i,int step,double h) -> N2 {
            const auto& a=v.n[std::max(0,i-step)];
            const auto& b=v.n[std::min(N-1,i+step)];
            double d=uz(a,b);
            if (!d) d=1;
            return {v.n[i][0]-((b[1]-a[1])/d)*h, v.n[i][1]+((b[0]-a[0])/d)*h};
        };
        Points sparse;
        for (int i=b0; i<=b1; i+=6) {
            const double s=i*mm/1024;
            sparse.push_back(offset(i,2,gen*(0.8*std::sin(s/5+f0)+0.22*std::sin(s/2.3+f1))));
        }
        if (sparse.size()<4) continue;
        const double kc=(v.bolge=="cene" && mx<0 && mx>-34 && mz<-60 && mz>-80) ? 1 : 0;
        const double length=N*mm/1024;
        out.add(std::move(sparse), t[0]*(1+1.4*kc), t[1]*(1-0.75*kc), t[2]*(1-0.75*kc), t[3], t[4],
                {.uc=7,.dal=1.6,.kir=length>34,.pay=pay});
        for (int i=0, count=int(std::round((length/10)*t[5])); i<count; ++i) {
            const double l=5+12*r();
            const int a=int(r()*std::max(1,N-6)), b=std::min(N-1,a+int(std::round((l*1024)/mm)));
            const double sign=r()<0.5 ? -1 : 1;
            const double side=sign*(1.1+3*std::pow(r(),1.3)), skew=(r()-0.5)*1.8;
            Points q;
            for (int j=0; j<=4; ++j) {
                const int c=std::clamp(int(std::round(a+((b-a)*j)/4.0)),1,N-2);
                q.push_back(offset(c,1,side+skew*(j/4.0-0.5)));
            }
            if (uz(q[0],q[4])<=3) continue;
            const double width=0.35+0.3*r(), depth=(0.03+0.07*r())*(1-kc);
            out.add(std::move(q),width,depth,0.28*(1-kc),2,1.2,{.uc=3.5});
        }
    }
}

void nose(Curves& out) {
    Random r(ADAM.tohum^0x6e6f);
    for (const auto& m : BURUN_ADAM) {
        const auto q=scale(m);
        double ox=0;
        for (size_t i=0; i<m.xy.size(); i+=2) ox+=m.xy[i];
        ox/=q.size();
        const double D1=m.D*(ox<195 ? 0.22 : ox>207 ? 0.7 : 0.85);
        const double f=6.28*r();
        out.add(q,m.en,0.015,D1,6,2,{.uc=3.6,.gez=0.8,.pay=[f](double s){return 0.85+0.2*std::sin(6*s+f);}});
        const double sign=r()<0.5 ? -1 : 1;
        const double h=sign*(1.5+0.8*r());
        if (q.size()<=4) continue;
        Points a(q.begin()+1,q.end()-1);
        for (size_t i=0; i<a.size(); ++i) {
            a[i][0]+=0.3*h;
            a[i][1]+=h*(1-0.25*i);
        }
        out.add(std::move(a),0.5,0.01,0.35*D1,5,1.5,{.uc=4,.gez=0.8});
    }
}
} // namespace

Curves basEgrileri(const BasYuz& y) {
    Random r(ADAM.tohum^0x4b1);
    Curves out;
    measured(r,out);
    valleys(y,r,out);
    details(y,r,out);
    nose(out);
    return out;
}
} // namespace nobody::skin::wrinkles
