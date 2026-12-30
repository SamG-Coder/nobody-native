#include "grid.hpp"
#include "tables.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <string_view>

namespace nobody::skin::extra {

void appendYuz(std::vector<uint32_t>& data);
void appendIz(std::vector<uint32_t>& data);

namespace {

// src/hucre/cizgiag.ts and yuzey90.ts. The header offsets and the two
// independent curve populations are also read by src/hucre/kubbe.wgsl.
constexpr int CGN = 512, CGK = 256, CGM = 256;
constexpr int H = CGN * CGN, coverStart = 4 + 2 * H;
constexpr int displacementStart = coverStart + CGK * CGK;
constexpr int segmentStart = displacementStart + CGM * CGM;
constexpr double step = 0.6;
constexpr double pi = std::numbers::pi;

int digit(char c) {
    constexpr std::string_view letters = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    const auto n = letters.find(c);
    if (n == letters.npos) throw std::runtime_error("Invalid skin grid character");
    return static_cast<int>(n);
}

uint32_t unorm8(double x) {
    return static_cast<uint32_t>(std::round(std::clamp(x, 0., 1.) * 255.));
}
uint32_t unorm16mm(double x) {
    return static_cast<uint32_t>(std::round(std::clamp(x / 400., 0., 1.) * 65535.));
}

struct Point { double x, y, depth, width, red; };
struct Segment {
    double ax, ay, bx, by, da, db, width, red;
    bool deep;
};
using Points = std::vector<Point>;
using Segments = std::vector<Segment>;
using Packed = std::array<float,8>;
using Grids = std::array<std::vector<Packed>,2>;

std::vector<double> smooth(const Points& points, double sigma, double Point::*field) {
    const int radius = int(std::ceil(2.5 * sigma));
    const int count = int(points.size());
    std::vector<double> result(count);
    for (int j = 0; j < count; ++j) {
        double a = 0, b = 0;
        for (int d = std::max(-radius,-j); d <= std::min(radius,count-1-j); ++d) {
            const double w = std::exp((-d*d)/(2*sigma*sigma));
            a += w * (points[j+d].*field);
            b += w;
        }
        result[j] = a / b;
    }
    return result;
}

// Clip and taper only the actual stroke ends. Code words that share an
// endpoint were joined by agAc so that no ripple is introduced at joins.
void emitStroke(const Points& stroke, Segments& out) {
    const int n = int(stroke.size()) - 1;
    if (n < 1) return;
    double w = 0, red = 0;
    for (auto& p : stroke) { w += p.width; red += p.red; }
    w /= stroke.size();
    red /= stroke.size();
    const double u = std::clamp((w-0.14)/0.2, 0., 1.);
    auto depth = smooth(stroke, (1.5+3*u)/step, &Point::depth);
    auto width = smooth(stroke, 4/step, &Point::width);
    const auto random = [&](int e) {
        const double v = std::sin(stroke[0].x*12.9898+stroke[0].y*78.233+e*37.719)*43758.5453;
        return v - std::floor(v);
    };
    const double l1 = 15+11*random(1), l2 = 6+4*random(2);
    const double f1 = 6.2832*random(3), f2 = 6.2832*random(4), f3 = 6.2832*random(5);
    for (int j = 0; j <= n; ++j) {
        const double a = 6.2832*j*step;
        depth[j] *= std::clamp(0.84+0.40*std::sin(a/l1+f1)+0.20*std::sin(a/l2+f2), 0.12, 1.25);
        width[j] *= 0.92+0.26*std::sin(a/(l1*0.7)+f3);
    }
    Points q;
    q.push_back({stroke[0].x,stroke[0].y,depth[0],width[0],red});
    for (int j=1; j<=n; ++j) {
        const Point& a = stroke[std::max(0,j-2)];
        const Point& b = stroke[j-1];
        const Point& c = stroke[j];
        const Point& e = stroke[std::min(n,j+1)];
        const double mx = (9*(b.x+c.x)-a.x-e.x)/16;
        const double my = (9*(b.y+c.y)-a.y-e.y)/16;
        if (std::hypot(mx-(b.x+c.x)/2,my-(b.y+c.y)/2)>0.026)
            q.push_back({mx,my,(depth[j-1]+depth[j])/2,(width[j-1]+width[j])/2,red});
        q.push_back({c.x,c.y,depth[j],width[j],red});
    }
    const int N = int(q.size())-1;
    const double r = std::max(1.,std::min((4+4*random(6))/step,0.45*N));
    const auto fade = [&](int j) {
        const double x = std::min(1.,std::min(j,N-j)/r);
        return x*x*(3-2*x);
    };
    const bool deep = n*step>12 && *std::max_element(depth.begin(),depth.end())>0.1;
    for (int j=1; j<=N; ++j) {
        const Point& a = q[j-1];
        const Point& b = q[j];
        out.push_back({a.x,a.y,b.x,b.y,a.depth*fade(j-1),b.depth*fade(j),(a.width+b.width)/2,red,deep});
    }
}

Segments agAc(std::string_view text) {
    constexpr double intensity[] = {0.45,0.75,1.05,1.4};
    constexpr double redness[] = {0,0.25,0.5,1};
    const auto k = [&](size_t i) { return digit(text.at(i)); };
    Segments result;
    Points stroke;
    double lastAngle = 0;
    for (size_t i=0; i+8<text.size();) {
        double x = ((k(i)*64+k(i+1)+0.5)/4096)*400;
        double y = ((k(i+2)*64+k(i+3)+0.5)/4096)*400;
        const double startAngle = k(i+4)/32.*pi;
        double angle = startAngle;
        const int n = k(i+5);
        if (!n) throw std::runtime_error("Empty skin grid stroke");
        const double depth = 0.01*std::pow(64.,k(i+6)/63.);
        const double s = (k(i+7)>>2)/15.;
        const double w = 0.06+0.9*(s*s), red = redness[k(i+7)&3];
        i+=8;
        Points p{{x,y,0,w,red}};
        for (int j=1; j<=n; ++j) {
            const int c = k(i++);
            if (j>1) angle += ((c>>2)-7.5)*8/180*pi;
            x += step*std::cos(angle);
            y += step*std::sin(angle);
            p.push_back({x,y,depth*intensity[c&3],w,red});
        }
        p.front().depth = p[1].depth;
        if (!stroke.empty() && std::hypot(stroke.back().x-p.front().x,stroke.back().y-p.front().y)<0.45
                            && std::cos(startAngle-lastAngle)>0.5) {
            stroke.back().x = (stroke.back().x+p.front().x)/2;
            stroke.back().y = (stroke.back().y+p.front().y)/2;
            stroke.insert(stroke.end(),p.begin()+1,p.end());
        } else {
            emitStroke(stroke,result);
            stroke = std::move(p);
        }
        lastAngle = angle;
    }
    emitStroke(stroke,result);
    return result;
}

bool insideEye(double x, double y) {
    const bool left = x > 198.6;
    const double u = x/400-(left?0.5965:0.3995), v = y/400-(left?0.661:0.666);
    const double s = left?-0.297:0.297, a = u*0.955+v*s, b = -u*s+v*0.955;
    return std::pow(std::abs(a)/0.086,2.5)+std::pow(std::abs(b)/(b>0?0.0678:0.053),2.5)
        < std::pow(1.08,2.5) && std::abs(x-200)>5.5 && y<288;
}

Grids strokes() {
    Grids grids;
    const auto add = [&](const Segment& s) {
        const Packed p{float(s.ax),float(s.ay),float(s.bx),float(s.by),float(s.da),float(s.db),float(s.width),float(s.red)};
        if (s.deep) grids[0].push_back(p);
        grids[1].push_back(p);
    };
    for (const auto& s : agAc(tables::hucre_cizgi90_CIZGI90))
        if (!insideEye((s.ax+s.bx)/2,(s.ay+s.by)/2)) add(s);
    for (const auto& s : agAc(tables::goz_yasli_tablo_GOZCIZGI90)) add(s);
    return grids;
}

template<class Visit>
void eachCell(const Grids& grids, Visit visit) {
    constexpr double scale = CGN/400., h = 0.62/scale;
    for (int layer=0; layer<2; ++layer) for (const auto& v : grids[layer]) {
        const double ax=v[0], ay=v[1], bx=v[2], by=v[3], w=v[6];
        const double r = 1.3*(layer?std::clamp(4.6*w,0.7,2.4):std::clamp(2.4*w,0.6,1.2));
        const double len = std::hypot(bx-ax,by-ay);
        const double L = len?len:1e-6, ex = (bx-ax)/L, ey = (by-ay)/L;
        const int q0 = std::max(0,int(std::floor((std::min(ay,by)-r)*scale)));
        const int q1 = std::min(CGN-1,int(std::floor((std::max(ay,by)+r)*scale)));
        const int p0 = std::max(0,int(std::floor((std::min(ax,bx)-r)*scale)));
        const int p1 = std::min(CGN-1,int(std::floor((std::max(ax,bx)+r)*scale)));
        for (int q=q0; q<=q1; ++q) for (int p=p0; p<=p1; ++p) {
            const double dx = (p+0.5)/scale-ax, dy = (q+0.5)/scale-ay;
            const double t = std::clamp(dx*ex+dy*ey,0.,L);
            const double x = dx-t*ex, y = dy-t*ey;
            if (x*x+y*y<(r+h)*(r+h)) visit(layer*H+q*CGN+p,v);
        }
    }
}

// The coverage grid stores the area near a measured stroke and the full
// footprint of the measurements after closing gaps between the strokes.
void coverage(const Grids& grids, std::vector<uint32_t>& out) {
    std::vector<float> src(CGK*CGK);
    for (const auto& v : grids[1]) {
        const int x = std::min(CGK-1,int(std::floor(v[0]*(CGK/400.))));
        const int y = std::min(CGK-1,int(std::floor(v[1]*(CGK/400.))));
        if (x>=0 && y>=0) src[y*CGK+x]=1;
    }
    for (int z=0; z<2; ++z) {
        auto a=src;
        std::vector<float> b(a.size());
        const auto filter = [&](int n, int mode) {
            for (int d=0; d<2; ++d) {
                for (int j=0; j<CGK; ++j) for (int i=0; i<CGK; ++i) {
                    double q = mode<0?1:0;
                    for (int e=-n; e<=n; ++e) {
                        const int x=i+(d?0:e), y=j+(d?e:0);
                        const double k=x<0||y<0||x>=CGK||y>=CGK?0:a[y*CGK+x];
                        q = mode>0?std::max(q,k):mode<0?std::min(q,k):q+k/(2*n+1);
                    }
                    b[j*CGK+i]=float(q);
                }
                a.swap(b);
            }
        };
        if (z==0) { filter(1,1); filter(1,0); }
        else { filter(6,1); filter(4,-1); filter(2,0); }
        for (int q=0; q<CGK*CGK; ++q) out[coverStart+q] |= unorm8(a[q])<<(8*(1+2*z));
    }
}

void displacement(std::vector<uint32_t>& out) {
    constexpr int M=128, N=CGM;
    std::vector<float> coarse(3*M*M), fine(3*N*N);
    for (int q=0; q<M*M; ++q) {
        int z=0;
        for (int e=0; e<5; ++e) z |= digit(tables::hucre_yuzey90_FARK90.at(5*q+e))<<(6*e);
        for (int e=0; e<3; ++e) coarse[3*q+e]=float((((z>>(10*e))&1023)-512)*0.05);
    }
    for (int y=0; y<N; ++y) for (int x=0; x<N; ++x) {
        const double gx=std::clamp((x+0.5)/2-0.5,0.,M-1.001);
        const double gy=std::clamp((y+0.5)/2-0.5,0.,M-1.001);
        const int a=int(gx), b=int(gy), q=3*(b*M+a);
        const double fx=gx-a, fy=gy-b;
        for (int e=0; e<3; ++e) {
            const double top=coarse[q+e]*(1-fx)+coarse[q+3+e]*fx;
            const double bottom=coarse[q+3*M+e]*(1-fx)+coarse[q+3*M+3+e]*fx;
            fine[3*(y*N+x)+e]=float(top*(1-fy)+bottom*fy);
        }
    }
    int i=0;
    for (int y=99; y<99+88; ++y) for (int x=83; x<83+97; ++x) for (int e=0; e<3; ++e) {
        auto& value=fine[3*(y*N+x)+e];
        value=float(value+(digit(tables::hucre_yuzey90_INCE90.at(i++))-32)*0.05);
    }
    for (int q=0; q<N*N; ++q) for (int e=0; e<3; ++e) {
        // Math.round rounds ties toward +infinity, including negative samples.
        const double d=std::clamp(std::floor(fine[3*q+e]/0.05+0.5),-512.,511.);
        out[displacementStart+q] |= uint32_t(d+512)<<(10*e);
    }
}

std::vector<uint32_t> agTampon() {
    const auto grids=strokes();
    std::vector<uint32_t> counts(2*H), offsets(2*H), written(2*H);
    eachCell(grids,[&](int c, const Packed&) { ++counts[c]; });
    uint32_t total=0;
    for (int c=0; c<2*H; ++c) {
        offsets[c]=total;
        counts[c]=std::min(255u,counts[c]);
        total+=counts[c];
    }
    std::vector<uint32_t> out(segmentStart+3*total);
    out[0]=0x43474147;
    out[1]=uint32_t(grids[0].size());
    out[2]=uint32_t(grids[1].size());
    out[3]=total;
    for (int c=0; c<2*H; ++c) out[4+c]=(offsets[c]<<8)|counts[c];
    eachCell(grids,[&](int c, const Packed& v) {
        if (written[c]>=counts[c]) return;
        const uint32_t q=segmentStart+3*(offsets[c]+written[c]++);
        out[q]=unorm16mm(v[0])|(unorm16mm(v[1])<<16);
        out[q+1]=unorm16mm(v[2])|(unorm16mm(v[3])<<16);
        out[q+2]=unorm8(v[4]/0.64)|(unorm8(v[5]/0.64)<<8)
              |(unorm8((v[6]-0.06)/0.9)<<16)|(unorm8(v[7])<<24);
    });
    coverage(grids,out);
    displacement(out);
    return out;
}

}

std::vector<uint32_t> grid() {
    auto data=agTampon();
    appendYuz(data);
    appendIz(data);
    return data;
}

}
