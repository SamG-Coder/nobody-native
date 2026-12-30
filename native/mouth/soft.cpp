// Procedural gum envelopes, palate, pharynx and mouth floor from src/agiz/et.ts.
// Positions are in millimetres in head space. Float grids match the original
// Float32Arrays; all interpolation and accumulation use double.
#include "oral.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <utility>
#include <vector>

namespace nobody::mouth {
namespace {
constexpr int SN = 400, HN = 46, SUT = 300;
constexpr double DS = 0.3, DH = 0.3, S0 = -(SN/2)*DS;
using Grid = std::vector<float>;

double sqr(double x) { return x*x; }

// Separable Gaussian with replicated boundary samples.
Grid blur(const Grid& x, bool horizontal, double sigma) {
    const int radius = static_cast<int>(std::ceil(2.5*sigma));
    std::vector<double> weights(2*radius+1);
    double sum = 0;
    for (int q = -radius; q <= radius; ++q) {
        weights[q+radius] = std::exp(-sqr(q)/2/sigma/sigma);
        sum += weights[q+radius];
    }
    Grid out(x.size());
    for (int j = 0; j < HN; ++j) {
        for (int i = 0; i < SN; ++i) {
            double value = 0;
            for (int q = -radius; q <= radius; ++q) {
                const int cell = horizontal ? j*SN+std::clamp(i+q,0,SN-1)
                                            : std::clamp(j+q,0,HN-1)*SN+i;
                value += weights[q+radius]*x[cell];
            }
            out[j*SN+i] = static_cast<float>(value/sum);
        }
    }
    return out;
}

std::array<Grid,3> giydir(Grid g) {
    int first = SN, last = 0;
    for (int k = 0; k < SN*HN; ++k) {
        if (g[k] > -50) {
            first = std::min(first, k%SN);
            last = std::max(last, k%SN);
        }
    }
    for (int j = 0; j < HN; ++j) {
        const int row = j*SN;
        if (j > 20) {
            for (int i = 0; i < SN; ++i) {
                if (g[row+i] < -50 && g[row-SN+i] > -50)
                    g[row+i] = static_cast<float>(g[row-SN+i]-0.02);
            }
        }
        int prev = -1;
        for (int i = 0; i < SN; ++i) {
            if (g[row+i] < -50) continue;
            if (prev >= 0 && i-prev > 1) {
                const double p = g[row+prev], q = g[row+i];
                const int n = i-prev;
                for (int m = 1; m < n; ++m) {
                    const double u = double(m)/n;
                    g[row+prev+m] = static_cast<float>(kar(p,q,u)-std::min(1.4,0.5*n*DS)*4*u*(1-u));
                }
            }
            prev = i;
        }
        for (int i = 0; i < SN; ++i) {
            if (g[row+i] >= -50) continue;
            const int c = i < first ? first : last;
            const double value = g[row+c];
            g[row+i] = static_cast<float>((value > -50 ? value : 2)-0.22*std::abs(i-c)*DS);
        }
    }
    Grid medium = blur(blur(g,true,0.8/DS),false,0.5/DH);
    Grid coarse = blur(blur(medium,true,2.6/DS),false,1.5/DH);
    return {std::move(g),std::move(medium),std::move(coarse)};
}

double oku(const Grid& x, double s, double h) {
    const double a = std::clamp((s-S0)/DS,0.0,SN-1.001), b = std::clamp(h/DH,0.0,HN-1.001);
    const int i = int(a), j = int(b), k = j*SN+i;
    return kar(kar(x[k],x[k+1],a-i),kar(x[k+SN],x[k+SN+1],a-i),b-j);
}

// Rasterize the actual tooth triangles in the arch coordinate chart (s,h).
// For each texel keep both the cheek and tongue facing envelopes.
std::array<Grid,2> zarf(const Yigin& Y, const std::vector<Dis>& teeth, const Yay& y) {
    Grid outer(SN*HN,-99), inner(SN*HN,-99);
    struct Projection { float s, h, o; bool valid; };
    std::vector<Projection> points(Y.n);
    std::array<const Dis*,28> byNumber{};
    for (const auto& tooth : teeth) {
        if (tooth.ust == y.ust) byNumber[tooth.no] = &tooth;
    }
    for (int i = 0; i < Y.n; ++i) {
        const float* v = &Y.v[16*i];
        if (v[7] != static_cast<float>(Type::dis) || v[9] < 1.5) continue;
        const Dis* d = byNumber[int(v[10])];
        if (!d) continue;
        const auto [s, o] = y.iz(v[0],v[2],d->yan*d->s);
        const double h = (v[1]-y.occ(v[2]))*(y.ust ? 1 : -1);
        points[i] = {float(s),float(h),float(o),true};
    }
    for (size_t t = 0; t < Y.u.size(); t += 3) {
        const auto& a = points[Y.u[t]];
        const auto& b = points[Y.u[t+1]];
        const auto& c = points[Y.u[t+2]];
        if (!a.valid || !b.valid || !c.valid) continue;
        const V3 x{(a.s-S0)/DS,(b.s-S0)/DS,(c.s-S0)/DS}, h{a.h/DH,b.h/DH,c.h/DH};
        const double area = (x[1]-x[0])*(h[2]-h[0])-(x[2]-x[0])*(h[1]-h[0]);
        if (std::abs(area) < 1e-6) continue;
        const auto [left,right] = std::minmax_element(x.begin(),x.end());
        const auto [bottom,top] = std::minmax_element(h.begin(),h.end());
        for (int i = std::max(0,int(std::ceil(*left))); i < SN && i <= *right; ++i) {
            for (int j = std::max(0,int(std::ceil(*bottom))); j < HN && j <= *top; ++j) {
                const double u = ((x[1]-i)*(h[2]-j)-(x[2]-i)*(h[1]-j))/area;
                const double v = ((x[2]-i)*(h[0]-j)-(x[0]-i)*(h[2]-j))/area;
                const double w = 1-u-v;
                if (u < -1e-4 || v < -1e-4 || w < -1e-4) continue;
                const double q = u*a.o+v*b.o+w*c.o;
                const int index = j*SN+i;
                if (q > 0.3) outer[index] = std::max(outer[index],float(q));
                if (q < -0.3) inner[index] = std::max(inner[index],float(-q));
            }
        }
    }
    return {std::move(outer),std::move(inner)};
}

using Ridge = std::array<V3,SUT+1>;

// Two gum strips per arch. Their innermost edge forms the palate / floor seam.
Ridge disEti(Yigin& Y, const std::vector<Dis>& teeth, const Yay& y, const AgizKisi& k) {
    auto envelope = zarf(Y,teeth,y);
    auto r = zar(k.tohum+(y.ust ? 41 : 43));
    std::vector<const Dis*> ordered;
    for (const auto& tooth : teeth) {
        if (tooth.ust == y.ust) ordered.push_back(&tooth);
    }
    std::sort(ordered.begin(),ordered.end(),[](const Dis* a, const Dis* b) {
        return a->yan*a->s < b->yan*b->s;
    });
    std::vector<double> S;
    for (const Dis* d : ordered) S.push_back(d->yan*d->s);
    const double limit = S.back()+5.2;
    const double up = y.ust ? 1.0 : -1.0;
    const auto contact = [](const Dis& q) {
        return ((q.tur.hc[0]+q.tur.hc[1])/2+degme(q))*q.tur.L*q.olc-q.asin;
    };
    struct Papilla { double s,h; };
    std::vector<Papilla> peaks;
    for (size_t i = 0; i+1 < ordered.size(); ++i) {
        const Dis& c = *ordered[i];
        const Dis& d = *ordered[i+1];
        const double s = (S[i]*d.tur.W+S[i+1]*c.tur.W)/(c.tur.W+d.tur.W);
        const double g = (c.gorunen+d.gorunen)/2, deg = std::min(contact(c),contact(d));
        const bool front = std::max(c.sira,d.sira) < 3;
        peaks.push_back({s,std::min(g-0.9,deg+0.1+k.ucgen*(0.15+0.5*r())*(front ? 0.62 : 0.8))});
    }
    auto margin = [&](double s, bool inner) {
        size_t i = 0;
        while (i < peaks.size() && s > peaks[i].s) ++i;
        const Dis& d = *ordered[i];
        const double z = d.gorunen+(inner ? 0.2 : 0);
        const bool right = s > S[i];
        if ((right && i == peaks.size()) || (!right && i == 0)) {
            const double u = std::min(1.0,std::abs(s-S[i])/(d.tur.W*0.55));
            return kar(z,z-3.4,yum(0.5,1.15,u));
        }
        const Papilla& a = peaks[right ? i : i-1];
        const double u = std::min(1.0,std::abs(s-S[i])/std::abs(a.s-S[i]));
        return kar(z,inner ? kar(a.h,z,0.25) : a.h,std::pow(u,2.6)-0.09*std::exp(-sqr((1-u)/0.12)));
    };

    constexpr std::array<double,15> rows{-9,-0.25,0,0.1,0.24,0.45,0.8,1.3,2,2.9,4,5.4,7,9,11.5};
    Ridge edge;
    for (bool inner : {false,true}) {
        const auto [G,M,C] = giydir(std::move(envelope[inner]));
        const int count = inner ? (y.ust ? 11 : 13) : int(rows.size());
        const double sign = inner ? -1.0 : 1.0;
        auto dal = zar(k.tohum+77+(inner ? 1 : 0));
        const V4 f0{6.28*dal(),6.28*dal(),6.28*dal(),6.28*dal()};
        Y.izgara(count,SUT+1,false,[&](int i, int j) -> Sample {
            const double s = -limit+2*limit*j/SUT, m = margin(s,inner);
            const double d0 = rows[i], end = yum(limit,limit-4,std::abs(s)), d = std::max(d0,0.0);
            double gap = std::abs(peaks.front().s-s);
            for (const auto& a : peaks) gap = std::min(gap,std::abs(a.s-s));
            const double h = d0 < -5 ? m+0.35 : m+d0;
            const double raw = std::max(oku(G,s,h),0.25);
            const double soft = std::max(kar(oku(M,s,h),oku(C,s,h),0.75*yum(1.5,5.5,d)),0.25);
            const double thickness = 0.07+0.5*(1-std::exp(-d/0.32))+0.45*(1-std::exp(-d/2.4));
            double o = d0 < -5 ? 0 : d0 < 0 ? raw-0.45 :
                std::max(kar(raw,soft,yum(0.25,1.8,d)),raw-1.8*yum(1.5,5,d))+thickness;
            if (d0 >= 0) {
                o += 0.12*std::sin(0.9*s+f0[0])*yum(1,4,d)+0.05*std::sin(2.3*s+f0[1]+d)
                   +(inner ? -0.22 : 0.16)*std::exp(-sqr(gap/0.75))*yum(0.25,0.9,d)*(1-yum(1.8,3.4,d));
                if (!inner) {
                    // Rolled free edge, raised roots and the groove between them.
                    double nearest = std::abs(s-S.front())/ordered.front()->tur.W;
                    for (size_t q = 1; q < S.size(); ++q)
                        nearest = std::min(nearest,std::abs(s-S[q])/ordered[q]->tur.W);
                    const double root = std::exp(-sqr(nearest/0.30)), groove = std::exp(-sqr(gap/0.9));
                    o += 0.24*std::exp(-sqr((d-0.95)/0.55))*(1-groove)
                       +(0.55*root-0.30*groove)*yum(1.6,3.6,d)*(1-yum(8,11,d));
                }
            }
            if (inner && d0 > 0) o += y.ust ? 0.10*d+0.075*d*d : -0.02*d;
            if (!inner && d0 > 0) o += 2.6*yum(6.5,12,d)-0.3*yum(2,5,d);
            o *= d0 < 0 ? 1 : kar(0.35,1,end);
            const auto [x,z,tx,tz,nx,nz] = y.yer(s);
            const double hy = d0 >= 0 && inner && y.ust ? m+d*(1-0.35*yum(1,6,d)) : h;
            const V3 p{x+sign*o*nx,y.occ(z)+up*hy,z+sign*o*nz};
            if (i == count-1 && inner) edge[j] = p;
            const double occlusion = d0 < 0 ? 0.25 : kar(0.8,1,yum(0,0.9,d))
                *kar(1,kar(0.75,1,yum(0,1.6,gap)),1-yum(1,3,d));
            return {p,y.ust ? 0.0 : 1.0,{s,d0 < 0 ? 0 : d,inner ? 1.0 : 0.0,occlusion},{gap,m,0,0}};
        },Type::et,inner != y.ust);
    }
    return edge;
}

double roof(double z) {
    constexpr V2 knots[]{{30,-45},{40,-39.5},{50,-37.2},{60,-36.6},{70,-38},{78,-41.2},{84,-44.2},{90,-45}};
    int i = 0;
    while (i < 6 && z > knots[i+1][0]) ++i;
    const double a = knots[i][0], b = knots[i+1][0];
    return kar(knots[i][1],knots[i+1][1],kar(yum(a,b,z),(z-a)/(b-a),0.6));
}

void addPalate(Yigin& Y, const Ridge& edge, const AgizKisi& k) {
    constexpr int N = 57, mid = SUT/2;
    auto r = zar(k.tohum+91);
    const double offset = 0.5*r.n();
    const double phase = 6*r();
    struct Node { V3 p; double w; };
    using Row = std::array<Node,N>;
    std::vector<Row> rows;
    const auto cross = [](int j) { return 2.0*j/(N-1)-1; };

    // Hard palate grows between matching points on the gum's inner rim.
    for (int c = mid+2; c <= SUT-9; c += c < mid+40 ? 2 : 3) {
        const V3& R = edge[c];
        const V3& L = edge[SUT-c];
        const double z0 = (R[2]+L[2])/2, y0 = (R[1]+L[1])/2, top = std::max(y0+0.6,roof(z0));
        Row& row = rows.emplace_back();
        for (int j = 0; j < N; ++j) {
            const double q = cross(j), t = (q+1)/2, arch = 1-std::pow(std::abs(q),2.7);
            const double z = kar(L[2],R[2],t)-1.2*arch*yum(70,84,z0);
            const double x = kar(L[0],R[0],t);
            double y = kar(L[1],R[1],t)+(top-y0)*arch;
            // Rugae, median seam and incisive papilla.
            const double ax = std::abs(x-offset);
            const double wave = std::sin((z+0.22*ax+1.1*std::sin(0.45*x+phase))*1.45);
            const double mask = yum(66,70,z)*yum(85,82,z)*yum(1.2,3,ax)*yum(15,10,ax);
            y -= 0.8*mask*std::pow(std::max(0.0,wave),1.5)*arch;
            y -= 0.35*std::exp(-sqr(x-offset)/1.2)*yum(82,78,z)*arch;
            y -= 1.1*std::exp(-sqr(x-offset)/3-sqr(z-82.3)/7);
            row[j] = {{x,y,z},0};
        }
    }

    // Soft palate and its two arches. The ends follow the jaw.
    const int hardRows = int(rows.size());
    const Row last = rows.back();
    constexpr int M = 20;
    for (int i = 1; i <= M; ++i) {
        const double u = double(i)/M, z = kar(last.front().p[2],30.5,u);
        const double width = kar(25.5,13.6,yum(0,1,u)), top = kar(-37.6,-44.8,std::pow(u,1.7));
        const double blend = yum(0,0.42,u);
        Row& row = rows.emplace_back();
        for (int j = 0; j < N; ++j) {
            const double q = cross(j), a = std::abs(q);
            const double f = std::min(1.0,a/0.6)*pi/2, t = std::max(0.0,(a-0.6)/0.4);
            const double x = width*(std::sin(f)+0.30*t*t);
            const double y = a < 0.6 ? top-(top+55)*std::pow(1-std::cos(f),1.05) : -55-15*t;
            const V3& A = last[j].p;
            const V3 B{((q > 0)-(q < 0))*x+0.4*offset,y,z+9*t*t-1.2*std::sin(f)};
            V3 p{kar(A[0],B[0],blend),kar(A[1]-1.5*u,B[1],blend),kar(z,B[2],blend)};
            const double uvula = std::exp(-sqr(p[0]-0.6)/9)*yum(0.75,1,u);
            p[1] -= 2.6*uvula;
            row[j] = {p,yum(-50,-64,p[1])*blend};
        }
    }
    const Row base = rows.back();
    constexpr V2 offsets[]{{-0.5,0.1},{-1.6,0.45},{-3.4,1.5},{-5.5,4},{-9,8}};
    for (const auto& [dz,rise] : offsets) {
        Row& row = rows.emplace_back();
        for (int j = 0; j < N; ++j) {
            const auto& [p,w] = base[j];
            row[j] = {{p[0]*(1+0.035*rise),p[1]+rise*(1-std::abs(cross(j))),p[2]+dz},w};
        }
    }
    Y.izgara(int(rows.size()),N,false,[&](int i, int j) -> Sample {
        const auto& [p,w] = rows[i][j];
        return {p,w,{p[0],p[2],yum(hardRows-3,hardRows+7,i),1},{}};
    },Type::damak);

    // Uvula, then the back wall of the throat.
    Y.izgara(17,20,true,[](int i, int j) -> Sample {
        const double t = std::pow(std::sin(i/16.0*pi/2),0.9), f = 2*pi*j/20;
        const double R = kar(3.4,2.7,yum(0,0.5,t))
            *std::sqrt(std::max(0.0004,1-sqr(std::max(0.0,(t-0.55)/0.45))));
        const V3 p{0.6+0.9*t*t+R*std::cos(f),-46-11.4*t,29.6+1.6*t*t+0.85*R*std::sin(f)};
        return {p,0,{p[0],p[2],1,1},{}};
    },Type::damak,true);

    Y.izgara(16,25,false,[](int i, int j) -> Sample {
        const double q = 2.0*j/24-1, y = kar(-34,-80,i/15.0);
        const V3 p{23*(1-0.3*yum(-52,-80,y))*std::sin(q*1.35),y,
                   12.5+15*(1-std::cos(q*1.35))+0.4*std::sin(y*0.6+5*q)};
        return {p,0.55*yum(-50,-75,y),{p[0],y,0,1},{}};
    },Type::bogaz);
}

void addFloor(Yigin& Y, const Ridge& edge) {
    constexpr int N = 33, first = SUT/2+2;
    constexpr int count = (SUT-6-first)/4+1;
    Y.izgara(count+6,N,false,[&](int i, int j) -> Sample {
        const int c = first+4*std::min(i,count-1);
        const V3& R = edge[c];
        const V3& L = edge[SUT-c];
        const double q = 2.0*j/(N-1)-1, t = (q+1)/2, extra = std::max(0,i-count+1);
        const double arch = 1-std::pow(std::abs(q),2.2);
        const double x = kar(L[0],R[0],t), z = kar(L[2],R[2],t)-4.5*extra;
        const double y = kar(L[1],R[1],t)-arch*3*yum(0,5,i)-1.2*extra
            +1.6*std::exp(-(x*x)/1.6)*yum(62,76,z)
            +0.9*std::exp(-sqr(std::abs(x)-4)/4)*yum(68,76,z)*yum(84,80,z);
        return {{x,y,z},1,{x,z,0,1},{}};
    },Type::taban);
}

// Retromolar folds join the cheeks to the palatal arches behind the last molars.
void addFolds(Yigin& Y) {
    constexpr V2 path[]{{32.6,60},{32.2,53},{31.6,46},{29.4,41},{25.2,37.6},{20.6,35},{16.5,31},{13.5,27}};
    constexpr int N = 22, M = 18;
    for (int side : {1,-1}) {
        Y.izgara(M,N,false,[&](int i, int j) -> Sample {
            const double t = double(j)/(N-1)*7;
            const int a = std::min(6,int(t));
            const double u = t-a, y = kar(-37,-71,double(i)/(M-1)), c = (y+54)/17;
            const double ridge = 1.5*std::exp(-sqr(t-3.7)/0.35)*(1-0.4*c*c);
            double x = kar(path[a][0],path[a+1][0],u);
            double z = kar(path[a][1],path[a+1][1],u);
            z += ridge+0.25*std::sin(0.9*y+2*t);
            x -= 0.5*ridge+1.6*c*c*yum(4,1,t);
            return {{side*x,y,z},yum(-47,-60,y),{x,z,1,kar(1,0.6,yum(2.4,4,t)*yum(6.5,4.5,t))},{}};
        },Type::damak,side > 0);
    }
}
} // namespace

void addSoft(Yigin& Y, const std::vector<Dis>& teeth, const Yay& upper, const Yay& lower, const AgizKisi& k) {
    const Ridge top = disEti(Y,teeth,upper,k);
    const Ridge bottom = disEti(Y,teeth,lower,k);
    addPalate(Y,top,k);
    addFloor(Y,bottom);
    addFolds(Y);
}
} // namespace nobody::mouth
