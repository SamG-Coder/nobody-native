#include "kivrim.hpp"
#include "head/head.hpp"

namespace nobody::tissue {
namespace {
// src/fizik/kivrim.ts. All curves are measured in mm. KAZ follows the
// underlying template. The other curves are in the reference head's space.
using Cizgi = std::span<const V3>;
constexpr V3 KAZ[3][3] = {
    {{50, 18, 75}, {57, 23, 71}, {65, 29, 64}},
    {{51, 14, 75}, {59, 15, 69}, {67, 16, 61}},
    {{50, 10, 77}, {57, 6, 73}, {65, 1, 66}}
};
constexpr V3 YOL[] = {
    {16.5, -5.5, 97}, {18.7, -9.8, 96.3}, {22, -17.2, 95.3}, {25.8, -23.3, 93.8}, {29.5, -31.7, 90.5},
    {32.6, -39.3, 87.8}, {34.8, -46.8, 85.2}, {35.9, -53, 84.1}, {35.8, -59, 83.8}, {34.8, -65, 83.6}
};
constexpr V3 GYOL[] = {
    {17.5, -5.5, 97}, {19.6, -9.2, 95.8}, {22.4, -13.6, 95}, {25.6, -19.2, 94.6}, {28.2, -25.8, 92.3}, {30.2, -31.7, 90.4},
    {31.9, -37.7, 88}, {34.1, -43.4, 86.2}, {35.9, -47.6, 84.8}, {36.9, -51.5, 84}, {37, -56.5, 83.6}, {36.2, -62, 83.4}
};
constexpr V3 GKAZ[2][3][5] = {
  {
    {{46.5, 16.6, 77.2}, {49.6, 17, 75.6}, {55.3, 15.8, 70.8}, {60, 15.4, 66.6}, {63.5, 15.6, 62.4}},
    {{49, 13.4, 75.5}, {52.3, 12.1, 71.4}, {58.4, 10, 69.5}, {61.9, 8.2, 66.7}, {64.4, 6.7, 62.9}},
    {{50.5, 10.8, 74.5}, {54.3, 9.3, 72.2}, {59.7, 6.3, 70.6}, {62.5, 4, 67.4}, {64.5, 1.6, 64.5}}
  },
  {
    {{43.3, 13, 81}, {45.6, 12.5, 78.5}, {51, 10.8, 74.8}, {58.2, 10.8, 69.6}, {63.4, 12.8, 64}},
    {{45.8, 9.8, 77.6}, {49.5, 8.5, 76.2}, {55.7, 6.4, 73.1}, {59.1, 4.8, 70}, {61.4, 3, 67.4}},
    {{47.3, 7.2, 77}, {51.2, 5.8, 76.1}, {56.4, 2.7, 74.2}, {59.5, 0.4, 70.9}, {61.2, -1.9, 69.6}}
  }
};
constexpr V3 OKAZ[2][3][4] = {
  {
    {{50.6, 8.8, 75.2}, {55.9, 8.2, 72.9}, {61.9, 7.4, 67}, {65.9, 6, 59.4}},
    {{54.6, 5.8, 73.9}, {58.2, 3.9, 73.1}, {61.8, 1.6, 69.5}, {64.2, -1.2, 66.1}},
    {{52, 2.6, 75.6}, {55.4, 0.2, 74.6}, {58.6, -2.8, 72.4}, {60.8, -6, 70}}
  },
  {
    {{47.1, 5.3, 78.2}, {52.3, 4.4, 76}, {59, 3.7, 70.6}, {62.7, 2.7, 65.3}},
    {{51, 2.3, 77.2}, {55.1, -0.1, 76.2}, {58, -2.4, 74.6}, {61.3, -4.4, 70.6}},
    {{48.6, -1, 78.2}, {52, -3.4, 77.4}, {55.2, -6.2, 75.6}, {57.6, -9.2, 73.4}}
  }
};

struct Yastik {
    double y[2], ic[2], dis[2], dip, yastik, alt;
};
constexpr Yastik YASTIK[] = {
    {{2.4, 0}, {4.6, 4}, {2.4, 2.6}, 1.15, 0.55, 0.5},
    {{3.4, -0.2}, {2.8, 2.3}, {0.2, 1.3}, 1.5, 1.15, 0.35}
};
struct Oluk {
    double kay[2], dip, ic, dis, orta[2], yig[3], dolgun[2], elma;
    double dolgu[2], dolguYer[2], dolguEn, bas, alt;
};
constexpr Oluk OLGUN = {
    {2, 2.9}, 0.5, 3.4, 3.6, {0, 0}, {2.2, 5.5, 8}, {2.4, 10}, 0.9,
    {1.8, 3.2}, {5.3, 4.8}, 3.2, 0.05, 4.5
};
constexpr struct {
    double kay[2], dip[2], ic[2], kalk[2][2], duz, dolgun[2], art[2], tepe[2];
    double ucgen[2], dolgu[2], elma;
} KAT = {
    {-1.6, -3.1}, {1.65, 1.6}, {7, 5.3}, {{2, 1.93}, {1.3, 2.05}}, 7.7,
    {0.4, 0.85}, {0.76, 0}, {0.5, 0.62}, {0.9, 0}, {0.9, 1}, 0.7
};
// BOLGELER numeric indices (src/sozlesme/kafa.ts).
constexpr int burunkanadi = 7, kapak = 18;
bool yer(uint8_t region) {
    switch (region) {
        case 10: case 9: case 8: case 11: case 13: // crease, cheek, cheekbone, upper lip, chin
        case 3: case 4: case 2: case 0: // below eye, crow's feet, temple, forehead
            return true;
        default: return false;
    }
}
double sq(double x) { return x*x; }
double gur(double x) { return std::exp(-x*x); }
double gozAlti(const Yastik& b, int k, double x, double y) {
    if (x<17 || x>53 || y< -16 || y>14) return 0;
    const double a=std::max(0.,34-x)/13, c=std::max(0.,x-34)/10;
    const double e=x<34? (-2*b.ic[k]*a)/13 : (2*b.dis[k]*c)/10;
    const double d=(y-b.y[k]-b.ic[k]*a*a-b.dis[k]*c*c)/head::hypot3(1,e,0);
    return yum(18,25,x)*(1-yum(43,51,x)) *
        (b.yastik*gur((d-4.2)/2.3)-b.dip*gur(d/(d>0?1.7:1.25))
         +b.alt*yum(0.2,4.5,-d)*gur(std::max(0.,-d-4.5)/7));
}

double yastikAl(const Kafa& kafa, const Yastik& b, size_t i) {
    const auto& P=kafa.konum;
    return P[3*i+2]>0.06 && (kafa.bolge[i]==kapak || yer(kafa.bolge[i]))
        ? gozAlti(b, P[3*i]>0 ? 0:1, 1000.*std::abs(P[3*i]), 1000.*P[3*i+1])/1000 : 0;
}

// Nearest segment, with signed distance and fractional path coordinate.
std::array<double,2> uzak(Cizgi c, double x, double y, double z) {
    double best=1e9, sign=1, t=0;
    for (size_t i=0; i+1<c.size(); ++i) {
        const auto [a,b,d]=c[i];
        const double u=c[i+1][0]-a, v=c[i+1][1]-b, w=c[i+1][2]-d;
        const double q=std::clamp(((x-a)*u+(y-b)*v+(z-d)*w)/(u*u+v*v+w*w),0.,1.);
        const double e=head::hypot3(x-a-q*u,y-b-q*v,z-d-q*w);
        if (e<best) {
            best=e;
            sign=-(x-a-q*u)*v+(y-b-q*v)*u < 0 ? -1:1;
            t=(i+q)/(c.size()-1);
        }
    }
    return {best*sign,t};
}

std::vector<V3> yumusakCizgi(Cizgi c) {
    std::vector<V3> out;
    out.reserve((c.size()-1)*6+1);
    for (size_t i=0; i+1<c.size(); ++i) {
        const auto& p=c[i==0?0:i-1];
        const auto& a=c[i];
        const auto& b=c[i+1];
        const auto& q=c[std::min(i+2,c.size()-1)];
        for (int k=0; k<6; ++k) {
            const double t=k/6.;
            V3 v;
            for (int e=0; e<3; ++e)
                v[e]=0.5*(2*a[e]+(b[e]-p[e])*t+(2*p[e]-5*a[e]+4*b[e]-q[e])*t*t
                        +(3*a[e]-p[e]-3*b[e]+q[e])*t*t*t);
            out.push_back(v);
        }
    }
    out.push_back(c.back());
    return out;
}

// Weight the signed side in the frontal plane to avoid a sign jump on bends.
double yanUzak(Cizgi c, double x, double y) {
    double t=0, u=0;
    for (size_t i=0; i+1<c.size(); ++i) {
        const double vx=c[i+1][0]-c[i][0], vy=c[i+1][1]-c[i][1], l=head::hypot3(vx,vy,0);
        const double ex=x-(c[i][0]+c[i+1][0])/2, ey=y-(c[i][1]+c[i+1][1])/2;
        const double w=1/sq(ex*ex+ey*ey+1);
        t+=w;
        u+=(w*(ey*vx-ex*vy))/l;
    }
    return u/t;
}

double gencKat(Cizgi yol, int k, double x, double y, double z, double opening) {
    const auto& b=KAT;
    const auto [q,t]=uzak(yol,x,y,z);
    const double s=std::abs(q);
    if (s>40) return 0;
    opening*=yum(20,25,x);
    const double v=yanUzak(yol,x,y)-b.kay[k]*yum(0,0.25,t)*(1-0.5*yum(0.6,0.9,t));
    const double p=std::max(0.,v), kn=1-(1-opening)*(1-yum(0,4,v));
    const double ram=1+b.art[k]*(2*std::min(1.,t/b.tepe[k])-1);
    const double w=b.kalk[0][k], yuk=b.kalk[1][k], ac=1-std::exp(-p/w);
    double h=0;
    if (s<34) h+=kn*ram*(yum(3,17,-y)*(1-yum(0.72,1,t))*yuk*ac*gur(std::max(0.,v-b.duz)/11)
                    -yum(0.02,0.3,t)*(1-yum(0.74,1,t))*b.dip[k]*(v<0 ? gur(v/b.ic[k])*yum(-9,-4,v):1-ac));
    h+=ram*yum(5,26,-y)*(1-yum(0.7,1,t))*b.dolgun[k]*(1-std::exp((-p*p)/(10*(p+2))))*gur(std::max(0.,v-16)/12);
    if (s<30) h+=b.dolgu[k]*gur((v-5.5)/3)*yum(0.3,0.5,t)*(1-yum(0.8,1,t));
    h+=b.elma*yum(8,20,-y)*std::exp(-(sq(x-42)+sq(y+22)+0.5*sq(z-85))/300)
       *(1-yum(0.04,0.3,t)*(1-yum(-1,8,v)));
    return h-b.ucgen[k]*std::exp(-sq((x-26)/5)-sq((y+31)/8))*(1-yum(-1,2,v))*opening;
}

template <size_t N>
double kazAl(const Kafa& kafa, const V3 (&curves)[2][3][N], double dip, double en, size_t i) {
    const double x=1000.*std::abs(kafa.konum[3*i]), y=1000.*kafa.konum[3*i+1], z=1000.*kafa.konum[3*i+2];
    if (!(x>36 && x<72 && y> -14 && y<26 && z>52 && yer(kafa.bolge[i]))) return 0;
    const int side=kafa.konum[3*i]>0?0:1;
    double d=0, t2=0;
    for (const auto& c:curves[side]) {
        const auto [q,t]=uzak(c,x,y,z);
        const double a=std::abs(q);
        if (a>6) continue;
        const double uc=yum(0,0.25,t)*(1-yum(0.65,1,t));
        d=std::max(d,uc*gur(a/en));
        t2=std::max(t2,uc*gur((a-2.3)/1.1));
    }
    return (0.3*t2*(1-d)-dip*d)/1000;
}
} // namespace

std::array<F32,2> olukKur(const Kafa& kafa) {
    const size_t n=kafa.konum.size()/3;
    std::array<F32,2> o{F32(n),F32(n)};
    const auto yol=yumusakCizgi(YOL), gyol=yumusakCizgi(GYOL);
    const auto& b=OLGUN;
    for (size_t i=0; i<n; ++i) {
        const double x=1000.*std::abs(kafa.konum[3*i]), y=1000.*kafa.konum[3*i+1], z=1000.*kafa.konum[3*i+2];
        const bool kanat=kafa.bolge[i]==burunkanadi;
        if (!(x>8 && x<80 && y> -85 && y<20 && z>45 && (yer(kafa.bolge[i]) || kanat))) continue;
        const auto [q,t]=uzak(yol,x,y,z);
        const double s=std::abs(q), v0=yanUzak(yol,x,y);
        const int k=kafa.konum[3*i]>0?0:1;
        const double opening=yum(20.3,23.3,x);
        const double elma=yum(8,20,-y)*std::exp(-(sq(x-42)+sq(y+22)+0.5*sq(z-85))/300);
        const double v=v0+b.kay[k]*yum(0,0.25,t)*(1-0.6*yum(0.6,0.9,t));
        const double p=std::max(0.,v), kn=1-(1-opening)*(1-yum(0,4,v));
        auto kalk=[p](double h,double w,double r){ return h*(1-std::exp((-p*p)/(w*(p+r)))); };
        double h=b.elma*elma*(1-yum(0.04,0.3,t)*(1-yum(-1,8,v)));
        if (s<34) h+=kn*(yum(b.alt,b.alt+14,-y)*(1-yum(0.62,0.98,t))
                     *kalk(b.yig[0],b.yig[1],0.8)*gur(std::max(0.,v-b.yig[2])/11)
                     -yum(b.bas,b.bas+0.3,t)*(1-yum(0.72,1,t))*b.dip*gur(v/(v>0?b.dis:b.ic)));
        if (s<40) h+=yum(b.alt+2,b.alt+23,-y)*(1-yum(0.68,1,t))*kalk(b.dolgun[0],b.dolgun[1],2)*gur(std::max(0.,v-16)/12);
        if (s<30) {
            h-=b.orta[k]*gur(v/(v>0?2:3))*yum(0.3,0.55,t)*(1-yum(0.72,0.97,t));
            h+=b.dolgu[k]*gur((v-b.dolguYer[k])/b.dolguEn)*yum(0.3,0.5,t)*(1-yum(0.8,1,t));
        }
        o[0][i]=float(((kanat?opening:1)*h)/1000);
        o[1][i]=float(((kanat?opening:1)*gencKat(gyol,k,x,y,z,opening))/1000);
    }
    return o;
}

F32 kivrimKur(const Kafa& kafa) {
    const size_t n=kafa.konum.size()/3;
    F32 o(2*n);
    U32 ids;
    F64 points;
    const F32 oluk=olukKur(kafa)[0];
    for (size_t i=0; i<n; ++i) {
        const auto& p=kafa.konum;
        const double x=std::abs(p[3*i]), y=p[3*i+1];
        if (x>0.008 && x<0.08 && y> -0.085 && y<0.045 && p[3*i+2]>0.045 && yer(kafa.bolge[i])) {
            ids.push_back(uint32_t(i));
            points.insert(points.end(),{p[3*i],y,p[3*i+2]});
        }
        o[2*i]=oluk[i];
    }
    const auto S=sablonda(kafa,points);
    for (size_t k=0; k<ids.size(); ++k) {
        double k2=0;
        for (const auto& c:KAZ) {
            const auto [q,r]=uzak(c,std::abs(S[3*k]),S[3*k+1],S[3*k+2]);
            if (std::abs(q)<6)
                k2+=yum(0,0.3,r)*(1-yum(0.55,1,r))*(0.45*gur((std::abs(q)-2.6)/1.3)-gur(q/1.1));
        }
        o[2*ids[k]+1]=float((0.8*k2)/1000);
    }
    // Match the two Float32Array writes in kivrimKur, including rounding
    // of the template term before applying the measured residual.
    for (size_t i=0; i<n; ++i)
        o[2*i+1]=float(o[2*i+1]+(yastikAl(kafa,YASTIK[0],i)+kazAl(kafa,OKAZ,0.95,0.95,i)));
    return o;
}

F32 gencKaz(const Kafa& kafa) {
    F32 o(kafa.konum.size()/3);
    for (size_t i=0; i<o.size(); ++i)
        o[i]=float(yastikAl(kafa,YASTIK[1],i)+kazAl(kafa,GKAZ,1.15,0.98,i));
    return o;
}
} // namespace nobody::tissue
