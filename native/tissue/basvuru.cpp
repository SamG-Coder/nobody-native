#include "basvuru.hpp"

namespace nobody::tissue {
namespace {
constexpr double EZIK = 12, SIKISIK = 0.15, GECIS = 0.03;
constexpr double J_TABAN = 0.1, J_ILK = 0, DUR_ADIM = 0.0004;
constexpr struct { double bas, b, cok; } ZAR{1.15,14,4};

// Incident elements in original corner order, preserving the accumulation order.
void liste(int n, const U32& indices, uint32_t width, U32& offsets, U32& entries) {
    offsets.resize(n+1);
    entries.resize(indices.size());
    for (auto i:indices) ++offsets[i+1];
    for (int i=0;i<n;++i) offsets[i+1]+=offsets[i];
    auto cursor=offsets;
    for (uint32_t i=0;i<indices.size();++i)
        entries[cursor[indices[i]]++]=((i/width)<<2)|(i%width);
}

double determinant(const double* f) {
    return f[0]*(f[4]*f[8]-f[5]*f[7])
         + f[1]*(f[5]*f[6]-f[3]*f[8])
         + f[2]*(f[3]*f[7]-f[4]*f[6]);
}

// The first of the four linear basis gradients is implicit.
V3 gradient(const double* g, uint32_t k) {
    if (k) {
        const double* p=g+3*(k-1);
        return {p[0],p[1],p[2]};
    }
    return {-g[0]-g[3]-g[6],-g[1]-g[4]-g[7],-g[2]-g[5]-g[8]};
}

// Math.hypot with scaled, compensated accumulation for finite inputs.
double norm(double x,double y,double z) {
    const double m=std::max({std::abs(x),std::abs(y),std::abs(z)});
    if (!m) return 0;
    x/=m; y/=m; z/=m;
    const double s=x*x+y*y;
    return std::sqrt(s+(z*z-(s-x*x-y*y)))*m;
}
} // namespace

Basvuru::Basvuru(const YuzAg& mesh, CozAyar settings)
    : ag(mesh), a(settings),
      u(3*ag.n), v(3*ag.n), ut(3*ag.n), y(3*ag.n), F(9*ag.m), Ft(9*ag.m),
      e(96), c(96,0.25), bagU(3*ag.n), bagN(ag.yon), hedef(4*ag.n), tutH(4*ag.n),
      duzlem(6*YER*ag.n), kuvvet(3*ag.n), kay(3*ag.n) {
    liste(ag.n,ag.tet,4,kb,kl);
    liste(ag.n,ag.kenar,2,eb,el);
    liste(ag.n,ag.es,4,sb,sl);
    uint32_t maxDegree=0;
    for (int i=0;i<ag.n;++i) maxDegree=std::max(maxDegree,kb[i+1]-kb[i]);
    cs.resize(maxDegree);
    etkin({});
    FKur();
}

void Basvuru::etkin(U8 mask) {
    if (!mask.empty() && mask.size()!=size_t(ag.n)) throw std::invalid_argument("Wrong tissue mask size");
    etk=std::move(mask);
    kn.clear();
    ta.clear();
    for (int i=0;i<ag.n;++i) if (etk.empty() || etk[i]) kn.push_back(i);
    for (int t=0;t<ag.m;++t) {
        const auto* p=ag.tet.data()+4*t;
        if (etk.empty() || etk[p[0]] || etk[p[1]] || etk[p[2]] || etk[p[3]]) ta.push_back(t);
    }
}

void Basvuru::FKur() {
    for (auto t:ta) {
        const auto* ids=ag.tet.data()+4*t;
        const auto* g=ag.G.data()+9*t;
        for (int i=0;i<3;++i) for (int j=0;j<3;++j) {
            double s=i==j ? 1 : 0;
            for (int k=1;k<4;++k)
                s+=(u[3*ids[k]+i]-u[3*ids[0]+i])*g[3*(k-1)+j];
            F[9*t+3*i+j]=s;
        }
    }
}

void Basvuru::adim(const Prepare& hazirla) {
    const double h=a.h, s=h/(1+h*a.sonum);
    if (hazirla) hazirla(h);
    for (auto i:kn) for (auto p=3*i;p<3*i+3;++p) {
        // Inertia and damping refer to the moving expression frame.
        u[p]=ut[p]=u[p]+kay[p];
        y[p]=ut[p]+s*v[p];
    }
    FKur();
    Ft=F;
    for (auto i:kn) for (auto p=3*i;p<3*i+3;++p) u[p]=y[p];
    FKur();
    guvenli();
    for (int k=0;k<a.tur;++k) tara(1/h/h,1/h);
    for (auto i:kn) {
        const auto o=3*i;
        const double dx=(u[o]-ut[o])/h, dy=(u[o+1]-ut[o+1])/h, dz=(u[o+2]-ut[o+2])/h;
        const double l=std::sqrt(dx*dx+dy*dy+dz*dz);
        const double q=l>a.hizSinir ? a.hizSinir/l : 1;
        v[o]=dx*q; v[o+1]=dy*q; v[o+2]=dz*q;
    }
}

// Roll fast vertices back when the inertial prediction inverted a tetrahedron.
void Basvuru::guvenli() {
    bool reset=false;
    for (auto t:ta) {
        if (!(determinant(&F[9*t])<J_ILK)) continue;
        for (uint32_t k=4*t;k<4*t+4;++k) {
            const auto i=ag.tet[k], o=3*i;
            if (!etk.empty() && !etk[i]) continue;
            if (norm(y[o]-ut[o],y[o+1]-ut[o+1],y[o+2]-ut[o+2])>0.3*ag.adim[i]) {
                std::copy_n(ut.begin()+o,3,u.begin()+o);
                reset=true;
            }
        }
    }
    if (reset) FKur();
}

// Static equilibrium via Chebyshev-accelerated sweeps.
void Basvuru::dur(int tur, const Prepare& hazirla, int ara, double ro, int isin) {
    if (ara<=0) throw std::invalid_argument("Nonpositive pose refresh interval");
    auto o1=u, o2=u;
    double w=1;
    for (int k=0;k<tur;++k) {
        FKur();
        if (k%ara==0) {
            if (hazirla) hazirla(1.0/480);
            ut=u;
            Ft=F;
            std::fill(kay.begin(),kay.end(),0.0);
        }
        tara(0,0);
        const int j=k-isin;
        w=(j<8 || ro==0) ? 1 : j==8 ? 2/(2-ro*ro) : 4/(4-ro*ro*w);
        if (w>1) for (size_t i=0;i<u.size();i+=3) {
            const double dx=(w-1)*(u[i]-o2[i]), dy=(w-1)*(u[i+1]-o2[i+1]), dz=(w-1)*(u[i+2]-o2[i+2]);
            const double l=std::sqrt(dx*dx+dy*dy+dz*dz);
            const double s=l>DUR_ADIM ? DUR_ADIM/l : 1;
            u[i]+=s*dx; u[i+1]+=s*dy; u[i+2]+=s*dz;
        }
        o1.swap(o2);
        o1=u;
    }
    FKur();
    std::fill(v.begin(),v.end(),0.0);
}

void Basvuru::tara(double ih2, double ih) {
    const auto& X=ag.X;
    for (auto i:kn) {
        const auto o=3*i;
        const double ux=u[o], uy=u[o+1], uz=u[o+2], mh=ag.kutle[i]*ih2;
        double fx=kuvvet[o]-mh*(ux-y[o]), fy=kuvvet[o+1]-mh*(uy-y[o+1]), fz=kuvvet[o+2]-mh*(uz-y[o+2]);
        double xx=mh, yy=mh, zz=mh, xy=0, xz=0, yz=0, jm=9;

        // Volumetric elasticity, viscosity and up to three muscle fibres per tet.
        for (auto q=kb[i];q<kb[i+1];++q) {
            const auto t=kl[q]>>2, p=9*t;
            const auto [gx,gy,gz]=gradient(&ag.G[p],kl[q]&3);
            const double a0=F[p], b=F[p+1], d=F[p+2], f=F[p+3], g=F[p+4], hh=F[p+5],
                         l=F[p+6], r=F[p+7], s=F[p+8];
            const double c0=g*s-hh*r, c1=hh*l-f*s, c2=f*r-g*l, J=a0*c0+b*c1+d*c2;
            const double cx=c0*gx+c1*gy+c2*gz;
            const double cy=(d*r-b*s)*gx+(a0*s-d*l)*gy+(b*l-a0*r)*gz;
            const double cz=(b*hh-d*g)*gx+(d*f-a0*hh)*gy+(a0*g-b*f)*gz;
            cs[q-kb[i]]={cx,cy,cz,J};
            jm=std::min(jm,J);
            const double W=ag.V[t], mu=ag.mal[3*t]*(J<0.4 ? 1+9*std::min(1.,(0.4-J)/0.4) : 1);
            const double sq=std::clamp((0.3-J)/0.3,0.,1.5);
            const double la=ag.mal[3*t+1]*(1+EZIK*sq*sq);
            const double eta=ag.mal[3*t+2], et=eta*ih*(sonum!=0 && gevsekPay(eta) ? 1+sonum : 1);
            const double P=la*(J-1)-mu, me=mu+et;
            const double Fx=a0*gx+b*gy+d*gz, Fy=f*gx+g*gy+hh*gz, Fz=l*gx+r*gy+s*gz;
            fx-=W*(me*Fx+P*cx-et*(Ft[p]*gx+Ft[p+1]*gy+Ft[p+2]*gz));
            fy-=W*(me*Fy+P*cy-et*(Ft[p+3]*gx+Ft[p+4]*gy+Ft[p+5]*gz));
            fz-=W*(me*Fz+P*cz-et*(Ft[p+6]*gx+Ft[p+7]*gy+Ft[p+8]*gz));
            const double D=W*me*(gx*gx+gy*gy+gz*gz), Q=W*la;
            xx+=D+Q*cx*cx; yy+=D+Q*cy*cy; zz+=D+Q*cz*cz;
            xy+=Q*cx*cy; xz+=Q*cx*cz; yz+=Q*cy*cz;
            for (auto j=3*t;j<3*t+3;++j) {
                const auto no=ag.kasNo[j];
                if (no<0) break;
                const double E=e[no], kk=W*ag.kasK[j]*kasSertlik(E)*std::clamp(4*J,0.05,1.);
                const double ax=ag.kasA[3*j], ay=ag.kasA[3*j+1], az=ag.kasA[3*j+2];
                const double da=ax*gx+ay*gy+az*gz;
                const double mx=a0*ax+b*ay+d*az, my=f*ax+g*ay+hh*az, mz=l*ax+r*ay+s*az;
                const double L=std::sqrt(mx*mx+my*my+mz*mz)+1e-12, Ls=1-c[no]*E;
                const double nx=mx/L, ny=my/L, nz=mz/L, z=kk*(L-Ls)*da;
                const double T=kk*da*da, R=std::max(0.,1-Ls/L), Tn=T*(1-R);
                fx-=z*nx; fy-=z*ny; fz-=z*nz;
                xx+=T*R+Tn*nx*nx; yy+=T*R+Tn*ny*ny; zz+=T*R+Tn*nz*nz;
                xy+=Tn*nx*ny; xz+=Tn*nx*nz; yz+=Tn*ny*nz;
            }
        }

        // Surface membrane. Smooth the compressed branch near rest, then use
        // the source's bounded fifth-order Fung expansion in extension.
        for (auto q=eb[i];q<eb[i+1];++q) {
            const auto j=el[q]>>2, z=ag.kenar[2*j+(1-(el[q]&3))]*3;
            const double dx=X[o]+ux-X[z]-u[z], dy=X[o+1]+uy-X[z+1]-u[z+1], dz=X[o+2]+uz-X[z+2]-u[z+2];
            const double L=std::sqrt(dx*dx+dy*dy+dz*dz)+1e-12, l0=ag.L0[j], la=L/l0;
            double k=ag.K[j], tg=0;
            if (la<1) {
                k*=la>1-GECIS ? 1-(1-SIKISIK)/2*(1-la)/GECIS : SIKISIK+(1-SIKISIK)/2*GECIS/(1-la);
            } else if (la>ZAR.bas) {
                const double g=ZAR.b*(la-ZAR.bas), p=std::min(g,ZAR.cok);
                k*=1+p+p*p*(0.5+p*(1./6+p*(1./24+p/120)));
                if (g<ZAR.cok) tg=k*ZAR.b*(la-1);
            }
            const double s=k*(1-l0/L), kt=std::max(0.,s), b=(k-kt+tg)/L/L;
            fx-=s*dx; fy-=s*dy; fz-=s*dz;
            xx+=kt+b*dx*dx; yy+=kt+b*dy*dy; zz+=kt+b*dz*dz;
            xy+=b*dx*dy; xz+=b*dx*dz; yz+=b*dy*dz;
        }

        // Mid-surface stitches, bone attachments and kinematic targets.
        for (auto q=sb[i];q<sb[i+1];++q) {
            const auto j=sl[q]>>2, w=sl[q]&3, s=4*j;
            const auto a0=3*ag.es[s], b=3*ag.es[s+1], d=3*ag.es[s+2], g=3*ag.es[s+3];
            const double B1=ag.esB[3*j], B2=ag.esB[3*j+1], B3=ag.esB[3*j+2];
            const double ci=w==0 ? 1 : -ag.esB[3*j+w-1], k=ag.esK[j]*ci;
            fx-=k*(u[a0]-B1*u[b]-B2*u[d]-B3*u[g]);
            fy-=k*(u[a0+1]-B1*u[b+1]-B2*u[d+1]-B3*u[g+1]);
            fz-=k*(u[a0+2]-B1*u[b+2]-B2*u[d+2]-B3*u[g+2]);
            xx+=k*ci; yy+=k*ci; zz+=k*ci;
        }
        const double contactWeight=std::clamp(jm/0.2,0.1,1.);
        if (ag.kn[i]>0) {
            const double bw=ag.kn[i]<150 ? contactWeight : 1, T=bw*ag.kt[i], M=bw*ag.kn[i]-T;
            const double nx=bagN[o], ny=bagN[o+1], nz=bagN[o+2];
            const double dx=ux-bagU[o], dy=uy-bagU[o+1], dz=uz-bagU[o+2], s=M*(dx*nx+dy*ny+dz*nz);
            fx-=T*dx+s*nx; fy-=T*dy+s*ny; fz-=T*dz+s*nz;
            xx+=T+M*nx*nx; yy+=T+M*ny*ny; zz+=T+M*nz*nz;
            xy+=M*nx*ny; xz+=M*nx*nz; yz+=M*ny*nz;
        }
        for (const auto* target:{&hedef,&tutH}) {
            const auto* h=target->data()+4*i;
            const double H=h[3]*(target==&hedef ? std::clamp((jm-0.1)/0.3,0.,1.) : 1);
            if (H>0) {
                fx+=H*(h[0]-ux); fy+=H*(h[1]-uy); fz+=H*(h[2]-uz);
                xx+=H; yy+=H; zz+=H;
            }
        }

        // A negative stiffness selects bilateral contact. Friction acts in
        // the plane, with the coefficient fading for small penetrations.
        for (auto q=6*YER*i;q<6*YER*(i+1);q+=6) {
            const double k=std::abs(duzlem[q+4])*contactWeight;
            if (k==0) continue;
            const double nx=duzlem[q], ny=duzlem[q+1], nz=duzlem[q+2];
            const double s=duzlem[q+3]-(nx*(X[o]+ux)+ny*(X[o+1]+uy)+nz*(X[o+2]+uz));
            if (s<=0 && duzlem[q+4]>0) continue;
            const double T=k*duzlem[q+5]*std::min(1.,std::abs(s)/2e-4);
            const double dx=ux-ut[o], dy=uy-ut[o+1], dz=uz-ut[o+2], w=dx*nx+dy*ny+dz*nz;
            fx+=k*s*nx-T*(dx-w*nx); fy+=k*s*ny-T*(dy-w*ny); fz+=k*s*nz-T*(dz-w*nz);
            const double M=k-T;
            xx+=T+M*nx*nx; yy+=T+M*ny*ny; zz+=T+M*nz*nz;
            xy+=M*nx*ny; xz+=M*nx*nz; yz+=M*ny*nz;
        }

        // Solve the symmetric local block and limit the step against every
        // adjacent determinant in the same reverse order as the reference.
        const double A=yy*zz-yz*yz, B=xz*yz-xy*zz, C=xy*yz-xz*yy, det=xx*A+xy*B+xz*C;
        if (!(det>1e-20)) continue;
        double dx=(A*fx+B*fy+C*fz)/det;
        double dy=(B*fx+(xx*zz-xz*xz)*fy+(xy*xz-xx*yz)*fz)/det;
        double dz=(C*fx+(xy*xz-xx*yz)*fy+(xx*yy-xy*xy)*fz)/det;
        const double L=std::sqrt(dx*dx+dy*dy+dz*dz), en=ag.adim[i], w=mh!=0 ? ag.asiri[i] : 1;
        double scale=L*w>en ? en/L : w;
        for (auto q=kb[i+1]-kb[i];q>0;--q) {
            const auto& t=cs[q-1];
            const double s=t[0]*dx+t[1]*dy+t[2]*dz;
            if (s<0 && t[3]>J_TABAN && t[3]+scale*s<J_TABAN) scale=(J_TABAN-t[3])/s;
        }
        dx*=scale; dy*=scale; dz*=scale;
        u[o]=ux+dx; u[o+1]=uy+dy; u[o+2]=uz+dz;
        for (auto q=kb[i];q<kb[i+1];++q) {
            const auto p=9*(kl[q]>>2);
            const auto [gx,gy,gz]=gradient(&ag.G[p],kl[q]&3);
            F[p]+=dx*gx;   F[p+1]+=dx*gy; F[p+2]+=dx*gz;
            F[p+3]+=dy*gx; F[p+4]+=dy*gy; F[p+5]+=dy*gz;
            F[p+6]+=dz*gx; F[p+7]+=dz*gy; F[p+8]+=dz*gz;
        }
    }
}

Durum Basvuru::durum() const {
    Durum result;
    int worst=-1;
    for (int t=0;t<ag.m;++t) {
        const double J=determinant(&F[9*t]);
        if (!(J>=result.J)) {
            result.J=J;
            worst=t;
        }
        if (!(J>0.1)) ++result.ters;
    }
    if (worst>=0) for (int j=0;j<3;++j)
        result.yer.push_back(int(std::floor(1000*ag.X[3*ag.tet[4*worst]+j]+0.5)));
    for (size_t j=0;j<ag.L0.size();++j) {
        const auto s=3*ag.kenar[2*j], t=3*ag.kenar[2*j+1];
        auto edge=[&](int k){return ag.X[s+k]+u[s+k]-ag.X[t+k]-u[t+k];};
        result.uzama=std::max(result.uzama,norm(edge(0),edge(1),edge(2))/ag.L0[j]);
    }
    for (size_t j=0;j<u.size();j+=3) {
        result.u=std::max(result.u,norm(u[j],u[j+1],u[j+2]));
        result.hiz=std::max(result.hiz,norm(v[j],v[j+1],v[j+2]));
    }
    return result;
}

} // namespace nobody::tissue
