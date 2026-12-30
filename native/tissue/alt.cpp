#include "tissue.hpp"
#include "head/head.hpp"
#include "tables.hpp"

namespace nobody::tissue {
F64 sablonda(const Kafa& k,const F64& P) {
    // sablon.ts computes weighted displacement from the measurement anchors
    // fitted to the neutral cage. The muscle paths remain in that template.
    constexpr auto& anchors = tables::fizik_sablon_tablo_CAPA;
    static_assert(std::size(anchors)%4==0);
    constexpr size_t count=std::size(anchors)/4;
    F64 A(6*count), out(P.size());
    for (size_t j=0;j<count;++j) {
        const int v=3*k.fizik.kose.at(anchors[4*j]);
        for(int a=0;a<3;++a) {
            const double x=1000.*k.konum.at(v+a);
            A[6*j+a]=x;
            A[6*j+3+a]=anchors[4*j+1+a]/10.-x;
        }
    }
    for (size_t i=0;i<P.size();i+=3) {
        const double x=1000*P[i],y=1000*P[i+1],z=1000*P[i+2];
        double s=0,dx=0,dy=0,dz=0;
        for (size_t j=0;j<6*count;j+=6) {
            const double a=x-A[j],b=y-A[j+1],c=z-A[j+2];
            const double q=1/(a*a+b*b+c*c+6),w=q*q*q;
            s+=w;
            dx+=w*A[j+3]; dy+=w*A[j+4]; dz+=w*A[j+5];
        }
        out[i]=x+dx/s; out[i+1]=y+dy/s; out[i+2]=z+dz/s;
    }
    return out;
}

namespace {
using head::Ag4;
using head::Bolum;
uint64_t edgeKey(uint32_t a,uint32_t b) {
    return uint64_t(std::min(a,b))*0x200000+std::max(a,b);
}

// The topology matches kafa.ts and bolme.ts. ag.ts::bol uses double-valued
// crease weights and preserves stencil order, even repeated columns.
Bolum subdivide(const Ag4& c) {
    Bolum d=head::bolum(c);
    d.sert.clear();
    for (size_t j=0;j<d.a.size();++j) {
        auto a=d.a[j], b=d.b[j];
        auto it=c.sert.find(edgeKey(a,b));
        if(it==c.sert.end() || it->second<=1.) continue;
        const auto i=uint32_t(c.n+j);
        d.sert[edgeKey(a,i)]=d.sert[edgeKey(b,i)]=it->second-1.;
    }
    return d;
}

Seyrek weights(const Ag4& c,const Bolum& d) {
    const auto& q=c.q;
    std::vector<U32> neighbors(c.n),diagonals(c.n),faces(d.a.size());
    for (uint32_t i=0;i<q.size();i+=4) {
        for(uint32_t j=0;j<4;++j) {
            const auto a=q[i+j],b=q[i+(j+1)%4];
            const auto e=d.kenar(a,b)-c.n;
            diagonals[a].push_back(q[i+(j+2)%4]);
            if(faces[e].empty()) {
                neighbors[a].push_back(b); neighbors[b].push_back(a);
            }
            faces[e].push_back(i);
        }
    }
    auto crease=[&](uint32_t a,uint32_t b) {
        if(faces[d.kenar(a,b)-c.n].size()==1) return 9.;
        const auto entry=c.sert.find(edgeKey(a,b));
        return entry==c.sert.end() ? 0. : entry->second;
    };
    Seyrek M;
    M.n=d.n;
    M.m=c.n;
    M.bas.reserve(d.n+1);
    M.kol.reserve(6*d.n); M.deg.reserve(6*d.n);
    auto add=[&](uint32_t i,double v){ M.kol.push_back(i); M.deg.push_back(v); };
    auto end=[&](){ M.bas.push_back(uint32_t(M.kol.size())); };
    end();
    U32 sharp;
    for(int v=0;v<c.n;++v) {
        sharp.clear();
        double sum=0;
        for(auto b:neighbors[v]) {
            double s=crease(v,b);
            if(s>0) { sharp.push_back(b); sum+=s; }
        }
        const double t=sharp.size()>=2 ? std::min(1.,sum/double(sharp.size())) : 0.;
        if (t<1) {
            const double w=1-t, m=double(neighbors[v].size());
            add(v,w*(1-7/(4*m)));
            for(auto b:neighbors[v]) add(b,w*1.5/(m*m));
            for(auto b:diagonals[v]) add(b,w*0.25/(m*m));
        }
        if(t>0) {
            if(sharp.size()==2) {
                add(v,0.75*t);
                for(auto b:sharp) add(b,0.125*t);
            } else add(v,t);
        }
        end();
    }
    for(size_t i=0;i<d.a.size();++i) {
        const auto a=d.a[i], b=d.b[i];
        const auto t=std::min(1.,crease(a,b));
        add(a,0.375+0.125*t); add(b,0.375+0.125*t);
        if(t<1) for (auto f:faces[i]) for (int j=0;j<4;++j) {
            auto v=q[f+j];
            if(v!=a && v!=b) add(v,(1-t)/16);
        }
        end();
    }
    for (size_t i=0;i<q.size();i+=4) {
        for(int j=0;j<4;++j) add(q[i+j],0.25);
        end();
    }
    return M;
}

// Accumulate duplicate columns in encounter order as in alt.ts::carpS.
Seyrek product(const Seyrek& A,const Seyrek& B) {
    Seyrek out;
    out.n=A.n; out.m=B.m;
    out.bas.resize(out.n+1);
    out.kol.reserve(12*out.n); out.deg.reserve(12*out.n);
    I32 where(B.m,-1);
    for(int i=0;i<A.n;++i) {
        int start=int(out.kol.size());
        for(uint32_t p=A.bas[i]; p<A.bas[i+1]; ++p) {
            auto j=A.kol[p];
            for(uint32_t q=B.bas[j]; q<B.bas[j+1]; ++q) {
                const auto k=B.kol[q];
                if(where[k]<start) {
                    where[k]=int(out.kol.size());
                    out.kol.push_back(k); out.deg.push_back(0);
                }
                out.deg[where[k]]+=A.deg[p]*B.deg[q];
            }
        }
        out.bas[i+1]=uint32_t(out.kol.size());
    }
    return out;
}
}

Alt altKur(const Kafa& k) {
    const auto d1=subdivide(head::kafesKur()), d2=subdivide(d1);
    auto d3=subdivide(d2);
    if(6*(d3.q.size()/4)!=k.ucgen.size()) throw std::invalid_argument("Tissue requires the original draw topology");
    I32 index(d1.n,-1);
    int n=0;
    for(size_t f=0;f<d1.q.size();f+=4) for(int j:{0,1,2,0,2,3}) {
        int& i=index[d1.q[f+j]];
        if(i<0) i=n++;
    }
    if(size_t(n)!=k.fizik.kose.size()) throw std::invalid_argument("Incompatible physics cage");
    auto M=product(weights(d2,d3),weights(d1,d2));
    for(auto& j:M.kol) j=index.at(j);
    U32 rows(k.konum.size()/3);
    for(size_t f=0;f<d3.q.size()/4;++f) {
        size_t p=4*f;
        for(int j:{0,1,4,5}) rows[k.ucgen[6*f+j]]=d3.q[p++];
    }
    return {std::move(M),std::move(rows),std::move(d3.q)};
}
}
