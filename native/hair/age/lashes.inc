namespace nobody::hair::age {
// src/kil/yas.ts gencKirpik. The young lashes are planted between existing
// roots on the same rim. Keep the search in triangle order for ties.
std::vector<Row> Young::gencKirpik() const {
    auto rng = rast(kisi.tohum + 2412u);
    auto vertex = [&](size_t i) -> V3 {
        const auto j = 3*U[i];
        return {P[j],P[j+1],P[j+2]};
    };
    auto length = [](V3 v) { return std::hypot(v[0],v[1],v[2]); };
    auto normalize = [&](V3 v) {
        const double n = length(v);
        for(double& x:v) x /= n;
        return v;
    };
    struct Lash { int index,type; V3 p,e,f; };
    std::vector<Lash> lashes;
    std::vector<Row> out;
    for(int i=0;i<T.kok.sayi;++i) {
        const auto off = KELIME*i;
        int type = T.tel[off+7]&255;
        if(type!=TUR.kirpikUst && type!=TUR.kirpikAlt) continue;
        const auto j = 3*T.tel[off], w = T.tel[off+1];
        const V3 a = vertex(j), e = vertex(j+1)-a, f = vertex(j+2)-a;
        const V3 p = a + ((w&65535)/65535.)*e + ((w>>16)/65535.)*f;
        lashes.push_back({i,type,p,e,f});
    }
    if(lashes.empty()) return out;

    struct Bounds {
        V3 lo{1e9,1e9,1e9}, hi{-1e9,-1e9,-1e9};
        bool contains(V3 p) const {
            for(int d=0;d<3;++d) if(p[d]<=lo[d] || p[d]>=hi[d]) return false;
            return true;
        }
    } box[2];
    for(const auto& k:lashes) {
        if(k.p[0]==0) continue;
        auto& eye = box[k.p[0]<0];
        for(int d=0;d<3;++d) {
            eye.lo[d] = std::min(eye.lo[d],k.p[d]-.0015);
            eye.hi[d] = std::max(eye.hi[d],k.p[d]+.0015);
        }
    }
    struct Triangle { uint32_t i; V3 a,e,f; double ee,ef,ff,det; };
    std::vector<Triangle> rim;
    for(uint32_t j=0;j<U.size();j+=3) {
        const auto a = vertex(j);
        if(!box[0].contains(a) && !box[1].contains(a)) continue;
        const V3 e=vertex(j+1)-a, f=vertex(j+2)-a;
        const double ee=ic(e,e), ef=ic(e,f), ff=ic(f,f);
        rim.push_back({j/3,a,e,f,ee,ef,ff,ee*ff-ef*ef});
    }
    std::vector<const Lash*> neighbours;
    for(const auto& k:lashes) {
        for(double n=(k.type==TUR.kirpikUst?1.15:1.1)+rng(); n>=1; --n) {
            neighbours.clear();
            for(const auto& q:lashes) {
                if(q.type!=k.type || &q==&k) continue;
                const double dist = length(q.p-k.p);
                if(dist<.0022 && dist>.0004) neighbours.push_back(&q);
            }
            if(neighbours.empty()) continue;
            const auto* neighbour = neighbours[size_t(rng()*double(neighbours.size()))];
            const V3 target = kar(k.p,neighbour->p,.15+.8*rng());
            const Triangle* best = nullptr;
            double nearest=1e9, b1=0, b2=0;
            for(const auto& t:rim) {
                const auto delta = target-t.a;
                if(std::abs(delta[0])>.0025 || std::abs(delta[1])>.0025 || !(t.det>0)) continue;
                const double x=ic(delta,t.e), y=ic(delta,t.f);
                double u=kis((t.ff*x-t.ef*y)/t.det,.01,.98);
                double v=kis((t.ee*y-t.ef*x)/t.det,.01,.98);
                const double sum = u+v;
                if(sum>.99) { u*=.99/sum; v*=.99/sum; }
                const double dist = length(delta-u*t.e-v*t.f);
                if(dist<nearest) { nearest=dist; best=&t; b1=u; b2=v; }
            }
            if(!best) continue;
            Row row{};
            auto& s = row.k;
            std::copy_n(T.tel.begin()+KELIME*k.index,KELIME,s.begin());
            const auto j=3*best->i;
            V3 N;
            for(int d=0;d<3;++d)
                N[d] = (1-b1-b2)*nor[3*U[j]+d]+b1*nor[3*U[j+1]+d]+b2*nor[3*U[j+2]+d];
            N=normalize(N);
            const double yx=int16_t(s[2]&65535)/32767., yy=int16_t(s[2]>>16)/32767.;
            V3 h=normalize(yx*k.e+yy*k.f);
            const double r0=rng(), r1=rng(), angle=.30*(r0+r1-1);
            h=std::cos(angle)*h + std::sin(angle)*capraz(N,h);
            h=h-ic(h,N)*N;
            const auto& t=*best;
            const double g1=ic(h,t.e), g2=ic(h,t.f);
            const double u=t.ff*g1-t.ef*g2, v=t.ee*g2-t.ef*g1;
            double m=std::max(std::abs(u),std::abs(v));
            if(!m) m=1;
            s[0]=t.i;
            s[1]=un(b1,b2);
            s[2]=sn(u/m,v/m);
            auto low=[](uint32_t w) { return unpackHalf(uint16_t(w)); };
            auto high=[](uint32_t w) { return unpackHalf(uint16_t(w>>16)); };
            // Draw in the same order as the original, independently of the
            // compiler's ordering of function arguments.
            s[3]=yari(low(s[3])+.16*(rng()-.5),high(s[3]));
            const double len=low(s[4])*(.62+.45*rng());
            s[4]=yari(len,high(s[4])*(.72+.28*rng()));
            const double bend=low(s[5])*(.8+.5*rng());
            s[5]=yari(bend,high(s[5])+40*(rng()-.5));
            s[7]=(s[7]&65535)|(uint32_t(rng()*65536)<<16);
            row.m=int((s[7]>>8)&255);
            out.push_back(row);
        }
    }
    return out;
}
}
