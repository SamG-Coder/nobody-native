#include "ag_impl.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <unordered_map>

namespace nobody::tissue::mesh {
namespace {
struct Elastic {
    double E, nu, density, eta; // Pa, Poisson ratio, kg/m³, Pa·s
};

Elastic properties(std::string_view name) {
    // MAL in src/fizik/ag.ts
    if (name == "yag")     return {2500,  0.45, 930,  2.5};
    if (name == "kas")     return {6000,  0.45, 1050, 2};
    if (name == "cigneme") return {12000, 0.45, 1060, 8};
    if (name == "alin")    return {6000,  0.45, 1000, 5};
    if (name == "kapak")   return {3500,  0.45, 1000, 3};
    if (name == "boyun")   return {4000,  0.45, 1000, 5};
    if (name == "burun")   return {11000, 0.43, 1050, 4};
    if (name == "kanat")   return {22000, 0.42, 1100, 12};
    if (name == "kulak")   return {70000, 0.40, 1100, 32};
    if (name == "meme")    return {2000,  0.45, 1000, 10};
    if (name == "dudak")   return {6000,  0.45, 1000, 3};
    if (name == "cene")    return {5500,  0.45, 1000, 5};
    throw std::logic_error("Unknown tissue material");
}
constexpr double KUCUK = 0.3e-9;
constexpr V3 BAG[] = {{52,-8,66}, {60,-8,54}, {36,-84,62}, {31,-72,72}};

// Closest point on a triangle in barycentric coordinates (Ericson §5.1.5).
V3 enYakin(V3 p, V3 a, V3 b, V3 c) {
    const auto ab=cik(b,a), ac=cik(c,a), ap=cik(p,a);
    const double d1=ic(ab,ap), d2=ic(ac,ap);
    if (d1<=0 && d2<=0) return {1,0,0};
    const auto bp=cik(p,b);
    const double d3=ic(ab,bp), d4=ic(ac,bp);
    if (d3>=0 && d4<=d3) return {0,1,0};
    const double vc=d1*d4-d3*d2;
    if (vc<=0 && d1>=0 && d3<=0) {
        const double v=d1/(d1-d3);
        return {1-v, v, 0};
    }
    const auto cp=cik(p,c);
    const double d5=ic(ab,cp), d6=ic(ac,cp);
    if (d6>=0 && d5<=d6) return {0,0,1};
    const double vb=d5*d2-d1*d6;
    if (vb<=0 && d2>=0 && d6<=0) {
        const double w=d2/(d2-d6);
        return {1-w,0,w};
    }
    const double va=d3*d6-d5*d4;
    if (va<=0 && d4-d3>=0 && d5-d6>=0) {
        const double w=(d4-d3)/(d4-d3+d5-d6);
        return {0,1-w,w};
    }
    const double q=1/(va+vb+vc);
    return {1-(vb+vc)*q, vb*q, vc*q};
}

struct MidFace {
    V3 centre{}, normal{};
    double radius{};
};
}

void Build::material() {
    namespace r=region;
    G.resize(9*m);
    V_.resize(m);
    mal.resize(3*m);
    kutle.assign(n,0);
    for (int t=0; t<m; ++t) {
        V_[t]=tetKur(X,tet,4*t,&G,9*t);
        const int v=tet[4*t], i=kok[v];
        const auto b=B(i);
        V3 p{};
        int deepest=0;
        for (int j=0; j<4; ++j) {
            const int u=tet[4*t+j];
            deepest=std::max(deepest,int(kat[u]));
            for (int a=0; a<3; ++a) p[a]+=X[3*u+a];
        }
        for (int a=0; a<3; ++a) p[a]=250*p[a]+RS[3*i+a]-1000*S0[3*i+a];
        auto [x,y,z]=p;
        std::string_view ad=BOL[b].material;
        if ((b==r::yanak || b==r::elmacik) && std::abs(x)>48 && z<50 && deepest>1)
            ad="cigneme";
        if (b==r::kulak && y< -17 && z> -14) ad="meme";
        if (b==r::burunsirti) ad=y<4 ? "burun" : "alin";

        // Stiffen tiny elements against inversion, less so by the mouth corners.
        auto [E,nu,ro,eta]=properties(ad);
        if (V_[t]<KUCUK && (ad=="dudak" || ad=="kapak" || ad=="yag" || ad=="cene")) {
            E *= ad!="kapak" && hypot2(std::abs(X[3*v])-0.027,X[3*v+1]+0.055)<0.03 ? 4 : 20;
            ++kucuk;
        }
        const double mu=E/2/(1+nu);
        mal[3*t]=mu;
        mal[3*t+1]=E*nu/((1+nu)*(1-2*nu))+mu;
        mal[3*t+2]=eta;
        for (int j=0; j<4; ++j) kutle[tet[4*t+j]]+=ro*V_[t]/4;
    }

    kn.assign(n,0);
    kt.assign(n,0);
    yon.assign(3*n,0);
    cene.assign(n,0);
    U8 sinirda(ns);
    for (int i=0;i<ns;++i) if (etkin[i]) {
        for (auto j:kom[i]) if (!etkin[j]) sinirda[i]=1;
    }
    V3 eyes[]={kafa.goz.at("L").merkez,kafa.goz.at("R").merkez};
    for (auto& eye:eyes) for (auto& a:eye) a*=1000;

    // Index the inner surface by cell, preserving face order within a cell.
    const auto son=[&](int i){ return ilk[i]+katman[i]; };
    std::vector<MidFace> faces(ucgen.size()/3);
    std::unordered_map<int,I32> cells;
    for (int t=0;t<int(ucgen.size());t+=3) {
        if (!etkin[ucgen[t]] || !etkin[ucgen[t+1]] || !etkin[ucgen[t+2]]) continue;
        auto& f=faces[t/3];
        for (int j=0;j<3;++j) {
            const int i=ucgen[t+j];
            for (int a=0;a<3;++a) {
                f.centre[a]+=X[3*son(i)+a];
                f.normal[a]+=N[3*i+a];
            }
        }
        for (auto& a:f.centre) a/=3;
        for (int j=0;j<3;++j)
            f.radius=std::max(f.radius,hypot3(cik(P(X,son(ucgen[t+j])),f.centre)));
        f.radius+=1e-9;
        cells[hk(f.centre[0],f.centre[1],f.centre[2])].push_back(t);
    }

    // Only the first three ear rings attach to the skull.
    kulakta.resize(ns);
    U8 kokte(ns);
    for (int i=0;i<ns;++i) {
        kulakta[i]=B(i)==r::kulak;
        kokte[i]=!kulakta[i];
    }
    for (int pass=0;pass<3;++pass) {
        U8 next=kokte;
        for (int i=0;i<ns;++i) if (!kokte[i]) {
            for (auto j:kom[i]) if (kokte[j]) next[i]=1;
        }
        kokte.swap(next);
    }

    // Fade mandibular motion into the cheek, hyoid region and neck.
    F64 CP(ns);
    I32 smooth;
    for (int i=0;i<ns;++i) {
        CP[i]=kafa.cene[kose[i]];
        const auto b=B(i);
        const double y=RS[3*i+1],z=RS[3*i+2];
        if (b==r::boyun || b==r::cenealti) {
            const double q=std::clamp((y+152)/42,0.,1.);
            CP[i]=(0.45+0.55*std::clamp((z-52)/33,0.,1.))*(0.5*q+0.5*yum(0,1,q))*yum(-14,30,z);
            if (etkin[i]) smooth.push_back(i);
        } else if (b==r::yanak && y< -58 && etkin[i]) smooth.push_back(i);
    }
    for (int pass=0;pass<12;++pass) {
        F64 next=CP;
        for (int i:smooth) {
            double sum=0;
            for (int j:kom[i]) sum+=CP[j];
            next[i]=0.4*CP[i]+0.6*sum/double(kom[i].size());
        }
        CP.swap(next);
    }
    for (int i=0;i<ns;++i) if (etkin[i]) {
        const int v=son(i);
        const V3 c=P(X,v), normal=P(N,i);
        const auto b=B(i);
        V3 p{},pr{};
        for (int a=0;a<3;++a) {
            p[a]=1000*c[a];
            pr[a]=p[a]+RS[3*i+a]-1000*S0[3*i+a];
        }
        for (int k=0;k<=katman[i];++k) {
            cene[ilk[i]+k]=CP[i];
            for (int a=0;a<3;++a) yon[3*(ilk[i]+k)+a]=normal[a];
        }
        bool goz=false;
        for (const auto& g:eyes)
            if (hypot2(p[0]-g[0],p[1]-g[1])<16.5 && p[2]>66) goz=true;
        if (tip[i]==2) {
            // Opposite sheet of thin tissue. Do not stitch the two lips together.
            const int key=hk(c[0],c[1],c[2]);
            const double limit=0.0012+(kulakta[i]?1.6:0.9)*boy[i];
            double best=limit*limit;
            int chosen=-1;
            V3 weights{};
            for (int x=-1;x<=1;++x) for (int y=-1;y<=1;++y) for (int z=-1;z<=1;++z) {
                const auto found=cells.find(key+x*16384+y*128+z);
                if (found==cells.end()) continue;
                for (int t:found->second) {
                    const auto& f=faces[t/3];
                    const V3 d=cik(c,f.centre);
                    const double radius=std::sqrt(best)+f.radius;
                    if (ic(d,d)>radius*radius || ic(normal,f.normal)>(kulakta[i]?1.2:0.3)) continue;
                    bool skip=false;
                    for (int j=0;j<3;++j) {
                        const int u=ucgen[t+j];
                        if (u==i || std::find(kom[i].begin(),kom[i].end(),u)!=kom[i].end() ||
                            (AGIZDA(b) && std::abs(double(kafa.cene[kose[u]])-kafa.cene[kose[i]])>0.6))
                            skip=true;
                    }
                    if (skip) continue;
                    const V3 w=enYakin(c,P(X,son(ucgen[t])),P(X,son(ucgen[t+1])),P(X,son(ucgen[t+2])));
                    V3 point{};
                    for (int j=0;j<3;++j) for (int a=0;a<3;++a)
                        point[a]+=w[j]*X[3*son(ucgen[t+j])+a];
                    const V3 gap=cik(c,point);
                    const double dist=ic(gap,gap);
                    if (dist<best) { best=dist; chosen=t; weights=w; }
                }
            }
            if (chosen>=0) {
                const double E=properties(BOL[b].material).E;
                esU.push_back(v);
                for (int j=0;j<3;++j) esU.push_back(son(ucgen[chosen+j]));
                esB.insert(esB.end(),weights.begin(),weights.end());
                esK.push_back(std::min(600.,(kulakta[i]?1.5:0.2)*E*alan[i]/std::max(0.0008,boy[i])));
                continue;
            }
        }

        // Independent normal and tangential stiffness for skull attachments.
        const double o=alan[i]*1e6/14;
        if (goz) { kn[v]=25*o; kt[v]=6*o; }
        else if (b==r::burunucu || b==r::burunkanadi || b==r::burunici) {
            kn[v]=(b==r::burunucu?16:30)*o;
            kt[v]=8*o;
        } else if (b==r::burunsirti) {
            const double kik=yum(8,0,pr[1]);
            kn[v]=(400-280*kik)*o;
            kt[v]=(60-35*kik)*o;
        } else if (b==r::kapak || b==r::kapakici || b==r::kulak) {
            if (b==r::kulak && kokte[i]) { kn[v]=200*o; kt[v]=60*o; }
            else ++bagsiz;
        } else if (b==r::boyun || b==r::cenealti) { kn[v]=45*o; kt[v]=8*o; }
        else {
            kn[v]=(b==r::yanak?60:400)*o;
            kt[v]=(b==r::alin || b==r::kasarasi || b==r::kafaderisi || b==r::sakak ? 1.5 : b==r::elmacik?9:7)*o;
            for (const auto& [x,y,z]:BAG)
                if (hypot3({std::abs(pr[0])-x,pr[1]-y,pr[2]-z})<7) kt[v]=200*o;
        }
        const double distance=hypot3({std::abs(pr[0])-27,pr[1]+55,pr[2]-88});
        const double q=0.3+0.7*(b==r::dudak?0:yum(5,11,distance));
        kn[v]*=q;
        kt[v]*=q;
    }
    for (int i=0;i<ns;++i) if (sinirda[i])
        for (int k=0;k<=katman[i];++k) kn[ilk[i]+k]=kt[ilk[i]+k]=4000;

    // Skin membrane. Preserve JS Map insertion order in the dense edge arrays.
    std::unordered_map<uint32_t,size_t> order;
    U32 keys;
    F64 pay;
    for (int t=0;t<int(ucgen.size());t+=3) for (int j=0;j<3;++j) {
        const auto a=ucgen[t+j], b=ucgen[t+(j+1)%3];
        if (!(etkin[a] && etkin[b])) continue;
        const auto key=std::min(a,b)*65536u+std::max(a,b);
        const auto [it,added]=order.emplace(key,keys.size());
        if (added) { keys.push_back(key); pay.push_back(0); }
        pay[it->second]+=0.5;
    }
    for (size_t i=0;i<keys.size();++i) {
        const int a=keys[i]>>16,b=keys[i]&65535;
        ke.push_back(ilk[a]);
        ke.push_back(ilk[b]);
        kl.push_back(hypot3(cik(P(S,a),P(S,b))));
        kk.push_back(0.6*0.5*pay[i]*(BOL[B(a)].spring+BOL[B(b)].spring)/2);
    }
}
} // namespace nobody::tissue::mesh
