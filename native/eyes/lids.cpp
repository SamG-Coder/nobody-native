#include "eyes/lids.hpp"
#include "eyes/lids_colour.hpp"

#include <unordered_map>
#include <stdexcept>

namespace nobody::eyes::lids {
namespace {
constexpr int N = 96;
constexpr double pi = std::numbers::pi;
constexpr std::array<double,5> PINAR_YER{2.7, 0.45, 1.1, -11.6, -16.6};
constexpr double RAF_ALT = 4.3;
constexpr std::array<double,2> RAF_KURE{0.22, 0.30};

// kapak.ts oturt. A sphere alone misses the aspheric bulge where the wet
// margin meets the iris. Iterate against the same 513-sample radial table.
double oturt(double x, double y, double clearance, double fallback, const Don& don, int turns = 6) {
    double z = std::sqrt(std::max(1., 156 - x*x - y*y));
    const auto& e = don[2];
    for (int i = 0; i < turns; ++i) {
        const double r = yuzeyR((x*e[0] + y*e[1] + z*e[2]) / std::sqrt(x*x + y*y + z*z)) + clearance;
        const double k = r*r - x*x - y*y;
        if (k < 1) return fallback;
        z = std::sqrt(k);
    }
    return std::max(z, fallback);
}

// The original grids are separate, including the two open ends at the
// canthus. Reverse both the winding and derivative normals in the mirror.
template<class Sample>
void izgara(LidGrid& grid, int nu, int nv, bool reverse, Sample sample) {
    const int base = int(grid.vertices.size());
    grid.vertices.resize(base + nu*nv);
    grid.indices.reserve(grid.indices.size() + 6*(nu-1)*(nv-1));
    auto index = [=](int i, int j) { return base + j*nu + i; };
    for (int j = 0; j < nv; ++j) for (int i = 0; i < nu; ++i) {
        LidVertex& v = grid.vertices[index(i,j)];
        v = sample(i,j);
        for (double& p : v.p) p = static_cast<float>(p);
        for (double& p : v.ek) p = static_cast<float>(p);
    }
    auto pos = [&](int i, int j) {
        return grid.vertices[index(std::clamp(i,0,nu-1), std::clamp(j,0,nv-1))].p;
    };
    for (int j = 0; j < nv; ++j) for (int i = 0; i < nu; ++i) {
        const V3 u = cik(pos(i+1,j),pos(i-1,j));
        const V3 v = cik(pos(i,j+1),pos(i,j-1));
        const V3 n = vek(u,v);
        const double len = std::sqrt(nok(n,n));
        const V3 unit = kat(n, (reverse ? -1. : 1.) / (len ? len : 1.));
        for (int k = 0; k < 3; ++k) grid.vertices[index(i,j)].n[k] = static_cast<float>(unit[k]);
        if (i+1 == nu || j+1 == nv) continue;
        const uint32_t a = index(i,j), b = a+1, c = a+nu, d = c+1;
        if (reverse) grid.indices.insert(grid.indices.end(), {a,c,b, b,c,d});
        else grid.indices.insert(grid.indices.end(), {a,b,c, b,d,c});
    }
}

// olcu.ts gurultu2(5,64,64). The crescent shape has its own independent
// seed in the original and does not consume the iris or vessel streams.
double pinarNoise(double x, double y) {
    static const auto noise = [] {
        uint32_t state = 5;
        std::array<float,4096> values;
        for (float& value : values) {
            state += 0x6d2b79f5u;
            uint32_t t = (state ^ (state >> 15)) * (1u | state);
            t = (t + (t ^ (t >> 7)) * (61u | t)) ^ t;
            value = float(double(t ^ (t >> 14)) / 2147483648. - 1);
        }
        return values;
    }();
    const auto i = int(std::floor(x)), j = int(std::floor(y));
    double f = x - i, g = y - j;
    f = f*f*(3-2*f);
    g = g*g*(3-2*g);
    const int a = i & 63, b = (i+1) & 63, c = (j & 63)*64, d = ((j+1) & 63)*64;
    return (noise[c+a]*(1-f) + noise[c+b]*f)*(1-g)
         + (noise[d+a]*(1-f) + noise[d+b]*f)*g;
}

std::array<float,6> pinarBicim(int i, int j, double scale) {
    auto sq = [](double x) { return x*x; };
    const double x = ara(-3.4, 8.4, i/79.), y = ara(-4.4, 4.4, j/47.);
    const double kv = 3.25 + 0.15*y*y + 0.20*pinarNoise(y*1.1+3,4);
    const double n = pinarNoise(x*1.7+40,y*1.7+30)*0.55 + pinarNoise(x*3.9+30,y*3.9+20)*0.3;
    const double r2 = sq((x-0.95)/1.62) + sq((y-0.05*x)/1.28);
    const double r = std::sqrt(r2) + 0.05*pinarNoise(x*1.3+12,y*1.3+7);
    const double bump = std::exp(-r*r*r), groove = std::exp(-sq((r-1.32)/0.22));
    const double fold = std::exp(-sq((x-kv+0.3)/0.55))*(1-yum(2.6,4.2,std::abs(y)));
    const double z = -0.34*std::min(x,4.4) - 0.055*y*y*yum(3,5.5,x)
                   - 0.8*yum(-1.5,-3.2,x) + 1.05*bump*(1+0.14*n) - 0.16*groove*yum(-1.9,-0.6,x)
                   + 0.22*fold + 0.07*n*yum(kv,kv-1,x) - 1.6*yum(7,8.4,x);
    return {float(x*scale),float(y),float(z),float(bump),float(fold),float(x-kv)};
}
} // namespace

// kapak_oynat.ts egriDiz. Use the posed vertex chains, including the two
// outer rows derived from geodesic distances on the head. Equal arc length
// is measured on the polyline before Catmull-Rom interpolation.
Curves agEgri(const Kafa& kafa, bool left) {
    const std::string side = left ? "L" : "R";
    const auto& centre = kafa.goz.at(side).merkez;
    auto resample = [&](std::string key) {
        const auto& chain = kafa.egri.at("kapak_" + key + "_" + side);
        if (chain.size() < 2) throw std::runtime_error("Empty eyelid chain");
        std::vector<V3> points(chain.size());
        std::vector<double> lengths(chain.size(), 0);
        for (size_t i = 0; i < chain.size(); ++i) {
            for (int k = 0; k < 3; ++k) points[i][k] = (kafa.konum.at(3*chain[i]+k)-centre[k])*1000;
            if (i) lengths[i] = lengths[i-1] + boy(cik(points[i], points[i-1]));
        }
        Path path;
        size_t j = 0;
        for (int i = 0; i < N; ++i) {
            const double x = (double(i)/(N-1)) * lengths.back();
            while (j+2 < chain.size() && lengths[j+1] < x) ++j;
            const double span = lengths[j+1]-lengths[j];
            const double f = kis((x-lengths[j])/(span ? span : 1));
            for (int k = 0; k < 3; ++k) {
                const double a = points[j?j-1:0][k], b = points[j][k];
                const double c = points[j+1][k], d = points[std::min(chain.size()-1, j+2)][k];
                path[i][k] = b + 0.5*f*(c-a + f*(2*a-5*b+4*c-d + f*(3*(b-c)+d-a)));
            }
        }
        return path;
    };
    return {resample("ust_on"),resample("ust_arka"),resample("alt_on"),
            resample("alt_arka"),resample("ust_dis"),resample("alt_dis")};
}

LidGrid siviAg(const Curves& e, const Don& don, double heightMm) {
    // Meniscus from the globe to the back of the eyelid, quadratic section.
    struct Section { V3 p0,p1,p2; double u,upper,fade; };
    std::array<Section,2*N> sections;
    const double sign = e.ustOn.front()[0] < 0 ? 1 : -1;
    for (int i = 0; i < 2*N; ++i) {
        const bool lower = i < N;
        const int k = lower ? i : 2*N-1-i;
        const auto& a = (lower ? e.altArka : e.ustArka)[k];
        const auto& f = (lower ? e.altOn : e.ustOn)[k];
        const double u = double(k)/(N-1), s = lower ? 1 : -1;
        const double h = heightMm * (lower ? 1 : 0.7)
                       * (0.55 + 0.45*std::sin(pi*kis(u,0.02,0.98)))
                       * (1 + 0.12*std::sin(u*23) + 0.08*std::sin(u*41+1));
        const double y0 = a[1] + s*h*1.25;
        const double fade = yum(PINAR_YER[3],PINAR_YER[3]+1.6,a[0]*sign) * (1-yum(9,10.6,a[0]*sign));
        sections[i] = {{a[0],y0,oturt(a[0],y0,0.012,a[2]-0.12,don)}, top(a,{0,s*0.03,0}),
                       top(a,kat(bir(cik(f,a)),h)),u,lower?0.:1.,fade};
    }
    LidGrid grid;
    izgara(grid,2*N,7,sign > 0,[&](int i,int j) {
        const Section& s = sections[i];
        const double v = j/6.;
        const V3 p = top(top(kat(s.p0,(1-v)*(1-v)),kat(s.p1,2*v*(1-v))),kat(s.p2,v*v));
        return LidVertex{p,{},{v,s.u,s.upper,s.fade}};
    });
    return grid;
}

LidGrid rafAg(const Curves& e, const Don& don, double cornerTaper) {
    std::array<std::array<double,N>,2> length{};
    for (int row = 0; row < 2; ++row) {
        const auto& path = row ? e.ustOn : e.altOn;
        for (int i = 1; i < N; ++i) length[row][i] = length[row][i-1]+boy(cik(path[i],path[i-1]));
    }
    const double sign = e.ustOn.front()[0] < 0 ? 1 : -1;
    LidGrid grid;
    izgara(grid,2*N,10,sign > 0,[&](int i,int j) {
        const bool lower = i < N;
        const int k = lower ? i : 2*N-1-i;
        const auto& a = (lower ? e.altArka : e.ustArka)[k];
        const auto& f = (lower ? e.altOn : e.ustOn)[k];
        const auto& d = (lower ? e.altDis : e.ustDis)[k];
        const double v = j<=6 ? j/6. : 1+(j-6)/3., u = double(k)/(N-1), s = lower ? 1 : -1;
        const double fade = yum(PINAR_YER[4],PINAR_YER[4]+2,a[0]*sign);
        LidVertex out{{},{},{lower && v>1 ? 1+(v-1)*RAF_ALT : v,lower?0.:1.,length[lower?0:1][k],fade}};
        // kapak.wgsl adjusts the outer corner according to KAPAK_YAS.disKose.
        const double corner = yum(ara(0.90,0.975,cornerTaper),ara(0.97,0.998,cornerTaper),u);
        if (v > 1) {
            out.p = kat(top(kat(f,2-v),kat(d,v-1)),
                        1+0.006*(1-0.6*(v-1))+(lower ? 0.022*std::sin(pi*(v-1)) : 0.));
        } else if (!j) {
            const double dx = -0.4*a[0], dy = 0.5*(e.ustArka[N/2][1]+e.altArka[N/2][1])-a[1];
            const double dk = yum(0.78,0.97,u);
            const double b = (RAF_KURE[0]+RAF_KURE[1]*dk*(1-0.8*cornerTaper))/std::max(0.3,boy({dx,dy,0}));
            const double x0 = a[0]+dx*b;
            const double y0 = ara(a[1]+dy*b,a[1]+0.55*((lower ? e.ustArka : e.altArka)[k][1]-a[1]),corner);
            out.p = {x0,y0,oturt(x0,y0,0.008+0.02*dk+0.5*corner,a[2]-2,don)};
        } else {
            const double swell = std::max(0.,boy(cik(f,a))-1.1)*std::sin(pi*v);
            out.p = top(top(kat(a,1-v),kat(f,v)),
                        {0,s*(0.05*(1-v)+0.14*std::sin(pi*v)+0.10*swell),
                         0.03+0.05*v+0.26*swell+0.7*(1-v)*corner});
        }
        return out;
    });
    return grid;
}

LidGrid pinarAg(const Curves& e, const Don& don) {
    const double sign = e.ustOn.front()[0] < 0 ? 1 : -1;
    const double scale = kis((-10.5-e.ustOn.front()[0]*sign)/6.8,0.6,1.1);
    const double x0 = e.ustOn.front()[0]*sign + PINAR_YER[0]*scale;
    const double y0 = e.ustOn.front()[1] + PINAR_YER[1];
    auto zAt = [=](const Path& path) {
        size_t i = 1;
        while (i+1 < path.size() && path[i][0]*sign < x0) ++i;
        const V3& a = path[i-1];
        const V3& b = path[i];
        const double dx = b[0]*sign-a[0]*sign;
        return ara(a[2],b[2],kis((x0-a[0]*sign)/(dx?dx:1)));
    };
    const double z0 = (zAt(e.ustOn)+zAt(e.altOn))/2-PINAR_YER[2];
    LidGrid grid;
    izgara(grid,80,48,sign < 0,[&](int i,int j) {
        const auto b = pinarBicim(i,j,scale);
        const double x = (x0+b[0])*sign, y = y0+b[1], z = z0+b[2];
        const double globe = oturt(x,y,0,-9,don,5);
        return LidVertex{{x,y,std::max(z,globe-0.15)},{},{b[3],b[4],b[5],globe < -8 ? 1 : kis((z-globe)/0.55)}};
    });
    izgara(grid,28,28,sign < 0,[&](int i,int j) {
        const double x = ara(9.4,14.4,i/27.), y = ara(-4,2.4,j/27.);
        const double globe = oturt(x*sign,y,0,-9,don);
        const double z = 3.05 - 1.55*(x-11.2) - 0.10*(y+0.6)*(y+0.6);
        return LidVertex{{x*sign,y,std::max(z,globe-0.15)},{},{0,0,-9,globe < -8 ? 1 : kis((z-globe)/0.7)}};
    });
    return grid;
}
// The 48 samples used by the material are uniformly spaced across x,
// unlike the 96 points used for the geometry, which are spaced by arc.
std::array<double,4> LidContext::linear(double x) const {
    const double u = kis((x+16)/32)*47;
    const int i = std::min(int(u),46);
    std::array<double,4> result;
    for (int k = 0; k < 4; ++k) result[k] = ara(heights[i][k],heights[i+1][k],u-i);
    return result;
}

std::array<double,4> LidContext::egri(double x) const {
    const double u = kis((x+16)/32)*47;
    const int i = std::min(int(u),46);
    const double f = u-i, h = 1-f;
    std::array<double,4> result;
    for (int k = 0; k < 4; ++k) {
        result[k] = (h*h*h*heights[std::max(i-1,0)][k] + (4-6*f*f+3*f*f*f)*heights[i][k]
                   + (4-6*h*h+3*h*h*h)*heights[i+1][k] + f*f*f*heights[std::min(i+2,47)][k])/6;
    }
    return result;
}

V3 LidContext::sclera(V3 p) const {
    return white.albedo({nok(rotation[0],p),nok(rotation[1],p),nok(rotation[2],p)});
}

namespace {
void egriPaket(LidContext& ctx, const Curves& e) {
    const std::array<const Path*,4> rows{&e.ustOn,&e.ustArka,&e.altOn,&e.altArka};
    for (int k = 0; k < 4; ++k) {
        const auto& path = *rows[k];
        auto read = [&](int i) -> const V3& { return path[ctx.side > 0 ? i : N-1-i]; };
        for (int i = 0; i < 48; ++i) {
            const double x = ara(-16,16,i/47.);
            int j = 0;
            while (j < N && x > read(j)[0]) ++j;
            double y;
            if (!j || j == N) y = read(j ? N-1 : 0)[1];
            else {
                const auto& a = read(j-1);
                const auto& b = read(j);
                y = ara(a[1],b[1],(x-a[0])/std::max(1e-6,b[0]-a[0]));
            }
            ctx.heights[i][k] = float(y);
        }
    }
}

// goz.wgsl pinarParca. Derive the pre-lighting tissue reflectance, veins,
// relief and water F0 from the same socket position and crescent channels.
double colourPinar(Vertex& out, const LidVertex& v, const LidContext& ctx) {
    using namespace lining;
    const auto [px,py,pz] = v.p;
    const double x = ctx.inner(px);
    const bool outer = px*ctx.side > 0;
    const auto edges = ctx.egri(px);
    const double kw = yum(1.2,3.6,x), kd = yum(4.2,2.6,x);
    const double topY = ara(ara(edges[0],edges[1],kw),std::min(edges[0],edges[1]),kd);
    const double bottomY = ara(ara(edges[2],edges[3],kw),std::max(edges[2],edges[3]),kd);
    const double overflow = std::max(py-topY,bottomY-py) + 0.30*kd;
    const double lid = yum(0.15,0.9,edges[0]-edges[2])*yum(-0.3,0.4,x)*yum(0.40,0.18,overflow);
    const double ka = yum(0,0.45,v.ek[3]), bump = v.ek[0];
    const auto [w8,w24,w58,w90] = weights(ctx.age);
    const double youth = w8+0.6*w24, away = 1-w58;
    auto noise = [=](double scale,double offset = 0) {
        return gzGur(px*scale+offset,py*scale+offset);
    };
    auto reliefAt = [](double a,double b) {
        return .085*gzGur(a*1.35+11,b*1.35+11) + .058*gzGur(a*3+5,b*3+5)
             + .020*gzGur(a*7.5,b*7.5) + .006*gzGur(a*17+9,b*17+9);
    };
    const double h = reliefAt(px,py), gx = (reliefAt(px+.03,py)-h)/.03, gy = (reliefAt(px,py+.03)-h)/.03;
    const auto& r = ctx.rotation;
    const V3 globeNormal = toSocket(r,bir(yuzey({nok(r[0],v.p),nok(r[1],v.p),nok(r[2],v.p)}).g));
    const V3 surface = cik(v.n,kat({gx,gy,0},ka*(1-.45*youth)));
    const V3 n = bir(mix(globeNormal,surface,yum(.25,.95,ka)));
    out.normal = {float(n[0]),float(n[1]),float(n[2])};
    const double g = noise(1.7,3)+.5*noise(4.1), g2 = noise(9,30);
    const double d = .4*noise(1.3)+70, d2 = .5*noise(2.3)+20;
    const double dm = 1-std::abs(gzGur(px*.7+d,py*.9+d));
    const double dm2 = 1-std::abs(gzGur(px*1.5+d2,py*2.1+d2));
    V3 a;
    if (outer) {
        a = kat(mix({.440,.290,.240},mix({.270,.115,.095},{.420,.270,.230},away),yum(.3,1,ka)),1+.1*g);
        a = mul(a,mix({.55,.36,.38},{.80,.70,.70},away));
    } else {
        a = mix({.545,.320,.275},{.565,.262,.222},yum(.08,.45,bump));
        a = tint(a,{.90,.78,.78},yum(.02,-.06,h)*yum(.1,.6,bump));
        a = mix(a,{.625,.385,.315},.65*yum(.62,1,bump+.14*g));
        a = mix(a,{.600,.385,.340},.55*v.ek[1]);
        a = kat(tint(a,{.86,.68,.68},yum(.01,.10,bump)*yum(.42,.16,bump)),
                (1+.06*g+.05*g2)*(1-.28*yum(.01,.08,bump)*yum(.30,.10,bump)));
        a = tint(a,{.90,.76,.76},yum(2,.2,x));
        a = mix(a,{.600,.390,.340},.5*youth);
        a = mul(a,mix({.56,.34,.36},white,away));
        const V3 corner = mix(mix({.430,.190,.155},{.500,.300,.255},w8),
                          mix(top({.320,.072,.062},kat({-.030,.038,.034},away*w24)),{.480,.205,.175},w8),
                          yum(ara(7,5,w8),ara(5,3.2,w8),x+.35*g));
        a = mix(a,kat(tint(corner,{1.12,1.05,1.08},w8),
                      (1+.10*g+.10*g2)*(1-.35*(1-w8)*yum(1.4,0,x))),away);
        a = kat(a,ctx.side > 0 ? .52*w8+1.5*w24+.60*w58+1.3*w90 : .50*w8+w24+.65*w58+.5*w90);
        a = tint(a,{1.16,.66,.70},w90);
    }
    const double veins = (yum(.88,.99,dm)+.7*yum(.90,.99,dm2))*(1-.75*bump)*(outer?.45:.7);
    a = mul(a,{std::exp(-.10*veins),std::exp(-.75*veins),std::exp(-.70*veins)});
    const double blend = outer ? yum(0,.25,w24) :
        yum(ara(3.9,3,w8),ara(6.2,5.6,w8),x+.5*noise(.9,15)+.25*noise(2.6,41));
    if (blend > 0) {
        const double len = boy(v.p);
        V3 p = kat(v.p,std::min(1.,11.62/len));
        if (!outer) {
            const double angle = -ctx.side*std::max(0.,len-11.62)/11.62;
            const double co = std::cos(angle), si = std::sin(angle);
            p = {p[0]*co+p[2]*si,p[1],p[2]*co-p[0]*si};
        }
        a = mix(a,ctx.sclera(p),blend);
    }
    const double moisture = yum(.2,1.4,x)*ara(.45,1,yum(-.2,.5,gzGur(px*1.25+62,py*1.8+62)))*(1-.4*youth);
    out.colour = reflectance(a);
    out.specular = float(waterF0*yum(.15,.7,ka)*(outer ? 1 : ara(3.2*moisture,1,blend)));
    out.roughness = outer ? .05f : .12f;
    const double alpha = outer ? ka : yum(0,.02,v.ek[3])*lid;
    return (v.ek[3] < .01 || (!outer && lid < .02)) ? 0 : alpha;
}

// In the source these are alpha-tested overlays. Clip their silhouettes at
// the coverage threshold in 3D so that rays never hit the invisible margins
// of each rectangular patch. Adjacent triangles share each cut edge.
template<class Colour>
void emitLining(Scene& dst, const LidGrid& grid, Material kind, V3 centre,
                const LidContext& ctx, Colour colour, double threshold) {
    Mesh out{kind,{},{}};
    out.vertices.reserve(grid.vertices.size());
    out.indices.reserve(grid.indices.size());
    std::vector<double> alpha;
    alpha.reserve(grid.vertices.size());
    auto fixNormal = [](Vertex& pt) {
        const V3 n{pt.normal[0],pt.normal[1],pt.normal[2]};
        const auto unit = nok(n,n)>1e-12 ? bir(n) : V3{0,0,1};
        for (int c = 0; c < 3; ++c) pt.normal[c] = float(unit[c]);
    };
    for (const auto& v : grid.vertices) {
        Vertex pt{};
        for (int c = 0; c < 3; ++c) {
            pt.position[c] = float(centre[c]+v.p[c]*.001);
            pt.normal[c] = float(v.n[c]);
        }
        pt.uv = {float((v.p[0]+16)/32),float((v.p[1]+16)/32)};
        alpha.push_back(colour(pt,v,ctx));
        fixNormal(pt);
        out.vertices.push_back(pt);
    }
    std::unordered_map<uint64_t,uint32_t> cuts;
    auto crossEdge = [&](uint32_t a, uint32_t b) {
        if (a > b) std::swap(a,b);
        const auto key = (uint64_t(a)<<32)|b;
        const auto [it,fresh] = cuts.emplace(key,uint32_t(out.vertices.size()));
        if (!fresh) return it->second;
        const double t = (threshold-alpha[a])/(alpha[b]-alpha[a]);
        const auto& p = out.vertices[a];
        const auto& q = out.vertices[b];
        Vertex s;
        for (int c = 0; c < 3; ++c) {
            s.position[c] = float(ara(p.position[c],q.position[c],t));
            s.normal[c] = float(ara(p.normal[c],q.normal[c],t));
            s.colour[c] = float(ara(p.colour[c],q.colour[c],t));
        }
        for (int c = 0; c < 2; ++c) s.uv[c] = float(ara(p.uv[c],q.uv[c],t));
        s.roughness = float(ara(p.roughness,q.roughness,t));
        s.specular = float(ara(p.specular,q.specular,t));
        fixNormal(s);
        out.vertices.push_back(s);
        return it->second;
    };
    for (size_t f = 0; f < grid.indices.size(); f+=3) {
        uint32_t polygon[4];
        int n = 0;
        for (int k = 0; k < 3; ++k) {
            const uint32_t a = grid.indices[f+k], b = grid.indices[f+(k+1)%3];
            const bool inside = alpha[a] >= threshold;
            if (inside) polygon[n++] = a;
            if (inside != (alpha[b] >= threshold)) polygon[n++] = crossEdge(a,b);
        }
        for (int i = 2; i < n; ++i) {
            const auto a = polygon[0], b = polygon[i-1], c = polygon[i];
            const auto edge = [&](uint32_t j) {
                V3 e;
                for (int k = 0; k < 3; ++k) e[k] = out.vertices[j].position[k]-out.vertices[a].position[k];
                return e;
            };
            const V3 normal = vek(edge(b),edge(c));
            if (nok(normal,normal) > 0) out.indices.insert(out.indices.end(),{a,b,c});
        }
    }
    if (!out.indices.empty()) dst.push_back(std::move(out));
}
} // namespace
} // namespace nobody::eyes::lids

namespace nobody::eyes {
void addLids(Scene& scene, const Kafa& kafa, double age, bool left, const Don& don, const Sclera& white) {
    using namespace lids;
    const auto& centre = kafa.goz.at(left?"L":"R").merkez;
    const auto e = agEgri(kafa,left);
    const double side = left ? 1 : -1;
    LidContext ctx{age,side,e.ustOn.front()[0]*side,e.ustOn.back()[0]*side,don,white,{}};
    egriPaket(ctx,e);
    const auto w = weights(age);
    emitLining(scene,pinarAg(e,don),Skin,centre,ctx,colourPinar,.02);
    emitLining(scene,rafAg(e,don,1-w[2]),Skin,centre,ctx,colourRaf,.004);
    emitLining(scene,siviAg(e,don,.30+.06*w[1]+.16*w[3]),Eyes,centre,ctx,colourSivi,.01);
}
} // namespace nobody::eyes
