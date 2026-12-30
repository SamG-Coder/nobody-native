// src/giysi/beden.ts and the body-field portion of cocuk_dik.ts.
// The neck/shoulder mesh and its hidden continuation form a single radial
// collision surface. Angular samples wrap in longitude only. All lengths are mm.
#include "giysi.hpp"
#include <algorithm>
#include <cmath>
#include <numbers>
#include <numeric>
#include <stdexcept>
#include <unordered_map>

namespace nobody::body {
namespace {
using std::abs;
using std::max;
using std::min;
using std::numbers::pi;
using Grid = std::vector<float>;
constexpr double tau = 2 * pi;
constexpr int cells = NP * NT;
constexpr V3 TASI{0, -59, -0.75};

// Neck and trunk as numbered by BOLGELER in sozlesme/kafa.ts.
constexpr uint8_t boyun = 15, govde = 22;

std::vector<uint32_t> connected(const Kafa& K, const std::vector<uint32_t>& faces) {
    const auto& pos = K.konum;
    const auto& area = K.bolge;
    if (faces.size() % 3 || pos.size() != area.size() * 3)
        throw std::invalid_argument("Inconsistent body mesh dimensions");
    std::vector<uint32_t> out;
    auto onBody = [&](uint32_t v) { return area.at(v) == boyun || area[v] == govde; };
    for (size_t i = 0; i < faces.size(); i += 3) {
        if (onBody(faces[i]) && onBody(faces[i+1]) && onBody(faces[i+2]))
            out.insert(out.end(), {faces[i],faces[i+1],faces[i+2]});
    }

    // Union the two copies along UV seams at 10 micrometre precision, then
    // keep only components connected to a trunk vertex. This excludes the
    // isolated patch under the chin that also carries the neck region ID.
    std::vector<int> parent(area.size(), -1);
    std::unordered_map<int64_t,int> welded;
    auto root = [&](int v) {
        while (parent[v] != v) v = parent[v] = parent[parent[v]];
        return v;
    };
    for (auto v : out) {
        if (parent[v] >= 0) continue;
        int64_t key = 0;
        for (int k = 0; k < 3; ++k)
            key = key * 65536 + int64_t(std::floor(1e5 * pos[3*v+k] + 0.5)) + 32768;
        parent[v] = welded.try_emplace(key, int(v)).first->second;
    }
    for (size_t i = 0; i < out.size(); i += 3) {
        int a = root(out[i]), b = root(out[i+1]), c = root(out[i+2]);
        parent[b] = parent[c] = a;
    }
    std::vector<uint8_t> trunk(area.size());
    for (auto v : out) if (area[v] == govde) trunk[root(v)] = 1;
    size_t n = 0;
    for (size_t i = 0; i < out.size(); i += 3) {
        if (!trunk[root(out[i])]) continue;
        for (int k = 0; k < 3; ++k) out[n++] = out[i+k];
    }
    out.resize(n);
    return out;
}

double kap(double x, double y, double z, double ax, double ay, double az,
           double bx, double by, double bz, double r) {
    bx -= ax; by -= ay; bz -= az;
    x -= ax; y -= ay; z -= az;
    const double t = std::clamp((x*bx + y*by + z*bz) / (bx*bx + by*by + bz*bz), 0., 1.);
    x -= t * bx; y -= t * by; z -= t * bz;
    return std::sqrt(x*x + y*y + z*z) - r;
}

double eli(double x, double y, double z, double a, double b, double c) {
    x /= a; y /= b; z /= c;
    double k = std::sqrt(x*x + y*y + z*z);
    x /= a; y /= b; z /= c;
    double g = std::sqrt(x*x + y*y + z*z);
    return g ? k * (k - 1) / g : -min({a,b,c});
}

double ek(double a, double b, double k) {
    const double h = max(0., k - abs(a - b)) / k;
    return min(a,b) - h*h*k/4;
}

double devam(double x, double y, double z) {
    x = abs(x);
    double d = eli(x, y+372, z+18, 178, 205, 96);
    d = ek(d, kap(x,y,z, 95,-206,-46, 186,-224,-36,40), 20);
    d = ek(d, kap(x,y,z, 193,-236,-32, 226,-470,-20,49), 24);
    d = ek(d, eli(x-76,y+312,z-34,88,72,42), 30);
    d = ek(d, eli(x-80,y+300,z+84,78,90,34), 30);
    return min(d, kap(x,y,z, 0,-200,-22, 0,-60,-4,44));
}

// Age 8 uses its own shoulder, chest and arm measurements and a rotated
// torso. TASI puts the smaller neck into the coordinate system of the map.
double cocukBeden(double x0, double y, double z0) {
    const double c = std::cos(2*pi/180), s = std::sin(2*pi/180);
    x0 -= TASI[0]; y -= TASI[1]; z0 -= TASI[2];
    const double neck = kap(x0,y,z0, 0,-148,-20, 0,-50,-4,33);
    const double z1 = z0 + 30, z = c*z1 - s*(x0 - 5) - 30;
    const double x = abs(c*(x0-5) + s*z1);
    double d = eli(x,y+288.7,z+19.3,116,160,79.3);
    d = ek(d, kap(x,y,z, 52,-133.8,-51.1, 100,-155,-34.1,45.5), 16);
    d = ek(d, kap(x,y,z, 129.4,-169.9,-16.3, 130.5,-350,-15.5,39.1), 18);
    d = ek(d, eli(x-50,y+231.8,z-21.1,60,58,30), 22);
    d = ek(d, eli(x-52,y+225.3,z+67,56,72,24), 22);
    return min(d, neck);
}

using Shape = double(*)(double,double,double);

Grid devamHarita(Shape shape) {
    constexpr int a = 73, b = 49;
    std::array<double, a*b> g;
    for (int j = 0; j < b; ++j) {
        for (int i = 0; i < a-1; ++i) {
            const double t = double(j)/(b-1)*pi, f = double(i)/(a-1)*tau - pi;
            const double x = std::sin(t)*std::sin(f), y = std::cos(t), z = std::sin(t)*std::cos(f);
            double r = 330;
            for (int k = 0; k < 24; ++k) {
                const double e = shape(MB[0]+r*x, MB[1]+r*y, MB[2]+r*z);
                r -= e * 1.05;
                if (abs(e) < 0.12 || r < 10) break;
            }
            g[j*a+i] = r;
        }
        g[j*a+a-1] = g[j*a];
    }
    Grid out(cells);
    for (int y = 0; y < NT; ++y) for (int x = 0; x < NP; ++x) {
        const double u = (x+0.5)/NP*(a-1), v = (y+0.5)/NT*(b-1);
        const int i = int(u), j = int(v), k = j*a+i;
        const double s = u-i, t = v-j;
        out[y*NP+x] = float((g[k]*(1-s) + g[k+1]*s)*(1-t) + (g[k+a]*(1-s) + g[k+a+1]*s)*t);
    }
    return out;
}

// Two forward/backward distance sweeps with a periodic horizontal boundary.
// Keep the same scan order and tie break as the TypeScript distance transform.
template<class Seed>
void uzaklik(Grid& d, Seed seed, std::vector<int>* nearest = nullptr) {
    for (int i = 0; i < cells; ++i) d[i] = seed(i) ? 0.f : 1.e4f;
    if (nearest) std::iota(nearest->begin(), nearest->end(), 0);
    auto relax = [&](int v, int c, int r, double length) {
        if (r < 0 || r >= NT) return;
        int q = r*NP + (c+NP)%NP;
        const double distance = d[q] + length;
        if (distance < d[v]) {
            d[v] = float(distance);
            if (nearest) (*nearest)[v] = (*nearest)[q];
        }
    };
    for (int pass = 0; pass < 2; ++pass) {
        for (int dir : {1,-1}) {
            for (int v = dir == 1 ? 0 : cells-1; v >= 0 && v < cells; v += dir) {
                if (d[v] == 0) continue;
                const int c = v % NP, r = v / NP;
                relax(v, c-dir, r,     1);
                relax(v, c,     r-dir, 1);
                relax(v, c-dir, r-dir, 1.414);
                relax(v, c+dir, r-dir, 1.414);
            }
        }
    }
}

Grid birlestir(const Grid& skin, const Grid& body) {
    constexpr double reach = 44;
    Grid outer(cells), inner(cells), radius(cells), temp(cells), out(4*cells);
    std::vector<int> nearest(cells);
    uzaklik(outer, [&](int i) { return skin[i] > 0; }, &nearest);
    uzaklik(inner, [&](int i) { return !skin[i]; });
    for (int i = 0; i < cells; ++i) {
        const double t = max(0., 1 - outer[i] / reach);
        const int q = nearest[i];
        const double delta = skin[q] ? double(skin[q])-body[q] : 0.;
        radius[i] = skin[i] ? skin[i] : float(body[i]+delta*t*t*(3-2*t));
    }
    const Grid original = radius;
    for (int iter = 0; iter < 14; ++iter) {
        for (int r = 0; r < NT; ++r) for (int c = 0; c < NP; ++c) {
            const int q = r*NP+c;
            if (inner[q] > 16 || outer[q] > reach+8) {
                temp[q] = radius[q];
                continue;
            }
            const int u = max(0,r-1)*NP+c, a = min(NT-1,r+1)*NP+c;
            const int right = r*NP + (c+1)%NP, left = r*NP + (c+NP-1)%NP;
            const double smooth = .2*(double(radius[q])+radius[u]+radius[a]+radius[right]+radius[left]);
            temp[q] = float(max(double(skin[q]),smooth));
        }
        radius.swap(temp);
    }
    for (int i = 0; i < cells; ++i) {
        const double t = std::clamp((inner[i]-2.)/9., 0., 1.);
        out[4*i] = inner[i] > 16 ? original[i] : radius[i];
        out[4*i+1] = skin[i] ? float(t*t*(3-2*t)) : 0.f;
    }
    uzaklik(outer, [&](int i) { return out[4*i+1] == 1; }, &nearest);
    for (int i = 0; i < cells; ++i) {
        const double t = max(0., 1 - outer[i]/70.);
        out[4*i+2] = float(nearest[i]);
        out[4*i+3] = out[4*nearest[i]+1] == 1 ? float(t*t*(3-2*t)) : 0.f;
    }
    return out;
}

// Rasterize the angular triangle footprint, then intersect each enclosed ray
// with the original 3D plane to retain the outermost actual skin distance.
Grid skinRadii(const Grid& pos, const std::vector<uint32_t>& faces) {
    Grid skin(cells);
    if (faces.size() % 3) throw std::invalid_argument("Incomplete body triangle");
    for (size_t i = 0; i < faces.size(); i += 3) {
        V3 x,y;
        std::array<double,9> Q;
        for (int k = 0; k < 3; ++k) {
            const size_t v = 3*size_t(faces[i+k]);
            const double a = 1000.*pos.at(v) - MB[0], b = 1000.*pos.at(v+1) - MB[1], c = 1000.*pos.at(v+2) - MB[2];
            Q[3*k] = a; Q[3*k+1] = b; Q[3*k+2] = c;
            x[k] = (std::atan2(a,c)+pi)/tau*NP - .5;
            y[k] = std::acos(b/std::sqrt(a*a+b*b+c*c))/pi*NT - .5;
            if (x[k]-x[0] > NP/2) x[k] -= NP;
            else if (x[0]-x[k] > NP/2) x[k] += NP;
        }
        const double ax = Q[3]-Q[0], ay = Q[4]-Q[1], az = Q[5]-Q[2];
        const double bx = Q[6]-Q[0], by = Q[7]-Q[1], bz = Q[8]-Q[2];
        const double nx = ay*bz-az*by, ny = az*bx-ax*bz, nz = ax*by-ay*bx;
        const double w = nx*Q[0] + ny*Q[1] + nz*Q[2];
        if (w <= 0) continue;
        const double d = (x[1]-x[0])*(y[2]-y[0]) - (y[1]-y[0])*(x[2]-x[0]);
        if (abs(d) < 1e-9) continue;
        const int r0 = max(0, int(std::ceil(min({y[0],y[1],y[2]}))));
        const int r1 = min(NT-1, int(std::floor(max({y[0],y[1],y[2]}))));
        const int c0 = int(std::ceil(min({x[0],x[1],x[2]})));
        const int c1 = int(std::floor(max({x[0],x[1],x[2]})));
        for (int r = r0; r <= r1; ++r) for (int c = c0; c <= c1; ++c) {
            const double u = ((x[1]-c)*(y[2]-r) - (y[1]-r)*(x[2]-c))/d;
            const double v = ((x[2]-c)*(y[0]-r) - (y[2]-r)*(x[0]-c))/d;
            if (u < -1e-6 || v < -1e-6 || u+v > 1+1e-6) continue;
            const double t = (r+.5)/NT*pi, f = (c+.5)/NP*tau - pi, s = std::sin(t);
            const double g = nx*s*std::sin(f) + ny*std::cos(t) + nz*s*std::cos(f);
            if (g <= 0) continue;
            const int o = r*NP + (c+NP)%NP;
            const double radius = w/g;
            if (radius > skin[o] && radius < 500) skin[o] = float(radius);
        }
    }
    return skin;
}

// Give the child's shirt clearance over the clavicle and shoulder blades.
void correctChild(Grid& h, const Beden& full) {
    constexpr int stride = 4*NP;
    const auto& w = full.devam;
    for (int i = 0; i < 4*cells; i += 4) {
        if (w[i+1] <= 0) continue;
        const double x = 8*min(1., 3*abs(std::cos(tau*((i/4)%NP)/NP)))-3;
        const double ramp = std::clamp((double(i/stride)/NT - .38)*18, 0., 1.);
        h[i] = float(max(double(h[i]), full.h[i]+x*ramp));
    }
    for (int i = stride; i < 4*cells; i += 4)
        if (!(w[i+1] > 0)) h[i] = float(max(double(h[i]), h[i-stride]-1.5));
}

Beden buildField(const Grid& pos, const std::vector<uint32_t>& faces,
                 const Beden* rest, Shape shape, const Beden* full) {
    const auto skin = skinRadii(pos,faces);
    Beden field;
    auto& h = field.h;
    auto& ext = field.devam;
    h.resize(4*cells);
    ext = rest ? rest->devam : birlestir(skin,devamHarita(shape));
    for (int i = 0; i < cells; ++i) {
        const double w = ext[4*i+1];
        const int e = int(ext[4*i+2]);
        const double r = ext[4*i] + (rest && skin[e] ? ext[4*i+3]*(double(skin[e])-rest->h[4*e]) : 0.);
        h[4*i] = float(skin[i] ? r + w*(skin[i]-r) : r);
    }
    if (full) correctChild(h,*full);

    // Outward gradient of |q| - radius(longitude, colatitude).
    for (int j = 0; j < NT; ++j) for (int i = 0; i < NP; ++i) {
        const int o = j*NP + i;
        const double r = h[4*o], a = h[4*(j*NP+(i+1)%NP)], b = h[4*(j*NP+(i+NP-1)%NP)];
        const double c = h[4*(min(NT-1,j+1)*NP+i)], e = h[4*(max(0,j-1)*NP+i)];
        const double t = (j+.5)/NT*pi, f = (i+.5)/NP*tau-pi;
        const double s = max(.02, std::sin(t)), ct = std::cos(t), sf = std::sin(f), cf = std::cos(f);
        const double gf = (a-b)*(NP/tau/2)/(r*s), gt = (c-e)*(NT/pi/2)/r;
        const double nx = s*sf-gf*cf-gt*ct*sf, ny = ct+gt*s, nz = s*cf+gf*sf-gt*ct*cf;
        const double length = std::sqrt(nx*nx+ny*ny+nz*nz);
        h[4*o+1] = float(nx/length);
        h[4*o+2] = float(ny/length);
        h[4*o+3] = float(nz/length);
    }
    return field;
}
} // namespace

std::vector<uint32_t> bedenUcgen(const Kafa& k) {
    return connected(k,k.ucgen);
}

Beden bedenKur(const Grid& konum, const std::vector<uint32_t>& faces, const Beden* dinlen) {
    return buildField(konum,faces,dinlen,devam,nullptr);
}

Beden cocukHarita(const Kafa& k8, const std::vector<uint32_t>& visible) {
    Grid pos = k8.konum;
    for (size_t i = 0; i < pos.size(); ++i) pos[i] = float(pos[i]+TASI[i%3]/1000);
    const auto full = bedenKur(pos,bedenUcgen(k8));
    return buildField(pos,connected(k8,visible),nullptr,cocukBeden,&full);
}

void yokla(const Beden& B, double x, double y, double z, std::array<double,4>& s) {
    x -= MB[0]; y -= MB[1]; z -= MB[2];
    const double r = std::sqrt(x*x+y*y+z*z);
    const double u = (std::atan2(x,z)+pi)/tau*NP - .5;
    const double v = std::clamp(std::acos(y/r)/pi*NT - .5, 0., NT-1.001);
    const int i = int(std::floor(u)), j = int(std::floor(v));
    const double a = u-i, b = v-j;
    const int o = 4*(j*NP+(i+NP)%NP), p = 4*(j*NP+(i+1)%NP);
    const int q = o+4*NP, t = p+4*NP;
    const double w0 = (1-a)*(1-b), w1 = a*(1-b), w2 = (1-a)*b, w3 = a*b;
    const auto& h = B.h;
    auto read = [&](int k) { return h[o+k]*w0 + h[p+k]*w1 + h[q+k]*w2 + h[t+k]*w3; };
    const double radius = read(0);
    double nx = read(1), ny = read(2), nz = read(3);
    const double l = 1/std::sqrt(nx*nx+ny*ny+nz*nz);
    nx *= l; ny *= l; nz *= l;
    s = {(r-radius)*((nx*x+ny*y+nz*z)/r), nx,ny,nz};
}
} // namespace nobody::body
