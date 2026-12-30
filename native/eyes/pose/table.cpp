// src/goz/kapak_oynat.ts, the non-reference ages of kurgu.
#include "internal.hpp"

namespace nobody::eyes::pose {
namespace {

using Columns = std::array<double,SUTUN>;
constexpr double DUZLE = 0.21;
constexpr double square(double a) { return a*a; }

// Match longitudes instead of pairing columns by ordinal. At a folded
// section multiple matches exist, so prefer the one nearest the column.
Columns esSutun(const Zemin& z) {
    Columns d{};
    for (int j = 0; j < SUTUN; ++j) {
        const double u = z.la[z.uo[j]];
        double best = 0;
        bool found = false;
        for (int i = 0; i+1 < SUTUN; ++i) {
            const double a = z.la[z.ao[i]], b = z.la[z.ao[i+1]];
            if (a == b || (a-u)*(b-u) > 0) continue;
            const double q = i + (u-a)/(b-a);
            if (!found || std::abs(q-j) < std::abs(best-j)) {
                best = q;
                found = true;
            }
        }
        if (found) d[j] = (best-j)*yum(0,5,j)*yum(0,8,SUTUN-1-j);
    }
    for (int pass = 0; pass < 8; ++pass) {
        const auto prev = d;
        for (int j = 1; j+1 < SUTUN; ++j)
            d[j] = (prev[j-1]+2*prev[j]+prev[j+1])/4;
    }
    return d;
}

// Weighted least-squares fit y = k0 + k1*x + k2*x*x. Keep the source's
// accumulation order in both the local edge fits and the global fold fit.
struct Quadratic {
    double s[5]{}, y[3]{};
    void add(double x, double v, double w) {
        for (int p = 0; p < 5; ++p) {
            s[p] += w;
            if (p < 3) y[p] += w*v;
            w *= x;
        }
    }
    bool solve(double& k0, double& k1, double& k2) const {
        const double d0 = s[2]*s[4]-s[3]*s[3];
        const double d1 = s[1]*s[4]-s[2]*s[3];
        const double d2 = s[1]*s[3]-s[2]*s[2];
        const double det = s[0]*d0-s[1]*d1+s[2]*d2;
        if (std::abs(det) < 1e-12) return false;
        const double e1 = s[0]*s[4]-s[2]*s[2];
        const double e2 = s[0]*s[3]-s[1]*s[2];
        const double g2 = s[0]*s[2]-s[1]*s[1];
        k0 = (y[0]*d0-y[1]*d1+y[2]*d2)/det;
        k1 = (-y[0]*d1+y[1]*e1-y[2]*e2)/det;
        k2 = (y[0]*d2-y[1]*e2+y[2]*g2)/det;
        return true;
    }
};

void smoothEdges(const Zemin& z, std::vector<float>& tablo) {
    for (int h = 0; h < 2; ++h) {
        const auto& edge = h ? z.ao : z.uo;
        const auto longitude = [&](int i) -> double { return z.la[edge[i]]; };
        for (int j = 0; j < SUTUN; ++j) {
            Quadratic fit;
            for (int i = 0; i < SUTUN; ++i) {
                const double x = (longitude(i)-longitude(j))/DUZLE;
                const double span = longitude(std::min(SUTUN-1,i+1))-longitude(std::max(0,i-1));
                fit.add(x,z.be[edge[i]],std::exp(-0.5*x*x)*std::abs(span));
            }
            double k0, k1, k2;
            if (fit.solve(k0,k1,k2)) {
                const double d = kis(k0-z.be[edge[j]],-0.08,0.08);
                tablo[tb(h,1,j)+3] = static_cast<float>(d*yum(8,18,j)*yum(5,14,SUTUN-1-j));
            }
        }
    }
}

// Find the first latitude peak in each section of the upper lid. For
// shallow folds, use a rise in thickness relative to the 1.5–3 mm band.
void fitFold(const Zemin& z, const std::vector<float>& t, Columns& kvj) {
    constexpr int H = 30, B = 19;
    struct Bin { double latitude{}, thickness{}, weight{}; };
    Bin bins[B][H]{};
    for (std::size_t i = 0; i < z.s.size(); ++i) {
        if (!z.ust[i] || z.icte[i] || z.s[i] <= 1.4 || z.s[i] >= 9) continue;
        const double u = z.u[i]/4;
        const int centre = static_cast<int>(std::floor(u+0.5));
        const int h = static_cast<int>(std::floor(z.s[i]/0.3));
        for (int b = std::max(0,centre-1); b <= std::min(B-1,centre+1); ++b) {
            const double w = std::exp(-square(u-b)*2);
            auto& bin = bins[b][h];
            bin.latitude += w*z.be[i];
            bin.thickness += w*t[i];
            bin.weight += w;
        }
    }
    std::array<double,B> c{}, f{};
    double sum = 0;
    int count = 0;
    for (int b = 3; b <= 16; ++b) {
        double peak = -9, distance = 0, tz = 0, tw = 0;
        for (int h = 5; h < H; ++h) {
            const auto& bin = bins[b][h];
            if (bin.weight < 0.3) continue;
            const double v = bin.latitude/bin.weight, k = bin.thickness/bin.weight;
            if (h < 10) { tz += k; ++tw; }
            else if (!c[b] && tw && k > tz/tw+0.6) c[b] = 0.3*(h+0.5);
            if (v > peak) { peak = v; distance = 0.3*(h+0.5); }
            else if (v < peak-0.03 && distance > 2.4) { c[b] = distance; break; }
        }
        if (c[b] > 0) { sum += c[b]; ++count; }
    }
    const double mean = count ? sum/count : 5;
    f.fill(mean);
    // A single robust arc prevents the crease from zigzagging between bins.
    if (count > 5) for (int pass = 0; pass < 3; ++pass) {
        Quadratic fit;
        for (int b = 0; b < B; ++b) {
            if (!c[b]) continue;
            fit.add((b-9.5)/6.5,c[b],1/(1+square((c[b]-f[b])/0.6)));
        }
        fit.s[4] += 0.15;
        double k0, k1, k2;
        if (!fit.solve(k0,k1,k2)) break;
        for (int b = 0; b < B; ++b) {
            const double x = kis((b-9.5)/6.5,-1.15,1.15);
            f[b] = kis(k0+k1*x+k2*x*x,0.65*mean,1.3*mean);
        }
    }
    for (int j = 0; j < SUTUN; ++j) {
        const double q = kis(j/4.0,0,B-1.001);
        const int i = static_cast<int>(q);
        kvj[j] = ara(f[i],f[i+1],q-i);
    }
}

// Beyond the two corners, adjacent vertices may follow opposite lids.
// Fade their influence by the distance to the other lid's skin.
void fitCornerWeights(const Zemin& z, std::vector<double>& sinir) {
    const auto n = z.s.size();
    double extent[2]{-99,-99};
    std::vector<V3> near[2][2];
    for (std::size_t i = 0; i < n; ++i) {
        if (!z.ust[i] || z.icte[i] || z.s[i] >= 0.4) continue;
        extent[0] = std::max(extent[0],z.P[3*i]);
        extent[1] = std::max(extent[1],-z.P[3*i]);
    }
    for (std::size_t i = 0; i < n; ++i) {
        if (z.icte[i] || z.s[i] >= 26) continue;
        const V3 p{z.P[3*i],z.P[3*i+1],z.P[3*i+2]};
        for (int c = 0; c < 2; ++c) {
            if ((c ? -p[0] : p[0]) > extent[c]-2)
                near[c][z.ust[i] ? 1 : 0].push_back(p);
        }
    }
    sinir.assign(n,1);
    for (std::size_t i = 0; i < n; ++i) {
        const double x = z.P[3*i], y = z.P[3*i+1], depth = z.P[3*i+2];
        const int c = x > 0 ? 0 : 1;
        const double xd = (c ? -x : x)-extent[c];
        if (xd < -1 || z.s[i] > 26) continue;
        const double g = c ? 6 : z.ust[i] ? 13 : 7;
        double closest = g*g;
        for (const auto& p : near[c][z.ust[i] ? 0 : 1]) {
            const double d = square(p[0]-x)+square(p[1]-y)+square(p[2]-depth);
            closest = std::min(closest,d);
        }
        sinir[i] = 1-(1-yum(0.2,g,std::sqrt(closest)))*yum(-1,0.9,xd)*yum(0.2,0.9,z.s[i]);
    }
}
} // namespace

void fitAge(const Zemin& z, const std::vector<float>& t, std::vector<float>& tablo,
            Columns& kvj, Columns& es, std::vector<double>& sinir) {
    smoothEdges(z,tablo);
    es = esSutun(z);
    fitFold(z,t,kvj);
    fitCornerWeights(z,sinir);
}
} // namespace nobody::eyes::pose
