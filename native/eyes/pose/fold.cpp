// Closed-lid corner and crease shaping, src/goz/kapak_oynat.ts kapali58.
#include "internal.hpp"

namespace nobody::eyes::pose {
namespace {
using Rim = std::array<std::array<double,2>,SUTUN>;
constexpr double squared(double x) { return x*x; }
inline double distanceXY(double x,double y) { return boy({x,y,0}); }

// Height above the lash line, millimetres, sampled at tenths from the
// inner corner to the outer. The two eyes have distinct measured folds.
constexpr double KATY[2][4][11] = {
    { // R
        {2.6,3.5,4.5,5.5,6.4,6.8,6.6,6.0,5.0,3.7,2.6},
        {2.7,3.6,4.6,5.7,6.7,7.4,7.6,7.3,6.3,4.8,3.3},
        {2.8,3.8,5.0,6.0,6.7,7.1,7.2,6.8,6.0,4.7,3.4},
        {2.8,3.3,4.2,5.3,6.3,7.0,7.4,7.3,6.7,5.4,3.7}
    },{ // L
        {2.6,4.2,5.6,6.7,7.2,7.0,6.4,5.7,4.8,3.6,2.4},
        {2.6,3.5,4.8,6.1,7.2,7.65,7.6,7.2,6.6,5.7,4.6},
        {2.9,4.6,6.4,7.8,8.4,8.3,7.8,7.2,6.3,4.9,3.4},
        {2.4,3.6,5.6,7.3,8.3,8.6,8.6,8.1,6.9,5.0,3.0}
    }
};

double kirpik(const Rim& E,double x) {
    int j = 0;
    while (j < SUTUN-2 && E[j+1][0] < x) ++j;
    const double f = kis((x-E[j][0])/std::max(1e-3,E[j+1][0]-E[j][0]));
    return ara(E[j][1],E[j+1][1],f);
}

// Undo the small inverted fold immediately above the outer corner.
// Gauss-Seidel order matters here. Start from the last free vertex.
void relaxCorner(std::vector<double>& X, const Zemin& z,
                 const std::vector<uint32_t>& ozgur, double x0, double y0) {
    const auto& bas = z.T.bas;
    const auto& kom = z.T.kom;
    for (int pass = 0; pass < 80; ++pass) {
        for (std::size_t n = 0; n < ozgur.size(); ++n) {
            const auto i = ozgur[pass & 1 ? n : ozgur.size()-1-n];
            const auto v = 3*i;
            const double w = 0.6*(1-yum(2.2,4.2,distanceXY(X[v]-x0-0.2,X[v+1]-y0-0.7)));
            if (w <= 0) continue;
            double a = 0, b = 0, m = 0;
            for (auto q = bas[i]; q < bas[i+1]; ++q) {
                if (z.icte[kom[q]]) continue;
                a += X[3*kom[q]];
                b += X[3*kom[q]+1];
                ++m;
            }
            if (m) {
                X[v] += w*(a/m-X[v]);
                X[v+1] += w*(b/m-X[v+1]);
            }
        }
    }
}

// Local weighted least-squares plane through the skin surrounding the
// corner. Use projected edge lengths to compensate for mesh density.
struct Sample { double x,y,depth,area; };
double planeDepth(const std::vector<Sample>& points,double x,double y) {
    constexpr double S2 = 2*squared(2.6);
    double m=0, a=0, b=0, aa=0, ab=0, bb=0, z=0, az=0, bz=0;
    for (const auto& point : points) {
        const double p = point.x-x, q = point.y-y;
        const double w = point.area*std::exp(-(p*p+q*q)/S2), h = point.depth;
        m += w;
        a += w*p;
        b += w*q;
        aa += w*p*p;
        ab += w*p*q;
        bb += w*q*q;
        z += w*h;
        az += w*p*h;
        bz += w*q*h;
    }
    const double det = m*(aa*bb-ab*ab)-a*(a*bb-ab*b)+b*(a*ab-aa*b);
    if (std::abs(det) < 1e-9) return z/m;
    return (z*(aa*bb-ab*ab)-a*(az*bb-ab*bz)+b*(az*ab-aa*bz))/det;
}

void projectCorner(std::vector<double>& X, const Zemin& z, const Kurgu& k,
                   const Rim& E, double x0, double y0) {
    const auto& bas = z.T.bas;
    const auto& kom = z.T.kom;
    std::vector<Sample> points;
    for (const auto i : k.kal) {
        const auto v = 3*i;
        if (z.icte[i] || z.kenar[i] || z.s[i] <= 0.9 || distanceXY(X[v]-x0,X[v+1]-y0) >= 16) continue;
        double total = 0;
        for (auto q = bas[i]; q < bas[i+1]; ++q)
            total += distanceXY(X[3*kom[q]]-X[v],X[3*kom[q]+1]-X[v+1]);
        const auto count = bas[i+1]-bas[i];
        points.push_back({X[v], X[v+1], X[v+2], squared(total/(count ? count : 1))});
    }
    std::vector<double> Y(z.s.size());
    for (const auto i : k.kal) {
        if (z.icte[i]) continue;
        const double x = X[3*i], y = X[3*i+1], a = x-x0, b = y-y0;
        const double w = 1-yum(4,8.5,distanceXY(a*(a < 0 ? 1.15 : 0.9), b > 0 ? b : 1.25*b));
        if (w <= 0) continue;
        const double e = x <= x0 ? y-kirpik(E,x) : distanceXY(a,b);
        Y[i] = w*(planeDepth(points,x,y)-0.35*std::exp(-squared(e/0.5))-X[3*i+2]);
    }
    // Transfer the edge displacement to the lining and keep it behind
    // the fitted surface near the corner.
    for (const auto i : k.kal) {
        if (!z.icte[i]) continue;
        const auto& edge = z.ust[i] ? z.uo : z.ao;
        const double q = kis(z.u[i],0,SUTUN-1.001);
        const int j = static_cast<int>(q);
        const double x = X[3*i], y = X[3*i+1], s = -z.s[i];
        const double w = 1-yum(2,5,distanceXY(x-x0,y-y0));
        Y[i] = ara(Y[edge[j]],Y[edge[j+1]],q-j)*(1-yum(4,9,s));
        if (w > 0) {
            const double limit = planeDepth(points,x,y)-0.8-0.3*std::min(3.0,s)-X[3*i+2];
            if (Y[i] > limit) Y[i] = ara(Y[i],limit,w);
        }
    }
    for (const auto i : k.kal) X[3*i+2] += Y[i];
}
} // namespace

void closedFold(std::vector<double>& X, const Zemin& z, const Kurgu& k,
                const std::vector<uint32_t>& ozgur, const Rim& E, double age) {
    const auto kd = 3*z.uo[SUTUN-1];
    const double x0 = X[kd], y0 = X[kd+1];
    relaxCorner(X,z,ozgur,x0,y0);
    projectCorner(X,z,k,E,x0,y0);

    const double xa = E.front()[0], xb = E.back()[0];
    const auto& heights = KATY[k.yon > 0 ? 1 : 0][age < 16 ? 0 : age < 40 ? 1 : age <= 58 ? 2 : 3];
    const auto hq = [&](double q) {
        const double t = kis(q)*10;
        const int i = std::min(9,static_cast<int>(t));
        const double f = t-i, a = heights[std::max(0,i-1)], b = heights[i];
        const double c = heights[i+1], d = heights[std::min(10,i+2)];
        return b+0.5*f*(c-a+f*(2*a-5*b+4*c-d+f*(3*(b-c)+d-a)));
    };
    const auto rise = [&](double x) { return kirpik(E,x)+hq((x-xa)/(xb-xa)); };
    const double yb = rise(xb), slope = kis((yb-rise(xb-2))/2,-0.55,-0.15);
    const auto fold = [&](double x) { return x <= xb ? rise(x) : yb+slope*(x-xb); };
    const double end = age < 16 ? 4 : 7, strength = age < 16 ? 0.55 : age < 40 ? 0.8 : 1;
    const double width = age < 40 ? 1.35 : 1;
    for (const auto i : ozgur) {
        const auto v = 3*i;
        const double x = X[v];
        if (!z.ust[i] && x <= xb-1) continue;
        const double q = (x-xa)/(xb-xa), h = hq(q), e = fold(x+0.5)-fold(x-0.5);
        const double d = (X[v+1]-fold(x))/distanceXY(1,e);
        const double uc = yum(-0.06,0.1,q)*(1-yum(xb+0.5,xb+end,x));
        const double ic = yum(-0.02,0.14,q)*(1-yum(0.86,1,q));
        const double ir = yum(-0.05,0.55,q);
        const double ridge = (0.35+0.2*ir)*yum(-0.7,age < 40 ? 2 : 1.5,d)*(1-yum(2.5,8,d));
        const double groove = (0.18+(age < 40 ? 0.24 : 0.32)*ir)*std::exp(-squared((d+0.3)/width));
        const double g = strength*uc*(ridge-groove)+0.3*ic*std::exp(-squared((d+0.5*h)/(0.42*h)));
        const double scale = 1+g/boy({X[v],X[v+1],X[v+2]});
        for (int c = 0; c < 3; ++c) X[v+c] *= scale;
    }
}
} // namespace nobody::eyes::pose
