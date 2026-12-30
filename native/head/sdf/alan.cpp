#include "shapes.hpp"
#include "tube.hpp"

// The fitted profile curves, radius samples and ellipsoids are from
// src/yontu/adam.ts. Their composition follows alan.ts and kulak.ts.
namespace nobody::head::sdf {
thread_local int kip = 0;
double taban(double x, double y, double z, int kip);

struct Burun {
    Cizgi sirt{{
        {34, 95},
        {27, 97.2},
        {22, 97},
        {14, 105},
        {6, 112.6},
        {-3, 116.8},
        {-11, 120.8},
        {-16, 122.5}
    }};
    Cizgi en{{
        {34, 7},
        {27, 4.6},
        {22, 3.6},
        {14, 3.8},
        {6, 5.4},
        {-2, 4},
        {-9, 2.6},
        {-16, 2.4}
    }};
    Elips uc{{0, -18.4, 113.2}, {8.8, 9, 12.4}};
    Elips kubbe{{4.9, -17.6, 113.6}, {6.5, 7.2, 10}};
    Elips alt{{0, -24.4, 114.5}, {5.2, 4.6, 8}};
    Elips delik{{7.6, -26.3, 109.2}, {3.9, 7.5, 7.3}, {18, 0, 3}};
    Elips ic{{7, -20, 108}, {3, 6.4, 5}, {10, 0, 6}};
    Tube kol{{
        {0, -26.6, 117.5, 3.1},
        {0, -27.6, 112, 3},
        {0, -27.8, 107, 3.7},
        {0, -28, 101, 5.4}
    }, 7, 7};
    Tube kanat{{
        {8.5, -17, 113, 4.4},
        {12.8, -18.6, 108.8, 5.4},
        {15, -20.6, 102.8, 5.3},
        {14.7, -23, 98, 4.5},
        {12.5, -26, 95.5, 3.6}
    }, 9, 14};
    Tube kenar{{
        {8.6, -25.4, 115.4, 2.7},
        {12.3, -27.7, 109.8, 3},
        {14.5, -28.3, 103.8, 3},
        {13.6, -29, 98.8, 2.9},
        {10.8, -29.6, 97.2, 2.7}
    }, 9, 14};
    Tube dolgu{{
        {5, 10, 88, 2.5},
        {6, 3, 93, 3.6},
        {7.2, -5, 97, 5.2},
        {8.6, -12, 99.6, 7},
        {9.2, -17, 101, 6.8}
    }, 8, 16};
    double operator()(double x, double y, double z) {
        constexpr double dip = 17, q = 1, o0 = 110, o1 = 116;
        const double a = sirt(y);
        double s = smax((z - a) * 0.86, (x - en(y)) * 0.9 + (z - a) * 0.43, 10 * q);
        s = smax(s, -(y + dip), 14 * q);
        double t = smin(smin(uc(x, y, z), kubbe(x, y, z), 7 * q), alt(x, y, z), 4 * q);
        t = smin(t, smin(s, dolgu(x, y, z), 10 * q), 7 * q);
        t = smin(t, kol(x, y, z), 2.5 * q);
        const double k = smin(kanat(x, y, z), kenar(x, y, z), 10 * q);
        t = smin(t, k, (4 + 3 * gecis(o0, o1, z)) * q);
        return smax(t, -smin(delik(x, y, z), ic(x, y, z), 3 * q), 2.8 * q);
    }
};

struct Goz {
    Cizgi ust{{
        {14, 13.2},
        {16.4, 14.9},
        {18.4, 16.6},
        {21, 18},
        {24.5, 19.2},
        {29, 20.1},
        {32, 20.2},
        {36, 19.7},
        {40, 18.8},
        {43.8, 17.4},
        {47, 15.8},
        {51, 13.3}
    }};
    Cizgi alt{{
        {14, 16.6},
        {16.4, 14.9},
        {18.4, 13.9},
        {21, 13.3},
        {24.5, 12.6},
        {29, 11.8},
        {33, 11.5},
        {37, 12.1},
        {41, 13.2},
        {44.4, 14.6},
        {47, 15.8},
        {51, 18}
    }};
    Cizgi dibi{{
        {12, 82.5},
        {15, 81},
        {18, 79.6},
        {21, 78.7},
        {23.2, 78.3},
        {25.4, 76.8},
        {28.5, 73.4},
        {32, 72},
        {38, 72.6},
        {41, 73.8},
        {43.5, 74.7},
        {46, 75.4},
        {50, 76}
    }};
    // Fold and lid profiles share the x/y coordinates of their tubes.
    const std::vector<Sample> kivrim{
        {21, 20.5, 81.6, 1.6},
        {25, 23.6, 84, 2.2},
        {31, 25.4, 85.9, 2.7},
        {37, 24, 85.2, 3},
        {42.5, 20.4, 81.8, 3.3},
        {47, 17, 76.4, 3},
        {51.5, 13.8, 69.8, 1.7},
        {55, 12, 63, 0.3}
    };
    const std::vector<Sample> kenar{
        {36, 20.9, 86, 0.4},
        {39.5, 20.1, 84.5, 0.9},
        {43.2, 18.8, 82.2, 1.1},
        {46.6, 17, 78.6, 1.2},
        {49.4, 14.9, 75.2, 1.1},
        {52, 12.8, 72.6, 0.8},
        {54.6, 10.8, 70.2, 0.3}
    };
    Cizgi uk{kenar}, yk{kivrim};
    Tube kiv{kivrim, 8, 14}, rim{kenar, 8, 6};
    Tube torba{{
        {20, 9, 81.4, 1.1},
        {24, 5.6, 83.6, 2.2},
        {30, 3.6, 84.6, 2.8},
        {36, 4.6, 83.2, 2.1},
        {42, 7.4, 79.4, 1.4},
        {47, 11, 74, 0.7}
    }, 8, 7};

    double operator()(double x, double y, double z, double yuz) {
        if (x < 5 || x > 68 || y < -14 || y > 42 || z < 46) return yuz;
        constexpr double ex = 32.2, ey = 17, ez = 74.6, R = 11.6;
        constexpr double tx = 32, ty = 17, tz = 81.6, tr = 6.5;
        constexpr double d0 = 43, d1 = 50, pinar = 15.2;
        const double r = std::sqrt(square(x - ex) + square(y - ey) + square(z - ez));
        const double k2 = std::sqrt(square(x - tx) + square(y - ty) + square(z - tz)) - tr;
        double d = smin(yuz, smin(r - 12.78, k2, 5), 3);
        d = smin(d, torba(x, y, z), 7);
        const double s = 13.2 / std::max(6., r);
        const double Y = ey + (y - ey) * (1 + (s - 1) * (y > ey ? 0.25 : 0.9));
        const double X = ex + (x - ex) * (1 + (s - 1) * 0.3);
        const double yar = std::max(Y - ust(X), alt(X) - Y) * 0.93;
        const double dip = smin(r - (R - 0.9), z - dibi(x - 0.22 * square(y - pinar)), 1.2);
        d = smax(d, -std::max(yar, -dip), 0.7);
        d = smin(d, rim(x, y, z), 0.5 + 3 * gecis(-0.2, 2.5, y - uk(x)));
        return smin(d, kiv(x, y, z), 0.8 + 6 * gecis(-0.5, 5, y - yk(x)) + 4 * gecis(d0, d1, x));
    }
};

struct Agiz {
    Cizgi uy{{
        {0, -50.7},
        {3, -50.4},
        {6.5, -49.9},
        {11, -50.4},
        {16, -51.5},
        {21, -53.1},
        {26, -54.9},
        {29, -55.4}
    }};
    Cizgi ur{{
        {0, 2.9},
        {3, 2.75},
        {6.5, 2.7},
        {11, 2.3},
        {16, 1.85},
        {21, 1.35},
        {26, 0.85},
        {30, 0.4}
    }};
    Cizgi uz{{
        {0, 107},
        {5, 106.6},
        {10, 104.5},
        {16, 100.6},
        {22, 95.2},
        {26, 90.8},
        {30, 82}
    }};
    Cizgi ay{{
        {0, -58},
        {7, -57.7},
        {12, -57.5},
        {17, -57},
        {22, -56.3},
        {26, -55.7},
        {29, -55.6}
    }};
    Cizgi ar{{
        {0, 4.5},
        {7, 4.8},
        {12, 4.2},
        {17, 3.1},
        {22, 1.8},
        {26, 0.6},
        {30, 0.4}
    }};
    Cizgi az{{
        {0, 103.8},
        {4, 103.9},
        {8, 103.2},
        {12, 101.4},
        {17, 97.6},
        {22, 93.2},
        {26, 89.6},
        {30, 81}
    }};

    static double dudak(double y, double z, double yc, double ry, double on, double dik, double der) {
        const double rz = der * ry, a = (y - yc) / ry, b = (z - on + rz) / rz;
        const double k0 = std::sqrt(a * a + b * b);
        const double k1 = std::sqrt(a * a / (ry * ry) + b * b / (rz * rz));
        return k1 < 1e-6 ? -ry : k0 * (k0 - 1) / k1 * dik;
    }

    double operator()(double x, double y, double z, double yuz) const {
        if (x > 32 || y < -72 || y > -38 || z < 76) return yuz;
        const double dik = 1 / std::sqrt(1 + square(0.052 * x));
        const double son = 0.09 * square(std::max(0., x - 24));
        const double u = dudak(y, z, uy(x), std::max(0.4, ur(x)), uz(x), dik, 1.9) + son;
        const double a = dudak(y, z, ay(x), std::max(0.4, ar(x)), az(x), dik, 1.4) + son;
        return smin(yuz, smin(u, a, 0.5), 3.2 + 2.6 * gecis(4, 18, x));
    }
};

struct Kulak {
    const Triple O{77, 2, -5};
    const Triple V = unit({0.165, 0.955, -0.245});
    const Triple W = unit(cross(unit({0.62, 0.02, -0.785}), V));
    const Triple U = cross(V, W);
    Elips kaba{{5, 0, -5}, {22, 38, 20}};
    Elips levha{{3.6, 4.6, -1.9}, {20.2, 28, 4}};
    Elips sirt{{0.5, -0.5, -9}, {13.5, 19, 8.5}, {}, 13};
    Elips tragusKok{{-9, -6.8, 1.5}, {4.8, 6.6, 1.5}, {0, 28, 0}, 13};
    Elips antit{{5.4, -13.4, 2.6}, {4, 2.7, 2.6}, {0, 0, 24}, 13};
    Elips meme{{5.8, -24.2, 1.2}, {8.8, 11.2, 3.4}, {-6, 6, -10}, 13};
    Elips kok{{-2, -19, -2.6}, {7.5, 9.5, 4}, {0, -12, 0}, 13};
    Elips konka{{1.4, -6.6, 0.5}, {9.4, 8.6, 9.8}, {}, 13};
    Elips simba{{0.6, 8, 0}, {10.4, 5.4, 7.4}, {0, 0, 6}, 13};
    Elips birles{{7, 1.4, 0}, {5.2, 8, 7.6}, {}, 13};
    Elips agiz{{-5.6, -6.6, -6.6}, {3.7, 5.4, 5.4}, {0, 38, 6}, 13};
    Elips ucgen{{0.6, 20.8, 1.6}, {7.4, 3.6, 3.6}, {0, 0, 22}, 13};
    Elips centik{{-0.6, -15.4, 5}, {2.4, 4.2, 6}, {0, 0, 12}, 13};
    Tube heliks{{
        {-9.6, 5, 0.4, 2.2},
        {-10.8, 10.5, 1.8, 2.5},
        {-10, 18, 3, 2.7},
        {-5.6, 26, 4.6, 2.9},
        {1.8, 31.6, 5, 2.9},
        {10, 31.8, 4.2, 2.9},
        {17, 27.6, 3, 2.9},
        {20.4, 19.5, 1.8, 2.6},
        {20.9, 10, 1.3, 2.2},
        {19.6, 0, 1.3, 2},
        {17.2, -9, 1.9, 2.1},
        {14.2, -17, 2.5, 2.2},
        {11.4, -23, 2.4, 1.5}
    }, 6, 10};
    Tube arka{{
        {-2, 28, 1.6, 2},
        {3, 30, 1.6, 2.7},
        {10, 29.6, 1, 3.1},
        {16.6, 26, -0.3, 3.2},
        {18.9, 18.6, -0.8, 3.1},
        {19.1, 9.6, -1, 2.9},
        {17.7, 0, -0.8, 2.6},
        {15.3, -9, 0, 2.4},
        {12.2, -17, 1, 2}
    }, 4, 12};
    Tube koku{{
        {-9.6, 5, 0.4, 2.2},
        {-6.4, 2.2, -1.6, 2.3},
        {-1.8, 1, -4.4, 2.1},
        {3, 1.2, -7.2, 1.6}
    }, 6, 6};
    Tube anti{{
        {6.8, -13, 2.4, 2.6},
        {10.8, -8.4, 0.8, 3.1},
        {12.9, -1.5, 0.2, 3.7},
        {12.6, 6, 0.1, 4},
        {10.4, 13.6, 0.2, 4},
        {8.2, 20, 0.2, 3.2},
        {7.6, 26, 0, 2.4}
    }, 6, 6};
    Tube bacak{{
        {10.6, 14, 1.2, 2.6},
        {5, 15.6, 0.8, 2.3},
        {-1, 15.4, 0.2, 2},
        {-7, 14.6, -1, 1.6}
    }, 4, 6};
    Tube skafa{{
        {3.6, 27.6, 3.4, 1.6},
        {11.4, 26.6, 2.8, 2.1},
        {16.2, 20, 2, 2.3},
        {17.2, 10, 1.6, 2.2},
        {16.7, 0, 2.3, 1.6},
        {15.2, -8, 4, 0.8},
        {13, -14, 5.6, 0.2}
    }, 6, 6};
    Tube tragus{{
        {-10, 0.6, 0.6, 1.4},
        {-6.2, -3, 2, 1.9},
        {-3.6, -7, 2.6, 2.1},
        {-5, -11.2, 2.6, 2},
        {-9, -14, 1.4, 1.4}
    }, 6, 8};
    Tube delik{{
        {-6, -6.4, -7, 3},
        {-9.4, -5.8, -11, 2.9},
        {-11.4, -4.8, -15, 2.6},
        {-11.8, -4.2, -17.5, 2.5}
    }, 4, 6};

    double operator()(double x, double y, double z, double yuz) {
        constexpr double olcek = 1, t = 1 / olcek;
        const double X = x - O[0], Y = y - O[1], Z = z - O[2];
        if (X * X + Y * Y + Z * Z > 55 * 55) return yuz;
        const double u = (X * U[0] + Y * U[1] + Z * U[2]) * t;
        const double v = (X * V[0] + Y * V[1] + Z * V[2]) * t;
        const double w = (X * W[0] + Y * W[1] + Z * W[2]) * t;
        if (kaba(u, v, w) > 11) return yuz;

        double d = smin(levha(u, v, w), sirt(u, v, w), 6);
        d = smin(d, smin(meme(u, v, w), kok(u, v, w), 6), 5);
        d = smin(d, smin(anti(u, v, w), bacak(u, v, w), 4), 4);
        d = smin(d, antit(u, v, w), 3.5);
        d = smin(d, arka(u, v, w), 8);
        d = smax(d, -skafa(u, v, w), 3);
        d = smax(d, -ucgen(u, v, w), 3.5);
        d = smin(d, heliks(u, v, w), 3.4 + 5 * gecis(-0.5, 2, -w));
        d = smin(yuz * t, d, 2.5 + 4 * gecis(-14, 4, -u));
        d = smax(d, -smin(smin(konka(u, v, w), simba(u, v, w), 3), birles(u, v, w), 3), 2.6);
        d = smin(d, koku(u, v, w), 3);
        d = smax(d, -smin(agiz(u, v, w), delik(u, v, w), 3), 3.4);
        d = smin(d, smin(tragus(u, v, w), tragusKok(u, v, w), 3), 2.8);
        return smax(d, -centik(u, v, w), 3) * olcek;
    }
};

struct Alan {
    Burun burun;
    Goz goz;
    Agiz agiz;
    Kulak kulak;
    double operator()(double x, double y, double z) {
        double d = taban(x, y, z, kip);
        if (y < -225) d = smax(d, -(y + 249), 8);
        if (x > 140) d = smax(d, x - 172, 8);
        if (z > 40 && y > -75 && y < 60) {
            if (x < 28 && y < 42 && y > -42 && d > -14) d = smin(d, burun(x, y, z), 5);
            d = goz(x, y, z, d);
            d = agiz(x, y, z, d);
        }
        if (x > 50 && y > -50 && y < 50) d = kulak(x, y, z, d);
        return d;
    }
};
} // namespace nobody::head::sdf

namespace nobody::head {
void kipKur(int k) { sdf::kip = k; }

double alan(double x, double y, double z) {
    // Neighbour queries reuse the latest mode-1 sample's local derivatives.
    // Keep caches across all subdivision levels and isolate worker threads.
    static thread_local sdf::Alan field;
    return field(x, y, z);
}
} // namespace nobody::head
