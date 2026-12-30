// Procedural relief multipliers from src/agiz/dudakboya.wgsl. All distances
// and the texel footprint are in millimetres along the rest surface.
#include "lip_shader.hpp"

namespace nobody::mouth {
namespace {
using std::abs;
using std::exp;
using std::floor;
using std::max;
using std::min;
using std::sin;
using std::sqrt;

float kare(float x) { return x * x; }
float fract(float x) { return x - floor(x); }
float h1(float n) { return fract(sin(n * 127.1f + 3.7f) * 43758.547f); }
float mix(float a, float b, float t) { return (1.f - t) * a + t * b; }
float smooth(float a, float b, float x) {
    const float t = std::clamp((x - a) / (b - a), 0.f, 1.f);
    return t * t * (3.f - 2.f * t);
}

// The vertical creases fan out from the centre of the mouth. Both the
// younger and older profiles sample the same phase along this coordinate.
float lateral(float u0, float o, const LipColour& dbA) {
    return u0 + dbA.ciz[3] * o * (u0 - 27.5f) / 27.5f + .10f * sin(1.1f * o + .6f * u0) +
           .26f * sin(.9f * u0 + .7f) + .11f * sin(2.3f * u0 + 2.1f);
}

float oluk(float u0, float o, float t0, float sik, float uzun, float fp) {
    const float u = u0 + .16f * sin(1.3f * o + .7f * u0) + .05f * sin(4.1f * o + 2.f * u0) +
                    .05f * o * (u0 - 27.5f) / 9.f;
    const float i0 = floor(u / sik - .5f);
    float g = 0;
    for (int j = 0; j <= 1; ++j) {
        const float i = i0 + float(j), k = i + t0;
        const float en = max(.05f + .07f * h1(k + .31f), .6f * fp);
        const float x = (u - (i + .5f + .8f * (h1(k) - .5f)) * sik) / en;
        const float boy = uzun * (.45f + .75f * h1(k + .77f));
        g += (exp(-x * x) - .42f * exp(-kare(x - 2.1f) * .6f)) * (.30f + .70f * h1(k + .53f)) *
             smooth(boy, .6f * boy, o) * min(1.f, .09f / en + .3f);
    }
    return g;
}
} // namespace

float cizgi(float u0, float o, float alt, float sik, float uzun, float fp, const LipColour& dbA) {
    const float u = lateral(u0, o, dbA), i0 = floor(u / sik), aged = dbA.yakin[1];
    float g = 0, isi = 0;
    for (int j = -1; j <= 1; ++j) {
        const float i = i0 + float(j), t = i + 91.f * alt;
        const float m = (i + .5f + mix(.62f, .85f, aged) * (h1(t) - .5f) +
                         .9f * (h1(t + .91f) - .5f) * min(o / 6.f, 1.f)) *
                        sik;
        const float en = max(.06f + .10f * h1(t + .31f) * sik, .7f * fp);
        const float boy = uzun * (.35f + .9f * h1(t + .77f)), bas = uzun * .25f * h1(t + .13f);
        const float x = (u - m) / en, depth = h1(t + .53f);
        g = max(g, exp(-x * x) * mix(.42f + .32f * depth, .15f + .95f * kare(depth), aged) *
                       smooth(boy, .55f * boy, o) * smooth(bas - 1.2f, bas, o) * min(1.f, .10f / en + .35f));
        isi = max(isi, exp(-kare(x - 2.f)) * h1(t + .17f) * smooth(boy, .5f * boy, o));
    }
    return g - .30f * (1.f - aged) * isi;
}

// The younger lips also have short diagonal cracks between their ridges.
float catlak(float u0, float o, float alt, float sik, float H, float fp, const LipColour& dbA) {
    const float u = lateral(u0, o, dbA), i0 = floor(u / sik), yv = mix(.62f, 1.05f, smooth(.8f, 3.f, o));
    float g = 0, isi = 0;
    for (int j = -1; j <= 1; ++j) {
        const float i = i0 + float(j), t = i + 91.f * alt;
        const float ha = h1(t + .77f), he = h1(t + .31f);
        const float m =
            (i + .5f + .62f * (h1(t) - .5f) + .85f * (h1(t + .91f) - .5f) * min(o / 6.f, 1.f)) * sik;
        const float en = max(.06f + .10f * he * sik, .7f * fp) * (.75f + .10f * o * he);
        const float ka = min(1.f, .10f / en + .35f), x = (u - m) / en;
        const float bas = H * .62f * smooth(.45f, 1.f, h1(t + .13f));
        g = max(g, exp(-x * x) * (.42f + .40f * h1(t + .53f)) *
                       smooth(H * (.45f + .9f * ha), .75f * H * (.45f + .9f * ha), o) *
                       smooth(bas - 1.2f, bas, o) * ka * yv *
                       (.60f + .40f * sin((1.5f + 1.3f * ha) * o + 40.f * ha)));
        isi = max(isi,
                  exp(-kare(x - 2.f)) * h1(t + .17f) * ka * (.62f + .38f * sin((1.5f + ha) * o + 23.f * ha)));
    }
    const float c = floor(u / 1.7f), f = o / 1.15f + 3.1f * h1(c + 7.7f) + .35f * sin(2.6f * u + 5.f * h1(c));
    const float a = h1(c * 3.1f + floor(f) * 7.3f + 5.f), width = max(.09f, .8f * fp);
    const float y = (fract(f) - .5f) * 1.15f / width;
    const float capraz = exp(-y * y) * a * float(a >= .45f) * sin(3.1416f * fract(u / 1.7f)) *
                         smooth(1.2f, 2.6f, o) * smooth(H, .75f * H, o) * min(1.f, .10f / width + .35f);
    return .88f * g - .80f * isi * smooth(1.05f * H, .80f * H, o) * smooth(.3f, 1.8f, o) + .42f * capraz +
           .026f;
}

// Close detail on the original 58-year-old lip. Two groove scales and
// the nearest jittered cell determine the relief and local wet highlight.
float ince(float u, float o, float t, float alt, float fp, const LipColour& dbA) {
    const float y = dbA.yakin[0] * (1.f - smooth(.05f, .14f, fp)) * smooth(-2.6f, -.8f, o);
    const float ic = smooth(1.06f, .84f, t), dis = max(ic, dbA.yakin[1] * smooth(1.9f, 1.2f, t));
    if (y * dis < .01f)
        return 1.f;
    const float ob = max(0.f, o);
    const float z1 = oluk(u, ob, 91.f * alt, 2.3f, 9.f, fp);
    const float z2 = oluk(u + 13.f, ob, 91.f * alt + 17.f, .78f, 4.6f, fp);
    const float gx = u / .50f + .35f * sin(2.3f * o + .6f * u), gy = o / .46f + .30f * sin(1.9f * u);
    const float x0 = floor(gx - .5f), y0 = floor(gy - .5f);
    float a = 9.f, r = 0, ex = 0, ey = 0;
    for (int j = 0; j <= 1; ++j)
        for (int i = 0; i <= 1; ++i) {
            const float x = x0 + float(i), y1 = y0 + float(j), k = h1(x + 57.f * y1);
            const float dx = gx - x - .2f - .6f * k, dy = gy - y1 - .2f - .6f * h1(y1 + 31.f * x),
                        l = dx * dx + dy * dy;
            if (l < a) {
                a = l;
                r = k;
                ex = dx;
                ey = dy;
            }
        }
    const float kab = 1.f - smooth(.02f, .42f, a);
    const float pir = exp(-(kare(ex + .16f) + kare(ey + .14f)) * 42.f) * smooth(.35f, .9f, h1(9.f * r + 3.f));
    return max(.2f, mix(1.f,
                        (1.f - .52f * z1 * dis) * (1.f - .24f * z2 * ic) *
                            mix(1.f, .91f + .13f * kab + .34f * pir, ic),
                        y));
}

F3 yuzey(float u0, float o, float t, float alt, float fp, const LipColour& dbA) {
    const float guc = dbA.yakin[0] * (1.f - smooth(.07f, .15f, fp)) * smooth(-2.2f, -.4f, o);
    const float ic = smooth(1.10f, .86f, t), dis = max(ic, dbA.yakin[1] * smooth(1.75f, 1.15f, t));
    if (guc * dis < .01f)
        return {1, 1, 1};
    const float ob = max(o, 0.f);
    const float u = u0 + .34f * sin(.8f * u0 + 1.f) + .09f * sin(1.1f * o + .9f * u0) +
                    .028f * sin(3.7f * o + 2.3f * u0) + .13f * sin(2.1f * u0 + .4f) +
                    .045f * ob * (u0 - 27.5f) / 9.f;
    const float sik = mix(.74f, mix(.98f, 1.9f, dbA.yakin[1]), alt), i0 = floor(u / sik - .5f);
    float z = 0, ay = 0, ya = 9.f;
    for (int j = 0; j <= 1; ++j) {
        const float i = i0 + float(j), k = i + 91.f * alt + 7.f, g = h1(k + .53f), ha = h1(k);
        const float en = max(mix(.020f, .056f, g * g), .50f * fp);
        const float x =
            u - (i + .5f + .82f * (ha - .5f) + .8f * (fract(ha * 23.9f) - .5f) * min(ob / 6.f, 1.f)) * sik;
        const float boy = mix(6.f, 10.f, alt) * (.22f + .85f * fract(ha * 57.3f));
        const float bas = .45f * boy * smooth(.55f, 1.f, fract(g * 41.7f));
        const float v = (.12f + .88f * g * g) * smooth(boy, .5f * boy, ob) * smooth(bas - .9f, bas + .1f, ob);
        z += v * (exp(-kare(x / en)) + .13f * exp(-(x / (3.2f * en)) * (x / (3.f * en))));
        ay += v * exp(-kare((x - 2.3f * en) / en));
        ya = min(ya, abs(x));
    }

    // Cell boundaries use the difference between the nearest two distances.
    const float qx = u / .46f + .30f * sin(2.1f * o), qy = ob / .42f + .35f * sin(1.7f * u);
    const float x0 = floor(qx - .5f), y0 = floor(qy - .5f);
    float a = 9.f, b = 9.f, hk = 0, ex = 0, ey = 0;
    if (ic > 0) {
        for (int j = 0; j <= 1; ++j)
            for (int i = 0; i <= 1; ++i) {
                const float x = x0 + float(i), y = y0 + float(j), h = h1(x + 57.f * y + 300.f * alt);
                const float dx = qx - x - .22f - .56f * h, dy = qy - y - .22f - .56f * fract(h * 47.3f);
                const float l = dx * dx + dy * dy;
                if (l < a) {
                    b = a;
                    a = l;
                    hk = h;
                    ex = dx;
                    ey = dy;
                } else if (l < b)
                    b = l;
            }
    }
    const float ag = 1.f - smooth(.03f, .17f + 1.2f * fp, sqrt(b) - sqrt(a));
    const float bol = smooth(.25f, .75f, .5f + .5f * sin(.55f * u + 1.3f) * sin(.9f * o + .35f * u + 2.f));
    const float yas = smooth(.10f, .55f, ya) * smooth(.10f, .35f, t) * smooth(1.f, .7f, t);
    const float iu = u * 2.45f + .35f * sin(1.3f * o + .7f * u0), ih = h1(floor(iu) + 211.f * alt + 3.f);
    const float inc = exp(-kare((fract(iu) - .5f - .5f * (ih - .5f)) / max(.10f, 2.f * fp))) * ih *
                      smooth(.15f, .5f, t) * smooth(1.f, .75f, t) * smooth(.10f, .06f, fp);
    const float on = 1.f - .11f * bol * ag * ic - .20f * inc * ic;
    const float kizil = std::clamp((.50f * z * dis + .18f * bol * ag * ic) * mix(1.35f, 1.f, alt), 0.f, .9f);
    const float par = 1.f +
                      (.24f * yas * (.35f + 1.1f * hk) + .10f * ay) * (.35f + .65f * dbA.yakin[3]) * ic *
                          mix(1.25f, 1.f, alt) +
                      .12f * dbA.yakin[1] * ay * dis;
    float pir = 0;
    if (hk > .42f && ic > 0) {
        pir = smooth(.42f, .62f, hk) *
              exp(-kare((ey + .10f - .25f * ex * (hk - .7f)) / max(.1f, 1.1f * fp / .42f))) *
              smooth(.50f, .18f, abs(ex + .3f * (fract(hk * 91.7f) - .5f))) * (1.f - min(1.f, 1.4f * z)) *
              smooth(.08f, .25f, t) * smooth(.95f, .6f, t) * mix(.3f, 1.f, alt) *
              (.22f + .78f * exp(-kare((u0 - 21.f) / 10.f))) * dbA.yakin[3];
    }
    const float red = mix(1.f, on * (1.f - .52f * kizil) * par * .975f, guc);
    const float gb = mix(1.f, on * (1.f - kizil) * par * .975f, guc);
    return {(1.f + pir * .55f * guc) * red, (1.f + pir * .95f * guc) * gb, (1.f + pir * .90f * guc) * gb};
}
} // namespace nobody::mouth
