// Local surfaces from src/agiz/agiz.wgsl. The Vulkan mesh holds linear
// diffuse reflectance, a perturbed shading normal, perceptual roughness and
// dielectric F0. Lighting, reflections and visibility are evaluated in engine.
#include "oral.hpp"

namespace nobody::mouth {
namespace {
using std::abs;
using std::clamp;
using std::cos;
using std::exp;
using std::max;
using std::min;
using std::sin;
using std::sqrt;

struct Vec {
    float x, y, z;
    Vec operator*(Vec b) const { return {x * b.x, y * b.y, z * b.z}; }
    Vec operator*(float s) const { return {x * s, y * s, z * s}; }
    Vec operator+(Vec b) const { return {x + b.x, y + b.y, z + b.z}; }
    Vec operator+(float s) const { return {x + s, y + s, z + s}; }
    Vec operator-(Vec b) const { return {x - b.x, y - b.y, z - b.z}; }
    Vec& operator*=(Vec b) { return *this = *this * b; }
    Vec& operator*=(float s) { return *this = *this * s; }
};
constexpr Vec white{1, 1, 1}, up{0, 1, 0};
struct Surface {
    Vec A, n;
    float alpha, F0;
};
struct Point {
    Vec p, n;
    float jaw;
    Type type;
    std::span<const float, 4> e, f;
};

float dot(Vec a, Vec b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
Vec unit(Vec a, Vec fallback) {
    const float l2 = dot(a, a);
    return l2 > 1.e-20f ? a * (1.f / sqrt(l2)) : fallback;
}
Vec tangent(Vec v, Vec n) { return v - n * dot(v, n); }
float sq(float x) { return x * x; }
float fract(float x) { return x - std::floor(x); }
float saturate(float x) { return clamp(x, 0.f, 1.f); }
float smooth(float a, float b, float x) {
    const float t = saturate((x - a) / (b - a));
    return t * t * (3.f - 2.f * t);
}
float mix(float a, float b, float t) { return a * (1.f - t) + b * t; }
Vec mix(Vec a, Vec b, float t) { return a * (1.f - t) + b * t; }

// karma in src/cizici/temel.wgsl, then h3 in src/agiz/agiz.wgsl.
float h3(int x, int y, int z) {
    uint32_t h = (uint32_t(x) * 0x9E3779B1u) ^ (uint32_t(y) * 0x85EBCA77u + 0x27D4EB2Fu);
    h = ((h ^ (h >> 15)) * 0x2C1B3C6Du) ^ (uint32_t(z) * 0xC2B2AE3Du);
    h = (h ^ (h >> 13)) * 0x297A2D39u;
    return float(h & 0xffffffu) / 16777216.f;
}
struct NoiseCell {
    float a, b, c, d, e, f, g, h;
    Vec w, u;
    explicit NoiseCell(Vec p) {
        const int x = int(std::floor(p.x)), y = int(std::floor(p.y)), z = int(std::floor(p.z));
        w = p - Vec{float(x), float(y), float(z)};
        u = w * w * (white * 3.f - w * 2.f);
        a = h3(x, y, z);
        b = h3(x + 1, y, z);
        c = h3(x, y + 1, z);
        d = h3(x + 1, y + 1, z);
        e = h3(x, y, z + 1);
        f = h3(x + 1, y, z + 1);
        g = h3(x, y + 1, z + 1);
        h = h3(x + 1, y + 1, z + 1);
    }
    float value() const {
        return mix(mix(mix(a, b, u.x), mix(c, d, u.x), u.y), mix(mix(e, f, u.x), mix(g, h, u.x), u.y), u.z) -
               .5f;
    }
    Vec gradient(float scale) const {
        const Vec du = w * 6.f * (white - w);
        const float k4 = a - b - c + d, k5 = a - c - e + g, k6 = a - b - e + f,
                    k7 = b + c + e + h - a - d - f - g;
        return du * scale *
               Vec{b - a + k4 * u.y + k6 * u.z + k7 * u.y * u.z, c - a + k5 * u.z + k4 * u.x + k7 * u.z * u.x,
                   e - a + k6 * u.x + k5 * u.y + k7 * u.x * u.y};
    }
};
float gur(Vec p) { return NoiseCell(p).value(); }
float fbm(Vec p) { return 1.03f * gur(p) + .58f * gur(p * 2.3f + 7.1f); }
Vec egimi(Vec p, float scale) { return NoiseCell(p * scale).gradient(scale); }

// Surface inputs use the original millimetre-space positions, before jaw
// motion or ageing. Take a point sample (pixel footprint zero) and the
// resting expression (gGul zero) for a view-independent mesh.
Surface disi(const Point& v, const AgizKisi& k, double age) {
    const int no = int(v.e[2] + .5f), sira = no % 7, seed = int(k.tohum % 1000);
    const bool ust = no < 14, on = sira < 3;
    const float h = max(v.e[1], 0.f), olk = max(-v.e[1], 0.f), tac = v.f[1], u = h / tac;
    const float ic = v.f[0], xn = v.e[0], r1 = h3(no, 3, seed), r2 = h3(no, 8, seed);
    const Vec p = v.p + 20.f * r1;
    const float sari = float(k.sari), genc = saturate(1.f - 2.5f * sari), yip = saturate(1.6f * sari - .2f);
    Vec orta = mix({.635f, .555f, .435f}, {.560f, .428f, .292f}, sari) + Vec{.015f, .032f, .060f} * genc;
    Vec boyun = mix({.586f, .488f, .351f}, {.500f, .372f, .248f}, sari) + Vec{.012f, .028f, .050f} * genc;
    if (sira == 2) {
        orta = mix(orta, boyun, .07f);
        boyun *= Vec{.98f, .96f, .92f};
    }
    const auto w = ageWeights(age);
    const float gn = saturate(float(w[0]) + float(w[1])),
                gumShift = float(-1.1 * w[0] - .9 * w[1] + 1.9 * w[3]);
    const float bul = fbm(p * Vec{.5f, .22f, .5f});
    Vec A = mix(orta, boyun, smooth(ust ? .25f : .12f, ust ? 1.f : .80f, u + .35f * bul));
    if (on)
        A = mix(A, {.430f, .285f, .150f},
                (1.f - .75f * gn) * (ust ? .46f : .55f) * smooth(.45f, 1.02f, u + .3f * bul));
    const float tint = mix(r2, .5f, .7f * gn), r3 = mix(h3(no, 61, seed), .5f, .7f * gn);
    A *= Vec{1, .985f + .03f * tint, .89f + .18f * tint} * (.90f + .12f * mix(r1, .5f, .7f * gn));
    A *= 1.f + (.10f - .06f * gn) * bul;
    A *=
        mix({1.16f, 1.16f, 1.14f}, mix({1.22f, 1.23f, 1.20f}, {1.05f, 1.01f, .915f}, r3), .35f + .65f * yip) *
        1.008f * (sira == 2 ? Vec{.95f, .965f, .99f} : white);

    // Translucent incisal band, rounded enamel edge and exposed dentin.
    const float say = on ? 1.f : .35f;
    const float bant =
        say * smooth(1.55f + 1.3f * (.35f * bul), .25f, h) * (1.f - .8f * smooth(.25f, .8f, ic));
    const float yan = .18f * say * smooth(.72f, 1.f, abs(xn)) * smooth(1.f, .5f, u);
    const float cizgi = (1.f - .6f * gn) * gur({p.x * 2.4f, h * .5f, p.z * 2.4f});
    A *= 1.f + .012f * cizgi;
    const float mam = .5f - .5f * cos(xn * 9.6f + 1.5f * r2) + .3f * cizgi;
    const Vec mavi = mix({.520f, .488f, .420f}, {.446f, .394f, .318f}, sari);
    A = mix(A, mavi, clamp((ust ? .25f : .07f) * bant * (.75f + .7f * mam) + yan, 0.f, .85f));
    if (on)
        A *= 1.f + (ust ? -.07f : .07f) * smooth(1.3f, .2f, h) + .05f * exp(-sq((h - .10f) / .09f)) +
             .12f * smooth(.80f, .93f, abs(xn)) * smooth(1.f, .95f, abs(xn)) * smooth(.9f, .4f, u);
    A = mix(A, boyun * Vec{.80f, .64f, .46f},
            .42f * exp(-v.f[3] / .50f) * smooth(.55f, .9f, abs(xn)) * smooth(.3f, 1.6f, h));
    if (on && ust)
        A *= 1.f - .32f * smooth(.30f, .95f, ic);
    const float dl = float(k.dentin) * (ust ? .8f : 1.f) * (.75f + .6f * r2);
    if (on && dl > .02f && ic > .4f) {
        const float dentin = smooth(.98f - .55f * dl, 1.12f - .55f * dl, ic + .22f * gur(p * 1.7f));
        A = mix(A, Vec{.480f, .350f, .215f} * (.9f + .4f * gur(p * 5.f)), (ust ? .20f : .40f) * dentin);
    }

    // Exposed root, enamel clouding and the gum line.
    const float kok = smooth(-1.3f, .8f, h - tac + .6f * bul) * saturate(1.f + gumShift);
    A = mix(A, Vec{.450f, .315f, .175f} * (.9f + .3f * r2), .62f * kok);
    A *= 1.f - .04f * exp(-sq((h - tac) / .10f));
    if (ust)
        A *= mix(white * 1.02f, {.99f, .89f, .70f}, .10f * smooth(.40f, .95f, u));
    if (on) {
        const float m1 = gur(p * Vec{1.5f, .8f, 1.5f} + 9.f);
        A *= 1.f + (.04f * m1 + .05f * cizgi * m1) * (1.f - .6f * gn);
        A = mix(A, {.660f, .610f, .530f},
                (.13f - .09f * gn) * smooth(.10f, .40f, m1 + .4f * bul) * smooth(.85f, .5f, u));
        A = mix(A, {.430f, .250f, .095f},
                .52f * yip * smooth(.42f, .95f, abs(xn)) * smooth(.42f, .95f, u + .25f * bul));
    }
    const float dalga = .13f * sin(1.9f * v.p.x + .7f) + .09f * sin(4.3f * v.p.x + 2.f + sin(.8f * v.p.x));
    const float kiyi = v.f[2] + gumShift + dalga - h;
    A = mix(A, A * Vec{.94f, .80f, .56f}, (1.f - .7f * gn) * .55f * smooth(3.2f, .2f, kiyi)) *
        (1.f - (1.f - .6f * gn) * .34f * exp(-max(kiyi, 0.f) / .45f));
    A *= 1.f - (.30f - .12f * gn) * exp(-v.f[3] / .09f) * smooth(.45f, .9f, abs(xn)) * smooth(.5f, 1.8f, h);
    float leke = float(k.tas) * (smooth(1.7f, .1f, kiyi) * (!ust && on ? 1.8f : 1.f) +
                                 .8f * smooth(.8f, .1f, v.f[3]) * smooth(.25f, .7f, u));
    if (leke > .002f)
        leke *= smooth(-.12f, .42f, fbm(p * 1.1f + 4.f));
    A = mix(A, {.235f, .135f, .058f}, clamp(2.6f * leke, 0.f, .62f));
    if (on && h3(no, 21, seed) < float(k.catlak) / 12.f + .1f) {
        const float c =
            (r2 - .5f) * 3.4f + .5f * gur({h * .45f, r1 * 9.f, 0}) + .12f * gur({h * 2.6f, r1 * 5.f, 2});
        const float q = (xn * 3.6f - c) / .030f, cat = .42f * smooth(.1f, .7f, h) * smooth(1.05f, .8f, u);
        A *= white +
             (Vec{.24f, .10f, -.24f} * exp(-sq(q)) - Vec{.20f, .24f, .26f} * exp(-sq((q - 1.9f) / 1.2f))) *
                 cat;
    }
    float al = .074f, F0 = .056f;
    if (!on && ic > .05f) {
        A = mix(A, {.300f, .185f, .100f}, .62f * smooth(.66f, 1.f, olk + .35f * gur(p * 1.9f)));
        if (age > 45 && no == 5) {
            const float filling = smooth(.46f, .60f, ic + .22f * gur(p * .9f));
            A = mix(A, {.200f, .170f, .145f}, .65f * filling);
            F0 = mix(F0, .25f, filling);
            al = mix(al, .34f, filling);
        }
    }

    // Enamel striae, meniscus and the salivary film. At rest the jaw axes
    // coincide with the local head axes.
    const Vec bg =
        egimi(p, .55f) * .060f + egimi(p * Vec{1, ust ? .25f : .6f, 1} + 5.f, 1.5f) * (ust ? .20f : .17f);
    const float men = .95f * smooth(.42f, .05f, kiyi) * smooth(-.25f, 0.f, kiyi);
    const float q = h * (7.f + 4.f * u) + 1.2f * gur({p.x * .7f, h * .6f, r1 * 4.f});
    const float per = .012f * (1.f - .9f * gn) * cos(q * 6.2832f) * smooth(.15f, .5f, u) * (1.f - kok);
    Vec n = unit(v.n - tangent(bg, v.n) * (1.f + 2.f * kok) + up * (per + (ust ? -men : men)), v.n);
    al = mix(al + (ust ? .05f : .16f) * smooth(.02f, .30f, gur(p * Vec{.8f, 1.5f, .8f} + 11.f)), .26f,
             .8f * kok) *
             (1.f - .6f * men) +
         .08f * saturate(3.f * leke);
    const Vec sag = unit({v.n.z, 0, -v.n.x}, {1, 0, 0});
    const float tilt = ust ? max(-.1f, .75f * (u + .05f - .35f * r1)) : .7f * (.55f + .08f * r2 - u);
    n = unit(n + (sag * (.20f * xn * (no % 14 < 7 ? 1.f : -1.f)) + up * (tilt * smooth(0.f, 3.6f, h))) *
                     (1.f - smooth(0.f, .3f, ic)),
             v.n);
    F0 *= (.22f + 1.25f * h3(no, 47, 3)) * (sira != 1 && on && ust ? (sira == 2 ? .25f : .72f) : 1.f) *
          mix(.80f, 1.12f, smooth(-.75f, .45f, sin(h * (1.3f + 1.3f * r2) + 9.f * r1 + 2.5f * xn)));
    if (on || ust)
        F0 *= .32f;
    const float ince = exp(-v.f[3] / .55f) * (1.f - smooth(0.f, .3f, ic)) * smooth(.35f, 1.6f, h);
    A = mix(A, A * Vec{1.04f, .80f, .50f}, .70f * ince);
    A *= mix(white, {.81f, .812f, .865f}, float(w[1]));
    const float islak = h3(no, 83, 9);
    return {A, n, al * mix(1.f, .55f, islak), F0 * mix(.75f, 1.25f, islak)};
}

Surface eti(const Point& v, const AgizKisi& k) {
    const Vec p = v.p;
    const float d = v.e[1], b = fbm(p * .35f), ridge = exp(-sq(v.f[0]) / .55f);
    Vec A = mix({.455f, .268f, .236f}, {.392f, .182f, .164f}, smooth(.3f, 1.9f, d + .8f * b));
    A = mix(A, {.285f, .070f, .064f}, smooth(3.4f, 6.4f, d + 1.5f * b));
    A *= mix(.82f, 1.f, smooth(0, .55f, d)) * mix(.80f, 1.22f, ridge * smooth(4, 1, d));
    A = mix(A, {.255f, .048f, .050f},
            float(k.kizar) * smooth(1.3f, 0, d) * (.65f + .7f * smooth(1.6f, 0, v.f[0])));
    A *= 1.f + .22f * b;
    const float dm = abs(gur(p * Vec{.9f, .35f, .9f} + 3.f) + .12f * b);
    A = mix(A, {.215f, .030f, .038f}, .45f * smooth(.05f, 0, dm) * smooth(-.05f, .25f, -b) * smooth(3, 6, d));
    const float nk = smooth(.7f, 1.6f, d) * smooth(5, 3.5f, d);
    const Vec bg = egimi(p, .7f) * .07f + egimi(p, 1.9f) * .13f * (.4f + nk);
    const float ken = max(smooth(1, .15f, d), .8f * ridge * smooth(3, 1, d) * smooth(-.15f, .2f, b));
    const Vec n = unit(v.n - tangent(bg, v.n) + up * (.45f * ken * (v.jaw > .5f ? 1.f : -1.f)), v.n);
    return {A, n, mix(.085f, .060f, ken), mix(.060f, .150f, ken)};
}

// Droplets in tongue surface coordinates, at a zero pixel footprint.
float dilNokta(float x, float y) {
    const float gx = x / 1.05f, gy = y / .90f;
    const int i0 = int(std::floor(gx)), j0 = int(std::floor(gy));
    float n = 0.f;
    for (int j = j0 - 1; j <= j0 + 1; ++j) {
        for (int i = i0 - 1; i <= i0 + 1; ++i) {
            const float rz = h3(i, j, 33);
            if (fract(rz * 5.7f) < .38f)
                continue;
            const float dx = float(i) + .1f + .8f * h3(i, j, 31) - gx;
            const float dy = (float(j) + .1f + .8f * h3(i, j, 32) - gy) * 1.25f;
            const float width = .14f + .20f * rz * rz;
            const float l = sqrt(dx * dx + dy * dy) / width;
            n = max(n, exp(-3.2f * l * l) * (.4f + .6f * rz));
        }
    }
    return n;
}

Surface dili(const Point& v, const AgizKisi& k, double age) {
    const Vec q{v.f[0], v.f[1], v.e[2] * 3.f};
    const float t = v.e[1], x = v.e[0], xl = x + .02f;
    const float yala = smooth(.05f, .35f, v.f[3]) * smooth(.95f, .70f, v.f[3]);
    const float lob = (1.f - .9f * yala) * smooth(.52f, .90f, t) * smooth(0, .5f, v.e[2]);
    const Vec nl = unit(v.n + Vec{clamp(xl * 7.f, -1.f, 1.f) * 1.6f * (abs(xl) - .32f), 0, .35f} * lob, v.n);
    const float b = fbm(q * .28f), ust = smooth(0, .5f, v.e[2]) * smooth(1, .72f, abs(x));
    Vec A = mix({.340f, .122f, .128f}, {.378f, .176f, .178f}, ust);
    A *= 1.f + .34f * b;
    A *= white + Vec{.22f, .34f, .32f} * gur({q.x * 1.5f, q.y * 1.25f, 4});
    A *= mix(white, {.94f, .80f, .84f}, smooth(-.1f, .45f, fbm(q * .13f + 5.f)));
    const float pas = float(k.pas) * ust * smooth(.95f, .4f, t + .4f * b) *
                      (.55f + .9f * smooth(.75f, .2f, abs(x) + .3f * b));
    A = mix(A, {.460f, .275f, .265f}, clamp(.70f * pas, 0.f, .6f));

    Vec bg = egimi(q, .40f) * .16f + egimi(q + 3.f, 1.10f) * .17f;
    const float ox = q.x - .9f * sin(4.2f * t + .5f);
    // isikX() in the original's front view with the HEYKEL key on the left.
    constexpr float isik = -1.f;
    float bolge = exp(-sq(t - .84f) * 34.f - sq(x * isik - .40f) * 8.f) +
                  .10f * exp(-sq(t - .87f) * 60.f - sq(x * isik + .26f) * 22.f);
    float tepe = .35f;
    if (ust > 0) {
        // Jittered filiform and fungiform papillae and their normal gradient.
        const float gx = q.x / .50f, gy = q.y / .44f;
        const int i0 = int(std::floor(gx)), j0 = int(std::floor(gy));
        float en = 9.f, kim = 0.f, pap = 0.f, egx = 0.f, egy = 0.f;
        for (int j = j0 - 1; j <= j0 + 1; ++j) {
            for (int i = i0 - 1; i <= i0 + 1; ++i) {
                const float rx = h3(i, j, 1), ry = h3(i, j, 2);
                const float dx = float(i) + .05f + .9f * rx - gx, dy = float(j) + .05f + .9f * ry - gy;
                const float l = dx * dx + dy * dy, kk = h3(i, j, 5), sk = 5.5f + 5.f * rx;
                const float ek = exp(-l * sk) * (.35f + 1.1f * fract(kk * 7.3f));
                pap += ek;
                egx += ek * sk * dx;
                egy += ek * sk * dy;
                if (l < en) {
                    en = l;
                    kim = kk;
                }
            }
        }
        const float man = kim >= .965f ? smooth(.35f, .8f, t) : 0.f;
        A = mix(A, {.36f, .085f, .082f}, .5f * man * smooth(.12f, .03f, en));
        A = mix(A, A * .92f + Vec{.034f, .020f, .022f}, ust * clamp(.42f * pap - .10f, 0.f, .5f));
        A *= 1.f - .24f * ust * smooth(.80f, .20f, pap);
        bg = bg + Vec{egx, 0, egy} * .15f * ust;
        tepe = smooth(.40f, .62f, pap + .35f * fbm(q * .9f + 21.f));
        const float c1 = ox - 3.2f - 2.4f * sin(11.f * t), c2 = ox + 5.2f - .9f * sin(8.f * t + 2.f);
        A *= 1.f - .30f * ust *
                       (exp(-sq(c1) * 9.f) * smooth(.60f, .65f, t) * smooth(.76f, .7f, t) +
                        exp(-sq(c2) * 9.f) * smooth(.68f, .73f, t) * smooth(.84f, .79f, t));
        const float kol = abs(abs(ox) - max(0.f, .66f - t) * 20.f);
        const float oluk = (1.f - .8f * yala) *
                           max(exp(-sq(ox) * 1.3f) * (.20f + .24f * saturate(.5f + b)) *
                                   smooth(.985f, .90f, t) * smooth(.50f, .66f, t),
                               exp(-sq(kol) * 1.2f) * .42f * smooth(.50f, .58f, t) * smooth(.70f, .64f, t));
        A *= white - Vec{.80f, 1, .96f} * ust * max(oluk, .26f * exp(-sq(ox) * .35f) * smooth(.96f, .84f, t));
        A *= mix(white, {.80f, .70f, .78f}, smooth(.70f, .98f, abs(x)));
    }
    if (yala > 0) {
        const float cs = std::copysign(std::pow(min(abs(x), 1.f), 1.163f), x);
        const float sn = -sqrt(max(0.f, 1.f - cs * cs));
        A = mix(A, Vec{.475f, .188f, .182f} * (1.f + .22f * b), .9f * yala);
        A *= 1.f - yala * smooth(.35f, .10f, v.e[2]) *
                       (.30f * smooth(.15f, .60f, v.f[2]) * exp(-sq((sn + .50f) / .13f)) +
                        .06f * smooth(-.45f, -.75f, sn));
        const float kir = smooth(.10f, .34f, fbm({q.x * .55f, q.y * .8f, 7})) *
                          smooth(-.10f, .25f, fbm({q.x * 1.7f, q.y * 1.4f, 3}));
        bolge = mix(bolge, 5.f * kir * smooth(.45f, .70f, t), yala);
    }
    if (yala < 1) {
        const float bn = exp(-sq((t - .885f) / .05f)) + .40f * exp(-sq((t - .79f) / .055f));
        const float yanP = mix(.30f, 1.f, smooth(-.35f, .25f, x * isik)) * smooth(.80f, .55f, abs(x));
        bolge = mix(1.5f * dilNokta(q.x, q.y) * bn * yanP + .03f * bolge, bolge, yala);
        tepe = mix(1.f, tepe, yala);
    }
    const float ya = (1.f - .7f * yala) * smooth(.75f, 1.3f, float((age - 25.) / 50.));
    const Vec n = unit(nl - tangent(bg * (1.f - .45f * ya), nl), nl);
    const float F0 = .008f * yala + .036f * (1.f - .72f * ya) *
                                        (.10f + 1.35f * mix(tepe, .42f + .30f * tepe, ya) * bolge *
                                                    (.45f + 1.5f * smooth(-.25f, .35f, fbm(q * .55f + 2.f))));
    return {A, n, mix(.06f, .055f, ust) + .095f * ya + .02f * yala, F0};
}

Surface zari(const Point& v) {
    const Vec p = v.p;
    const float b = fbm(p * .22f);
    Vec A;
    if (v.type == damak)
        A = mix({.4f, .176f, .146f}, {.35f, .148f, .124f}, v.e[2]);
    else if (v.type == taban)
        A = {.325f, .112f, .100f};
    else if (v.type == membrane)
        A = mix({.265f, .096f, .101f}, {.150f, .044f, .044f}, smooth(2.5f, 12.f, v.e[0]));
    else
        A = {.365f, .166f, .140f};
    A *= 1.f + .3f * b;
    const float dm = v.type == membrane ? 1.f : abs(gur(p * Vec{.62f, .34f, .62f} + 1.f) + .12f * b);
    A = mix(A, {.21f, .028f, .034f},
            .17f * smooth(.07f, 0, dm) * smooth(-.02f, .28f, b) *
                smooth(.1f, .9f, v.e[2] + (v.type == damak ? 0.f : 1.f)));
    const bool throat = v.type == bogaz;
    const Vec bg = egimi(p, .45f) * (throat ? .42f : (v.type == membrane || abs(p.x) > 16 ? .30f : .16f)) +
                   egimi(p, 1.5f) * (throat ? .10f : (v.type == membrane ? .15f : .05f));
    return {A, unit(v.n - tangent(bg, v.n), v.n), throat ? .20f : (v.type == membrane ? .075f : .13f), .028f};
}
} // namespace

void setMaterial(Vertex& v, std::span<const float, 16> raw, const AgizKisi& k, double age) {
    const Point point{{raw[0], raw[1], raw[2]},
                      unit({v.normal[0], v.normal[1], v.normal[2]}, {0, 0, 1}),
                      raw[3],
                      static_cast<Type>(int(raw[7])),
                      raw.subspan<8, 4>(),
                      raw.subspan<12, 4>()};
    Surface surface;
    switch (point.type) {
    case dis:
        surface = disi(point, k, age);
        break;
    case et:
        surface = eti(point, k);
        break;
    case dil:
        surface = dili(point, k, age);
        break;
    default:
        surface = zari(point);
        break;
    }
    v.colour = {surface.A.x, surface.A.y, surface.A.z};
    v.normal = {surface.n.x, surface.n.y, surface.n.z};
    v.roughness = sqrt(surface.alpha);
    v.specular = surface.F0;
}
} // namespace nobody::mouth
