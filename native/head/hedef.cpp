// Port of src/kafes/hedef.ts. Work in mm, accumulating into Float32
// buffers at exactly the same points as the source.
#include "hedef.hpp"
#include "tables.hpp"

namespace nobody::head {

I32 katman(int n, const U32& q, int channels, int layer, KodReader& read) {
    // Directed adjacency from higher to lower index. Preserve duplicate edges
    // across faces and levels because they affect both predictors.
    U32 start(n + 1), neighbours(q.size());
    auto edges = [&](auto emit) {
        for (size_t i = 0; i < q.size(); ++i) {
            const auto a = q[i], b = q[(i & 3) == 3 ? i - 3 : i + 1];
            emit(std::max(a, b), std::min(a, b));
        }
    };
    edges([&](uint32_t higher, uint32_t) { ++start[higher + 1]; });
    for (int i = 0; i < n; ++i) start[i + 1] += start[i];
    auto cursor = start;
    edges([&](uint32_t higher, uint32_t lower) { neighbours[cursor[higher]++] = lower; });

    I32 result(n * channels), magnitude(n);
    for (int v = 0; v < n; ++v) {
        const uint32_t first = start[v], last = start[v + 1];
        double sum = 0;
        for (auto i = first; i < last; ++i) sum += magnitude[neighbours[i]];
        const double mean = last > first ? sum / (last - first) : 6;
        const int group = mean < 0.05 ? 0 : mean < 0.5 ? 1 : mean < 1.5 ? 2 :
                          mean < 4 ? 3 : mean < 10 ? 4 : mean < 25 ? 5 : mean < 70 ? 6 : 7;
        int total = 0;
        for (int e = 0; e < channels; ++e) {
            int prediction = 0;
            if (!(layer & 3) && last > first) {
                double value = 0;
                for (auto i = first; i < last; ++i) value += result[channels * neighbours[i] + e];
                // JS Math.round rounds exact half-integers towards +infinity.
                prediction = static_cast<int>(std::floor(value / (last - first) + 0.5));
            }
            const int residual = read(16 * layer + 8 * (e > 0) + group);
            result[channels * v + e] = prediction + residual;
            total += std::abs(residual);
        }
        magnitude[v] = channels > 1 ? static_cast<int>(total / 1.5) : 2 * total;
    }
    return result;
}

namespace {
constexpr double adim[] = {0.2, 0.15, 0.055, 0.07, 0.045};
constexpr double govdeAdim[] = {0.4, 0.3};
constexpr double kulakAdim[] = {0.2, 0.12, 0.09};
constexpr double cukurAdim[] = {0.2, 0.08};
constexpr double boyunAdim[] = {0.24, 0.26};

double yanakta(const F64& x, size_t v) {
    if (x[3*v + 2] < -10) return 0;
    const double a = (std::abs(x[3*v]) - 53) / 16, b = (x[3*v + 1] + 40) / 42;
    return std::clamp(1.6 - 1.6 * (a*a + b*b), 0.0, 1.0);
}

double omuzda(const F64& x, size_t v) {
    return yum(0, 12, std::abs(x[3*v]) - 42) * yum(0, 12, -114 - x[3*v + 1])
         * yum(0, 14, 34 - x[3*v + 2]);
}

double kapakta(double x, double y, const V3& m) {
    const double r = std::hypot((x - m[0]) / 17, (y - m[1] - 3) / 12);
    return yum(0, 0.3, 1.35 - r);
}

F32 scaled(const I32& q, double scale) {
    F32 result(q.size());
    for (size_t i = 0; i < q.size(); ++i) result[i] = static_cast<float>(scale * q[i]);
    return result;
}

void accumulate(F32& x, const I32& q, double scale) {
    for (size_t i = 0; i < q.size(); ++i) x[i] = static_cast<float>(x[i] + scale * q[i]);
}

void add(F32& x, const F32& y) {
    for (size_t i = 0; i < y.size(); ++i) x[i] += y[i];
}

F64 displaced(const F64& x, const F32& delta) {
    F64 result = x;
    for (size_t i = 0; i < result.size(); ++i) result[i] += delta[i];
    return result;
}

// The first-level normal follows the coarse head. At level two it must
// instead be computed after storing the displaced coordinates as floats.
F32 relief(const std::vector<Bolum>& d, const std::vector<F64>& xd, const F32& coarse) {
    auto shadow = kodOku(decode(tables::kafes_golge_tablo_GOLGE), 16);
    auto neck = kodOku(decode(tables::kafes_boyun_tablo_BOYUN), 32);
    F32 result(3 * d[0].n);
    auto apply = [&](KodReader& stream, int level, const F64& normals, double scale) {
        const I32 q = katman(d[level].n, d[level].q, 1, level, stream);
        for (size_t i = 0; i < result.size(); ++i)
            result[i] = static_cast<float>(result[i] + scale * q[i/3] * normals[i]);
    };
    const F64 n = normaller(d[0].n, d[0].q, displaced(xd[0], coarse));
    apply(shadow, 0, n, 0.08);
    apply(neck, 0, n, boyunAdim[0]);
    for (size_t level = 1; level < d.size(); ++level) {
        result = d[level].tasi(result);
        if (level == 1) {
            F32 y = d[1].tasi(coarse);
            for (size_t i = 0; i < y.size(); ++i) y[i] = static_cast<float>(y[i] + xd[1][i]);
            apply(neck, 1, normaller(d[1].n, d[1].q, y), boyunAdim[1]);
        }
    }
    return result;
}
} // namespace

std::pair<F32, F32> hedefKay(const Kafes& k, const std::vector<Bolum>& d,
                           const std::vector<F64>& xd, const std::function<bool(int)>& acik) {
    auto target = kodOku(decode(tables::kafes_hedef_tablo_HEDEF), 80);
    auto body = kodOku(decode(tables::kafes_govde_tablo_GOVDE), 32);
    auto layer = [&](int n, const U32& q, int channels, int i) {
        return scaled(katman(n, q, channels, i, target), adim[i]);
    };

    F32 base = layer(k.n, k.q, 3, 0);
    accumulate(base, katman(k.n, k.q, 3, 0, body), govdeAdim[0]);
    const auto& b1 = d[0];
    F32 coarse = b1.tasi(base), mask(b1.n);
    const F32 r = layer(b1.n, b1.q, 3, 1);
    for (size_t i = 0; i < r.size(); ++i)
        coarse[i] = static_cast<float>(coarse[i] + r[i] * (1 - yanakta(xd[0], i/3)));
    accumulate(coarse, katman(b1.n, b1.q, 3, 1, body), govdeAdim[1]);
    for (int v = 0; v < b1.n; ++v) mask[v] = acik(v) ? 1.f : 0.f;
    const F32 shadow = relief(d, xd, coarse);

    // Move wrinkles along surface normals. Keep the amount that can vary
    // with age separate from folds on lips, eyes, nostrils and ears.
    F32 height;
    for (size_t i = 1; i < d.size(); ++i) {
        coarse = d[i].tasi(coarse);
        mask = d[i].tasi(mask, 1);
        if (i > 1) height = d[i].tasi(height, 1);
        if (i > 2) continue;
        F32 e = layer(d[i].n, d[i].q, 1, static_cast<int>(i) + 1);
        for (size_t v = 0; v < e.size(); ++v)
            e[v] = static_cast<float>(e[v] * ((1 - yanakta(xd[i], v)) * (1 - omuzda(xd[i], v))));
        if (i == 1) height = std::move(e);
        else add(height, e);
    }
    F32 fine(coarse.size());
    if (d.size() == 1) return {std::move(coarse), std::move(fine)};
    const F64 x = displaced(xd.back(), coarse);
    const F64 normals = normaller(d.back().n, d.back().q, x);
    for (size_t v = 0; v < height.size(); ++v) {
        if (!height[v]) continue;
        for (size_t j = 3*v; j < 3*v + 3; ++j) {
            const double t = height[v] * normals[j];
            fine[j] = static_cast<float>(mask[v] * t);
            coarse[j] = static_cast<float>(coarse[j] + (1.0 - mask[v]) * t);
        }
    }

    // Blend toward a common radial direction across the eyelid fold.
    auto orbit = kodOku(decode(tables::kafes_cukur_tablo_CUKUR), 32);
    F32 c = scaled(katman(b1.n, b1.q, 1, 0, orbit), cukurAdim[0]);
    c = d[1].tasi(c, 1);
    add(c, scaled(katman(d[1].n, d[1].q, 1, 1, orbit), cukurAdim[1]));
    for (size_t i = 2; i < d.size(); ++i) c = d[i].tasi(c, 1);
    for (size_t v = 0; v < c.size(); ++v) {
        if (!c[v]) continue;
        const auto j = 3*v;
        const auto& m = GOZLER[x[j] > 0 ? 0 : 1];
        const V3 a{x[j] - m[0], x[j+1] - m[1], x[j+2] - m[2] + 24};
        const double l = hypot3(a[0], a[1], a[2]), w = kapakta(x[j], x[j+1], m);
        for (size_t e = 0; e < 3; ++e)
            coarse[j+e] = static_cast<float>(coarse[j+e] + c[v] * ((1-w)*normals[j+e] + w*a[e]/l));
    }
    if (d.size() == 3) {
        auto lids = kodOku(decode(tables::kafes_kapak_tablo_KAPAK), 16);
        F32 lid = scaled(katman(k.n, k.q, 3, 0, lids), 0.1);
        for (const auto& b : d) lid = b.tasi(lid);
        add(coarse, lid);
    }
    add(coarse, shadow);
    if (d.size() == 3) {
        // Rare corrections refer to the combined adjacency of every level.
        U32 quads = k.q;
        for (const auto& b : d) quads.insert(quads.end(), b.q.begin(), b.q.end());
        add(coarse, layer(d.back().n, quads, 3, 4));
        auto ears = kodOku(decode(tables::kafes_kulak_tablo_KULAK), 48);
        F32 y(3 * b1.n);
        for (int i = 0; i < 3; ++i) {
            if (i) y = d[i].tasi(y);
            accumulate(y, katman(d[i].n, d[i].q, 3, i, ears), kulakAdim[i]);
        }
        add(coarse, y);
    }
    return {std::move(coarse), std::move(fine)};
}

} // namespace nobody::head
