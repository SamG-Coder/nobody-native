#include "equilibrium.hpp"
#include "denetim.hpp"
#include "skin/half.hpp"

#include <atomic>
#include <future>

namespace nobody::tissue {
namespace {
constexpr int muscles = int(KASLAR.size());
constexpr int iterations = 400;
constexpr int refresh = 4;
constexpr int warmup = iterations * 2 / 5;

// coz.wgsl alanYaz packs its output into binary16 pairs, then alanOku
// expands them into a Float32Array. Keep the same rounding boundary.
float stored(float v) {
    const auto bits = skin::half(v);
    const int exp = (bits >> 10) & 31;
    if (exp == 31) throw std::runtime_error("Non-finite tissue equilibrium field");
    const int fraction = bits & 1023;
    const float magnitude = exp ? std::ldexp(float(1024 + fraction), exp - 25)
                                : std::ldexp(float(fraction), -24);
    return bits & 32768 ? -magnitude : magnitude;
}

void solveField(const YuzAg& ag, const Kafa& kafa, int index, F32& out) {
    const bool jaw = index >= muscles;
    const int channel = jaw ? muscles + index : 2 * index;
    const double angle = jaw ? CENE_ALAN[index - muscles] : 0;
    const auto springs = jaw ? agizCek(ag, ceneMat(angle), angle)
                             : cekKur(ag, KASLAR[index]);

    Denetim d(ag, kafa);
    if (!jaw) d.kasEk[channel] = d.kasEk[channel+1] = 1;
    const auto& full = d.adim(AYAR.h);
    F32 frame = full;
    std::fill(frame.begin() + KARE.alan, frame.end(), 0.f);

    // Basvuru.dur uses the original double-precision CPU reference VBD
    // solver. The browser performs the same sweeps at shader precision.
    // Apply the spring's full target, ramping only its stiffness.
    Basvuru z(ag);
    int sweep = 0;
    z.dur(iterations, [&](double) {
        sweep += refresh;
        const double r = std::min(1., double(sweep) / warmup);
        for (int j=KARE.kas; j<KARE.alan; j+=2)
            frame[j] = float(full[j] * r);
        const auto rotation = ceneMat(angle * r);
        for (int j=0; j<12; ++j) frame[KARE.cene+j] = float(rotation[j]);
        frame[KARE.tut+3] = float(r);
        d.hazirla(z, frame);
        for (int i=0; i<ag.n; ++i) {
            const int p = 4*i;
            if (springs[p+3] <= 0) continue;
            for (int a=0; a<3; ++a) z.tutH[p+a] = springs[p+a];
            z.tutH[p+3] = springs[p+3] * frame[KARE.tut+3];
        }
    }, refresh, 0.985, warmup);

    for (int i=0; i<ag.n; ++i) {
        const int p=4*i, o=3*i;
        const float k = springs[p+3];
        const float t = std::clamp((float(ag.X[o]) + 0.006f) / 0.012f, 0.f, 1.f);
        const float left = t*t*(3.f-2.f*t);
        for (int side=0; side<(jaw ? 1 : 2); ++side) {
            const float weight = jaw ? 1.f : (side ? 1.f-left : left);
            const size_t dest = ALAN_B * (size_t(channel + side) * ag.n + i);
            for (int a=0; a<3; ++a) {
                const float u = float(z.u[o+a]);
                const float displacement = u - (jaw ? float(z.bagU[o+a]) : 0.f);
                const float residual = k * (springs[p+a] - u);
                out[dest+a] = stored(weight * displacement);
                out[dest+4+a] = stored(weight * residual);
            }
            out[dest+3] = stored(weight * k);
        }
    }
}
}

F32 alanKur(const YuzAg& ag, const Kafa& kafa, const std::vector<int>& indices) {
    // Each solve has its own state. Assign each channel exactly once so the
    // worker writes only to its own non-overlapping part of the result.
    std::vector<int> jobs;
    for (int index : indices) {
        if (index < 0 || index >= muscles+3)
            throw std::out_of_range("Unknown tissue equilibrium field");
        if (std::find(jobs.begin(), jobs.end(), index) == jobs.end())
            jobs.push_back(index);
    }
    F32 result(size_t(ALAN_B) * ALAN_N * ag.n);
    std::atomic<size_t> next{0};
    auto solve = [&]() {
        for (;;) {
            const auto j = next.fetch_add(1, std::memory_order_relaxed);
            if (j >= jobs.size()) break;
            solveField(ag, kafa, jobs[j], result);
        }
    };
    std::vector<std::future<void>> workers;
    for (size_t w=1; w<std::min(size_t{4}, jobs.size()); ++w)
        workers.push_back(std::async(std::launch::async, solve));
    solve();
    for (auto& worker : workers) worker.get();
    return result;
}
}
