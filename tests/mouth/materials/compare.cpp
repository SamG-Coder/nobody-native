#include "mouth/lip_shader.hpp"
#include "skin/gpu.hpp"
#include "skin_shaders.hpp"
#include <iostream>

namespace {
using namespace nobody;
using namespace nobody::mouth;
using skin::load;
using Result = std::array<float, 8>;
using Row = std::array<float, 16>;

struct Report {
    std::array<double, 8> total{}, peak{};
    size_t count = 0;

    void add(const Result& cpu, const Result& gpu) {
        ++count;
        for (size_t j = 0; j < 8; ++j) {
            const double error = std::abs(double(cpu[j]) - gpu[j]);
            if (!std::isfinite(error))
                throw std::runtime_error("Nonfinite result in sample " + std::to_string(count));
            total[j] += error;
            peak[j] = std::max(peak[j], error);
        }
    }
    void show(std::string_view title, std::initializer_list<const char*> names) const {
        std::cout << title << " (" << count << " samples)\n";
        size_t j = 0;
        for (const char* name : names) {
            std::cout << "  " << name << "  mean abs " << total[j] / count << "  max abs " << peak[j] << '\n';
            ++j;
        }
    }
};

template <class T, class U>
auto dispatch(skin::Gpu& gpu, std::string_view entry, const std::vector<T>& data,
              const std::vector<U>& uniforms) {
    const auto output = gpu.buffer(data.size() * uniforms.size() * sizeof(Result));
    gpu.compute(entry, {{0, gpu.storage(data)}, {1, gpu.storage(uniforms)}, {2, output}},
                static_cast<uint32_t>((data.size() + 63) / 64), static_cast<uint32_t>(uniforms.size()));
    return gpu.read<Result>(output);
}

Report oralMaterials(skin::Gpu& gpu) {
    const auto ages = load<double>("ages.bin");
    const auto vertices = load<Row>("vertices.bin");
    const auto params = load<std::array<float, 20>>("params.bin");
    if (ages.size() != params.size())
        throw std::runtime_error("Age and parameter counts differ");
    const auto result = dispatch(gpu, "oracle", vertices, params);
    Report report;
    for (size_t i = 0; i < ages.size(); ++i) {
        // Use the exact f32 inputs from agizYas on both sides. This tests
        // setMaterial independently of the geometry and ageing transforms.
        const auto& a = params[i];
        AgizKisi k{};
        k.tohum = uint32_t(a[0]);
        k.sari = a[1];
        k.tas = a[2];
        k.dentin = a[3];
        k.pas = a[4];
        k.kizar = a[5];
        k.catlak = a[6];
        for (const auto& raw : vertices) {
            Vertex v;
            v.normal = {raw[4], raw[5], raw[6]};
            setMaterial(v, raw, k, ages[i]);
            const Result cpu{v.colour[0], v.colour[1], v.colour[2], v.roughness,
                             v.specular,  v.normal[0], v.normal[1], v.normal[2]};
            report.add(cpu, result.at(report.count));
        }
    }
    return report;
}

Report lipDetail(skin::Gpu& gpu) {
    // The sin-derived hash is sensitive to GPU range reduction and fused
    // arithmetic. Report the CPU helper differences separately.
    std::vector<std::array<float, 8>> samples;
    for (float alt : {0.f, 1.f})
        for (int j = -10; j <= 40; ++j)
            for (int i = 0; i <= 256; ++i)
                for (float fp : {.02f, .09f, .15f, .25f}) {
                    const float o = .25f * float(j);
                    samples.push_back({.43f * float(i) * .5f, o, o / 7.f, alt, fp, 0, 0, 0});
                }
    const auto params = load<std::array<F4, 11>>("lip-params.bin");
    const auto result = dispatch(gpu, "lips", samples, params);
    Report report;
    for (const auto& data : params) {
        LipColour k{};
        k.ciz = data[4];
        k.yakin = data[8];
        for (const auto& p : samples) {
            const float u = p[0], o = p[1], t = p[2], alt = p[3], fp = p[4], ob = std::max(o, 0.f);
            F3 y = yuzey(u, o, t, alt, fp, k);
            const Result cpu{ince(u, o, t, alt, fp, k),
                             y[0],
                             y[1],
                             y[2],
                             cizgi(u, ob, alt, k.ciz[1], k.ciz[2], fp, k),
                             catlak(u, ob, alt, k.ciz[1], k.ciz[2] * (alt ? 1.7f : 1.2f), fp, k),
                             0,
                             0};
            report.add(cpu, result.at(report.count));
        }
    }
    return report;
}
} // namespace

int main() try {
    nobody::skin::Gpu gpu;
    std::cout << gpu.deviceName() << '\n';
    const auto oral = oralMaterials(gpu);
    oral.show("Oral surfaces", {"red", "green", "blue", "roughness", "F0", "nx", "ny", "nz"});
    const auto lips = lipDetail(gpu);
    lips.show("Lip CPU helpers (diagnostic)", {"ince", "yuzey R", "yuzey G", "yuzey B", "cizgi", "catlak"});
    if (*std::max_element(oral.peak.begin(), oral.peak.end()) > 1e-4) {
        std::cerr << "Oral material error exceeded 1e-4\n";
        return 1;
    }
    return 0;
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 2;
}
