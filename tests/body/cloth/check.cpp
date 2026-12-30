// Compare all typed arrays against the source at the same precision boundaries.
#include "body/kalip.hpp"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>

namespace {
namespace fs = std::filesystem;
fs::path root;
int failures = 0;
size_t compared = 0;

template<class T> std::vector<T> read(const std::string& name) {
    const auto file = root/name;
    const auto size = fs::file_size(file);
    std::vector<T> values(size/sizeof(T));
    if (size % sizeof(T) || !std::ifstream(file, std::ios::binary)
        .read(reinterpret_cast<char*>(values.data()), size))
        throw std::runtime_error("Invalid oracle file " + file.string());
    return values;
}

template<class T> void check(const std::string& name, const T& actual, double tolerance = 0) {
    const auto expected = read<typename T::value_type>(name);
    if (actual.size() != expected.size()) throw std::runtime_error(name + " length mismatch");
    compared += actual.size();
    size_t differences = 0, largestIndex = 0;
    double largest = 0;
    for (size_t i = 0; i < actual.size(); ++i) if (actual[i] != expected[i]) {
        ++differences;
        const double delta = std::abs(double(actual[i]) - expected[i]);
        if (!std::isfinite(delta) || delta > largest) {
            largestIndex = i;
            largest = delta;
        }
    }
    if (differences) {
        if (!std::isfinite(largest) || largest > tolerance) ++failures;
        std::cerr << name << ": " << differences << '/' << actual.size() << " differ, max "
                  << largest << " at " << largestIndex << ", expected " << expected[largestIndex]
                  << " actual " << actual[largestIndex] << " tolerance " << tolerance << '\n';
    }
}
} // namespace

int main(int argc, char** argv) {
    using namespace nobody;
    using namespace nobody::body;
    root = argc > 1 ? argv[1] : "build/cloth-oracle";
    for (bool child : {false,true}) {
        const Kalip pattern(child ? COCUK : TISORT, child ? uzakC : uzak);
        const std::string name = child ? "child." : "adult.";
        check(name + "yol", pattern.yol);
        // V8 and MSVC have slightly different double trig results at the
        // centreline of the initial pattern. Settled points must match exactly.
        if (!child) check("initial", ilkYer(TISORT, pattern), 1e-11);
        for (int st : {4,2,1}) for (int es : {0,1}) {
            const auto constraints = pattern.kisit(st, es);
            const auto prefix = name + std::to_string(st) + "." + std::to_string(es) + ".";
            check(prefix + "ij", constraints.ij);
            check(prefix + "boy", constraints.boy);
            check(prefix + "k", constraints.k);
            check(prefix + "kb", constraints.kb);
        }
    }
    Kafa k;
    k.konum = read<float>("adult.konum");
    k.ucgen = read<uint32_t>("ucgen");
    k.bolge = read<uint8_t>("bolge");
    const auto adult = dik(k);
    check("bodyTriangles", adult.ucgen);
    check("visible", gorunenDeri(k,adult.P));
    check("adult.h", adult.beden.h);
    check("adult.devam", adult.beden.devam);
    check("adult.P", adult.P);
    check("sweater.P", dik(KAZAK, k).P);
    k.konum = read<float>("child.konum");
    const auto child = cocukHarita(k, read<uint32_t>("visible"));
    check("child.h", child.h);
    check("child.devam", child.devam);
    check("child.P", oturtChild(child));
    std::cout << compared << " field, pattern and cloth values checked, "
              << failures << " arrays outside tolerance\n";
    return failures ? 1 : 0;
}
