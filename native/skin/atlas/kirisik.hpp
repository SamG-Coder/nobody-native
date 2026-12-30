#pragma once
#include "basta.hpp"

namespace nobody::skin {
// Original GPU records, before conversion to float32 for upload.
struct Kr {
    std::vector<std::array<double,12>> parca;
    std::vector<std::array<double,6>> ornek;
};
Kr kirisikKur(const BasYuz& yuz);
std::vector<std::array<double,12>> izKur(const BasYuz& yuz);
namespace wrinkles {
extern const std::vector<double> LEKE_ADAM;
std::vector<std::vector<double>> paintCurves();
}
inline const std::vector<double>& lekeAdam() { return wrinkles::LEKE_ADAM; }
} // namespace nobody::skin
