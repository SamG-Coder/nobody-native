#include "kod.hpp"
#include <stdexcept>
#include <utility>

namespace nobody::head {
namespace {
// 16 bits for the exponent and eight suffix contexts per exponent.
constexpr int contextSize = 16 + 16 * 8;
}

KodReader::KodReader(std::vector<uint8_t> bytes, int contexts)
    : bytes_(std::move(bytes)), probabilities_(contextSize * contexts, 1024) {
    if (bytes_.size() < 5) throw std::runtime_error("Incomplete range code");
    for (int i = 1; i < 5; ++i) code_ = (code_ << 8) | bytes_[i];
}

int KodReader::bit(int index) {
    auto& p = probabilities_[index];
    const uint32_t split = (range_ >> 11) * p;
    const int b = code_ >= split;
    if (b) {
        code_ -= split;
        range_ -= split;
        p -= p >> 4;
    } else {
        range_ = split;
        p += (2048 - p) >> 4;
    }
    while (range_ < 0x1000000u) {
        range_ <<= 8;
        code_ = (code_ << 8) | (next_ < bytes_.size() ? bytes_[next_++] : 0);
    }
    return b;
}

int KodReader::operator()(int context) {
    if (static_cast<std::size_t>(context) >= probabilities_.size() / contextSize)
        throw std::out_of_range("Range code context");
    const int offset = context * contextSize;
    int k = 0;
    while (bit(offset + k))
        if (++k == 16) throw std::runtime_error("Invalid range code exponent");
    int y = 1;
    for (int d = 0; d < k; ++d) {
        // Track the tree of the first three bits, then share the last slot.
        const int suffix = d < 3 ? y - 1 : 7;
        y = 2 * y + bit(offset + 16 + 8 * k + suffix);
    }
    --y;
    return (y & 1) ? -((y + 1) >> 1) : y >> 1;
}

} // namespace nobody::head
