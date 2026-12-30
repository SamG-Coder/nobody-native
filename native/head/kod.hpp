#pragma once

#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace nobody::head {

// src/kafes/kod.ts. Each stream keeps its own adaptive probabilities across
// successive layers. The same decoder is used for the age and skin tables.
class KodReader {
public:
    KodReader(std::vector<uint8_t> bytes, int contexts);
    int operator()(int context);

private:
    int bit(int index);
    std::vector<uint8_t> bytes_;
    std::vector<uint16_t> probabilities_;
    std::size_t next_ = 5;
    uint32_t range_ = 0xffffffffu;
    uint32_t code_ = 0;
};

inline KodReader kodOku(std::vector<uint8_t> bytes, int contexts) {
    return KodReader(std::move(bytes), contexts);
}

} // namespace nobody::head
