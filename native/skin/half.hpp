#pragma once

#include <bit>
#include <concepts>
#include <cstdint>

namespace nobody::skin {
namespace detail {
// IEEE 754 round-to-nearest, ties-to-even. Converting a JS Number directly
// avoids double rounding in paths that do not first pass through Float32Array.
template<int Fraction, int Exponent, typename Bits>
constexpr uint16_t halfBits(Bits raw) noexcept {
    constexpr int maxExp = (1 << Exponent) - 1;
    constexpr Bits implicit = Bits{1} << Fraction;
    const auto sign = static_cast<uint16_t>((raw >> (Fraction + Exponent)) << 15);
    const int exp = static_cast<int>((raw >> Fraction) & maxExp);
    const Bits mantissa = raw & (implicit - 1);
    if (exp == maxExp) return static_cast<uint16_t>(sign | (mantissa ? 0x7e00 : 0x7c00));
    const int e = exp - (maxExp >> 1);
    if (e < -25) return sign;
    if (e > 15) return static_cast<uint16_t>(sign | 0x7c00);

    // At e=-14 the hidden bit occupies bit 10 of the half. Subnormals
    // share this exponent and shift the significand further to the right.
    const int shift = Fraction - 10 + (e < -14 ? -14 - e : 0);
    const Bits value = implicit | mantissa;
    const Bits halfway = Bits{1} << (shift - 1);
    const Bits rounded = (value + (halfway - 1) + ((value >> shift) & 1)) >> shift;
    const int base = e < -14 ? 0 : (e + 14) << 10;
    return static_cast<uint16_t>(sign | (base + rounded));
}
} // namespace detail

constexpr uint16_t half(float v) noexcept {
    return detail::halfBits<23, 8>(std::bit_cast<uint32_t>(v));
}
constexpr uint16_t half(double v) noexcept {
    return detail::halfBits<52, 11>(std::bit_cast<uint64_t>(v));
}
template<std::integral T>
constexpr uint16_t half(T v) noexcept { return half(static_cast<double>(v)); }
} // namespace nobody::skin
