// Philox4x32-10 counter-based random number generator.
//
// Reference: Salmon, Moraes, Dror, Shaw, "Parallel Random Numbers: As Easy
// as 1, 2, 3" (SC'11). Standardised in C++26 as std::philox4x32.
//
// A counter-based RNG is a keyed bijection: output = f_key(counter). There is
// no state to advance, so "the 2 normals for dims (2k, 2k+1) of path i" is a
// pure function call. That is what makes results independent of thread count:
// no thread ever owns a stream.
#pragma once

#include <array>
#include <cstdint>

namespace mcp::rng {

using Counter = std::array<std::uint32_t, 4>;  // 128-bit counter
using Key = std::array<std::uint32_t, 2>;      // 64-bit key

namespace detail {

// Multipliers and Weyl key-schedule constants from the paper.
inline constexpr std::uint32_t kMul0 = 0xD2511F53u;
inline constexpr std::uint32_t kMul1 = 0xCD9E8D57u;
inline constexpr std::uint32_t kWeyl0 = 0x9E3779B9u;  // golden ratio
inline constexpr std::uint32_t kWeyl1 = 0xBB67AE85u;  // sqrt(3) - 1

// One round: two 32x32 -> 64 multiplies, the high halves are mixed with the
// neighbouring word and the round key, then the words are permuted.
constexpr Counter philox_round(const Counter& c, const Key& k) noexcept {
    const std::uint64_t p0 = static_cast<std::uint64_t>(kMul0) * c[0];
    const std::uint64_t p1 = static_cast<std::uint64_t>(kMul1) * c[2];
    const auto hi0 = static_cast<std::uint32_t>(p0 >> 32);
    const auto lo0 = static_cast<std::uint32_t>(p0);
    const auto hi1 = static_cast<std::uint32_t>(p1 >> 32);
    const auto lo1 = static_cast<std::uint32_t>(p1);
    return {hi1 ^ c[1] ^ k[0], lo1, hi0 ^ c[3] ^ k[1], lo0};
}

}  // namespace detail

// 10 rounds, with the key bumped by a Weyl sequence between rounds.
constexpr Counter philox4x32_10(Counter c, Key k) noexcept {
    for (int round = 0; round < 10; ++round) {
        if (round > 0) {
            k[0] += detail::kWeyl0;
            k[1] += detail::kWeyl1;
        }
        c = detail::philox_round(c, k);
    }
    return c;
}

// 64 random bits -> double strictly inside (0, 1).
// Keep the top 52 bits and centre the value in its bin:
//   u = (m + 0.5) * 2^-52,  m in [0, 2^52).
// Why 52 and not 53: m + 0.5 must be exact in a double (53-bit mantissa), so
// m can have at most 52 bits. With 53 bits the largest m would round up and
// give u == 1.0, where the inverse normal CDF is infinite.
// Properties: u is never 0 or 1, and both u and 1 - u are exactly
// representable, so the reflection u -> 1 - u is exact.
constexpr double to_open_unit(std::uint32_t lo, std::uint32_t hi) noexcept {
    const std::uint64_t bits = (static_cast<std::uint64_t>(hi) << 32) | lo;
    return (static_cast<double>(bits >> 12) + 0.5) * 0x1.0p-52;
}

}  // namespace mcp::rng
