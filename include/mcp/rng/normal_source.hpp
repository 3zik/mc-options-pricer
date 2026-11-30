// NormalSource: standard normals addressed by (path index, dimension).
//
// This is the same addressing a quasi-random sequence uses (point index,
// coordinate), so a Sobol source can replace PhiloxNormal later without the
// path generator changing.
#pragma once

#include <concepts>
#include <cstddef>
#include <cstdint>
#include <span>

#include "mcp/rng/inverse_normal.hpp"
#include "mcp/rng/philox.hpp"

namespace mcp::rng {

// A NormalSource fills z[i] with the normal for path (first_path + i).
//   fill(first_path, dim, z)             one dimension
//   fill_pair(first_path, pair, z0, z1)  dimensions 2*pair and 2*pair + 1
// Both must be pure functions of their arguments (no hidden state), and
// fill(p, 2k + h, .) must agree bitwise with half h of fill_pair(p, k, ., .).
template <class S>
concept NormalSource = requires(const S& s, std::uint64_t first_path, std::uint32_t d,
                                std::span<double> z) {
    { s.fill(first_path, d, z) } -> std::same_as<void>;
    { s.fill_pair(first_path, d, z, z) } -> std::same_as<void>;
};

// Stream tags occupy the last counter word. They separate independent uses of
// randomness that share a seed (e.g. path noise vs. a future RQMC scramble).
namespace stream {
inline constexpr std::uint32_t kPaths = 0;
}

// Philox keyed by the seed, counter = (path_lo, path_hi, dim / 2, stream).
// One Philox call yields 128 bits = two 52-bit uniforms = two normals, so
// dimensions 2k and 2k+1 share a call.
class PhiloxNormal {
public:
    explicit constexpr PhiloxNormal(std::uint64_t seed,
                                    std::uint32_t stream_tag = stream::kPaths) noexcept
        : key_{static_cast<std::uint32_t>(seed), static_cast<std::uint32_t>(seed >> 32)},
          stream_(stream_tag) {}

    void fill(std::uint64_t first_path, std::uint32_t dim, std::span<double> z) const noexcept {
        const std::uint32_t pair = dim / 2;
        const bool second = (dim % 2) != 0;
        for (std::size_t i = 0; i < z.size(); ++i) {
            const Counter r = block(first_path + i, pair);
            z[i] = inverse_normal_cdf(second ? to_open_unit(r[2], r[3])
                                             : to_open_unit(r[0], r[1]));
        }
    }

    void fill_pair(std::uint64_t first_path, std::uint32_t pair, std::span<double> z0,
                   std::span<double> z1) const noexcept {
        for (std::size_t i = 0; i < z0.size(); ++i) {
            const Counter r = block(first_path + i, pair);
            z0[i] = inverse_normal_cdf(to_open_unit(r[0], r[1]));
            z1[i] = inverse_normal_cdf(to_open_unit(r[2], r[3]));
        }
    }

private:
    Counter block(std::uint64_t path, std::uint32_t pair) const noexcept {
        return philox4x32_10({static_cast<std::uint32_t>(path),
                              static_cast<std::uint32_t>(path >> 32), pair, stream_},
                             key_);
    }

    Key key_;
    std::uint32_t stream_;
};

}  // namespace mcp::rng
