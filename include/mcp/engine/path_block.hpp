// PathBlock: all scratch memory one worker needs to simulate one block of
// paths. Constructed once per worker; nothing is allocated per block or per
// path. Every buffer is structure-of-arrays (see util/rows.hpp).
#pragma once

#include <cstddef>
#include <span>

#include "mcp/util/aligned_buffer.hpp"
#include "mcp/util/rows.hpp"

namespace mcp {

class PathBlock {
public:
    // capacity   paths per block
    // n_factors  normals per path per step
    // n_state    model state arrays per path
    // n_stored   spot observations kept per path (1 = terminal only)
    PathBlock(std::size_t capacity, std::size_t n_factors, std::size_t n_state,
              std::size_t n_stored)
        : capacity_(capacity),
          z_(capacity * n_factors),
          carry_(capacity),
          state_(capacity * n_state),
          spot_(capacity * n_stored),
          samples_(capacity),
          n_stored_(n_stored) {}

    std::size_t capacity() const noexcept { return capacity_; }
    std::size_t n_stored() const noexcept { return n_stored_; }

    // Views over the first n paths (n <= capacity).
    MutRows z(std::size_t n) noexcept { return {z_.data(), capacity_, n}; }
    MutRows state(std::size_t n) noexcept { return {state_.data(), capacity_, n}; }
    MutRows spot(std::size_t n) noexcept { return {spot_.data(), capacity_, n}; }
    std::span<double> carry(std::size_t n) noexcept { return {carry_.data(), n}; }
    std::span<double> samples(std::size_t n) noexcept { return {samples_.data(), n}; }

private:
    std::size_t capacity_;
    AlignedBuffer z_;        // n_factors rows: normals for the current step
    AlignedBuffer carry_;    // second half of a Philox pair, kept for the next step
    AlignedBuffer state_;    // n_state rows: model state
    AlignedBuffer spot_;     // n_stored rows: spot observations, time-major
    AlignedBuffer samples_;  // one payoff value per path
    std::size_t n_stored_;
};

}  // namespace mcp
