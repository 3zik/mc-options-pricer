// Payoff concept and the view of simulated paths that payoffs read.
#pragma once

#include <concepts>
#include <cstddef>
#include <span>

#include "mcp/util/rows.hpp"

namespace mcp {

// Spot prices for one block of paths, time-major: at(t)[i] is path i at
// observation t. If the payoff asked for the full path there are n_steps + 1
// observations (t = 0 is S(0)); otherwise there is only the terminal one.
struct PathView {
    ConstRows spot;
    std::size_t n_times = 0;

    std::size_t n_paths() const noexcept { return spot.size; }
    std::span<const double> at(std::size_t t) const noexcept { return spot.row(t); }
    std::span<const double> terminal() const noexcept { return spot.row(n_times - 1); }
};

// A Payoff maps a block of paths to one undiscounted cashflow per path.
// It works on a whole block so that the call (static or virtual) happens once
// per ~1000 paths and the loop over paths lives inside the payoff.
//   requires_path()   true if it needs every observation, false if terminal only
//   operator()(v, out) writes out[i] for i < v.n_paths()
template <class P>
concept Payoff = requires(const P& p, PathView v, std::span<double> out) {
    { p.requires_path() } -> std::convertible_to<bool>;
    { p(v, out) } -> std::same_as<void>;
};

}  // namespace mcp
