// Model concept: a risk-neutral dynamics that advances a whole block of paths
// one time step at a time.
#pragma once

#include <concepts>
#include <cstddef>
#include <span>

#include "mcp/util/rows.hpp"

namespace mcp {

// A Model declares
//   n_factors  normals consumed per path per step   (GBM 1, Heston 2)
//   n_state    state arrays per path                (GBM 1: log S; Heston 2)
// and provides
//   spot0                       S(0), stored exactly as path observation 0
//   init(state)               set every path to its time-0 state
//   step(state, z, dt)          advance every path by dt using z.row(f)
//   spot(state, out)            observable asset price for every path
//   discount_factor(maturity)   present value of 1 paid at maturity
template <class M>
concept Model = requires(const M& m, MutRows state, ConstRows z, double t,
                         std::span<double> out) {
    { M::n_factors } -> std::convertible_to<std::size_t>;
    { M::n_state } -> std::convertible_to<std::size_t>;
    { m.spot0 } -> std::convertible_to<double>;
    { m.init(state) } -> std::same_as<void>;
    { m.step(state, z, t) } -> std::same_as<void>;
    { m.spot(ConstRows(state), out) } -> std::same_as<void>;
    { m.discount_factor(t) } -> std::convertible_to<double>;
};

}  // namespace mcp
