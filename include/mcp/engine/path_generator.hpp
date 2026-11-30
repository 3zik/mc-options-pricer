// Path generation for one block: normals -> model steps -> spot observations.
//
// Kept separate from the pricing engine because other consumers (the hedging
// simulator, the Python bindings) need paths without a pricing loop.
#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <span>

#include "mcp/engine/path_block.hpp"
#include "mcp/models/model.hpp"
#include "mcp/payoffs/payoff.hpp"
#include "mcp/rng/normal_source.hpp"

namespace mcp {

// Simulates paths [first_path, first_path + n) on a uniform grid of n_steps
// steps to `maturity`, into blk. Returns a view of the stored spots.
//
// Dimension numbering: step t, factor f uses dimension t * n_factors + f.
// A path's normals depend only on (seed, path index, dimension), never on
// which block or thread the path landed in.
template <Model M, rng::NormalSource S>
PathView generate_paths(const M& model, const S& normals, double maturity,
                        std::size_t n_steps, bool store_path, std::uint64_t first_path,
                        std::size_t n, PathBlock& blk) {
    const MutRows state = blk.state(n);
    const MutRows z = blk.z(n);
    const MutRows spot = blk.spot(n);
    const std::span<double> carry = blk.carry(n);

    const std::size_t n_factors = M::n_factors;
    const std::size_t total_dims = n_steps * n_factors;
    const double dt = maturity / static_cast<double>(n_steps);

    model.init(state);
    // S(0) itself, not spot(init state): exp(log(S0)) can differ from S0 in the last bit.
    if (store_path) std::ranges::fill(spot.row(0), model.spot0);

    std::size_t dim = 0;
    for (std::size_t t = 0; t < n_steps; ++t) {
        // Fill z.row(0..n_factors) with dimensions dim..dim + n_factors.
        // The source produces dimensions in pairs (2k, 2k+1). If a pair
        // straddles two steps, its second half waits in `carry`.
        std::size_t f = 0;
        if (dim % 2 == 1) {
            std::copy(carry.begin(), carry.end(), z.row(0).begin());
            ++f;
            ++dim;
        }
        while (f < n_factors) {
            const auto pair = static_cast<std::uint32_t>(dim / 2);
            if (f + 1 < n_factors) {  // both halves used in this step
                normals.fill_pair(first_path, pair, z.row(f), z.row(f + 1));
                f += 2;
                dim += 2;
            } else if (dim + 1 < total_dims) {  // second half used next step
                normals.fill_pair(first_path, pair, z.row(f), carry);
                f += 1;
                dim += 1;
            } else {  // very last dimension: don't compute an unused normal
                normals.fill(first_path, static_cast<std::uint32_t>(dim), z.row(f));
                f += 1;
                dim += 1;
            }
        }

        model.step(state, z, dt);
        if (store_path) model.spot(state, spot.row(t + 1));
    }
    if (!store_path) model.spot(state, spot.row(0));

    return PathView{spot, store_path ? n_steps + 1 : 1};
}

}  // namespace mcp
