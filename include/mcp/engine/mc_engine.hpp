// Monte Carlo pricing engine.
#pragma once

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <stdexcept>
#include <thread>
#include <vector>

#include "mcp/engine/accumulator.hpp"
#include "mcp/engine/path_block.hpp"
#include "mcp/engine/path_generator.hpp"
#include "mcp/engine/run_blocks.hpp"
#include "mcp/models/model.hpp"
#include "mcp/payoffs/payoff.hpp"
#include "mcp/rng/normal_source.hpp"

namespace mcp {

struct McConfig {
    std::uint64_t n_paths = 1'000'000;
    std::uint64_t seed = 42;
    std::size_t n_steps = 1;        // time steps to maturity
    std::size_t block_size = 1024;  // paths per block
    unsigned n_threads = 0;         // 0 = std::thread::hardware_concurrency()
};

struct McResult {
    double price = 0.0;      // discounted sample mean
    double std_error = 0.0;  // discounted sample std dev / sqrt(n_paths)
    double ci_lo = 0.0;      // 95% confidence interval: price -/+ 1.96 std errors
    double ci_hi = 0.0;
    std::uint64_t n_paths = 0;
    double wall_seconds = 0.0;
    unsigned n_threads = 0;  // threads actually used
};

// 97.5% quantile of the standard normal.
inline constexpr double kZ95 = 1.959963984540054;

// Turns reduced statistics into a price and error bar.
inline McResult finalize(const BlockStats& s, double discount) {
    // A NaN sum means a model was given parameters it cannot simulate. Without
    // this, max(0, NaN) below would report it as price NaN, standard error 0.
    if (std::isnan(s.sum))
        throw std::domain_error("Monte Carlo sum is NaN: check the model parameters "
                                "(e.g. HestonQE needs sigma > 0 and kappa > 0, |rho| <= 1)");
    const double n = static_cast<double>(s.n);
    const double mean = s.sum / n;
    // Unbiased sample variance. Rounding can push it slightly below zero when
    // every payoff is identical (e.g. all zero), hence the clamp.
    const double var = std::max(0.0, (s.sum_sq - s.sum * mean) / (n - 1.0));

    McResult r;
    r.price = discount * mean;
    r.std_error = discount * std::sqrt(var / n);
    r.ci_lo = r.price - kZ95 * r.std_error;
    r.ci_hi = r.price + kZ95 * r.std_error;
    r.n_paths = s.n;
    return r;
}

// Prices `payoff` paid at `maturity` under `model`, drawing from `normals`
// (cfg.seed is not used: the source carries its own seed or scramble).
//
// For fixed (normals, n_paths, n_steps, block_size) and a fixed binary, price
// and std_error are bitwise identical for every n_threads.
template <Model M, Payoff P, rng::NormalSource S>
McResult price(const M& model, const P& payoff, double maturity, const McConfig& cfg,
               const S& normals) {
    if (cfg.n_paths < 2) throw std::invalid_argument("n_paths must be at least 2");
    if (cfg.n_steps < 1) throw std::invalid_argument("n_steps must be at least 1");
    if (cfg.block_size < 1) throw std::invalid_argument("block_size must be at least 1");
    if (!(maturity > 0.0)) throw std::invalid_argument("maturity must be positive");

    const auto start = std::chrono::steady_clock::now();

    unsigned n_threads = cfg.n_threads;
    if (n_threads == 0) n_threads = std::max(1u, std::thread::hardware_concurrency());

    const bool store_path = payoff.requires_path();
    const std::size_t n_stored = store_path ? cfg.n_steps + 1 : 1;

    const auto make_scratch = [&] {
        return PathBlock(cfg.block_size, M::n_factors, M::n_state, n_stored);
    };
    const auto block_fn = [&](PathBlock& blk, std::uint64_t first, std::size_t n) {
        const PathView paths = generate_paths(model, normals, maturity, cfg.n_steps,
                                              store_path, first, n, blk);
        const std::span<double> samples = blk.samples(n);
        payoff(paths, samples);
        return BlockStats::of(samples);
    };

    const std::vector<BlockStats> blocks = run_blocks<BlockStats>(
        cfg.n_paths, cfg.block_size, n_threads, make_scratch, block_fn);
    const BlockStats total = pairwise_reduce(std::span<const BlockStats>(blocks));

    McResult r = finalize(total, model.discount_factor(maturity));
    r.n_threads = n_threads;
    r.wall_seconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    return r;
}

// Default source: PhiloxNormal keyed by cfg.seed.
template <Model M, Payoff P>
McResult price(const M& model, const P& payoff, double maturity, const McConfig& cfg) {
    return price(model, payoff, maturity, cfg, rng::PhiloxNormal(cfg.seed));
}

}  // namespace mcp
