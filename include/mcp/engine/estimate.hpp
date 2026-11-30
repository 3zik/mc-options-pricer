// Multi-leg estimator: one driver for antithetic variates, control variates
// and common-random-number bumps.
//
// Per path i the sample is
//   Y_i = sum_k w_k * payoff(path i simulated under leg k's model, with +Z or -Z)
// and every leg of path i is evaluated inside the same block from the same
// normals. So an antithetic pair (or a bump pair) can never be split across
// blocks or threads, and the result is bitwise identical at any thread count,
// exactly like price().
//
//   antithetic   legs {model, 1/2, +Z}, {model, 1/2, -Z}
//   delta bump   legs {S0 + h, +1/(2h)}, {S0 - h, -1/(2h)}
//   control      one leg, plus a second payoff X with known mean
#pragma once

#include <algorithm>
#include <chrono>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <stdexcept>
#include <thread>
#include <vector>

#include "mcp/engine/mc_engine.hpp"

namespace mcp {

// Sufficient statistics for a sample Y and (optionally) a control X.
struct CvStats {
    std::uint64_t n = 0;
    double sy = 0.0, syy = 0.0;
    double sx = 0.0, sxx = 0.0, sxy = 0.0;

    // x is empty when there is no control. Summed in path order.
    static CvStats of(std::span<const double> y, std::span<const double> x) noexcept {
        CvStats s;
        s.n = y.size();
        for (const double v : y) {
            s.sy += v;
            s.syy += v * v;
        }
        for (std::size_t i = 0; i < x.size(); ++i) {
            s.sx += x[i];
            s.sxx += x[i] * x[i];
            s.sxy += x[i] * y[i];
        }
        return s;
    }

    friend CvStats merge(const CvStats& a, const CvStats& b) noexcept {
        return {a.n + b.n,     a.sy + b.sy,   a.syy + b.syy,
                a.sx + b.sx,   a.sxx + b.sxx, a.sxy + b.sxy};
    }
};

template <Model M>
struct Leg {
    M model;
    double weight = 1.0;
    bool negate = false;  // simulate with -Z (leg 0 must use +Z)
};

struct NoControl {};

template <Payoff C>
struct Control {
    C payoff;
    double mean;  // E[control payoff], undiscounted, known in closed form
    // 0: beta from the pricing sample (biased O(1/n), see DESIGN.md V2).
    // >0: beta from this many extra, independent paths (unbiased).
    std::uint64_t pilot_paths = 0;
};

struct Estimate {
    McResult plain;       // mean of Y, control ignored
    McResult controlled;  // mean of Y - beta (X - E[X]); equals plain without a control
    double beta = 0.0;
    double corr = 0.0;  // sample correlation of Y and X
};

inline Estimate finalize_cv(const CvStats& s, double discount, bool has_control,
                            double control_mean, std::optional<double> fixed_beta) {
    Estimate e;
    e.plain = finalize(BlockStats{s.n, s.sy, s.syy}, discount);
    e.controlled = e.plain;
    if (!has_control) return e;

    const double n = static_cast<double>(s.n);
    const double my = s.sy / n, mx = s.sx / n;
    const double syy = s.syy - s.sy * my;  // centred sums
    const double sxx = s.sxx - s.sx * mx;
    const double sxy = s.sxy - s.sx * my;
    e.beta = fixed_beta ? *fixed_beta : (sxx > 0.0 ? sxy / sxx : 0.0);
    e.corr = (sxx > 0.0 && syy > 0.0) ? sxy / std::sqrt(sxx * syy) : 0.0;

    // Residual sum of squares of Y - beta X. An estimated beta costs one more
    // degree of freedom (it is the regression slope).
    const double rss = std::max(0.0, syy - 2.0 * e.beta * sxy + e.beta * e.beta * sxx);
    const double dof = fixed_beta ? n - 1.0 : n - 2.0;
    McResult& r = e.controlled;
    r.price = discount * (my - e.beta * (mx - control_mean));
    r.std_error = discount * std::sqrt(rss / dof / n);
    r.ci_lo = r.price - kZ95 * r.std_error;
    r.ci_hi = r.price + kZ95 * r.std_error;
    return e;
}

namespace detail {

// One block's normals, row d = dimension d. Leg 0 records what it draws; the
// other legs replay it (negated for antithetic legs), so the Philox call and
// the inverse CDF are paid once per path, not once per leg.
template <rng::NormalSource S>
struct Recording {
    const S* inner;
    double* cache;
    std::size_t stride;

    void fill(std::uint64_t first, std::uint32_t dim, std::span<double> z) const {
        inner->fill(first, dim, z);
        std::copy(z.begin(), z.end(), cache + dim * stride);
    }
    void fill_pair(std::uint64_t first, std::uint32_t pair, std::span<double> z0,
                   std::span<double> z1) const {
        inner->fill_pair(first, pair, z0, z1);
        std::copy(z0.begin(), z0.end(), cache + 2 * std::size_t{pair} * stride);
        std::copy(z1.begin(), z1.end(), cache + (2 * std::size_t{pair} + 1) * stride);
    }
};

struct Replay {
    const double* cache;
    std::size_t stride;
    double sign;

    void fill(std::uint64_t, std::uint32_t dim, std::span<double> z) const noexcept {
        const double* c = cache + dim * stride;
        for (std::size_t i = 0; i < z.size(); ++i) z[i] = sign * c[i];
    }
    void fill_pair(std::uint64_t, std::uint32_t pair, std::span<double> z0,
                   std::span<double> z1) const noexcept {
        fill(0, 2 * pair, z0);
        fill(0, 2 * pair + 1, z1);
    }
};

struct LegScratch {
    PathBlock blk;
    std::vector<double> y, x, cache;
};

}  // namespace detail

// cfg.n_paths counts samples Y_i (antithetic: pairs). `control` is NoControl
// or Control<C>. Same reproducibility guarantee as price().
template <Model M, Payoff P, class Ctl, rng::NormalSource S>
Estimate estimate(std::span<const Leg<M>> legs, const P& payoff, const Ctl& control,
                  double maturity, const McConfig& cfg, const S& normals) {
    constexpr bool has_control = !std::same_as<Ctl, NoControl>;
    (void)control;
    if (legs.empty() || legs[0].negate) throw std::invalid_argument("leg 0 must exist and use +Z");
    if (cfg.n_paths < 3) throw std::invalid_argument("n_paths must be at least 3");
    if (cfg.n_steps < 1) throw std::invalid_argument("n_steps must be at least 1");
    if (cfg.block_size < 1) throw std::invalid_argument("block_size must be at least 1");
    if (!(maturity > 0.0)) throw std::invalid_argument("maturity must be positive");

    const auto start = std::chrono::steady_clock::now();

    unsigned n_threads = cfg.n_threads;
    if (n_threads == 0) n_threads = std::max(1u, std::thread::hardware_concurrency());

    bool store_path = payoff.requires_path();
    if constexpr (has_control) store_path = store_path || control.payoff.requires_path();
    const std::size_t n_stored = store_path ? cfg.n_steps + 1 : 1;
    const std::size_t stride = cfg.block_size;
    const bool multi = legs.size() > 1;
    const std::size_t cache_rows = multi ? cfg.n_steps * M::n_factors : 0;

    const auto make_scratch = [&] {
        return detail::LegScratch{PathBlock(stride, M::n_factors, M::n_state, n_stored),
                                  std::vector<double>(stride),
                                  std::vector<double>(has_control ? stride : 0),
                                  std::vector<double>(cache_rows * stride)};
    };

    // Statistics of paths [offset, offset + n_paths).
    const auto collect = [&](std::uint64_t offset, std::uint64_t n_paths) {
        const auto block_fn = [&](detail::LegScratch& s, std::uint64_t first, std::size_t n) {
            const std::span<double> y(s.y.data(), n);
            const std::span<double> x(s.x.data(), has_control ? n : 0);
            std::ranges::fill(y, 0.0);
            std::ranges::fill(x, 0.0);
            const std::span<double> tmp = s.blk.samples(n);

            for (std::size_t k = 0; k < legs.size(); ++k) {
                const Leg<M>& leg = legs[k];
                const auto gen = [&](const auto& source) {
                    return generate_paths(leg.model, source, maturity, cfg.n_steps, store_path,
                                          first + offset, n, s.blk);
                };
                const PathView paths =
                    k > 0   ? gen(detail::Replay{s.cache.data(), stride, leg.negate ? -1.0 : 1.0})
                    : multi ? gen(detail::Recording<S>{&normals, s.cache.data(), stride})
                            : gen(normals);

                payoff(paths, tmp);
                for (std::size_t i = 0; i < n; ++i) y[i] += leg.weight * tmp[i];
                if constexpr (has_control) {
                    control.payoff(paths, tmp);
                    for (std::size_t i = 0; i < n; ++i) x[i] += leg.weight * tmp[i];
                }
            }
            return CvStats::of(y, x);
        };
        const std::vector<CvStats> blocks =
            run_blocks<CvStats>(n_paths, cfg.block_size, n_threads, make_scratch, block_fn);
        return pairwise_reduce(std::span<const CvStats>(blocks));
    };

    std::optional<double> fixed_beta;
    double control_mean = 0.0;
    if constexpr (has_control) {
        control_mean = control.mean;
        if (control.pilot_paths > 0) {
            if (control.pilot_paths < 3) throw std::invalid_argument("pilot_paths must be 0 or at least 3");
            // Path indices past the pricing sample: independent normals, same seed.
            const CvStats pilot = collect(cfg.n_paths, control.pilot_paths);
            fixed_beta = finalize_cv(pilot, 1.0, true, 0.0, std::nullopt).beta;
        }
    }

    Estimate e = finalize_cv(collect(0, cfg.n_paths), legs[0].model.discount_factor(maturity),
                             has_control, control_mean, fixed_beta);
    const double wall =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    for (McResult* r : {&e.plain, &e.controlled}) {
        r->n_threads = n_threads;
        r->wall_seconds = wall;
    }
    return e;
}

// Weighted legs, no control, Philox keyed by cfg.seed.
template <Model M, Payoff P>
McResult price_legs(std::span<const Leg<M>> legs, const P& payoff, double maturity,
                    const McConfig& cfg) {
    return estimate(legs, payoff, NoControl{}, maturity, cfg, rng::PhiloxNormal(cfg.seed)).plain;
}

// Antithetic variates: cfg.n_paths pairs (Z, -Z), i.e. 2 * n_paths payoff
// evaluations from n_paths sets of normals. The standard error is computed
// from the pair averages, which are i.i.d.; the two halves of a pair are not.
template <Model M, Payoff P>
McResult price_antithetic(const M& model, const P& payoff, double maturity,
                          const McConfig& cfg) {
    const Leg<M> legs[] = {{model, 0.5, false}, {model, 0.5, true}};
    return price_legs<M, P>(legs, payoff, maturity, cfg);
}

// Control variate: price of `payoff` using control.payoff, whose mean is known.
template <Model M, Payoff P, Payoff C>
Estimate price_cv(const M& model, const P& payoff, const Control<C>& control, double maturity,
                  const McConfig& cfg) {
    const Leg<M> legs[] = {{model, 1.0, false}};
    return estimate(std::span<const Leg<M>>(legs), payoff, control, maturity, cfg,
                    rng::PhiloxNormal(cfg.seed));
}

}  // namespace mcp
