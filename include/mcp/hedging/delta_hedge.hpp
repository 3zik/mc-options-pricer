// Delta-hedging P&L simulator: sell a European call at a Black-Scholes price,
// hedge it with the Black-Scholes delta at discrete times, record the P&L at
// expiry and its per-step attribution. Derivations: docs/DESIGN.md D1-D5.
//
// Sign convention: everything is the P&L of the option SELLER. Positive = the
// hedger made money.
//
// Timeline, with n = cfg.n_steps intervals of length dt = T / n:
//   t_0        receive V(S_0; mark_vol), buy delta_0 shares, rest in cash
//   t_1..t_n-1 cash accrues at r, shares grow at q (dividends reinvested),
//              rebalance to the new delta, pay k * S * |shares traded|
//   t_n = T    unwind the shares, pay max(S_T - K, 0)
// The setup trade at t_0 and the unwind at T are free: only rebalancing costs
// are charged, which is the quantity Leland's adjusted vol prices (D5).
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <stdexcept>
#include <thread>
#include <vector>

#include "mcp/analytic/black_scholes.hpp"
#include "mcp/engine/mc_engine.hpp"  // McConfig
#include "mcp/engine/path_block.hpp"
#include "mcp/engine/path_generator.hpp"
#include "mcp/engine/run_blocks.hpp"
#include "mcp/models/model.hpp"
#include "mcp/rng/normal_source.hpp"

namespace mcp::hedging {

// The hedger's view of the world. The model that generates the paths is
// passed separately and need not agree with any of this.
struct HedgeSpec {
    double strike;
    double maturity;
    double rate;        // r: cash accrues at this rate
    double div;         // q: dividend yield earned on the shares
    double mark_vol;    // implied vol: the sale price and the mark-to-model use it
    double hedge_vol;   // vol inside the hedge delta (= mark_vol for the standard hedge)
    double cost = 0.0;  // k: a rebalance of x shares at spot S costs k * S * |x|
};

// One scenario. pnl is computed from the cash account alone; the six
// attribution terms are accumulated step by step from the mark-to-model
// portfolio value and satisfy
//   pnl = gamma + theta + carry + delta + cost + residual     (to rounding)
// Greeks are Black-Scholes at mark_vol, taken at the start of each step.
struct HedgeSample {
    double pnl;       // cash + shares - payoff at T
    double gamma;     // sum of -1/2 Gamma dS^2          (short gamma: <= 0)
    double theta;     // sum of -Theta dt                (short option: usually >= 0)
    double carry;     // interest on cash + dividends on shares
    double delta;     // sum of (hedge delta - mark delta) dS; 0 if hedge_vol == mark_vol
    double cost;      // minus the transaction costs paid (<= 0)
    double residual;  // everything else: third and higher order terms of the option's Taylor expansion
    // sum of e^{r (T - t_i)} 1/2 Gamma_i S_i^2 dt: multiply by
    // (mark_vol^2 - realised vol^2) to get the predicted P&L (DESIGN.md D2).
    double gamma_dollar;

    double attributed() const noexcept { return gamma + theta + carry + delta + cost + residual; }
};

// Simulates cfg.n_paths independent hedging scenarios with cfg.n_steps
// rebalancing intervals. Sample i is path index i: the result is identical
// for every thread count and block size.
template <Model M, rng::NormalSource S>
std::vector<HedgeSample> simulate_delta_hedge(const M& model, const HedgeSpec& h,
                                              const McConfig& cfg, const S& normals) {
    if (cfg.n_paths < 1 || cfg.n_steps < 1 || cfg.block_size < 1)
        throw std::invalid_argument("n_paths, n_steps and block_size must be at least 1");
    if (!(h.maturity > 0.0) || !(h.strike > 0.0) || !(h.mark_vol > 0.0) || !(h.hedge_vol > 0.0) ||
        !(h.cost >= 0.0))
        throw std::invalid_argument("HedgeSpec: maturity, strike and vols must be positive, cost >= 0");

    using analytic::black_scholes;
    using analytic::BsResult;
    using analytic::OptionType;

    const std::size_t n = cfg.n_steps;
    const double T = h.maturity, dt = T / static_cast<double>(n);
    const double grow_r = std::exp(h.rate * dt), grow_q = std::exp(h.div * dt);
    const bool same_vol = h.hedge_vol == h.mark_vol;
    const auto bs = [&](double spot, double tau, double vol) {
        return black_scholes(OptionType::Call, {spot, h.strike, h.rate, h.div, vol, tau});
    };

    unsigned n_threads = cfg.n_threads;
    if (n_threads == 0) n_threads = std::max(1u, std::thread::hardware_concurrency());

    const auto make_scratch = [&] {
        return PathBlock(cfg.block_size, M::n_factors, M::n_state, n + 1);
    };
    const auto block_fn = [&](PathBlock& blk, std::uint64_t first, std::size_t count) {
        const PathView paths = generate_paths(model, normals, T, n, true, first, count, blk);
        std::vector<HedgeSample> out(count);
        for (std::size_t p = 0; p < count; ++p) {
            HedgeSample s{};
            double spot = paths.at(0)[p];
            BsResult mark = bs(spot, T, h.mark_vol);
            double shares = same_vol ? mark.delta : bs(spot, T, h.hedge_vol).delta;
            double cash = mark.price - shares * spot;  // portfolio value starts at 0
            double to_expiry = std::exp(h.rate * T);   // e^{r (T - t_i)}

            for (std::size_t i = 0; i < n; ++i) {
                const double next = paths.at(i + 1)[p];
                const double tau = i + 1 < n ? T - static_cast<double>(i + 1) * dt : 0.0;
                const double dS = next - spot;
                const BsResult next_mark = bs(next, tau, h.mark_vol);  // tau = 0: the payoff

                // Change in (cash + shares - option value) over the step, before costs.
                const double carry = cash * (grow_r - 1.0) + shares * next * (grow_q - 1.0);
                const double step = carry + shares * dS - (next_mark.price - mark.price);
                const double gamma = -0.5 * mark.gamma * dS * dS;
                const double theta = -mark.theta * dt;
                const double delta = (shares - mark.delta) * dS;
                s.gamma += gamma;
                s.theta += theta;
                s.carry += carry;
                s.delta += delta;
                s.residual += step - carry - gamma - theta - delta;
                s.gamma_dollar += to_expiry * 0.5 * mark.gamma * spot * spot * dt;

                cash *= grow_r;
                shares *= grow_q;
                if (i + 1 < n) {
                    const double target =
                        same_vol ? next_mark.delta : bs(next, tau, h.hedge_vol).delta;
                    const double fee = h.cost * next * std::abs(target - shares);
                    cash -= (target - shares) * next + fee;
                    s.cost -= fee;
                    shares = target;
                }
                spot = next;
                mark = next_mark;
                to_expiry /= grow_r;
            }
            s.pnl = cash + shares * spot - std::max(spot - h.strike, 0.0);
            out[p] = s;
        }
        return out;
    };

    const std::vector<std::vector<HedgeSample>> blocks = run_blocks<std::vector<HedgeSample>>(
        cfg.n_paths, cfg.block_size, n_threads, make_scratch, block_fn);
    std::vector<HedgeSample> all;
    all.reserve(static_cast<std::size_t>(cfg.n_paths));
    for (const auto& b : blocks) all.insert(all.end(), b.begin(), b.end());
    return all;
}

template <Model M>
std::vector<HedgeSample> simulate_delta_hedge(const M& model, const HedgeSpec& h,
                                              const McConfig& cfg) {
    return simulate_delta_hedge(model, h, cfg, rng::PhiloxNormal(cfg.seed));
}

// Leland (1985) volatility for a seller who rebalances every dt and pays k
// per unit traded (one way): the vol at which the extra gamma income offsets
// the expected rebalancing cost. DESIGN.md D5.
inline double leland_vol(double vol, double cost, double dt) noexcept {
    return vol * std::sqrt(1.0 + std::sqrt(8.0 / 3.14159265358979323846) * cost /
                                     (vol * std::sqrt(dt)));
}

// Sample moments of f(sample), summed in path order (so deterministic).
struct Moments {
    double mean, std_dev, std_error;  // std_error is of the mean
    double skew, excess_kurtosis;
    // Standard error of std_dev: sd * sqrt((kurtosis - 1) / (4 n)), kurtosis = excess + 3.
    double std_dev_error;
};

template <class F>
Moments moments(std::span<const HedgeSample> xs, F f) {
    const double n = static_cast<double>(xs.size());
    double m1 = 0.0;
    for (const HedgeSample& x : xs) m1 += f(x);
    m1 /= n;
    double m2 = 0.0, m3 = 0.0, m4 = 0.0;
    for (const HedgeSample& x : xs) {
        const double d = f(x) - m1, d2 = d * d;
        m2 += d2;
        m3 += d2 * d;
        m4 += d2 * d2;
    }
    m2 /= n, m3 /= n, m4 /= n;
    const double sd = std::sqrt(m2 * n / (n - 1.0));
    const double kurt = m2 > 0.0 ? m4 / (m2 * m2) : 3.0;
    return {m1, sd, sd / std::sqrt(n), m2 > 0.0 ? m3 / (m2 * std::sqrt(m2)) : 0.0, kurt - 3.0,
            sd * std::sqrt(std::max(kurt - 1.0, 0.0) / (4.0 * n))};
}

}  // namespace mcp::hedging
