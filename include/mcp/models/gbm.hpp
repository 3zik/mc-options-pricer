// Geometric Brownian motion under the risk-neutral measure:
//   dS = (r - q) S dt + sigma S dW
//
// The SDE has a closed-form solution, so we step log S exactly:
//   log S(t + dt) = log S(t) + (r - q - sigma^2 / 2) dt + sigma sqrt(dt) Z
// There is no discretisation bias for any dt. One step to maturity is enough
// for European payoffs; multiple steps exist for path-dependent payoffs.
#pragma once

#include <cmath>
#include <cstddef>
#include <span>

#include "mcp/util/rows.hpp"

namespace mcp {

struct Gbm {
    double spot0;  // S(0)
    double rate;   // r, continuously compounded
    double div;    // q, continuous dividend yield
    double vol;    // sigma

    static constexpr std::size_t n_factors = 1;
    static constexpr std::size_t n_state = 1;  // state row 0 = log S

    void init(MutRows state) const noexcept {
        const double x0 = std::log(spot0);
        for (double& x : state.row(0)) x = x0;
    }

    void step(MutRows state, ConstRows z, double dt) const noexcept {
        const double drift = (rate - div - 0.5 * vol * vol) * dt;
        const double diffusion = vol * std::sqrt(dt);
        const std::span<double> x = state.row(0);
        const std::span<const double> z0 = z.row(0);
        for (std::size_t i = 0; i < x.size(); ++i) x[i] += drift + diffusion * z0[i];
    }

    void spot(ConstRows state, std::span<double> out) const noexcept {
        const std::span<const double> x = state.row(0);
        for (std::size_t i = 0; i < x.size(); ++i) out[i] = std::exp(x[i]);
    }

    double discount_factor(double maturity) const noexcept {
        return std::exp(-rate * maturity);
    }
};

}  // namespace mcp
