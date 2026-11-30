// Path-dependent payoffs. The monitoring dates are the simulation grid points
// t_1 .. t_m (m = n_steps, t_i = i T / m). S(0) is not monitored.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <span>

#include "mcp/payoffs/payoff.hpp"

namespace mcp {

// max(A - K, 0), A = arithmetic mean of S(t_1..t_m). No closed form.
struct ArithmeticAsianCall {
    double strike;

    constexpr bool requires_path() const noexcept { return true; }

    void operator()(PathView v, std::span<double> out) const noexcept {
        const std::size_t m = v.n_times - 1;
        std::ranges::fill(out, 0.0);
        for (std::size_t t = 1; t <= m; ++t) {
            const std::span<const double> s = v.at(t);
            for (std::size_t i = 0; i < s.size(); ++i) out[i] += s[i];
        }
        for (double& a : out) a = std::max(a / static_cast<double>(m) - strike, 0.0);
    }
};

// max(G - K, 0), G = geometric mean of S(t_1..t_m). G is lognormal, so the
// price is closed form (analytic::geometric_asian_call): the control variate
// for the arithmetic Asian.
struct GeometricAsianCall {
    double strike;

    constexpr bool requires_path() const noexcept { return true; }

    void operator()(PathView v, std::span<double> out) const noexcept {
        const std::size_t m = v.n_times - 1;
        std::ranges::fill(out, 0.0);
        for (std::size_t t = 1; t <= m; ++t) {
            const std::span<const double> s = v.at(t);
            for (std::size_t i = 0; i < s.size(); ++i) out[i] += std::log(s[i]);
        }
        for (double& g : out) g = std::max(std::exp(g / static_cast<double>(m)) - strike, 0.0);
    }
};

// Discretely monitored up-and-out call: max(S_T - K, 0) unless S(t_i) >= B at
// some monitoring date.
struct UpAndOutCall {
    double strike;
    double barrier;

    constexpr bool requires_path() const noexcept { return true; }

    void operator()(PathView v, std::span<double> out) const noexcept {
        std::ranges::fill(out, 1.0);  // alive flag
        for (std::size_t t = 1; t < v.n_times; ++t) {
            const std::span<const double> s = v.at(t);
            for (std::size_t i = 0; i < s.size(); ++i) {
                if (s[i] >= barrier) out[i] = 0.0;
            }
        }
        const std::span<const double> s = v.terminal();
        for (std::size_t i = 0; i < s.size(); ++i) out[i] *= std::max(s[i] - strike, 0.0);
    }
};

}  // namespace mcp
