// European payoffs, static-dispatch versions. They satisfy the Payoff concept
// directly, so the engine template inlines them.
#pragma once

#include <algorithm>
#include <cstddef>
#include <span>

#include "mcp/payoffs/payoff.hpp"

namespace mcp {

struct EuropeanCall {
    double strike;

    constexpr bool requires_path() const noexcept { return false; }
    constexpr double value(double s) const noexcept { return std::max(s - strike, 0.0); }
    // d value / d s, defined almost everywhere (pathwise Greeks).
    constexpr double dvalue(double s) const noexcept { return s > strike ? 1.0 : 0.0; }

    void operator()(PathView v, std::span<double> out) const noexcept {
        const std::span<const double> s = v.terminal();
        for (std::size_t i = 0; i < s.size(); ++i) out[i] = value(s[i]);
    }
};

struct EuropeanPut {
    double strike;

    constexpr bool requires_path() const noexcept { return false; }
    constexpr double value(double s) const noexcept { return std::max(strike - s, 0.0); }
    constexpr double dvalue(double s) const noexcept { return s < strike ? -1.0 : 0.0; }

    void operator()(PathView v, std::span<double> out) const noexcept {
        const std::span<const double> s = v.terminal();
        for (std::size_t i = 0; i < s.size(); ++i) out[i] = value(s[i]);
    }
};

// Forward contract: pays S(T) - K. Its price is known in closed form
// (S0 e^{-qT} - K e^{-rT}), and call - put = forward path by path, which is
// what the put-call parity test uses.
struct Forward {
    double strike;

    constexpr bool requires_path() const noexcept { return false; }
    constexpr double value(double s) const noexcept { return s - strike; }

    void operator()(PathView v, std::span<double> out) const noexcept {
        const std::span<const double> s = v.terminal();
        for (std::size_t i = 0; i < s.size(); ++i) out[i] = value(s[i]);
    }
};

// Cash-or-nothing call: pays `cash` if S(T) > K.
struct DigitalCall {
    double strike;
    double cash = 1.0;

    constexpr bool requires_path() const noexcept { return false; }
    constexpr double value(double s) const noexcept { return s > strike ? cash : 0.0; }
    // Zero almost everywhere: all the sensitivity sits in the jump at K, which
    // a pathwise derivative cannot see. This is why pathwise delta fails here.
    constexpr double dvalue(double) const noexcept { return 0.0; }

    void operator()(PathView v, std::span<double> out) const noexcept {
        const std::span<const double> s = v.terminal();
        for (std::size_t i = 0; i < s.size(); ++i) out[i] = value(s[i]);
    }
};

// The digital with its jump replaced by a linear ramp over [K - eps, K + eps].
// This is exactly a call spread: cash/(2 eps) * (call(K - eps) - call(K + eps)).
// It is Lipschitz, so pathwise Greeks work, at the price of an O(eps^2) bias
// against the true digital.
struct SmoothedDigitalCall {
    double strike;
    double cash = 1.0;
    double eps = 1.0;

    constexpr bool requires_path() const noexcept { return false; }
    constexpr double value(double s) const noexcept {
        return cash * std::clamp((s - strike + eps) / (2.0 * eps), 0.0, 1.0);
    }
    constexpr double dvalue(double s) const noexcept {
        return (s > strike - eps && s < strike + eps) ? cash / (2.0 * eps) : 0.0;
    }

    void operator()(PathView v, std::span<double> out) const noexcept {
        const std::span<const double> s = v.terminal();
        for (std::size_t i = 0; i < s.size(); ++i) out[i] = value(s[i]);
    }
};

}  // namespace mcp
