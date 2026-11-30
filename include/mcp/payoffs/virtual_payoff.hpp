// Runtime-polymorphic payoffs, for comparison with the static path and for
// the Python bindings (which cannot instantiate templates).
//
// Two granularities, so the benchmark can separate "cost of an indirect call"
// from "cost of losing inlining":
//   per path   value() is virtual and is called once per path.
//   per block  evaluate_block() is overridden; one virtual call per block and
//              the loop over paths is inside the override.
#pragma once

#include <algorithm>
#include <cstddef>
#include <span>

#include "mcp/payoffs/payoff.hpp"

namespace mcp {

class IPayoff {
public:
    virtual ~IPayoff() = default;

    virtual bool requires_path() const { return false; }

    // Cashflow given the terminal spot.
    virtual double value(double terminal_spot) const = 0;

    // Default: one virtual value() call per path.
    virtual void evaluate_block(PathView v, std::span<double> out) const {
        const std::span<const double> s = v.terminal();
        for (std::size_t i = 0; i < s.size(); ++i) out[i] = value(s[i]);
    }
};

// Adapter: makes any IPayoff satisfy the Payoff concept, so the engine has a
// single code path for both dispatch styles.
class VirtualPayoff {
public:
    explicit VirtualPayoff(const IPayoff& payoff) noexcept : payoff_(&payoff) {}

    bool requires_path() const { return payoff_->requires_path(); }
    void operator()(PathView v, std::span<double> out) const {
        payoff_->evaluate_block(v, out);
    }

private:
    const IPayoff* payoff_;
};

// --- per-path virtual dispatch ---------------------------------------------

class VirtualCall : public IPayoff {
public:
    explicit VirtualCall(double strike) noexcept : strike_(strike) {}
    double value(double s) const override { return std::max(s - strike_, 0.0); }

private:
    double strike_;
};

class VirtualPut : public IPayoff {
public:
    explicit VirtualPut(double strike) noexcept : strike_(strike) {}
    double value(double s) const override { return std::max(strike_ - s, 0.0); }

private:
    double strike_;
};

// --- per-block virtual dispatch --------------------------------------------

class VirtualBlockCall final : public IPayoff {
public:
    explicit VirtualBlockCall(double strike) noexcept : strike_(strike) {}
    double value(double s) const override { return std::max(s - strike_, 0.0); }
    void evaluate_block(PathView v, std::span<double> out) const override {
        const std::span<const double> s = v.terminal();
        for (std::size_t i = 0; i < s.size(); ++i) out[i] = std::max(s[i] - strike_, 0.0);
    }

private:
    double strike_;
};

class VirtualBlockPut final : public IPayoff {
public:
    explicit VirtualBlockPut(double strike) noexcept : strike_(strike) {}
    double value(double s) const override { return std::max(strike_ - s, 0.0); }
    void evaluate_block(PathView v, std::span<double> out) const override {
        const std::span<const double> s = v.terminal();
        for (std::size_t i = 0; i < s.size(); ++i) out[i] = std::max(strike_ - s[i], 0.0);
    }

private:
    double strike_;
};

}  // namespace mcp
