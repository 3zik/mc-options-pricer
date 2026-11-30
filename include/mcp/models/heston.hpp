// Heston stochastic volatility under the risk-neutral measure:
//   dS = (r - q) S dt + sqrt(v) S dW_s
//   dv = kappa (theta - v) dt + sigma sqrt(v) dW_v,     d<W_s, W_v> = rho dt
//
// Two discretisations, both plug-in Models (2 factors, state = log S and v):
//   HestonEuler  Euler on (log S, v) with full truncation (Lord, Koekkoek, van Dijk 2010)
//   HestonQE     Andersen's quadratic-exponential scheme with martingale correction (2008)
// Equations and the Feller-condition discussion: docs/DESIGN.md H2-H4.
//
// Factor 0 drives the variance, factor 1 is the independent part of the spot.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <span>

#include "mcp/analytic/black_scholes.hpp"  // normal_cdf
#include "mcp/util/rows.hpp"

namespace mcp {

struct HestonParams {
    double spot0;  // S(0)
    double rate;   // r
    double div;    // q
    double v0;     // v(0), a variance (0.04 = 20% vol)
    double kappa;  // mean-reversion speed, > 0
    double theta;  // long-run variance, > 0
    double sigma;  // vol of variance ("vol of vol")
    double rho;    // correlation of the two Brownian motions

    static constexpr std::size_t n_factors = 2;
    static constexpr std::size_t n_state = 2;  // row 0 = log S, row 1 = v

    // 2 kappa theta >= sigma^2: the variance never reaches zero.
    bool feller() const noexcept { return 2.0 * kappa * theta >= sigma * sigma; }

    void init(MutRows state) const noexcept {
        std::ranges::fill(state.row(0), std::log(spot0));
        std::ranges::fill(state.row(1), v0);
    }
    void spot(ConstRows state, std::span<double> out) const noexcept {
        const std::span<const double> x = state.row(0);
        for (std::size_t i = 0; i < x.size(); ++i) out[i] = std::exp(x[i]);
    }
    double discount_factor(double maturity) const noexcept { return std::exp(-rate * maturity); }
};

// Euler with full truncation: v may go negative, but only v+ = max(v, 0)
// enters the drift and the diffusion. Weak order 1 when Feller holds; much
// slower in practice when it fails (DESIGN.md H3).
struct HestonEuler : HestonParams {
    void step(MutRows state, ConstRows z, double dt) const noexcept {
        const std::span<double> x = state.row(0), v = state.row(1);
        const std::span<const double> zv = z.row(0), zi = z.row(1);
        const double sqrt_dt = std::sqrt(dt), rho_c = std::sqrt(1.0 - rho * rho);
        for (std::size_t i = 0; i < x.size(); ++i) {
            const double vp = std::max(v[i], 0.0);
            const double sd = std::sqrt(vp) * sqrt_dt;
            // E[exp(-vp dt / 2 + sd Z)] = 1: the discounted spot is an exact martingale.
            x[i] += (rate - div - 0.5 * vp) * dt + sd * (rho * zv[i] + rho_c * zi[i]);
            v[i] += kappa * (theta - vp) * dt + sigma * sd * zv[i];
        }
    }
};

// Andersen QE-M with gamma1 = gamma2 = 1/2 and psi_c = 1.5.
// v(t+dt) is sampled from a distribution matching the exact conditional mean
// and variance of the CIR process: a squared shifted normal when psi = s^2/m^2
// is small, a point mass at 0 plus an exponential tail when psi is large.
// Requires sigma > 0 and kappa > 0 (it divides by both); for sigma = 0 use
// HestonEuler. Violations give NaN, which the engine reports as an exception.
struct HestonQE : HestonParams {
    void step(MutRows state, ConstRows z, double dt) const noexcept {
        const std::span<double> x = state.row(0), v = state.row(1);
        const std::span<const double> zv = z.row(0), zi = z.row(1);

        const double e = std::exp(-kappa * dt);
        const double c1 = sigma * sigma * e * (1.0 - e) / kappa;                    // s^2 = c1 v + c2
        const double c2 = theta * sigma * sigma * (1.0 - e) * (1.0 - e) / (2.0 * kappa);
        const double k1 = 0.5 * dt * (kappa * rho / sigma - 0.5) - rho / sigma;
        const double k2 = 0.5 * dt * (kappa * rho / sigma - 0.5) + rho / sigma;
        const double k3 = 0.5 * dt * (1.0 - rho * rho);                             // = k4
        const double k0 = -rho * kappa * theta * dt / sigma;  // uncorrected drift constant
        const double A = k2 + 0.5 * k3;
        const double carry = (rate - div) * dt;

        for (std::size_t i = 0; i < x.size(); ++i) {
            const double v_old = v[i];
            const double m = theta + (v_old - theta) * e;
            const double psi = (c1 * v_old + c2) / (m * m);
            double v_new, log_mgf;  // log E[exp(A v_new) | v_old]
            bool mgf_ok;
            if (psi <= 1.5) {
                const double t = 2.0 / psi;
                const double b2 = t - 1.0 + std::sqrt(t) * std::sqrt(t - 1.0);
                const double a = m / (1.0 + b2);
                const double s = std::sqrt(b2) + zv[i];
                v_new = a * s * s;
                const double den = 1.0 - 2.0 * A * a;
                mgf_ok = den > 0.0;
                log_mgf = mgf_ok ? A * b2 * a / den - 0.5 * std::log(den) : 0.0;
            } else {
                const double p = (psi - 1.0) / (psi + 1.0);
                const double beta = (1.0 - p) / m;
                // Inverse CDF with U = Phi(z): 1 - U = Phi(-z), accurate in the tail.
                const double tail = analytic::normal_cdf(-zv[i]);
                v_new = tail < 1.0 - p ? std::log((1.0 - p) / tail) / beta : 0.0;
                mgf_ok = A < beta;
                log_mgf = mgf_ok ? std::log(p + beta * (1.0 - p) / (beta - A)) : 0.0;
            }
            // Martingale correction: K0* = -log_mgf - (k1 + k3/2) v_old, which makes
            // E[S(t+dt) | S, v] = S e^{(r-q) dt} exactly. For rho <= 0, A <= 0 and
            // the moment always exists; otherwise fall back to Andersen's plain K0.
            const double drift = mgf_ok ? -log_mgf - 0.5 * k3 * v_old : k0 + k1 * v_old;
            x[i] += carry + drift + k2 * v_new + std::sqrt(k3 * (v_old + v_new)) * zi[i];
            v[i] = v_new;
        }
    }
};

}  // namespace mcp
