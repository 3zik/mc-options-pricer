// Closed forms used as references and control-variate means: cash-or-nothing
// digital, discretely monitored geometric Asian, continuously monitored
// up-and-out call, and the Broadie-Glasserman-Kou barrier shift.
// Derivations are in docs/DESIGN.md (V4, V7, V8).
#pragma once

#include <cmath>
#include <cstddef>

#include "mcp/analytic/black_scholes.hpp"

namespace mcp::analytic {

struct DigitalResult {
    double price;
    double delta;
    double gamma;
    double vega;
};

// Pays `cash` at T if S(T) > K:  price = cash e^{-rT} N(d2).
inline DigitalResult digital_call(const BsInputs& in, double cash = 1.0) noexcept {
    const double sd = in.vol * std::sqrt(in.maturity);
    const double d1 =
        (std::log(in.spot / in.strike) + (in.rate - in.div + 0.5 * in.vol * in.vol) * in.maturity) / sd;
    const double d2 = d1 - sd;
    const double c = cash * std::exp(-in.rate * in.maturity);
    const double pdf = normal_pdf(d2);
    return {c * normal_cdf(d2),
            c * pdf / (in.spot * sd),
            -c * pdf * d1 / (in.spot * in.spot * sd * sd),
            -c * pdf * d1 / in.vol};  // d(d2)/d(sigma) = -d1 / sigma
}

// Call on the geometric mean of S(t_1..t_m), t_i = i T / m.
// log G ~ N(mean, var) with
//   mean = log S + (r - q - sigma^2/2) T (m+1)/(2m)
//   var  = sigma^2 T (m+1)(2m+1)/(6 m^2)
// m = 1 is the Black-Scholes call.
inline double geometric_asian_call(const BsInputs& in, std::size_t m) noexcept {
    const double n = static_cast<double>(m);
    const double mean = std::log(in.spot) + (in.rate - in.div - 0.5 * in.vol * in.vol) *
                                                in.maturity * (n + 1.0) / (2.0 * n);
    const double var =
        in.vol * in.vol * in.maturity * (n + 1.0) * (2.0 * n + 1.0) / (6.0 * n * n);
    const double sd = std::sqrt(var);
    const double d1 = (mean - std::log(in.strike) + var) / sd;
    const double d2 = d1 - sd;
    return std::exp(-in.rate * in.maturity) *
           (std::exp(mean + 0.5 * var) * normal_cdf(d1) - in.strike * normal_cdf(d2));
}

// Continuously monitored up-and-out call, no rebate (Reiner-Rubinstein;
// Haug's A - B + C - D with phi = 1, eta = -1). Zero if S >= B or K >= B.
inline double up_and_out_call(const BsInputs& in, double barrier) noexcept {
    const double S = in.spot, K = in.strike, H = barrier;
    if (S >= H || K >= H) return 0.0;
    const double sd = in.vol * std::sqrt(in.maturity);
    const double mu = (in.rate - in.div - 0.5 * in.vol * in.vol) / (in.vol * in.vol);
    const double s_q = S * std::exp(-in.div * in.maturity);
    const double k_r = K * std::exp(-in.rate * in.maturity);
    const double drift = (1.0 + mu) * sd;
    const double x1 = std::log(S / K) / sd + drift;
    const double x2 = std::log(S / H) / sd + drift;
    const double y1 = std::log(H * H / (S * K)) / sd + drift;
    const double y2 = std::log(H / S) / sd + drift;
    const double p1 = std::pow(H / S, 2.0 * (mu + 1.0));
    const double p0 = std::pow(H / S, 2.0 * mu);

    const double a = s_q * normal_cdf(x1) - k_r * normal_cdf(x1 - sd);
    const double b = s_q * normal_cdf(x2) - k_r * normal_cdf(x2 - sd);
    const double c = s_q * p1 * normal_cdf(-y1) - k_r * p0 * normal_cdf(-y1 + sd);
    const double d = s_q * p1 * normal_cdf(-y2) - k_r * p0 * normal_cdf(-y2 + sd);
    return a - b + c - d;
}

// Broadie-Glasserman-Kou (1997) continuity correction. A barrier monitored
// every dt is priced, to o(sqrt(dt)), by the continuous formula with the
// barrier moved away from the spot:  B exp(direction * beta sigma sqrt(dt)),
// direction = +1 for an up barrier, -1 for a down barrier.
inline constexpr double kBgkBeta = 0.5826;  // -zeta(1/2) / sqrt(2 pi)

inline double bgk_barrier(double barrier, double vol, double dt, double direction) noexcept {
    return barrier * std::exp(direction * kBgkBeta * vol * std::sqrt(dt));
}

}  // namespace mcp::analytic
