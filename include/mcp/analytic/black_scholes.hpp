// Black-Scholes-Merton closed forms for European options on an asset paying a
// continuous dividend yield q. This is the reference the Monte Carlo engine
// is tested against.
//
// Units: vega is per 1.00 of volatility (divide by 100 for "per vol point"),
// theta is per year (divide by 365 for "per calendar day"), rho is per 1.00
// of rate.
#pragma once

#include <algorithm>
#include <cmath>

namespace mcp::analytic {

enum class OptionType { Call, Put };

struct BsInputs {
    double spot;      // S
    double strike;    // K
    double rate;      // r
    double div;       // q
    double vol;       // sigma
    double maturity;  // T, in years
};

struct BsResult {
    double price;
    double delta;  // dV/dS
    double gamma;  // d2V/dS2
    double vega;   // dV/dsigma
    double theta;  // dV/dt = -dV/dT
    double rho;    // dV/dr
};

inline constexpr double kInvSqrt2 = 0.70710678118654752440;    // 1 / sqrt(2)
inline constexpr double kInvSqrt2Pi = 0.39894228040143267794;  // 1 / sqrt(2 pi)

// Standard normal CDF via erfc. 0.5 * erfc(-x / sqrt(2)) stays accurate in
// the lower tail, where 0.5 * (1 + erf(x / sqrt(2))) cancels to zero.
inline double normal_cdf(double x) noexcept {
    return 0.5 * std::erfc(-x * kInvSqrt2);
}

inline double normal_pdf(double x) noexcept {
    return kInvSqrt2Pi * std::exp(-0.5 * x * x);
}

inline BsResult black_scholes(OptionType type, const BsInputs& in) noexcept {
    const double S = in.spot, K = in.strike, r = in.rate, q = in.div;
    const double sigma = in.vol, T = in.maturity;
    const double sign = (type == OptionType::Call) ? 1.0 : -1.0;
    const double df_r = std::exp(-r * T);  // discount factor
    const double df_q = std::exp(-q * T);  // dividend factor

    // Degenerate case: no time or no volatility left. The option is worth its
    // discounted intrinsic value on the forward; second-order Greeks are zero
    // away from the kink.
    if (!(T > 0.0) || !(sigma > 0.0)) {
        const double fwd_intrinsic = sign * (S * df_q - K * df_r);
        const bool itm = fwd_intrinsic > 0.0;
        return {std::max(fwd_intrinsic, 0.0),
                itm ? sign * df_q : 0.0,
                0.0,
                0.0,
                itm ? sign * (q * S * df_q - r * K * df_r) : 0.0,
                itm ? sign * K * T * df_r : 0.0};
    }

    const double sqrt_T = std::sqrt(T);
    const double d1 = (std::log(S / K) + (r - q + 0.5 * sigma * sigma) * T) / (sigma * sqrt_T);
    const double d2 = d1 - sigma * sqrt_T;
    const double pdf_d1 = normal_pdf(d1);
    // sign * d gives N(d) for calls and N(-d) for puts.
    const double N1 = normal_cdf(sign * d1);
    const double N2 = normal_cdf(sign * d2);

    BsResult out;
    out.price = sign * (S * df_q * N1 - K * df_r * N2);
    out.delta = sign * df_q * N1;
    out.gamma = df_q * pdf_d1 / (S * sigma * sqrt_T);
    out.vega = S * df_q * pdf_d1 * sqrt_T;
    out.theta = -S * df_q * pdf_d1 * sigma / (2.0 * sqrt_T) -
                sign * r * K * df_r * N2 + sign * q * S * df_q * N1;
    out.rho = sign * K * T * df_r * N2;
    return out;
}

}  // namespace mcp::analytic
