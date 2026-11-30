// Semi-analytic Heston price of a European option: the reference the
// simulation schemes are measured against.
//
//   characteristic function  "little Heston trap" form (Albrecher, Mayer,
//                            Schoutens, Tistaert 2007): continuous in u, no
//                            branch-cut jumps of the complex logarithm
//   pricing integral         Lewis (2001): one integral, integrand O(u^-2),
//                            no 1/u singularity at the origin
//   quadrature               adaptive Gauss-Kronrod (G7, K15) on doubling panels
// Derivation, alternatives and benchmarks: docs/DESIGN.md H1.
#pragma once

#include <cmath>
#include <complex>
#include <stdexcept>

#include "mcp/analytic/black_scholes.hpp"
#include "mcp/models/heston.hpp"

namespace mcp::analytic {

namespace detail {

template <class F>
double gk15(const F& f, double a, double b, double tol, int depth) {
    // QUADPACK qk15: Kronrod nodes; odd indices are the 7-point Gauss nodes.
    static constexpr double xk[8] = {0.991455371120812639206854697526329,
                                     0.949107912342758524526189684047851,
                                     0.864864423359769072789712788640926,
                                     0.741531185599394439863864773280788,
                                     0.586087235467691130294144838258730,
                                     0.405845151377397166906606412076961,
                                     0.207784955007898467600689403773245,
                                     0.0};
    static constexpr double wk[8] = {0.022935322010529224963732008058970,
                                     0.063092092629978553290700663189204,
                                     0.104790010322250183839876322541518,
                                     0.140653259715525918745189590510238,
                                     0.169004726639267902826583426598550,
                                     0.190350578064785409913256402421014,
                                     0.204432940075298892414161999234649,
                                     0.209482141084727828012999174891714};
    static constexpr double wg[4] = {0.129484966168869693270611432679082,
                                     0.279705391489276667901467771423780,
                                     0.381830050505118944950369775488975,
                                     0.417959183673469387755102040816327};
    const double c = 0.5 * (a + b), h = 0.5 * (b - a);
    const double fc = f(c);
    double kron = wk[7] * fc, gauss = wg[3] * fc;
    for (int j = 0; j < 7; ++j) {
        const double s = f(c - h * xk[j]) + f(c + h * xk[j]);
        kron += wk[j] * s;
        if (j % 2 == 1) gauss += wg[j / 2] * s;
    }
    // |K15 - G7| is the error of the 7-point rule, so it overstates K15's error.
    if (std::abs(kron - gauss) * h <= tol || depth == 0) return kron * h;
    return gk15(f, a, c, 0.5 * tol, depth - 1) + gk15(f, c, b, 0.5 * tol, depth - 1);
}

}  // namespace detail

// Integral of f over [a, b], absolute tolerance tol.
template <class F>
double integrate(const F& f, double a, double b, double tol = 1e-12) {
    return detail::gk15(f, a, b, tol, 40);
}

// Integral over [0, inf) of an integrand whose envelope decays: panels
// [0,1], [1,2], [2,4], [4,8], ... until two in a row contribute less than tol
// (two, because an oscillating integrand can cancel on one panel by accident).
template <class F>
double integrate_to_infinity(const F& f, double tol = 1e-12) {
    double total = 0.0, a = 0.0, b = 1.0;
    for (int panel = 0, small = 0; panel < 64 && small < 2; ++panel) {
        const double part = integrate(f, a, b, tol);
        total += part;
        small = std::abs(part) < tol ? small + 1 : 0;
        a = b;
        b *= 2.0;
    }
    return total;
}

// E[exp(i z X_T)],  X_T = log(S_T / F),  F = S0 e^{(r-q)T}, for complex z.
//
// Little-trap form: with beta = kappa - i rho sigma z, d = sqrt(beta^2 +
// sigma^2 (i z + z^2)) (principal root, Re d > 0) and g = (beta - d)/(beta + d),
//   log phi = kappa theta / sigma^2 * [ (beta - d) T - 2 log((1 - g e^{-dT}) / (1 - g)) ]
//           + v0 / sigma^2 * (beta - d) (1 - e^{-dT}) / (1 - g e^{-dT})
// Here |g e^{-dT}| < 1, so the log's argument never crosses the negative axis.
//
// Written with h = (beta - d) / sigma^2 = -(i z + z^2) / (beta + d), which
// removes the cancellation in beta - d and the division by sigma^2, so the
// formula is accurate as sigma -> 0 (and valid at sigma = 0: deterministic variance).
inline std::complex<double> heston_cf(std::complex<double> z, const HestonParams& p,
                                      double T) {
    using cd = std::complex<double>;
    const cd i(0.0, 1.0);
    const double s2 = p.sigma * p.sigma;
    const cd w = i * z + z * z;
    const cd beta = p.kappa - i * p.rho * p.sigma * z;
    const cd d = std::sqrt(beta * beta + s2 * w);
    const cd h = -w / (beta + d);
    const cd g = s2 * h / (beta + d);
    const cd decay = std::exp(-d * T);
    const cd y = h * (1.0 - decay) / ((beta + d) * (1.0 - g));  // log arg = 1 + s2 y
    const cd x = s2 * y;
    // log(1 + x) / s2; series for tiny x, where 1 + x would lose x's digits.
    const cd log_over_s2 =
        std::abs(x) < 1e-4 ? y * (1.0 - x * (0.5 - x / 3.0)) : std::log(1.0 + x) / s2;
    return std::exp(p.kappa * p.theta * (h * T - 2.0 * log_over_s2) +
                    p.v0 * h * (1.0 - decay) / (1.0 - g * decay));
}

// European option price under Heston. Lewis (2001), with k = log(F / K):
//   call = S e^{-qT} - sqrt(S K) e^{-(r+q)T/2} / pi
//          * Integral_0^inf Re[ e^{i u k} phi(u - i/2) ] / (u^2 + 1/4) du
// The put follows from parity. Absolute accuracy is about 1e-12 * S, so a far
// out-of-the-money price has few significant digits (it is a difference).
inline double heston_price(OptionType type, const HestonParams& p, double strike, double T,
                           double tol = 1e-12) {
    if (!(p.spot0 > 0.0) || !(strike > 0.0) || !(T > 0.0) || !(p.kappa > 0.0) ||
        !(p.theta >= 0.0) || !(p.v0 >= 0.0) || !(p.sigma >= 0.0) || !(std::abs(p.rho) <= 1.0))
        throw std::invalid_argument("heston_price: invalid parameters");
    constexpr double kPi = 3.14159265358979323846;
    const double k = std::log(p.spot0 / strike) + (p.rate - p.div) * T;
    const auto integrand = [&](double u) {
        const std::complex<double> phi = heston_cf({u, -0.5}, p, T);
        return (std::cos(u * k) * phi.real() - std::sin(u * k) * phi.imag()) / (u * u + 0.25);
    };
    const double df_q = std::exp(-p.div * T), df_r = std::exp(-p.rate * T);
    const double call = p.spot0 * df_q - std::sqrt(p.spot0 * strike) *
                                             std::exp(-0.5 * (p.rate + p.div) * T) / kPi *
                                             integrate_to_infinity(integrand, tol);
    return type == OptionType::Call ? call : call - p.spot0 * df_q + strike * df_r;
}

}  // namespace mcp::analytic
