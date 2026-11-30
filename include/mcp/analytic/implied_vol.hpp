// Black-Scholes implied volatility.
//
//   1. No-arbitrage bounds:  max(+-(S e^{-qT} - K e^{-rT}), 0) < price < S e^{-qT} (call)
//                                                                       or K e^{-rT} (put).
//      Outside them no volatility exists, and we say so instead of iterating.
//   2. The bounds are also a bracket: price(0+) is the lower bound and
//      price(sigma sqrt(T) = 100) equals the upper bound in double precision.
//   3. Newton from a Corrado-Miller guess (Manaster-Koehler inflection point
//      when Corrado-Miller's square root goes negative). Every iterate
//      tightens the bracket.
//   4. If vega is too small to trust, or a Newton step leaves the bracket, or
//      Newton has not converged in 50 steps: Brent on the current bracket.
//
// Where it degrades is measured in docs/results/tier1.md and explained in
// docs/DESIGN.md V6.
#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "mcp/analytic/black_scholes.hpp"

namespace mcp::analytic {

enum class IvStatus { Ok, BelowLowerBound, AboveUpperBound, NotConverged };

struct IvResult {
    double vol = std::numeric_limits<double>::quiet_NaN();
    IvStatus status = IvStatus::NotConverged;
    int evaluations = 0;  // Black-Scholes evaluations
    bool used_brent = false;
};

// in.vol is ignored.
inline IvResult implied_vol(OptionType type, double price, BsInputs in) {
    if (!(in.spot > 0.0) || !(in.strike > 0.0) || !(in.maturity > 0.0))
        throw std::invalid_argument("implied_vol: spot, strike and maturity must be positive");

    const bool call = type == OptionType::Call;
    const double fwd = in.spot * std::exp(-in.div * in.maturity);     // S e^{-qT}
    const double pvk = in.strike * std::exp(-in.rate * in.maturity);  // K e^{-rT}
    const double lower = std::max(call ? fwd - pvk : pvk - fwd, 0.0);
    const double upper = call ? fwd : pvk;

    IvResult out;
    if (!(price > lower)) return out.status = IvStatus::BelowLowerBound, out;
    if (!(price < upper)) return out.status = IvStatus::AboveUpperBound, out;

    const auto f = [&](double sigma, double* vega) {
        in.vol = sigma;
        const BsResult r = black_scholes(type, in);
        ++out.evaluations;
        if (vega) *vega = r.vega;
        return r.price - price;
    };
    const auto done = [&](double sigma) {
        out.vol = sigma;
        out.status = IvStatus::Ok;
        return out;
    };

    const double sqrt_T = std::sqrt(in.maturity);
    double lo = 0.0, f_lo = lower - price;               // < 0
    double hi = 100.0 / sqrt_T, f_hi = upper - price;    // > 0

    // Initial guess. Corrado-Miller (1996) is accurate to a few vol points over
    // a wide band around the money, so Newton needs 2-4 steps there. Far from
    // the money its radicand is negative; then start at the inflection point
    // of price(sigma), sqrt(2 |log(F/K)| / T), from which Newton converges
    // monotonically (Manaster-Koehler 1982).
    constexpr double kPi = 3.14159265358979323846;
    const double c = call ? price : price + fwd - pvk;  // call price by parity
    const double h = c - 0.5 * (fwd - pvk);
    const double rad = h * h - (fwd - pvk) * (fwd - pvk) / kPi;
    double sigma = rad >= 0.0
                       ? std::sqrt(2.0 * kPi) / (fwd + pvk) * (h + std::sqrt(rad)) / sqrt_T
                       : std::sqrt(2.0 * std::abs(std::log(fwd / pvk)) / in.maturity);
    if (!(sigma > lo && sigma < hi)) sigma = 1.0 / sqrt_T;

    // Below this, moving sigma by 1.00 changes the price by less than the
    // rounding error of the price itself: f / vega is noise.
    const double tiny_vega = std::numeric_limits<double>::epsilon() * (fwd + pvk);

    for (int it = 0; it < 50; ++it) {
        double vega = 0.0;
        const double fs = f(sigma, &vega);
        if (fs == 0.0) return done(sigma);
        if (fs < 0.0) {
            lo = sigma;
            f_lo = fs;
        } else {
            hi = sigma;
            f_hi = fs;
        }
        if (!(vega > tiny_vega)) break;
        const double next = sigma - fs / vega;
        if (!(next > lo && next < hi)) break;
        if (std::abs(next - sigma) <= 1e-12 * next) return done(next);
        sigma = next;
    }

    // Brent (1973): inverse quadratic interpolation / secant, with bisection
    // whenever the interpolated step is not clearly shrinking the bracket.
    out.used_brent = true;
    double a = lo, fa = f_lo, b = hi, fb = f_hi, c_ = hi, fc = f_hi;
    double d = b - a, e = d;
    for (int it = 0; it < 200; ++it) {
        if ((fb > 0.0) == (fc > 0.0)) {  // keep the root between b and c
            c_ = a;
            fc = fa;
            d = e = b - a;
        }
        if (std::abs(fc) < std::abs(fb)) {  // b is the best estimate
            a = b, b = c_, c_ = a;
            fa = fb, fb = fc, fc = fa;
        }
        const double tol = 2.0 * std::numeric_limits<double>::epsilon() * std::abs(b) + 5e-15;
        const double xm = 0.5 * (c_ - b);
        if (std::abs(xm) <= tol || fb == 0.0) return done(b);

        if (std::abs(e) >= tol && std::abs(fa) > std::abs(fb)) {
            const double s = fb / fa;
            double p, q;
            if (a == c_) {  // secant
                p = 2.0 * xm * s;
                q = 1.0 - s;
            } else {  // inverse quadratic
                const double qq = fa / fc, r = fb / fc;
                p = s * (2.0 * xm * qq * (qq - r) - (b - a) * (r - 1.0));
                q = (qq - 1.0) * (r - 1.0) * (s - 1.0);
            }
            if (p > 0.0) q = -q;
            p = std::abs(p);
            if (2.0 * p < std::min(3.0 * xm * q - std::abs(tol * q), std::abs(e * q))) {
                e = d;
                d = p / q;
            } else {
                d = e = xm;
            }
        } else {
            d = e = xm;
        }
        a = b;
        fa = fb;
        b += std::abs(d) > tol ? d : std::copysign(tol, xm);
        fb = f(b, nullptr);
    }
    return out;  // NotConverged
}

}  // namespace mcp::analytic
