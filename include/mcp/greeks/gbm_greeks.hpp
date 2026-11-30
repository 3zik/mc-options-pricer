// Greeks of a European (terminal) payoff under GBM, three ways.
//
// Pathwise and likelihood-ratio estimators are written as Payoff functionals
// of S(T), so they run through the unchanged price() and get its error bar:
//   pathwise          f'(S_T) * dS_T/dtheta
//   likelihood ratio  f(S_T)  * d log p(S_T; theta)/dtheta
// Both need only S_T because the lognormal law of S_T is known:
//   Z = (log(S_T/S0) - (r - q - sigma^2/2) T) / (sigma sqrt(T)).
//
// Bump-and-revalue uses the multi-leg driver: every leg of a path sees the
// same normals (common random numbers), and the standard error is that of the
// per-path difference. Bumps work for any Model and any Payoff.
#pragma once

#include <cmath>
#include <cstddef>
#include <span>
#include <stdexcept>

#include "mcp/engine/estimate.hpp"
#include "mcp/models/gbm.hpp"

namespace mcp {

enum class Greek { Delta, Vega, Gamma };
enum class GreekMethod { Pathwise, LikelihoodRatio };

// F provides value(s) and dvalue(s) = d value / d s (almost everywhere).
template <class F>
struct GbmGreek {
    Gbm model;
    double maturity;
    F payoff;
    Greek greek;
    GreekMethod method;

    constexpr bool requires_path() const noexcept { return false; }

    void operator()(PathView v, std::span<double> out) const {
        // Pathwise gamma would need f'', which is a Dirac mass for a call.
        if (method == GreekMethod::Pathwise && greek == Greek::Gamma)
            throw std::invalid_argument("there is no pathwise gamma estimator");

        const std::span<const double> s = v.terminal();
        const double s0 = model.spot0, sig = model.vol;
        const double sd = sig * std::sqrt(maturity);  // sigma sqrt(T)
        const double mu = (model.rate - model.div - 0.5 * sig * sig) * maturity;

        for (std::size_t i = 0; i < s.size(); ++i) {
            const double x = std::log(s[i] / s0);
            if (method == GreekMethod::Pathwise) {
                // dS_T/dS0 = S_T/S0;  dS_T/dsigma = S_T (sqrt(T) Z - sigma T).
                const double ds = greek == Greek::Delta ? s[i] / s0
                                                        : s[i] * (x - mu - sd * sd) / sig;
                out[i] = payoff.dvalue(s[i]) * ds;
            } else {
                const double z = (x - mu) / sd;
                const double score =
                    greek == Greek::Delta   ? z / (s0 * sd)
                    : greek == Greek::Vega  ? (z * z - 1.0) / sig - z * sd / sig
                                            : (z * z - z * sd - 1.0) / (s0 * s0 * sd * sd);
                out[i] = payoff.value(s[i]) * score;
            }
        }
    }
};

// Central differences with common random numbers. h is absolute.
// Bias O(h^2). Variance stays bounded as h -> 0 for Lipschitz payoffs (delta
// and vega of a call) but grows like 1/h for a discontinuous payoff or for
// any second difference (gamma), so h must not be tiny there.
template <Model M, Payoff P>
McResult bump_delta(const M& model, const P& payoff, double maturity, const McConfig& cfg,
                    double h) {
    M up = model, dn = model;
    up.spot0 += h;
    dn.spot0 -= h;
    const Leg<M> legs[] = {{up, 0.5 / h, false}, {dn, -0.5 / h, false}};
    return price_legs<M, P>(legs, payoff, maturity, cfg);
}

template <Model M, Payoff P>
McResult bump_vega(const M& model, const P& payoff, double maturity, const McConfig& cfg,
                   double h) {
    M up = model, dn = model;
    up.vol += h;
    dn.vol -= h;
    const Leg<M> legs[] = {{up, 0.5 / h, false}, {dn, -0.5 / h, false}};
    return price_legs<M, P>(legs, payoff, maturity, cfg);
}

template <Model M, Payoff P>
McResult bump_gamma(const M& model, const P& payoff, double maturity, const McConfig& cfg,
                    double h) {
    M up = model, dn = model;
    up.spot0 += h;
    dn.spot0 -= h;
    const double w = 1.0 / (h * h);
    const Leg<M> legs[] = {{up, w, false}, {model, -2.0 * w, false}, {dn, w, false}};
    return price_legs<M, P>(legs, payoff, maturity, cfg);
}

}  // namespace mcp
