// Asian and barrier payoffs against closed forms.
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <cmath>

#include "mcp/analytic/black_scholes.hpp"
#include "mcp/analytic/exotics.hpp"
#include "mcp/analytic/heston.hpp"  // integrate()
#include "mcp/engine/estimate.hpp"
#include "mcp/models/gbm.hpp"
#include "mcp/payoffs/european.hpp"
#include "mcp/payoffs/path_dependent.hpp"

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;
using namespace mcp::analytic;

namespace {
constexpr double kS = 100.0, kK = 100.0, kR = 0.05, kQ = 0.02, kVol = 0.2, kT = 1.0;
constexpr double kNumSe = 4.0;
const mcp::Gbm kModel{kS, kR, kQ, kVol};
const BsInputs kIn{kS, kK, kR, kQ, kVol, kT};

mcp::McConfig config(std::uint64_t n, std::size_t steps) {
    mcp::McConfig cfg;
    cfg.n_paths = n;
    cfg.n_steps = steps;
    cfg.seed = 314159;
    cfg.n_threads = 2;
    return cfg;
}
}  // namespace

TEST_CASE("Geometric Asian closed form: one date is Black-Scholes; MC agrees for many", "[asian]") {
    CHECK_THAT(geometric_asian_call(kIn, 1),
               WithinRel(black_scholes(OptionType::Call, kIn).price, 1e-12));
    for (const std::size_t m : {2u, 12u, 50u}) {
        CAPTURE(m);
        const auto mc = mcp::price(kModel, mcp::GeometricAsianCall{kK}, kT, config(200'000, m));
        CHECK(std::abs(mc.price - geometric_asian_call(kIn, m)) <= kNumSe * mc.std_error);
    }
}

TEST_CASE("Arithmetic Asian with one monitoring date is the European call", "[asian]") {
    const auto mc = mcp::price(kModel, mcp::ArithmeticAsianCall{kK}, kT, config(200'000, 1));
    const auto eu = mcp::price(kModel, mcp::EuropeanCall{kK}, kT, config(200'000, 1));
    CHECK(mc.price == eu.price);  // same paths, same payoff
}

TEST_CASE("Arithmetic Asian: geometric control variate agrees with plain MC, VRF > 500",
          "[asian]") {
    const std::size_t m = 12;
    const mcp::McConfig cfg = config(200'000, m);
    const double geo = geometric_asian_call(kIn, m);
    const mcp::Control<mcp::GeometricAsianCall> control{
        mcp::GeometricAsianCall{kK}, geo / kModel.discount_factor(kT), 0};
    const auto e = mcp::price_cv(kModel, mcp::ArithmeticAsianCall{kK}, control, kT, cfg);

    // Independent check of the controlled price: a plain run on another seed.
    mcp::McConfig other = cfg;
    other.seed = 271828;
    const auto plain = mcp::price(kModel, mcp::ArithmeticAsianCall{kK}, kT, other);
    CHECK(std::abs(e.controlled.price - plain.price) <=
          kNumSe * std::hypot(e.controlled.std_error, plain.std_error));

    CHECK(e.controlled.price > geo);  // AM >= GM path by path
    CHECK(e.corr > 0.999);
    CHECK(std::pow(e.plain.std_error / e.controlled.std_error, 2) > 500.0);
}

TEST_CASE("Up-and-out closed form: limits", "[barrier]") {
    const double vanilla = black_scholes(OptionType::Call, kIn).price;
    CHECK_THAT(up_and_out_call(kIn, 1e6), WithinRel(vanilla, 1e-10));  // barrier never hit
    CHECK(up_and_out_call(kIn, kS) == 0.0);                             // already knocked out
    CHECK(up_and_out_call(kIn, kK) == 0.0);                             // B <= K: never pays
    CHECK_THAT(up_and_out_call(kIn, kS * (1 + 1e-9)), WithinAbs(0.0, 1e-6));  // continuous at S = B
    const double p = up_and_out_call(kIn, 120.0);
    CHECK(p > 0.0);
    CHECK(p < vanilla);
}

// Independent of the reflection-principle formula: given S_T, a Brownian
// bridge in log space crosses log B with probability
//   exp(-2 ln(B/S0) ln(B/S_T) / (sigma^2 T)),
// whatever the drift. So the price is a one-dimensional integral over S_T.
TEST_CASE("Up-and-out closed form equals the Brownian-bridge integral", "[barrier]") {
    struct Case {
        double S, K, B, r, q, vol, T;
    };
    for (const Case& c : {Case{100, 100, 120, 0.05, 0.02, 0.2, 1.0}, Case{100, 90, 130, 0.01, 0.06, 0.35, 2.0},
                          Case{50, 55, 60, 0.08, 0.0, 0.15, 0.25}}) {
        CAPTURE(c.S, c.K, c.B);
        const double sd = c.vol * std::sqrt(c.T);
        const double mu = (c.r - c.q - 0.5 * c.vol * c.vol) * c.T;
        const auto integrand = [&](double z) {
            const double st = c.S * std::exp(mu + sd * z);
            const double hit = std::exp(-2.0 * std::log(c.B / c.S) * std::log(c.B / st) / (sd * sd));
            return normal_pdf(z) * (st - c.K) * (1.0 - hit);
        };
        const double z_k = (std::log(c.K / c.S) - mu) / sd, z_b = (std::log(c.B / c.S) - mu) / sd;
        CHECK_THAT(up_and_out_call({c.S, c.K, c.r, c.q, c.vol, c.T}, c.B),
                   WithinAbs(std::exp(-c.r * c.T) * integrate(integrand, z_k, z_b, 1e-13), 1e-12));
    }
}

TEST_CASE("Discrete up-and-out: biased above the continuous formula, fixed by the BGK shift",
          "[barrier][slow]") {
    const double B = 120.0;
    const double continuous = up_and_out_call(kIn, B);
    double previous_bias = 1e9;
    for (const std::size_t m : {10u, 50u, 250u}) {
        CAPTURE(m);
        const auto mc = mcp::price(kModel, mcp::UpAndOutCall{kK, B}, kT, config(400'000, m));
        // Fewer monitoring dates -> fewer knock-outs -> a higher price. The
        // gap is far outside the noise and shrinks as m grows.
        const double bias = mc.price - continuous;
        CHECK(bias > kNumSe * mc.std_error);
        CHECK(bias < previous_bias);
        previous_bias = bias;

        // BGK is an asymptotic approximation, not exact: its measured error
        // here is 1.5% at m = 52 and 0.6% at m = 252 (docs/results/tier1.md),
        // and worse below that. Tolerance: 4 standard errors plus 2% of the
        // price, for m >= 50. The uncorrected bias is 28% and 12% there.
        if (m < 50) continue;
        const double bgk = up_and_out_call(kIn, bgk_barrier(B, kVol, kT / static_cast<double>(m), +1.0));
        CHECK(std::abs(mc.price - bgk) <= kNumSe * mc.std_error + 0.02 * bgk);
    }
}

TEST_CASE("A barrier below every path knocks everything out", "[barrier]") {
    const auto mc = mcp::price(kModel, mcp::UpAndOutCall{kK, 1e-9}, kT, config(1000, 4));
    CHECK(mc.price == 0.0);
}
