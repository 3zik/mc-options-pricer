// Antithetic and control variates. Statistical tolerance: 4 standard errors
// of the estimator under test (see test_engine.cpp for what that means).
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <cmath>

#include "mcp/analytic/black_scholes.hpp"
#include "mcp/engine/estimate.hpp"
#include "mcp/models/gbm.hpp"
#include "mcp/payoffs/european.hpp"

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;
using mcp::analytic::black_scholes;
using mcp::analytic::OptionType;

namespace {
constexpr double kS = 100.0, kK = 105.0, kR = 0.03, kQ = 0.01, kVol = 0.25, kT = 1.0;
const mcp::Gbm kModel{kS, kR, kQ, kVol};
const double kBsCall = black_scholes(OptionType::Call, {kS, kK, kR, kQ, kVol, kT}).price;
const double kMeanST = kS * std::exp((kR - kQ) * kT);

mcp::McConfig config(std::uint64_t n, unsigned threads = 2) {
    mcp::McConfig cfg;
    cfg.n_paths = n;
    cfg.seed = 20261116;
    cfg.n_threads = threads;
    return cfg;
}
mcp::Control<mcp::Forward> spot_control(std::uint64_t pilot = 0) {
    return {mcp::Forward{0.0}, kMeanST, pilot};
}
}  // namespace

TEST_CASE("One leg without a control reproduces price() bitwise", "[vr]") {
    const mcp::McConfig cfg = config(100'000);
    const mcp::Leg<mcp::Gbm> legs[] = {{kModel, 1.0, false}};
    const auto a = mcp::price(kModel, mcp::EuropeanCall{kK}, kT, cfg);
    const auto b = mcp::price_legs<mcp::Gbm, mcp::EuropeanCall>(legs, mcp::EuropeanCall{kK}, kT, cfg);
    CHECK(a.price == b.price);
    CHECK(a.std_error == b.std_error);
}

TEST_CASE("Antithetic call price: within 4 standard errors, variance more than halved", "[vr]") {
    const mcp::McConfig cfg = config(200'000);
    const auto plain = mcp::price(kModel, mcp::EuropeanCall{kK}, kT, cfg);
    const auto anti = mcp::price_antithetic(kModel, mcp::EuropeanCall{kK}, kT, cfg);
    CHECK(std::abs(anti.price - kBsCall) <= 4.0 * anti.std_error);
    // A pair costs two evaluations, so antithetic only pays if the pair
    // variance is below half the single-path variance (negative covariance,
    // guaranteed for a monotone payoff).
    CHECK(anti.std_error * anti.std_error < 0.5 * plain.std_error * plain.std_error);
}

TEST_CASE("Antithetic pairs of a symmetric payoff cancel exactly", "[vr]") {
    // With zero drift in log space, log S_T(Z) = -log S_T(-Z) around log S0,
    // so f(S) = log(S / S0) averages to exactly 0 over each pair. If a pair
    // were ever split or mismatched, the sum would not be 0.
    struct LogReturn {
        double s0;
        bool requires_path() const { return false; }
        void operator()(mcp::PathView v, std::span<double> out) const {
            const auto s = v.terminal();
            for (std::size_t i = 0; i < s.size(); ++i) out[i] = std::log(s[i] / s0);
        }
    };
    const double vol = 0.3;
    const mcp::Gbm driftless{kS, 0.5 * vol * vol, 0.0, vol};  // r - q - vol^2/2 = 0
    mcp::McConfig cfg = config(10'000, 3);
    cfg.block_size = 37;  // odd, and does not divide n_paths
    cfg.n_steps = 5;      // odd step count: exercises the carried Philox half
    const auto r = mcp::price_antithetic(driftless, LogReturn{kS}, kT, cfg);
    CHECK_THAT(r.price, WithinAbs(0.0, 1e-14));
    CHECK_THAT(r.std_error, WithinAbs(0.0, 1e-14));
}

TEST_CASE("Antithetic and control-variate estimates are bitwise identical at any thread count",
          "[vr][repro]") {
    mcp::McConfig cfg = config(50'000, 1);
    cfg.n_steps = 3;
    const auto anti1 = mcp::price_antithetic(kModel, mcp::EuropeanCall{kK}, kT, cfg);
    const auto cv1 = mcp::price_cv(kModel, mcp::EuropeanCall{kK}, spot_control(1000), kT, cfg);
    for (const unsigned threads : {2u, 4u, 8u}) {
        cfg.n_threads = threads;
        const auto anti = mcp::price_antithetic(kModel, mcp::EuropeanCall{kK}, kT, cfg);
        const auto cv = mcp::price_cv(kModel, mcp::EuropeanCall{kK}, spot_control(1000), kT, cfg);
        CHECK(anti.price == anti1.price);
        CHECK(anti.std_error == anti1.std_error);
        CHECK(cv.controlled.price == cv1.controlled.price);
        CHECK(cv.controlled.std_error == cv1.controlled.std_error);
        CHECK(cv.beta == cv1.beta);
    }
    // Block size changes only the summation grouping, never which paths pair up.
    cfg.block_size = 7;
    const auto anti7 = mcp::price_antithetic(kModel, mcp::EuropeanCall{kK}, kT, cfg);
    CHECK_THAT(anti7.price, WithinRel(anti1.price, 1e-12));
}

TEST_CASE("Control variate S(T): within 4 standard errors, pilot beta near-optimal", "[vr]") {
    const mcp::McConfig cfg = config(200'000);
    for (const std::uint64_t pilot : {std::uint64_t{0}, std::uint64_t{20'000}}) {
        CAPTURE(pilot);
        const auto e = mcp::price_cv(kModel, mcp::EuropeanCall{kK}, spot_control(pilot), kT, cfg);
        CHECK(std::abs(e.controlled.price - kBsCall) <= 4.0 * e.controlled.std_error);
        CHECK(e.corr > 0.8);
        CHECK(e.beta > 0.0);
        const double vrf = std::pow(e.plain.std_error / e.controlled.std_error, 2);
        // With same-sample beta, VRF (1 - corr^2) = (n - 2)/(n - 1) for any
        // data: an identity, not evidence. It is a real check only for the
        // pilot beta, which must be close to optimal: 2% either way.
        if (pilot > 0) CHECK_THAT(vrf, WithinRel(1.0 / (1.0 - e.corr * e.corr), 0.02));
    }
}

TEST_CASE("A control equal to the payoff removes all the variance", "[vr]") {
    const mcp::McConfig cfg = config(20'000);
    const auto e = mcp::price_cv(kModel, mcp::Forward{0.0}, spot_control(), kT, cfg);
    CHECK_THAT(e.beta, WithinRel(1.0, 1e-9));
    CHECK_THAT(e.controlled.price, WithinRel(kS * std::exp(-kQ * kT), 1e-9));
    CHECK(e.controlled.std_error < 1e-6);
    CHECK(e.plain.std_error > 0.01);
}
