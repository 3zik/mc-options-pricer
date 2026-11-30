// Heston: characteristic-function price against published values and the
// Black-Scholes limit; both simulation schemes against the semi-analytic price.
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>

#include "mcp/analytic/black_scholes.hpp"
#include "mcp/analytic/heston.hpp"
#include "mcp/engine/mc_engine.hpp"
#include "mcp/models/heston.hpp"
#include "mcp/payoffs/european.hpp"

using Catch::Matchers::WithinAbs;
using namespace mcp::analytic;
using mcp::HestonParams;

namespace {
constexpr double kNumSe = 4.0;

// Feller satisfied (2 kappa theta = 0.16 > sigma^2 = 0.09).
const HestonParams kMild{100.0, 0.03, 0.0, 0.04, 2.0, 0.04, 0.3, -0.7};
// Feller violated (0.04 << 1): Andersen (2008) case I, maturity 10.
const HestonParams kHard{100.0, 0.0, 0.0, 0.04, 0.5, 0.04, 1.0, -0.9};

mcp::McConfig config(std::uint64_t n, std::size_t steps) {
    mcp::McConfig cfg;
    cfg.n_paths = n;
    cfg.n_steps = steps;
    cfg.seed = 20261116;
    cfg.n_threads = 2;
    return cfg;
}
}  // namespace

TEST_CASE("Gauss-Kronrod integrator: the 15-point rule is exact for degree 22", "[heston]") {
    // tol = inf forces a single panel, so this checks the node and weight tables.
    const double inf = std::numeric_limits<double>::infinity();
    CHECK_THAT(integrate([](double x) { return std::pow(x, 22); }, -1.0, 1.0, inf),
               WithinAbs(2.0 / 23.0, 1e-15));
    CHECK_THAT(integrate([](double) { return 1.0; }, 0.0, 3.0, inf), WithinAbs(3.0, 1e-15));
    // Adaptive: a peaked integrand, and a semi-infinite oscillating one.
    CHECK_THAT(integrate([](double x) { return 1.0 / (1e-4 + x * x); }, -1.0, 1.0),
               WithinAbs(200.0 * std::atan(100.0), 1e-10));
    CHECK_THAT(integrate_to_infinity([](double x) { return std::exp(-x) * std::cos(3.0 * x); }),
               WithinAbs(0.1, 1e-12));
}

TEST_CASE("Heston characteristic-function price matches published values", "[heston]") {
    // Provenance of every value here: docs/DESIGN.md R4.
    // Broadie & Kaya (2006) parameter sets and "true option price"; confirmed
    // through a secondary source that quotes them, table numbers not checked.
    CHECK_THAT(heston_price(OptionType::Call, {100, 0.0319, 0, 0.010201, 6.21, 0.019, 0.61, -0.70},
                            100, 1.0),
               WithinAbs(6.8061, 5e-5));
    CHECK_THAT(heston_price(OptionType::Call, {100, 0.05, 0, 0.09, 2.0, 0.09, 1.0, -0.30}, 100, 5.0),
               WithinAbs(34.9998, 5e-5));

    // Andersen's cases I and II (parameters checked against Table 1 of the
    // working paper). The paper tabulates biases, not prices: 13.085 and
    // 16.649 are recalled values that this code reproduces, not citations.
    CHECK_THAT(heston_price(OptionType::Call, {100, 0, 0, 0.04, 0.5, 0.04, 1.0, -0.9}, 100, 10.0),
               WithinAbs(13.085, 5e-4));
    CHECK_THAT(heston_price(OptionType::Call, {100, 0, 0, 0.04, 0.3, 0.04, 0.9, -0.5}, 100, 15.0),
               WithinAbs(16.649, 5e-4));

    // Lewis's high-precision reference set (Wilmott forum, "Heston - Reference
    // Prices", Dec 2015; digits checked against the post): S=100, r=1%, q=2%,
    // T=1, v0=0.04, kappa=4, theta=0.25, sigma=1, rho=-0.5.
    const HestonParams lewis{100, 0.01, 0.02, 0.04, 4.0, 0.25, 1.0, -0.5};
    const double strikes[] = {80, 90, 100, 110, 120};
    const double calls[] = {26.774758743998854, 20.933349000596710, 16.070154917028834,
                            12.132211516709845, 9.024913483457836};
    for (int i = 0; i < 5; ++i) {
        CAPTURE(strikes[i]);
        CHECK_THAT(heston_price(OptionType::Call, lewis, strikes[i], 1.0),
                   WithinAbs(calls[i], 1e-10));
    }
    CHECK_THAT(heston_price(OptionType::Put, lewis, 80, 1.0), WithinAbs(7.958878113256768, 1e-10));
}

TEST_CASE("Heston price tends to Black-Scholes as vol-of-vol goes to zero", "[heston]") {
    for (const double K : {70.0, 100.0, 140.0}) {
        CAPTURE(K);
        // v0 = theta: constant variance 0.04.
        const double bs = black_scholes(OptionType::Call, {100, K, 0.03, 0.01, 0.2, 2.0}).price;
        CHECK_THAT(heston_price(OptionType::Call, {100, 0.03, 0.01, 0.04, 1.5, 0.04, 0.0, -0.7}, K, 2.0),
                   WithinAbs(bs, 1e-10));
        // The difference is O(sigma): it must shrink 10x when sigma does.
        const double e2 = std::abs(
            heston_price(OptionType::Call, {100, 0.03, 0.01, 0.04, 1.5, 0.04, 1e-2, -0.7}, K, 2.0) - bs);
        const double e3 = std::abs(
            heston_price(OptionType::Call, {100, 0.03, 0.01, 0.04, 1.5, 0.04, 1e-3, -0.7}, K, 2.0) - bs);
        CHECK(e2 < 0.1);
        CHECK(e3 < 0.11 * e2);

        // v0 != theta, sigma = 0: deterministic variance, so Black-Scholes with
        // the time-averaged variance theta + (v0 - theta)(1 - e^{-kappa T})/(kappa T).
        const double kappa = 1.5, theta = 0.04, v0 = 0.09, T = 2.0;
        const double avg = theta + (v0 - theta) * (1.0 - std::exp(-kappa * T)) / (kappa * T);
        const double bs_avg =
            black_scholes(OptionType::Put, {100, K, 0.03, 0.01, std::sqrt(avg), T}).price;
        CHECK_THAT(heston_price(OptionType::Put, {100, 0.03, 0.01, v0, kappa, theta, 0.0, 0.3}, K, T),
                   WithinAbs(bs_avg, 1e-10));
    }
}

TEST_CASE("Heston schemes keep the discounted spot a martingale", "[heston]") {
    // Exact for Euler in log space and for QE with the martingale correction,
    // at any step size, even where the option price is badly biased.
    for (const std::size_t steps : {1u, 4u}) {
        CAPTURE(steps);
        const auto eu = mcp::price(mcp::HestonEuler{kMild}, mcp::Forward{0.0}, 1.0, config(400'000, steps));
        const auto qe = mcp::price(mcp::HestonQE{kMild}, mcp::Forward{0.0}, 1.0, config(400'000, steps));
        CHECK(std::abs(eu.price - 100.0) <= kNumSe * eu.std_error);
        CHECK(std::abs(qe.price - 100.0) <= kNumSe * qe.std_error);
    }
    const auto hard = mcp::price(mcp::HestonQE{kHard}, mcp::Forward{0.0}, 10.0, config(400'000, 10));
    CHECK(std::abs(hard.price - 100.0) <= kNumSe * hard.std_error);
}

TEST_CASE("Heston QE converges to the semi-analytic price", "[heston][slow]") {
    // Tolerance: 4 standard errors plus 0.02 for the remaining step bias
    // (bounded by about 0.002 on set B and 0.01 on set A: both are under
    // 5 standard errors in docs/results/heston.md section 2).
    const double mild = heston_price(OptionType::Call, kMild, 100, 1.0);
    const auto a = mcp::price(mcp::HestonQE{kMild}, mcp::EuropeanCall{100}, 1.0, config(1'000'000, 16));
    CHECK(std::abs(a.price - mild) <= kNumSe * a.std_error + 0.02);

    const double hard = heston_price(OptionType::Call, kHard, 100, 10.0);
    const auto b = mcp::price(mcp::HestonQE{kHard}, mcp::EuropeanCall{100}, 10.0, config(1'000'000, 80));
    CHECK(std::abs(b.price - hard) <= kNumSe * b.std_error + 0.02);
}

TEST_CASE("Heston Euler (full truncation) converges to the semi-analytic price",
          "[heston][slow]") {
    const double ref = heston_price(OptionType::Call, kMild, 100, 1.0);
    const auto coarse = mcp::price(mcp::HestonEuler{kMild}, mcp::EuropeanCall{100}, 1.0, config(1'000'000, 2));
    const auto fine = mcp::price(mcp::HestonEuler{kMild}, mcp::EuropeanCall{100}, 1.0, config(1'000'000, 128));
    // Coarse: the bias is visible. Fine: within 4 standard errors plus 0.01.
    CHECK(std::abs(coarse.price - ref) > kNumSe * coarse.std_error);
    CHECK(std::abs(fine.price - ref) <= kNumSe * fine.std_error + 0.01);
    CHECK(std::abs(fine.price - ref) < std::abs(coarse.price - ref));
}

// The at-the-money price hardly depends on rho (9.2425 at -0.7, 9.2236 at 0),
// so the tests above pass with the correlation deleted from a scheme. The
// wings carry the skew: with rho = 0 the K = 80 put is 0.90 instead of 1.33
// and the K = 120 call 2.70 instead of 1.84. Tolerance: 4 standard errors
// (about 0.02) plus the same step-bias allowances as above.
TEST_CASE("Heston schemes price the skew: out-of-the-money options on set B", "[heston][slow]") {
    const double put = heston_price(OptionType::Put, kMild, 80, 1.0);
    const double call = heston_price(OptionType::Call, kMild, 120, 1.0);
    const auto check = [&](const auto& scheme, std::size_t steps, double allowance) {
        const auto p = mcp::price(scheme, mcp::EuropeanPut{80}, 1.0, config(1'000'000, steps));
        const auto c = mcp::price(scheme, mcp::EuropeanCall{120}, 1.0, config(1'000'000, steps));
        CHECK(std::abs(p.price - put) <= kNumSe * p.std_error + allowance);
        CHECK(std::abs(c.price - call) <= kNumSe * c.std_error + allowance);
    };
    SECTION("Euler, 128 steps") { check(mcp::HestonEuler{kMild}, 128, 0.01); }
    SECTION("QE-M, 16 steps") { check(mcp::HestonQE{kMild}, 16, 0.02); }
}

// rho > 0: the martingale correction uses A > 0 here (the moment generating
// function of v', not just its mean). Forward at 4 SE; wings at 4 SE + 0.01.
TEST_CASE("Heston QE-M with positive correlation", "[heston][slow]") {
    const HestonParams p{100.0, 0.02, 0.0, 0.04, 2.0, 0.04, 0.4, 0.7};
    const double T = 0.5;
    const mcp::McConfig cfg = config(1'000'000, 32);
    const auto fwd = mcp::price(mcp::HestonQE{p}, mcp::Forward{0.0}, T, cfg);
    CHECK(std::abs(fwd.price - 100.0) <= kNumSe * fwd.std_error);
    const auto put = mcp::price(mcp::HestonQE{p}, mcp::EuropeanPut{90}, T, cfg);
    const auto call = mcp::price(mcp::HestonQE{p}, mcp::EuropeanCall{120}, T, cfg);
    CHECK(std::abs(put.price - heston_price(OptionType::Put, p, 90, T)) <= kNumSe * put.std_error + 0.01);
    CHECK(std::abs(call.price - heston_price(OptionType::Call, p, 120, T)) <= kNumSe * call.std_error + 0.01);
}

// HestonQE divides by sigma. The result is NaN, which used to be reported as
// price NaN with standard error 0; the engine now throws.
TEST_CASE("Parameters a model cannot simulate throw instead of returning NaN", "[heston]") {
    const HestonParams no_vol_of_vol{100.0, 0.03, 0.0, 0.04, 2.0, 0.04, 0.0, -0.7};
    CHECK_THROWS_AS(mcp::price(mcp::HestonQE{no_vol_of_vol}, mcp::EuropeanCall{100}, 1.0, config(1000, 4)),
                    std::domain_error);
    // The Euler scheme handles sigma = 0 (deterministic variance).
    CHECK_NOTHROW(mcp::price(mcp::HestonEuler{no_vol_of_vol}, mcp::EuropeanCall{100}, 1.0, config(1000, 4)));
}
