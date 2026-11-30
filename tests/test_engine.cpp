// Monte Carlo engine against Black-Scholes.
//
// Statistical tolerance: |MC - exact| <= 4 standard errors. For a correct
// estimator that fails with probability 6.3e-5 per check. The seed is fixed,
// so a given build either passes or fails deterministically; the bound says
// how unlucky a seed would have to be to fail a correct implementation
// (about 0.4% over the ~60 checks in this file).
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <atomic>
#include <cmath>
#include <stdexcept>
#include <vector>

#include "mcp/analytic/black_scholes.hpp"
#include "mcp/engine/mc_engine.hpp"
#include "mcp/models/gbm.hpp"
#include "mcp/payoffs/european.hpp"

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;
using mcp::analytic::black_scholes;
using mcp::analytic::OptionType;

namespace {
constexpr double kSpot = 100.0, kRate = 0.03, kDiv = 0.01;
constexpr double kNumSe = 4.0;
// The 4-standard-error test rests on the CLT, which needs enough paths to
// finish in the money. For a deep OTM option where fewer than ~100 paths are
// expected to pay (e.g. the K=80, T=0.25, sigma=10% put: about 0.02 paths out
// of 200k), the sample standard error is itself unreliable or exactly zero.
// Those grid points only get a one-sided sanity check.
constexpr double kMinItmPaths = 100.0;
}  // namespace

static_assert(mcp::Model<mcp::Gbm>);
static_assert(mcp::Payoff<mcp::EuropeanCall>);
static_assert(mcp::Payoff<mcp::EuropeanPut>);
static_assert(mcp::rng::NormalSource<mcp::rng::PhiloxNormal>);

TEST_CASE("MC prices are within 4 standard errors of Black-Scholes on a grid", "[engine][slow]") {
    mcp::McConfig cfg;
    cfg.n_paths = 200'000;
    cfg.seed = 20261116;
    cfg.n_threads = 2;

    int checked = 0;
    for (const double K : {80.0, 100.0, 120.0}) {
        for (const double T : {0.25, 1.0, 2.0}) {
            for (const double sigma : {0.1, 0.2, 0.4}) {
                const mcp::Gbm model{kSpot, kRate, kDiv, sigma};
                const mcp::analytic::BsInputs in{kSpot, K, kRate, kDiv, sigma, T};
                CAPTURE(K, T, sigma);

                // Expected number of in-the-money paths: N * N(+/- d2).
                const double d2 = (std::log(kSpot / K) + (kRate - kDiv - 0.5 * sigma * sigma) * T) /
                                  (sigma * std::sqrt(T));
                const auto expected_itm = [&](double sign) {
                    return static_cast<double>(cfg.n_paths) * mcp::analytic::normal_cdf(sign * d2);
                };

                const auto call = mcp::price(model, mcp::EuropeanCall{K}, T, cfg);
                const double bs_call = black_scholes(OptionType::Call, in).price;
                CHECK(call.n_paths == cfg.n_paths);
                if (expected_itm(+1.0) >= kMinItmPaths) {
                    CHECK(std::abs(call.price - bs_call) <= kNumSe * call.std_error);
                    ++checked;
                } else {
                    CHECK(call.price <= bs_call + kNumSe * call.std_error + 1e-3);
                }

                const auto put = mcp::price(model, mcp::EuropeanPut{K}, T, cfg);
                const double bs_put = black_scholes(OptionType::Put, in).price;
                if (expected_itm(-1.0) >= kMinItmPaths) {
                    CHECK(std::abs(put.price - bs_put) <= kNumSe * put.std_error);
                    ++checked;
                } else {
                    CHECK(put.price <= bs_put + kNumSe * put.std_error + 1e-3);
                }

                // The error bar itself must be sane: positive unless the
                // option is so far out of the money that no path paid.
                CHECK(call.std_error >= 0.0);
                CHECK(call.ci_lo <= call.price);
                CHECK(call.price <= call.ci_hi);
            }
        }
    }
    // 54 option/parameter combinations; only the deep out-of-the-money,
    // short-dated, low-vol corners may be excluded.
    CHECK(checked >= 50);
}

// Multi-step GBM is exact in distribution for any step count, so the same
// 4-standard-error tolerance applies with no bias allowance.
TEST_CASE("Multi-step GBM prices agree with Black-Scholes", "[engine][slow]") {
    const double K = 105.0, T = 1.5, sigma = 0.25;
    const mcp::Gbm model{kSpot, kRate, kDiv, sigma};
    const double bs =
        black_scholes(OptionType::Call, {kSpot, K, kRate, kDiv, sigma, T}).price;

    mcp::McConfig cfg;
    cfg.n_paths = 200'000;
    cfg.n_threads = 2;
    for (const std::size_t steps : {1u, 2u, 3u, 16u, 63u}) {  // odd and even: both carry paths
        cfg.n_steps = steps;
        CAPTURE(steps);
        const auto r = mcp::price(model, mcp::EuropeanCall{K}, T, cfg);
        CHECK(std::abs(r.price - bs) <= kNumSe * r.std_error);
    }
}

// Put-call parity, two ways.
//  1. Path by path, max(S-K,0) - max(K-S,0) == S-K exactly, so with a shared
//     seed MC call - MC put must equal the MC forward up to summation
//     rounding (tolerance 1e-10 relative).
//  2. The MC forward must be within 4 standard errors of S e^{-qT} - K e^{-rT}.
TEST_CASE("Monte Carlo prices satisfy put-call parity", "[engine][slow]") {
    mcp::McConfig cfg;
    cfg.n_paths = 400'000;
    cfg.n_threads = 2;

    for (const double K : {90.0, 100.0, 115.0}) {
        const double T = 1.0, sigma = 0.3;
        const mcp::Gbm model{kSpot, kRate, kDiv, sigma};
        CAPTURE(K);

        const auto call = mcp::price(model, mcp::EuropeanCall{K}, T, cfg);
        const auto put = mcp::price(model, mcp::EuropeanPut{K}, T, cfg);
        const auto fwd = mcp::price(model, mcp::Forward{K}, T, cfg);

        CHECK_THAT(call.price - put.price, WithinAbs(fwd.price, 1e-10 * kSpot));

        const double exact = kSpot * std::exp(-kDiv * T) - K * std::exp(-kRate * T);
        CHECK(std::abs(fwd.price - exact) <= kNumSe * fwd.std_error);
    }
}

// The standard error should fall like 1/sqrt(N): 16x the paths, 1/4 the error.
// The ratio of two sample standard deviations at these sizes is accurate to
// well under 5%.
TEST_CASE("Standard error scales as 1/sqrt(N)", "[engine]") {
    const mcp::Gbm model{kSpot, kRate, kDiv, 0.2};
    mcp::McConfig cfg;
    cfg.n_threads = 2;
    cfg.n_paths = 50'000;
    const auto small = mcp::price(model, mcp::EuropeanCall{100.0}, 1.0, cfg);
    cfg.n_paths = 800'000;
    const auto large = mcp::price(model, mcp::EuropeanCall{100.0}, 1.0, cfg);
    CHECK_THAT(small.std_error / large.std_error, WithinRel(4.0, 0.05));
}

// The reported standard error must match the analytic one. For a forward,
// Var(S_T) = F^2 (e^{sigma^2 T} - 1) with F = S0 e^{(r-q)T}. The sample
// standard deviation of n = 400k draws is accurate to roughly 1%
// (heavier-than-normal tails); tolerance 3%.
TEST_CASE("Reported standard error matches the analytic variance", "[engine]") {
    const double T = 1.0, sigma = 0.3;
    const mcp::Gbm model{kSpot, kRate, kDiv, sigma};
    mcp::McConfig cfg;
    cfg.n_paths = 400'000;
    cfg.n_threads = 2;
    const auto fwd = mcp::price(model, mcp::Forward{100.0}, T, cfg);

    const double F = kSpot * std::exp((kRate - kDiv) * T);
    const double sd = F * std::sqrt(std::exp(sigma * sigma * T) - 1.0);
    const double expected = std::exp(-kRate * T) * sd / std::sqrt(400'000.0);
    CHECK_THAT(fwd.std_error, WithinRel(expected, 0.03));
}

TEST_CASE("Engine rejects invalid configurations", "[engine]") {
    const mcp::Gbm model{kSpot, kRate, kDiv, 0.2};
    mcp::McConfig cfg;
    cfg.n_paths = 1;
    CHECK_THROWS_AS(mcp::price(model, mcp::EuropeanCall{100.0}, 1.0, cfg), std::invalid_argument);
    cfg = {};
    cfg.n_steps = 0;
    CHECK_THROWS_AS(mcp::price(model, mcp::EuropeanCall{100.0}, 1.0, cfg), std::invalid_argument);
    cfg = {};
    cfg.block_size = 0;
    CHECK_THROWS_AS(mcp::price(model, mcp::EuropeanCall{100.0}, 1.0, cfg), std::invalid_argument);
    cfg = {};
    CHECK_THROWS_AS(mcp::price(model, mcp::EuropeanCall{100.0}, 0.0, cfg), std::invalid_argument);
}

TEST_CASE("pairwise_reduce uses a fixed tree and sums correctly", "[engine]") {
    std::vector<mcp::BlockStats> xs;
    for (int i = 1; i <= 1000; ++i) {
        const double v = static_cast<double>(i);
        xs.push_back({1, v, v * v});
    }
    const auto total = mcp::pairwise_reduce(std::span<const mcp::BlockStats>(xs));
    CHECK(total.n == 1000);
    CHECK(total.sum == 500500.0);          // exact: all partial sums are integers < 2^53
    CHECK(total.sum_sq == 333833500.0);
}

// A payoff that asks for the whole path gets n_steps + 1 observations, the
// first being exactly S(0), and its terminal value matches the terminal-only run.
// S0 = 3.7 because exp(log(3.7)) != 3.7 (checked on glibc and MSVC), so the
// exact comparison fails if observation 0 is recomputed from log S0.
struct TerminalViaPath {
    double s0;
    double strike;
    bool requires_path() const { return true; }
    void operator()(mcp::PathView v, std::span<double> out) const {
        for (std::size_t i = 0; i < v.n_paths(); ++i) {
            out[i] = (v.n_times == 9 && v.at(0)[i] == s0)
                         ? std::max(v.terminal()[i] - strike, 0.0)
                         : -1e300;  // poison the result if the layout is wrong
        }
    }
};

TEST_CASE("Full-path storage gives the same result as terminal-only", "[engine]") {
    const double s0 = 3.7;
    const mcp::Gbm model{s0, kRate, kDiv, 0.2};
    mcp::McConfig cfg;
    cfg.n_paths = 50'000;
    cfg.n_steps = 8;
    cfg.n_threads = 2;
    const auto a = mcp::price(model, mcp::EuropeanCall{s0}, 1.0, cfg);
    const auto b = mcp::price(model, TerminalViaPath{s0, s0}, 1.0, cfg);
    CHECK(a.price == b.price);
    CHECK(a.std_error == b.std_error);
}

// An exception thrown inside a worker must reach the caller as itself, after
// every worker has joined, instead of calling std::terminate.
struct PayoffError : std::runtime_error {
    using std::runtime_error::runtime_error;
};

struct ThrowingPayoff {
    std::atomic<int>* calls;  // blocks evaluated so far, across all threads
    int throw_at;             // throw on this call (0-based)
    bool requires_path() const { return false; }
    void operator()(mcp::PathView v, std::span<double> out) const {
        if (calls->fetch_add(1) == throw_at) throw PayoffError("payoff failed");
        for (std::size_t i = 0; i < v.n_paths(); ++i) out[i] = v.terminal()[i];
    }
};

TEST_CASE("An exception in a worker is rethrown on the calling thread", "[engine]") {
    const mcp::Gbm model{kSpot, kRate, kDiv, 0.2};
    mcp::McConfig cfg;
    cfg.n_paths = 100'000;  // 98 blocks
    for (const unsigned threads : {1u, 4u}) {
        for (const int throw_at : {0, 50}) {
            CAPTURE(threads, throw_at);
            cfg.n_threads = threads;
            std::atomic<int> calls{0};
            CHECK_THROWS_AS(mcp::price(model, ThrowingPayoff{&calls, throw_at}, 1.0, cfg),
                            PayoffError);
            // The other workers stopped early instead of finishing the run.
            CHECK(calls.load() < 98);
        }
    }
    // Every worker throwing at once is also handled (one exception escapes).
    cfg.n_threads = 8;
    struct AlwaysThrows {
        bool requires_path() const { return false; }
        void operator()(mcp::PathView, std::span<double>) const { throw PayoffError("all"); }
    };
    CHECK_THROWS_AS(mcp::price(model, AlwaysThrows{}, 1.0, cfg), PayoffError);
}
