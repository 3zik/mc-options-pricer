// Fixed-seed regression: pins the exact bits of price and standard error for a
// few configurations. It catches accidental changes to the RNG, the dimension
// numbering, the block decomposition or the reduction order, any of which
// shifts the last bits even when every statistical test still passes.
//
// If you change one of those on purpose, update the constants and say why in
// the commit message. Capture new values from the failure message (it prints the
// actual bits).
//
// The values are per math library. exp/log are not correctly rounded on every
// platform, so glibc (GCC and Clang on Linux) and the MSVC UCRT can disagree in
// the last bits; see DESIGN.md "Reproducibility: what is and is not promised".
// The values below were captured from the original engine before the build/test
// refactors, so they also prove those refactors changed nothing.
#include <catch2/catch_test_macros.hpp>

#include <bit>
#include <cmath>
#include <cstdint>

#include "mcp/engine/estimate.hpp"
#include "mcp/engine/mc_engine.hpp"
#include "mcp/models/gbm.hpp"
#include "mcp/models/heston.hpp"
#include "mcp/payoffs/european.hpp"
#include "mcp/rng/normal_source.hpp"

namespace {

std::uint64_t bits(double x) { return std::bit_cast<std::uint64_t>(x); }

#if defined(_MSC_VER)
constexpr std::uint64_t kPut7StdError = 0x3facd467ada73950;  // MSVC UCRT
#else
constexpr std::uint64_t kPut7StdError = 0x3facd467ada7394e;  // glibc
#endif

template <class P>
void check_pinned(const mcp::Gbm& model, const P& payoff, double maturity, mcp::McConfig cfg,
                  std::uint64_t price_bits, std::uint64_t se_bits) {
    for (const unsigned threads : {1u, 3u}) {
        cfg.n_threads = threads;
        CAPTURE(threads);
        const auto r = mcp::price(model, payoff, maturity, cfg);
        CAPTURE(r.price, r.std_error);
        CHECK(bits(r.price) == price_bits);
        CHECK(bits(r.std_error) == se_bits);
    }
}

}  // namespace

TEST_CASE("Regression: one-step call, default block size", "[regression]") {
    mcp::McConfig cfg;
    cfg.n_paths = 100'000;
    cfg.seed = 42;
    check_pinned(mcp::Gbm{100.0, 0.05, 0.02, 0.2}, mcp::EuropeanCall{105.0}, 1.0, cfg,
                 0x401ba64e0e009777, 0x3fa3bf5082f162c4);
}

// Odd step count: exercises the carried second half of each Philox pair.
// Odd path count and block size 1000: the last block is short.
TEST_CASE("Regression: seven-step put, short last block", "[regression]") {
    mcp::McConfig cfg;
    cfg.n_paths = 50'001;
    cfg.seed = 7;
    cfg.n_steps = 7;
    cfg.block_size = 1000;
    check_pinned(mcp::Gbm{90.0, 0.03, 0.0, 0.35}, mcp::EuropeanPut{95.0}, 0.5, cfg,
                 0x402601ba2041a569, kPut7StdError);
}

// Seed above 2^32: exercises the high key word. Small blocks: a deep tree.
TEST_CASE("Regression: two-step forward, 64-bit seed, small blocks", "[regression]") {
    mcp::McConfig cfg;
    cfg.n_paths = 20'000;
    cfg.seed = (std::uint64_t{1} << 33) + 5;
    cfg.n_steps = 2;
    cfg.block_size = 64;
    check_pinned(mcp::Gbm{100.0, 0.01, 0.03, 0.4}, mcp::Forward{100.0}, 2.0, cfg,
                 0xc00e5434afc1b42c, 0x3fda1c6c1c976554);
}

// The pins above only cover price() under GBM. These cover the multi-leg
// driver (record/replay of normals, pilot offset) and the Heston factor order.
// Captured 2026-11-16 (review fixes); GCC 13, Clang 18 and MSVC agree on every
// bit of the GBM pins. The Heston pins are compared to 1e-13 (see below).
TEST_CASE("Regression: antithetic and pilot control variate", "[regression]") {
    mcp::McConfig cfg;
    cfg.n_paths = 50'000;
    cfg.seed = 42;
    cfg.n_steps = 3;  // odd: antithetic replay of the carried half-pair
    cfg.block_size = 1000;
    const mcp::Gbm model{100.0, 0.05, 0.02, 0.2};
    for (const unsigned threads : {1u, 3u}) {
        cfg.n_threads = threads;
        CAPTURE(threads);
        const auto anti = mcp::price_antithetic(model, mcp::EuropeanCall{105.0}, 1.0, cfg);
        CHECK(bits(anti.price) == 0x401be8dc6c417d88);
        CHECK(bits(anti.std_error) == 0x3fa0474d5dfbc4db);
        const auto cv = mcp::price_cv(model, mcp::EuropeanCall{105.0},
                                      mcp::Control<mcp::Forward>{mcp::Forward{0.0}, 103.0, 5000}, 1.0, cfg);
        CHECK(bits(cv.controlled.price) == 0x401bd7fcdaaee791);
        CHECK(bits(cv.controlled.std_error) == 0x3f9b323544808616);
        CHECK(bits(cv.beta) == 0x3fe0c663be0062df);
    }
}

// Set A at dt = 1: QE-M uses both of its sampling branches.
// Not exact bits: under MSVC the last bit of the QE-M result differed between
// two builds of the same source (measured: price ...955 / ...956, std error
// ...984 / ...985). 1e-13 relative still catches any real change: a different
// stream, factor order or branch moves the price by 1e-3 or more.
TEST_CASE("Regression: Heston Euler and QE-M", "[regression]") {
    const auto near = [](double x, std::uint64_t pinned) {
        const double want = std::bit_cast<double>(pinned);
        return std::abs(x - want) <= 1e-13 * want;
    };
    mcp::McConfig cfg;
    cfg.n_paths = 20'000;
    cfg.seed = 42;
    cfg.n_steps = 10;
    const mcp::HestonParams p{100.0, 0.0, 0.0, 0.04, 0.5, 0.04, 1.0, -0.9};
    for (const unsigned threads : {1u, 3u}) {
        cfg.n_threads = threads;
        CAPTURE(threads);
        const auto qe = mcp::price(mcp::HestonQE{p}, mcp::EuropeanCall{100.0}, 10.0, cfg);
        CAPTURE(bits(qe.price), bits(qe.std_error));
        CHECK(near(qe.price, 0x402ab88af1f5f956));
        CHECK(near(qe.std_error, 0x3fb6998a35d96985));
        const auto eu = mcp::price(mcp::HestonEuler{p}, mcp::EuropeanCall{100.0}, 10.0, cfg);
        CAPTURE(bits(eu.price), bits(eu.std_error));
        CHECK(near(eu.price, 0x40336e6fc28a0d0f));
        CHECK(near(eu.std_error, 0x3fcb1f980f2c9ad4));
    }
}

TEST_CASE("Regression: an explicit PhiloxNormal source equals the default", "[regression]") {
    mcp::McConfig cfg;
    cfg.n_paths = 100'000;
    cfg.seed = 42;
    cfg.n_threads = 2;
    const mcp::Gbm model{100.0, 0.05, 0.02, 0.2};
    const auto r = mcp::price(model, mcp::EuropeanCall{105.0}, 1.0, cfg, mcp::rng::PhiloxNormal(42));
    CHECK(bits(r.price) == 0x401ba64e0e009777);
    CHECK(bits(r.std_error) == 0x3fa3bf5082f162c4);
}
