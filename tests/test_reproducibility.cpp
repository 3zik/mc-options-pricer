// Determinism: same inputs -> the same bits, whatever the thread count.
#include <catch2/catch_test_macros.hpp>

#include <bit>
#include <cstdint>

#include "mcp/engine/mc_engine.hpp"
#include "mcp/models/gbm.hpp"
#include "mcp/payoffs/european.hpp"
#include "mcp/payoffs/virtual_payoff.hpp"

namespace {

// Compare bit patterns, not values: == would also accept -0.0 vs +0.0.
std::uint64_t bits(double x) { return std::bit_cast<std::uint64_t>(x); }

const mcp::Gbm kModel{100.0, 0.05, 0.02, 0.25};

}  // namespace

TEST_CASE("Results are bitwise identical at 1, 2, 4 and 8 threads", "[repro]") {
    mcp::McConfig cfg;
    cfg.n_paths = 300'007;  // not a multiple of the block size: last block is short
    cfg.seed = 12345;

    for (const std::size_t steps : {1u, 5u}) {
        cfg.n_steps = steps;
        cfg.n_threads = 1;
        const auto ref_call = mcp::price(kModel, mcp::EuropeanCall{105.0}, 1.0, cfg);
        const auto ref_put = mcp::price(kModel, mcp::EuropeanPut{105.0}, 1.0, cfg);

        for (const unsigned threads : {2u, 4u, 8u}) {
            cfg.n_threads = threads;
            CAPTURE(steps, threads);
            const auto call = mcp::price(kModel, mcp::EuropeanCall{105.0}, 1.0, cfg);
            const auto put = mcp::price(kModel, mcp::EuropeanPut{105.0}, 1.0, cfg);
            CHECK(call.n_threads == threads);
            CHECK(bits(call.price) == bits(ref_call.price));
            CHECK(bits(call.std_error) == bits(ref_call.std_error));
            CHECK(bits(put.price) == bits(ref_put.price));
            CHECK(bits(put.std_error) == bits(ref_put.std_error));
        }
    }
}

TEST_CASE("Repeated runs with the same seed are bitwise identical", "[repro]") {
    mcp::McConfig cfg;
    cfg.n_paths = 100'000;
    cfg.n_threads = 4;
    const auto a = mcp::price(kModel, mcp::EuropeanCall{100.0}, 1.0, cfg);
    const auto b = mcp::price(kModel, mcp::EuropeanCall{100.0}, 1.0, cfg);
    CHECK(bits(a.price) == bits(b.price));
    CHECK(bits(a.std_error) == bits(b.std_error));
}

TEST_CASE("Different seeds give different results", "[repro]") {
    mcp::McConfig cfg;
    cfg.n_paths = 100'000;
    cfg.n_threads = 2;
    cfg.seed = 1;
    const auto a = mcp::price(kModel, mcp::EuropeanCall{100.0}, 1.0, cfg);
    cfg.seed = 2;
    const auto b = mcp::price(kModel, mcp::EuropeanCall{100.0}, 1.0, cfg);
    cfg.seed = 1ull << 32;  // differs only in the high key word
    const auto c = mcp::price(kModel, mcp::EuropeanCall{100.0}, 1.0, cfg);
    CHECK(bits(a.price) != bits(b.price));
    CHECK(bits(a.price) != bits(c.price));
}

// Static and virtual dispatch run the same arithmetic on the same paths, so
// they must agree to the bit. This is what makes the dispatch benchmark a fair
// comparison: only the dispatch mechanism differs.
TEST_CASE("Static and virtual payoff dispatch agree bitwise", "[repro]") {
    mcp::McConfig cfg;
    cfg.n_paths = 100'000;
    cfg.n_threads = 2;

    const auto call = mcp::price(kModel, mcp::EuropeanCall{95.0}, 1.0, cfg);
    const auto put = mcp::price(kModel, mcp::EuropeanPut{95.0}, 1.0, cfg);

    const mcp::VirtualCall v_call(95.0);
    const mcp::VirtualPut v_put(95.0);
    const mcp::VirtualBlockCall vb_call(95.0);
    const mcp::VirtualBlockPut vb_put(95.0);

    const auto run = [&](const mcp::IPayoff& p) {
        return mcp::price(kModel, mcp::VirtualPayoff(p), 1.0, cfg);
    };
    CHECK(bits(run(v_call).price) == bits(call.price));
    CHECK(bits(run(vb_call).price) == bits(call.price));
    CHECK(bits(run(v_put).price) == bits(put.price));
    CHECK(bits(run(vb_put).price) == bits(put.price));
    CHECK(bits(run(v_call).std_error) == bits(call.std_error));
    CHECK(bits(run(vb_put).std_error) == bits(put.std_error));
}

// The random draws do not depend on the block size, so prices at different
// block sizes may differ only by summation rounding (a different reduction
// tree), i.e. by a few ulps, not by sampling noise.
TEST_CASE("Block size changes only the rounding of the sum", "[repro]") {
    mcp::McConfig cfg;
    cfg.n_paths = 100'000;
    cfg.n_threads = 2;
    cfg.block_size = 1024;
    const auto a = mcp::price(kModel, mcp::EuropeanCall{100.0}, 1.0, cfg);
    cfg.block_size = 100;
    const auto b = mcp::price(kModel, mcp::EuropeanCall{100.0}, 1.0, cfg);
    CHECK(std::abs(a.price - b.price) <= 1e-12 * a.price);
    CHECK(a.std_error > 1e-3);  // sampling noise is ~10 orders of magnitude larger
}
