// Implied-vol solver: bounds, and round trips over a grid that includes deep
// ITM/OTM and one-day expiries.
//
// Two round trips with different guarantees:
//   price -> iv -> price  must reproduce the price to rounding error wherever
//                         the solver says Ok. Always achievable.
//   sigma -> price -> iv  recovers sigma only as well as the price determines
//                         it: error ~ (rounding error of the price) / vega.
//                         Deep ITM the time value sinks below the rounding
//                         error of the intrinsic value and sigma is lost.
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "mcp/analytic/implied_vol.hpp"

using Catch::Matchers::WithinRel;
using namespace mcp::analytic;

namespace {
constexpr double kS = 100.0, kR = 0.03, kQ = 0.01;
constexpr double kEps = std::numeric_limits<double>::epsilon();
}  // namespace

TEST_CASE("Implied vol: prices outside the no-arbitrage bounds are rejected", "[iv]") {
    const BsInputs in{kS, 90.0, kR, kQ, 0.0, 1.0};
    const double fwd = kS * std::exp(-kQ), pvk = 90.0 * std::exp(-kR);
    CHECK(implied_vol(OptionType::Call, fwd - pvk, in).status == IvStatus::BelowLowerBound);
    CHECK(implied_vol(OptionType::Call, fwd - pvk - 1.0, in).status == IvStatus::BelowLowerBound);
    CHECK(implied_vol(OptionType::Call, fwd, in).status == IvStatus::AboveUpperBound);
    CHECK(implied_vol(OptionType::Put, 0.0, in).status == IvStatus::BelowLowerBound);
    CHECK(implied_vol(OptionType::Put, pvk, in).status == IvStatus::AboveUpperBound);
    CHECK(std::isnan(implied_vol(OptionType::Call, fwd, in).vol));
    CHECK_THROWS_AS(implied_vol(OptionType::Call, 1.0, {kS, 90.0, kR, kQ, 0.0, 0.0}),
                    std::invalid_argument);
}

TEST_CASE("Implied vol: textbook at-the-money case converges in a few Newton steps", "[iv]") {
    const BsInputs in{kS, 100.0, kR, kQ, 0.2, 1.0};
    const auto iv = implied_vol(OptionType::Call, black_scholes(OptionType::Call, in).price, in);
    CHECK(iv.status == IvStatus::Ok);
    CHECK_THAT(iv.vol, WithinRel(0.2, 1e-12));
    CHECK_FALSE(iv.used_brent);
    CHECK(iv.evaluations <= 5);
}

TEST_CASE("Implied vol: round trips over moneyness, expiry and vol", "[iv]") {
    int solved = 0, lost = 0, brent = 0;
    for (const OptionType type : {OptionType::Call, OptionType::Put}) {
        for (const double T : {1.0 / 365.0, 7.0 / 365.0, 0.25, 1.0, 5.0}) {
            for (const double mny : {0.25, 0.5, 0.8, 0.95, 1.0, 1.05, 1.25, 2.0, 4.0}) {
                for (const double sigma : {0.05, 0.2, 0.5, 1.0, 3.0}) {
                    const double K = kS * mny;
                    const BsInputs in{kS, K, kR, kQ, sigma, T};
                    const BsResult bs = black_scholes(type, in);
                    const IvResult iv = implied_vol(type, bs.price, in);
                    CAPTURE(type == OptionType::Call, T, mny, sigma, bs.price, bs.vega, iv.vol);

                    if (iv.status != IvStatus::Ok) {
                        // Only legitimate reason: the price carries no time
                        // value in double precision (or underflowed to 0).
                        CHECK(iv.status == IvStatus::BelowLowerBound);
                        CHECK(bs.vega < 1e-9);
                        ++lost;
                        continue;
                    }
                    ++solved;
                    brent += iv.used_brent;
                    CHECK(iv.evaluations <= 120);

                    // price -> iv -> price: to rounding error of the price.
                    BsInputs back = in;
                    back.vol = iv.vol;
                    const double scale = std::max(kS, K);
                    CHECK(std::abs(black_scholes(type, back).price - bs.price) <=
                          64.0 * kEps * scale + 1e-12 * bs.price);

                    // sigma -> price -> iv: conditioning bound. The price is
                    // known to about eps * scale, which moves sigma by that
                    // over vega. 1e-9 covers the well-conditioned cases.
                    CHECK(std::abs(iv.vol - sigma) <=
                          1e-9 * sigma + 64.0 * kEps * scale / bs.vega);
                }
            }
        }
    }
    CAPTURE(solved, lost, brent);
    CHECK(solved >= 350);  // of 450; the rest have no time value left
    CHECK(brent > 0);      // the fallback is exercised by this grid
}

TEST_CASE("Implied vol: far out-of-the-money prices keep full relative accuracy", "[iv]") {
    // An OTM price is tiny but has ~16 significant digits, so sigma is
    // recoverable long after the equivalent ITM price has lost it.
    const BsInputs in{kS, 300.0, kR, kQ, 0.2, 1.0};
    const double p = black_scholes(OptionType::Call, in).price;
    REQUIRE(p < 1e-6);
    REQUIRE(p > 0.0);
    const auto iv = implied_vol(OptionType::Call, p, in);
    CHECK(iv.status == IvStatus::Ok);
    CHECK_THAT(iv.vol, WithinRel(0.2, 1e-9));
}
