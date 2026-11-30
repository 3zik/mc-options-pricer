// Black-Scholes closed forms.
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <cmath>

#include "mcp/analytic/black_scholes.hpp"

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;
using namespace mcp::analytic;

TEST_CASE("normal_cdf: reference values and tail accuracy", "[bs]") {
    CHECK(normal_cdf(0.0) == 0.5);
    CHECK_THAT(normal_cdf(1.0), WithinRel(0.8413447460685429, 1e-15));
    CHECK_THAT(normal_cdf(-1.96), WithinRel(0.024997895148220435, 1e-14));
    // Deep lower tail: a (1 + erf) formulation returns exactly 0 here.
    CHECK_THAT(normal_cdf(-10.0), WithinRel(7.619853024160527e-24, 1e-13));
    CHECK_THAT(normal_cdf(3.0) + normal_cdf(-3.0), WithinRel(1.0, 1e-15));
}

// Hull, "Options, Futures, and Other Derivatives", standard example:
// S = 42, K = 40, r = 10%, sigma = 20%, T = 0.5 -> call 4.76, put 0.81.
// And the widely quoted S = K = 100, r = 5%, sigma = 20%, T = 1 case.
TEST_CASE("black_scholes reproduces textbook prices", "[bs]") {
    const BsInputs hull{42.0, 40.0, 0.10, 0.0, 0.20, 0.5};
    CHECK_THAT(black_scholes(OptionType::Call, hull).price, WithinAbs(4.76, 0.005));
    CHECK_THAT(black_scholes(OptionType::Put, hull).price, WithinAbs(0.81, 0.005));

    const BsInputs atm{100.0, 100.0, 0.05, 0.0, 0.20, 1.0};
    CHECK_THAT(black_scholes(OptionType::Call, atm).price, WithinRel(10.450583572185565, 1e-12));
    CHECK_THAT(black_scholes(OptionType::Put, atm).price, WithinRel(5.573526022256971, 1e-12));
}

TEST_CASE("black_scholes satisfies put-call parity", "[bs]") {
    for (const double K : {60.0, 100.0, 150.0}) {
        for (const double T : {0.1, 1.0, 5.0}) {
            for (const double q : {0.0, 0.03}) {
                const BsInputs in{100.0, K, 0.04, q, 0.25, T};
                const double c = black_scholes(OptionType::Call, in).price;
                const double p = black_scholes(OptionType::Put, in).price;
                const double fwd = 100.0 * std::exp(-q * T) - K * std::exp(-0.04 * T);
                CHECK_THAT(c - p, WithinAbs(fwd, 1e-11));
            }
        }
    }
}

// Each Greek against a central finite difference of the price. The
// difference has truncation error O(h^2) and rounding error O(eps / h);
// tolerance 1e-5 relative (1e-4 for gamma, a second difference).
TEST_CASE("black_scholes Greeks match finite differences of the price", "[bs]") {
    for (const OptionType type : {OptionType::Call, OptionType::Put}) {
        for (const double K : {80.0, 100.0, 125.0}) {
            const BsInputs in{100.0, K, 0.05, 0.02, 0.3, 0.75};
            const BsResult g = black_scholes(type, in);
            const auto px = [&](BsInputs x) { return black_scholes(type, x).price; };
            const auto bump = [&](double BsInputs::* field, double h) {
                BsInputs up = in, dn = in;
                up.*field += h;
                dn.*field -= h;
                return (px(up) - px(dn)) / (2.0 * h);
            };

            CHECK_THAT(g.delta, WithinRel(bump(&BsInputs::spot, 1e-3), 1e-5));
            CHECK_THAT(g.vega, WithinRel(bump(&BsInputs::vol, 1e-5), 1e-5));
            CHECK_THAT(g.rho, WithinRel(bump(&BsInputs::rate, 1e-5), 1e-5));
            CHECK_THAT(g.theta, WithinRel(-bump(&BsInputs::maturity, 1e-5), 1e-5));

            const double h = 1e-2;
            BsInputs up = in, dn = in;
            up.spot += h;
            dn.spot -= h;
            const double gamma_fd = (px(up) - 2.0 * px(in) + px(dn)) / (h * h);
            CHECK_THAT(g.gamma, WithinRel(gamma_fd, 1e-4));
        }
    }
}

TEST_CASE("black_scholes degenerates to discounted intrinsic value", "[bs]") {
    // At expiry.
    CHECK(black_scholes(OptionType::Call, {110.0, 100.0, 0.05, 0.0, 0.2, 0.0}).price == 10.0);
    CHECK(black_scholes(OptionType::Put, {110.0, 100.0, 0.05, 0.0, 0.2, 0.0}).price == 0.0);
    // Zero volatility: intrinsic value of the forward.
    const double expected = 100.0 - 90.0 * std::exp(-0.05);
    CHECK_THAT(black_scholes(OptionType::Call, {100.0, 90.0, 0.05, 0.0, 0.0, 1.0}).price,
               WithinRel(expected, 1e-15));
    // And it is the limit of the regular formula.
    CHECK_THAT(black_scholes(OptionType::Call, {100.0, 90.0, 0.05, 0.0, 1e-6, 1.0}).price,
               WithinRel(expected, 1e-12));
}
