// Monte Carlo Greeks against closed forms, at 4 standard errors of each
// estimator. Bump estimators are unbiased for the finite difference of the
// price, not for the derivative; for the smooth payoffs here the O(h^2) gap
// is far below one standard error (checked explicitly for the digital).
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <cmath>
#include <stdexcept>

#include "mcp/analytic/black_scholes.hpp"
#include "mcp/analytic/exotics.hpp"
#include "mcp/greeks/gbm_greeks.hpp"
#include "mcp/payoffs/european.hpp"

using Catch::Matchers::WithinRel;
using mcp::Greek;
using mcp::GreekMethod;
using mcp::analytic::black_scholes;
using mcp::analytic::BsInputs;
using mcp::analytic::OptionType;

namespace {
constexpr double kS = 100.0, kR = 0.03, kQ = 0.01, kVol = 0.25, kT = 0.75;
constexpr double kNumSe = 4.0;
const mcp::Gbm kModel{kS, kR, kQ, kVol};

mcp::McConfig config() {
    mcp::McConfig cfg;
    cfg.n_paths = 400'000;
    cfg.seed = 99;
    cfg.n_threads = 2;
    return cfg;
}

template <class F>
mcp::McResult functional(const F& f, Greek g, GreekMethod m) {
    return mcp::price(kModel, mcp::GbmGreek<F>{kModel, kT, f, g, m}, kT, config());
}

void check(const mcp::McResult& r, double ref) {
    CAPTURE(r.price, r.std_error, ref);
    CHECK(r.std_error > 0.0);
    CHECK(std::abs(r.price - ref) <= kNumSe * r.std_error);
}

template <class F>
void check_all(const F& f, double delta, double vega, double gamma) {
    const mcp::McConfig cfg = config();
    SECTION("delta") {
        check(functional(f, Greek::Delta, GreekMethod::Pathwise), delta);
        check(functional(f, Greek::Delta, GreekMethod::LikelihoodRatio), delta);
        check(mcp::bump_delta(kModel, f, kT, cfg, 1e-3 * kS), delta);
    }
    SECTION("vega") {
        check(functional(f, Greek::Vega, GreekMethod::Pathwise), vega);
        check(functional(f, Greek::Vega, GreekMethod::LikelihoodRatio), vega);
        check(mcp::bump_vega(kModel, f, kT, cfg, 1e-3), vega);
    }
    SECTION("gamma") {
        check(functional(f, Greek::Gamma, GreekMethod::LikelihoodRatio), gamma);
        check(mcp::bump_gamma(kModel, f, kT, cfg, 1e-2 * kS), gamma);
    }
}
}  // namespace

TEST_CASE("Call Greeks: pathwise, likelihood ratio and CRN bump match Black-Scholes", "[greeks]") {
    const double K = GENERATE(90.0, 100.0, 115.0);
    CAPTURE(K);
    const auto bs = black_scholes(OptionType::Call, {kS, K, kR, kQ, kVol, kT});
    check_all(mcp::EuropeanCall{K}, bs.delta, bs.vega, bs.gamma);
}

TEST_CASE("Put Greeks: pathwise, likelihood ratio and CRN bump match Black-Scholes", "[greeks]") {
    const double K = GENERATE(90.0, 100.0, 115.0);
    CAPTURE(K);
    const auto bs = black_scholes(OptionType::Put, {kS, K, kR, kQ, kVol, kT});
    check_all(mcp::EuropeanPut{K}, bs.delta, bs.vega, bs.gamma);
}

TEST_CASE("Digital closed-form Greeks match finite differences of the price", "[greeks]") {
    const BsInputs in{kS, 105.0, kR, kQ, kVol, kT};
    const auto d = mcp::analytic::digital_call(in);
    const auto at = [&](double s, double vol) {
        BsInputs b = in;
        b.spot = s;
        b.vol = vol;
        return mcp::analytic::digital_call(b).price;
    };
    const double h = 1e-3;
    CHECK_THAT((at(kS + h, kVol) - at(kS - h, kVol)) / (2 * h), WithinRel(d.delta, 1e-6));
    CHECK_THAT((at(kS + h, kVol) - 2 * d.price + at(kS - h, kVol)) / (h * h), WithinRel(d.gamma, 1e-4));
    CHECK_THAT((at(kS, kVol + 1e-5) - at(kS, kVol - 1e-5)) / 2e-5, WithinRel(d.vega, 1e-6));
}

TEST_CASE("Digital: pathwise delta is identically zero, hence wrong", "[greeks]") {
    const mcp::DigitalCall digital{105.0};
    const auto ref = mcp::analytic::digital_call({kS, 105.0, kR, kQ, kVol, kT});
    const auto pw = functional(digital, Greek::Delta, GreekMethod::Pathwise);
    CHECK(pw.price == 0.0);
    CHECK(pw.std_error == 0.0);  // confidently wrong: zero error bar
    CHECK(ref.delta > 0.01);
}

TEST_CASE("Digital: likelihood-ratio Greeks match the closed form", "[greeks]") {
    const mcp::DigitalCall digital{105.0};
    const auto ref = mcp::analytic::digital_call({kS, 105.0, kR, kQ, kVol, kT});
    check(functional(digital, Greek::Delta, GreekMethod::LikelihoodRatio), ref.delta);
    check(functional(digital, Greek::Vega, GreekMethod::LikelihoodRatio), ref.vega);
    check(functional(digital, Greek::Gamma, GreekMethod::LikelihoodRatio), ref.gamma);
}

TEST_CASE("Digital: CRN bump delta estimates the finite difference of the price", "[greeks]") {
    const double K = 105.0, h = 1.0;
    const BsInputs in{kS, K, kR, kQ, kVol, kT};
    BsInputs up = in, dn = in;
    up.spot += h;
    dn.spot -= h;
    const double fd = (mcp::analytic::digital_call(up).price - mcp::analytic::digital_call(dn).price) / (2 * h);
    check(mcp::bump_delta(kModel, mcp::DigitalCall{K}, kT, config(), h), fd);
    // ... and that finite difference is within 0.1% of the true delta.
    CHECK_THAT(fd, WithinRel(mcp::analytic::digital_call(in).delta, 1e-3));
}

TEST_CASE("Digital: pathwise delta works once the jump is smoothed into a ramp", "[greeks]") {
    const double K = 105.0, eps = 1.0;
    // The ramp is the call spread (C(K - eps) - C(K + eps)) / (2 eps): its
    // delta is known exactly, so the test separates noise from smoothing bias.
    const double exact =
        (black_scholes(OptionType::Call, {kS, K - eps, kR, kQ, kVol, kT}).delta -
         black_scholes(OptionType::Call, {kS, K + eps, kR, kQ, kVol, kT}).delta) / (2 * eps);
    check(functional(mcp::SmoothedDigitalCall{K, 1.0, eps}, Greek::Delta, GreekMethod::Pathwise), exact);
    CHECK_THAT(exact, WithinRel(mcp::analytic::digital_call({kS, K, kR, kQ, kVol, kT}).delta, 1e-3));
}

TEST_CASE("Pathwise gamma is rejected", "[greeks]") {
    CHECK_THROWS_AS(functional(mcp::EuropeanCall{100.0}, Greek::Gamma, GreekMethod::Pathwise),
                    std::invalid_argument);
}
