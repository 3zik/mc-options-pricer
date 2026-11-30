// Delta-hedging simulator. Strikes are away from the money on purpose
// (REVIEW F1). What each test cannot see is noted next to it.
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "mcp/analytic/black_scholes.hpp"
#include "mcp/hedging/delta_hedge.hpp"
#include "mcp/models/gbm.hpp"
#include "mcp/models/heston.hpp"

using namespace mcp;
using namespace mcp::hedging;
using analytic::black_scholes;
using analytic::OptionType;

namespace {

const double kS0 = 100.0, kRate = 0.03, kT = 1.0;
const auto pnl = [](const HedgeSample& x) { return x.pnl; };

McConfig config(std::uint64_t paths, std::size_t steps, std::uint64_t seed) {
    McConfig cfg;
    cfg.n_paths = paths;
    cfg.n_steps = steps;
    cfg.seed = seed;
    return cfg;
}

Moments run(double real_vol, const HedgeSpec& h, const McConfig& cfg) {
    const std::vector<HedgeSample> s =
        simulate_delta_hedge(Gbm{kS0, h.rate, h.div, real_vol}, h, cfg);
    return moments(std::span<const HedgeSample>(s), pnl);
}

double premium(double strike, double vol) {
    return black_scholes(OptionType::Call, {kS0, strike, kRate, 0.0, vol, kT}).price;
}

}  // namespace

// The P&L comes from the cash account; the six terms come from the
// mark-to-model value step by step. They share only the path and the trades.
TEST_CASE("Hedging attribution adds up to the cash-account P&L", "[hedging]") {
    const auto check = [](const std::vector<HedgeSample>& s, bool standard_hedge, bool free) {
        for (const HedgeSample& x : s) {
            REQUIRE(std::abs(x.attributed() - x.pnl) < 1e-10);
            REQUIRE(x.gamma <= 0.0);
            REQUIRE(x.cost <= 0.0);
            if (standard_hedge) REQUIRE(x.delta == 0.0);
            if (free) REQUIRE(x.cost == 0.0);
        }
    };
    const McConfig cfg = config(2000, 37, 7);
    for (const double K : {90.0, 110.0}) {
        // Everything switched on: q > 0, wrong implied vol, a third vol in the delta, costs.
        check(simulate_delta_hedge(Gbm{kS0, kRate, 0.01, 0.25},
                                   HedgeSpec{K, kT, kRate, 0.01, 0.20, 0.23, 0.001}, cfg),
              false, false);
        check(simulate_delta_hedge(Gbm{kS0, kRate, 0.0, 0.20},
                                   HedgeSpec{K, kT, kRate, 0.0, 0.20, 0.20}, cfg),
              true, true);
        check(simulate_delta_hedge(HestonQE{{kS0, kRate, 0.0, 0.04, 2.0, 0.04, 0.3, -0.7}},
                                   HedgeSpec{K, kT, kRate, 0.0, 0.20, 0.20, 0.001}, cfg),
              true, false);
    }
}

TEST_CASE("Hedging samples do not depend on threads or block size", "[hedging][repro]") {
    const Gbm model{kS0, kRate, 0.0, 0.25};
    const HedgeSpec h{110.0, kT, kRate, 0.0, 0.20, 0.20, 0.001};
    McConfig cfg = config(1000, 13, 99);
    cfg.n_threads = 1;
    const std::vector<HedgeSample> ref = simulate_delta_hedge(model, h, cfg);
    cfg.n_threads = 4;
    cfg.block_size = 37;
    const std::vector<HedgeSample> other = simulate_delta_hedge(model, h, cfg);
    REQUIRE(ref.size() == other.size());
    for (std::size_t i = 0; i < ref.size(); ++i) {
        REQUIRE(ref[i].pnl == other[i].pnl);
        REQUIRE(ref[i].residual == other[i].residual);
    }
}

// Under the risk-neutral drift the mean is e^{rT} (V_imp - V_real) for ANY
// hedge ratio, so these two tests check the sale price, the financing and the
// payoff, not the delta. The scaling test below is the one that sees the delta.
TEST_CASE("Hedging at the true vol has zero mean P&L", "[hedging][slow]") {
    for (const double K : {90.0, 110.0}) {
        const Moments m = run(0.20, {K, kT, kRate, 0.0, 0.20, 0.20}, config(1u << 16, 64, 11));
        INFO("K = " << K << " mean " << m.mean << " se " << m.std_error);
        REQUIRE(std::abs(m.mean) < 4.0 * m.std_error);
        REQUIRE(m.std_error < 0.01 * premium(K, 0.20));  // the bound means something
    }
}

TEST_CASE("Mean P&L when realised vol differs from implied", "[hedging][slow]") {
    for (const double real : {0.25, 0.15}) {
        for (const double K : {90.0, 110.0}) {
            const double exact = std::exp(kRate * kT) * (premium(K, 0.20) - premium(K, real));
            const Moments m = run(real, {K, kT, kRate, 0.0, 0.20, 0.20}, config(1u << 16, 64, 12));
            INFO("real " << real << " K " << K << " mean " << m.mean << " exact " << exact);
            REQUIRE(std::abs(m.mean - exact) < 4.0 * m.std_error);
            // Seller loses when realised > implied; resolved at more than 5 SE.
            REQUIRE((real > 0.20 ? -m.mean : m.mean) > 5.0 * m.std_error);
        }
    }
}

// A wrong delta (wrong vol, wrong sign, stale by one step) leaves an error
// that does not shrink with n, which bends this slope towards 0.
TEST_CASE("Hedging error scales like 1/sqrt(n)", "[hedging][slow]") {
    for (const double K : {90.0, 110.0}) {
        double sx = 0, sy = 0, sxx = 0, sxy = 0;
        const std::vector<std::size_t> steps{16, 64, 256, 1024};
        for (const std::size_t n : steps) {
            const Moments m =
                run(0.20, {K, kT, kRate, 0.0, 0.20, 0.20}, config(1u << 14, n, 100 + n));
            const double x = std::log(static_cast<double>(n)), y = std::log(m.std_dev);
            sx += x, sy += y, sxx += x * x, sxy += x * y;
        }
        const double k = static_cast<double>(steps.size());
        const double slope = (k * sxy - sx * sy) / (k * sxx - sx * sx);
        INFO("K = " << K << " slope " << slope);
        REQUIRE(std::abs(slope + 0.5) < 0.03);
    }
}

// Hedged at the implied vol, P&L is (imp^2 - real^2) x the gamma-dollar sum,
// path by path, up to discrete-hedging noise. Hedged at the realised vol, the
// P&L is nearly the same on every path.
TEST_CASE("Path dependence: hedging at implied against realised vol", "[hedging][slow]") {
    const double K = 110.0, imp = 0.20, real = 0.25, dvar = imp * imp - real * real;
    const McConfig cfg = config(1u << 13, 1024, 13);
    const Gbm model{kS0, kRate, 0.0, real};
    const std::vector<HedgeSample> at_imp =
        simulate_delta_hedge(model, {K, kT, kRate, 0.0, imp, imp}, cfg);
    const std::span<const HedgeSample> v(at_imp);
    const Moments p = moments(v, pnl);
    const Moments err =
        moments(v, [dvar](const HedgeSample& x) { return x.pnl - dvar * x.gamma_dollar; });
    INFO("std pnl " << p.std_dev << " std of pnl - predicted " << err.std_dev);
    REQUIRE(err.std_dev < 0.5 * p.std_dev);

    const Moments at_real = run(real, {K, kT, kRate, 0.0, imp, real}, cfg);
    INFO("std hedged at realised " << at_real.std_dev);
    REQUIRE(at_real.std_dev < 0.5 * p.std_dev);
}

TEST_CASE("Leland vol offsets most of the rebalancing cost", "[hedging][slow]") {
    const double K = 110.0, vol = 0.20, k = 0.002;
    const std::size_t n = 256;
    const McConfig cfg = config(1u << 15, n, 14);
    const Moments plain = run(vol, {K, kT, kRate, 0.0, vol, vol, k}, cfg);
    REQUIRE(plain.mean < -5.0 * plain.std_error);  // costs are a resolved loss
    const double vl = leland_vol(vol, k, kT / static_cast<double>(n));
    REQUIRE(vl > vol);
    const Moments adj = run(vol, {K, kT, kRate, 0.0, vl, vl, k}, cfg);
    INFO("plain mean " << plain.mean << " Leland mean " << adj.mean << " se " << adj.std_error);
    REQUIRE(std::abs(adj.mean) < 0.2 * std::abs(plain.mean));
}
