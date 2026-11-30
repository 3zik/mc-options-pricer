// tier1_study: measures every table in docs/results/tier1.md and prints them
// as markdown (build/msvc-release/tier1_study). Every number is measured by
// this run; timings are the fastest of 3 runs.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <thread>

#include "mcp/analytic/black_scholes.hpp"
#include "mcp/analytic/exotics.hpp"
#include "mcp/analytic/implied_vol.hpp"
#include "mcp/engine/estimate.hpp"
#include "mcp/greeks/gbm_greeks.hpp"
#include "mcp/models/gbm.hpp"
#include "mcp/payoffs/european.hpp"
#include "mcp/payoffs/path_dependent.hpp"

namespace {

using namespace mcp;
using analytic::BsInputs;
using analytic::OptionType;

constexpr double kS = 100.0, kR = 0.05, kQ = 0.02, kVol = 0.2, kT = 1.0;

double secs(const McResult& r) { return r.wall_seconds; }
double secs(const Estimate& e) { return e.controlled.wall_seconds; }

// Results are deterministic, so repeating only changes the timing.
template <class Fn>
auto fastest(Fn&& fn) {
    auto best = fn();
    for (int i = 0; i < 2; ++i) {
        auto r = fn();
        if (secs(r) < secs(best)) best = r;
    }
    return best;
}

double sq(double x) { return x * x; }
double z_score(double est, double ref, double se) { return se > 0.0 ? (est - ref) / se : 0.0; }

void vr_row(const char* name, const McResult& r, const McResult& base, double ref) {
    std::printf("| %s | %.5f | %.6f | %+.2f | %.2f | %.3f | %.2f |\n", name, r.price, r.std_error,
                z_score(r.price, ref, r.std_error), sq(base.std_error / r.std_error),
                r.wall_seconds,
                sq(base.std_error) * base.wall_seconds / (sq(r.std_error) * r.wall_seconds));
}

void variance_reduction() {
    McConfig cfg;
    cfg.n_paths = 1u << 24;
    cfg.seed = 2026;
    std::printf("## 1. Variance reduction, European call\n\n"
                "S=%g, r=%g, q=%g, sigma=%g, T=%g, N = 2^24 = %llu samples, 1 step.\n"
                "VRF = (plain SE / method SE)^2 at equal N. Efficiency gain = "
                "(SE^2 x time) of plain / (SE^2 x time) of the method.\n"
                "An antithetic sample is a pair, so it costs two payoff evaluations.\n\n",
                kS, kR, kQ, kVol, kT, static_cast<unsigned long long>(cfg.n_paths));
    for (const double K : {90.0, 100.0, 120.0}) {
        const Gbm m{kS, kR, kQ, kVol};
        const EuropeanCall call{K};
        const double bs = analytic::black_scholes(OptionType::Call, {kS, K, kR, kQ, kVol, kT}).price;
        const double ex = kS * std::exp((kR - kQ) * kT);
        const McResult plain = fastest([&] { return price(m, call, kT, cfg); });
        const McResult anti = fastest([&] { return price_antithetic(m, call, kT, cfg); });
        const Estimate cv = fastest(
            [&] { return price_cv(m, call, Control<Forward>{Forward{0.0}, ex, 0}, kT, cfg); });
        const Estimate cvp = fastest([&] {
            return price_cv(m, call, Control<Forward>{Forward{0.0}, ex, 1u << 16}, kT, cfg);
        });
        std::printf("**K = %g** (Black-Scholes %.5f)\n\n"
                    "| Method | Price | Std error | z vs BS | VRF | Time (s) | Efficiency gain |\n"
                    "|---|---|---|---|---|---|---|\n", K, bs);
        vr_row("Plain", plain, plain, bs);
        vr_row("Antithetic (N pairs)", anti, plain, bs);
        vr_row("Control S(T), beta same sample", cv.controlled, plain, bs);
        vr_row("Control S(T), beta from 2^16 pilot paths", cvp.controlled, plain, bs);
        std::printf("\nbeta = %.4f, corr(payoff, S(T)) = %.4f, 1/(1 - corr^2) = %.2f\n\n", cv.beta,
                    cv.corr, 1.0 / (1.0 - sq(cv.corr)));
    }
}

// Mean of R independent small-sample control-variate estimates. The standard
// error of that mean shrinks like 1/sqrt(R) but an O(1/n) bias does not.
void beta_bias() {
    const double K = 120.0;
    const Gbm m{kS, kR, kQ, kVol};
    const double bs = analytic::black_scholes(OptionType::Call, {kS, K, kR, kQ, kVol, kT}).price;
    const double ex = kS * std::exp((kR - kQ) * kT);
    const int reps = 200'000;
    std::printf("## 2. Bias from estimating beta on the pricing sample\n\n"
                "Call K=%g (Black-Scholes %.5f), control S(T). Each row averages %d independent\n"
                "runs of n paths (seeds 1..%d). \"Pilot\" estimates beta on n separate paths.\n\n"
                "| n per run | beta from | Mean of estimates | Std error of mean | Bias | Bias / SE |\n"
                "|---|---|---|---|---|---|\n", K, bs, reps, reps);
    for (const std::uint64_t n : {10u, 100u, 1000u}) {
        for (const bool pilot : {false, true}) {
            McConfig cfg;
            cfg.n_paths = n;
            cfg.block_size = static_cast<std::size_t>(n);
            cfg.n_threads = 1;
            double sum = 0.0, sum_sq = 0.0;
            for (int r = 1; r <= reps; ++r) {
                cfg.seed = static_cast<std::uint64_t>(r);
                const double p = price_cv(m, EuropeanCall{K},
                                          Control<Forward>{Forward{0.0}, ex, pilot ? n : 0}, kT, cfg)
                                     .controlled.price;
                sum += p;
                sum_sq += p * p;
            }
            const double mean = sum / reps;
            const double se = std::sqrt((sum_sq / reps - mean * mean) / (reps - 1));
            std::printf("| %llu | %s | %.5f | %.5f | %+.5f | %+.1f |\n",
                        static_cast<unsigned long long>(n), pilot ? "pilot" : "same sample", mean,
                        se, mean - bs, (mean - bs) / se);
        }
    }
    std::printf("\n");
}

void greek_row(const char* greek, const char* method, const McResult& r, double ref) {
    std::printf("| %s | %s | %.6f | %.6f | %.6f | %+.2f |\n", greek, method, r.price, r.std_error,
                ref, z_score(r.price, ref, r.std_error));
}

template <class F>
void greek_rows(const Gbm& m, const F& f, const McConfig& cfg, double delta, double vega,
                double gamma, double h_delta, double h_vega, double h_gamma) {
    const auto fn = [&](Greek g, GreekMethod meth) {
        return price(m, GbmGreek<F>{m, kT, f, g, meth}, kT, cfg);
    };
    char label[64];
    greek_row("Delta", "pathwise", fn(Greek::Delta, GreekMethod::Pathwise), delta);
    greek_row("Delta", "likelihood ratio", fn(Greek::Delta, GreekMethod::LikelihoodRatio), delta);
    std::snprintf(label, sizeof label, "bump CRN, h = %g", h_delta);
    greek_row("Delta", label, bump_delta(m, f, kT, cfg, h_delta), delta);
    greek_row("Vega", "pathwise", fn(Greek::Vega, GreekMethod::Pathwise), vega);
    greek_row("Vega", "likelihood ratio", fn(Greek::Vega, GreekMethod::LikelihoodRatio), vega);
    std::snprintf(label, sizeof label, "bump CRN, h = %g", h_vega);
    greek_row("Vega", label, bump_vega(m, f, kT, cfg, h_vega), vega);
    greek_row("Gamma", "likelihood ratio", fn(Greek::Gamma, GreekMethod::LikelihoodRatio), gamma);
    std::snprintf(label, sizeof label, "bump CRN, h = %g", h_gamma);
    greek_row("Gamma", label, bump_gamma(m, f, kT, cfg, h_gamma), gamma);
}

void greeks() {
    McConfig cfg;
    cfg.n_paths = 1u << 22;
    cfg.seed = 7;
    const double K = 100.0;
    const Gbm m{kS, kR, kQ, kVol};
    const BsInputs in{kS, K, kR, kQ, kVol, kT};
    const char* head = "| Greek | Estimator | Estimate | Std error | Closed form | z |\n"
                       "|---|---|---|---|---|---|\n";

    const auto bs = analytic::black_scholes(OptionType::Call, in);
    std::printf("## 3. Greeks\n\nS=%g, K=%g, r=%g, q=%g, sigma=%g, T=%g, N = 2^22 = %llu paths. "
                "z = (estimate - closed form) / std error.\n\n### European call\n\n%s",
                kS, K, kR, kQ, kVol, kT, static_cast<unsigned long long>(cfg.n_paths), head);
    greek_rows(m, EuropeanCall{K}, cfg, bs.delta, bs.vega, bs.gamma, 0.1, 0.001, 1.0);

    const auto dg = analytic::digital_call(in);
    std::printf("\n### Digital call (pays 1 if S(T) > K), closed-form price %.6f\n\n%s", dg.price, head);
    greek_rows(m, DigitalCall{K}, cfg, dg.delta, dg.vega, dg.gamma, 1.0, 0.01, 2.0);
    for (const double eps : {2.0, 0.5}) {
        char label[64];
        std::snprintf(label, sizeof label, "pathwise on ramp, eps = %g", eps);
        greek_row("Delta", label,
                  price(m, GbmGreek<SmoothedDigitalCall>{m, kT, {K, 1.0, eps}, Greek::Delta,
                                                         GreekMethod::Pathwise}, kT, cfg),
                  dg.delta);
    }

    std::printf("\n### Digital delta by bump: bias against variance\n\n"
                "The exact value of the central difference of the closed-form price is the\n"
                "estimator's true mean, so (that - delta) is its bias.\n\n"
                "| h | Estimate | Std error | Bias of the difference quotient | Bias / SE |\n"
                "|---|---|---|---|---|\n");
    for (const double h : {8.0, 2.0, 0.5, 0.125, 0.01}) {
        const McResult r = bump_delta(m, DigitalCall{K}, kT, cfg, h);
        BsInputs up = in, dn = in;
        up.spot += h;
        dn.spot -= h;
        const double bias =
            (analytic::digital_call(up).price - analytic::digital_call(dn).price) / (2.0 * h) - dg.delta;
        std::printf("| %g | %.6f | %.6f | %+.2e | %+.2f |\n", h, r.price, r.std_error, bias,
                    bias / r.std_error);
    }

    std::printf("\n### Call delta: likelihood-ratio variance against pathwise as T shrinks\n\n"
                "| T | K | Pathwise std error | Likelihood-ratio std error | Variance ratio LR / pathwise |\n"
                "|---|---|---|---|---|\n");
    for (const double T : {1.0, 0.25, 1.0 / 52.0, 1.0 / 365.0}) {
        for (const double strike : {100.0, 90.0}) {
            const EuropeanCall c{strike};
            const McResult pw = price(
                m, GbmGreek<EuropeanCall>{m, T, c, Greek::Delta, GreekMethod::Pathwise}, T, cfg);
            const McResult lr = price(
                m, GbmGreek<EuropeanCall>{m, T, c, Greek::Delta, GreekMethod::LikelihoodRatio}, T, cfg);
            std::printf("| %.4f | %g | %.6f | %.6f | %.1f |\n", T, strike, pw.std_error,
                        lr.std_error, sq(lr.std_error / pw.std_error));
        }
    }
    std::printf("\n");
}

void asian() {
    McConfig cfg;
    cfg.n_paths = 1u << 20;
    cfg.seed = 11;
    const double K = 100.0;
    const Gbm m{kS, kR, kQ, kVol};
    const BsInputs in{kS, K, kR, kQ, kVol, kT};
    std::printf("## 4. Arithmetic Asian call, geometric Asian as control\n\n"
                "S=%g, K=%g, r=%g, q=%g, sigma=%g, T=%g, N = 2^20 = %llu paths, m monitoring dates.\n"
                "\"Plain\" is a separate run without the control (its time excludes the control's cost).\n\n"
                "| m | Plain price | Plain SE | Plain time (s) | CV price | CV SE | CV time (s) | "
                "corr | VRF | Efficiency gain | Geometric (closed form) |\n"
                "|---|---|---|---|---|---|---|---|---|---|---|\n",
                kS, K, kR, kQ, kVol, kT, static_cast<unsigned long long>(cfg.n_paths));
    for (const std::size_t steps : {4u, 12u, 52u, 252u}) {
        cfg.n_steps = steps;
        const ArithmeticAsianCall payoff{K};
        const double geo = analytic::geometric_asian_call(in, steps);
        const Control<GeometricAsianCall> control{{K}, geo / m.discount_factor(kT), 0};
        const McResult plain = fastest([&] { return price(m, payoff, kT, cfg); });
        const Estimate cv = fastest([&] { return price_cv(m, payoff, control, kT, cfg); });
        const McResult& c = cv.controlled;
        std::printf("| %llu | %.5f | %.6f | %.3f | %.5f | %.6f | %.3f | %.6f | %.0f | %.0f | %.5f |\n",
                    static_cast<unsigned long long>(steps), plain.price, plain.std_error,
                    plain.wall_seconds, c.price, c.std_error, c.wall_seconds, cv.corr,
                    sq(plain.std_error / c.std_error),
                    sq(plain.std_error) * plain.wall_seconds / (sq(c.std_error) * c.wall_seconds),
                    geo);
    }
    std::printf("\n");
}

void barrier() {
    McConfig cfg;
    cfg.n_paths = 1u << 22;
    cfg.seed = 13;
    const double K = 100.0, B = 120.0;
    const Gbm m{kS, kR, kQ, kVol};
    const BsInputs in{kS, K, kR, kQ, kVol, kT};
    const double cont = analytic::up_and_out_call(in, B);
    std::printf("## 5. Discretely monitored up-and-out call\n\n"
                "S=%g, K=%g, B=%g, r=%g, q=%g, sigma=%g, T=%g, N = 2^22 = %llu paths.\n"
                "Continuous-monitoring closed form: %.5f. BGK = the same formula with the barrier at "
                "B exp(0.5826 sigma sqrt(T/m)).\n\n"
                "| m | MC (discrete) | Std error | MC - continuous | in SE | Relative bias | "
                "BGK formula | MC - BGK | in SE |\n"
                "|---|---|---|---|---|---|---|---|---|\n",
                kS, K, B, kR, kQ, kVol, kT, static_cast<unsigned long long>(cfg.n_paths), cont);
    for (const std::size_t steps : {4u, 12u, 52u, 252u, 1008u}) {
        cfg.n_steps = steps;
        const McResult r = price(m, UpAndOutCall{K, B}, kT, cfg);
        const double bgk = analytic::up_and_out_call(
            in, analytic::bgk_barrier(B, kVol, kT / static_cast<double>(steps), +1.0));
        std::printf("| %llu | %.5f | %.5f | %+.5f | %+.1f | %+.1f%% | %.5f | %+.5f | %+.1f |\n",
                    static_cast<unsigned long long>(steps), r.price, r.std_error, r.price - cont,
                    (r.price - cont) / r.std_error, 100.0 * (r.price - cont) / cont, bgk,
                    r.price - bgk, (r.price - bgk) / r.std_error);
    }
    std::printf("\n");
}

void implied_vol() {
    std::printf("## 6. Implied vol round trip: sigma -> price -> implied vol\n\n"
                "Calls, S=%g, r=%g, q=%g. Each cell is the worst case over sigma in "
                "{0.1, 0.2, 0.5, 1.0}:\nthe largest relative error |iv - sigma| / sigma, or how many "
                "of the 4 prices had no time value left in double precision\n(price <= lower bound, "
                "reported as BelowLowerBound) or underflowed to 0.\n\n"
                "| T \\ K/S | 0.25 | 0.5 | 0.8 | 0.95 | 1 | 1.05 | 1.25 | 2 | 4 |\n"
                "|---|---|---|---|---|---|---|---|---|---|\n", kS, kR, kQ);
    int max_evals = 0, brent = 0, total = 0;
    for (const double T : {1.0 / 365.0, 7.0 / 365.0, 0.25, 1.0, 5.0}) {
        std::printf("| %.4f |", T);
        for (const double mny : {0.25, 0.5, 0.8, 0.95, 1.0, 1.05, 1.25, 2.0, 4.0}) {
            double worst = 0.0;
            int lost = 0;
            for (const double sigma : {0.1, 0.2, 0.5, 1.0}) {
                const BsInputs in{kS, kS * mny, kR, kQ, sigma, T};
                const double p = analytic::black_scholes(OptionType::Call, in).price;
                const auto iv = analytic::implied_vol(OptionType::Call, p, in);
                if (iv.status != analytic::IvStatus::Ok) {
                    ++lost;
                    continue;
                }
                ++total;
                brent += iv.used_brent;
                max_evals = std::max(max_evals, iv.evaluations);
                worst = std::max(worst, std::abs(iv.vol - sigma) / sigma);
            }
            if (lost == 4) std::printf(" all lost |");
            else if (lost > 0) std::printf(" %.0e (%d lost) |", worst, lost);
            else std::printf(" %.0e |", worst);
        }
        std::printf("\n");
    }
    std::printf("\nSolved %d points; %d needed the Brent fallback; at most %d Black-Scholes "
                "evaluations for one point.\n\n", total, brent, max_evals);
}

}  // namespace

int main() {
    std::printf("Hardware threads used: %u.\n\n", std::max(1u, std::thread::hardware_concurrency()));
    variance_reduction();
    beta_bias();
    greeks();
    asian();
    barrier();
    implied_vol();
    return 0;
}
