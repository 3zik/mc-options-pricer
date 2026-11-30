// heston_study: measures every table in docs/results/heston.md, prints them
// as markdown, and writes the smile data as CSV.
//
//   heston_study [--quick] [smile.csv]
//
// --quick divides every path count by 16 (for trying the program out).
// Run from the repo root: the CSV defaults to docs/results/heston_smile.csv.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <string>
#include <thread>
#include <vector>

#include "mcp/analytic/black_scholes.hpp"
#include "mcp/analytic/heston.hpp"
#include "mcp/analytic/implied_vol.hpp"
#include "mcp/engine/estimate.hpp"
#include "mcp/models/heston.hpp"
#include "mcp/payoffs/european.hpp"

namespace {

using namespace mcp;
using analytic::heston_price;
using analytic::OptionType;
using u64 = std::uint64_t;

int g_shift = 0;  // --quick: 4
u64 paths(int log2n) { return u64{1} << (log2n - g_shift); }
unsigned long long ull(u64 x) { return static_cast<unsigned long long>(x); }

struct Case {
    const char* name;
    HestonParams p;
    double T, K;
    std::vector<std::size_t> steps;
    int log2_paths;  // bias study
};

// Andersen (2008) case I: Feller badly violated, 2 kappa theta / sigma^2 = 0.04.
const Case kHard{"A (Feller violated)", {100.0, 0.0, 0.0, 0.04, 0.5, 0.04, 1.0, -0.9}, 10.0, 100.0,
                 {10, 20, 40, 80, 160, 320, 640, 1280}, 24};
// Feller satisfied: 2 kappa theta / sigma^2 = 1.78.
const Case kMild{"B (Feller satisfied)", {100.0, 0.03, 0.0, 0.04, 2.0, 0.04, 0.3, -0.7}, 1.0, 100.0,
                 {1, 2, 4, 8, 16, 32, 64, 128}, 26};

void describe(const Case& c) {
    const HestonParams& p = c.p;
    std::printf("**Set %s.** S0=%g, K=%g, T=%g, r=%g, q=%g, v0=%g, kappa=%g, theta=%g, "
                "sigma_v=%g, rho=%g. 2 kappa theta / sigma_v^2 = %.3g. "
                "Semi-analytic call price %.6f.\n\n",
                c.name, p.spot0, c.K, c.T, p.rate, p.div, p.v0, p.kappa, p.theta, p.sigma, p.rho,
                2.0 * p.kappa * p.theta / (p.sigma * p.sigma),
                heston_price(OptionType::Call, p, c.K, c.T));
}

// ---------------------------------------------------------------- 1. reference
void references() {
    struct Ref {
        const char* source;
        HestonParams p;
        double K, T, published;
        int digits;
    };
    const HestonParams lewis{100, 0.01, 0.02, 0.04, 4.0, 0.25, 1.0, -0.5};
    const Ref refs[] = {
        {"Broadie-Kaya (2006)", {100, 0.0319, 0, 0.010201, 6.21, 0.019, 0.61, -0.70}, 100, 1, 6.8061, 4},
        {"Broadie-Kaya (2006)", {100, 0.05, 0, 0.09, 2.0, 0.09, 1.0, -0.30}, 100, 5, 34.9998, 4},
        {"Andersen case I parameters (value recalled)", {100, 0, 0, 0.04, 0.5, 0.04, 1.0, -0.9}, 100, 10, 13.085, 3},
        {"Andersen case II parameters (value recalled)", {100, 0, 0, 0.04, 0.3, 0.04, 0.9, -0.5}, 100, 15, 16.649, 3},
        {"Lewis reference set", lewis, 80, 1, 26.774758743998854, 13},
        {"Lewis reference set", lewis, 90, 1, 20.933349000596710, 13},
        {"Lewis reference set", lewis, 100, 1, 16.070154917028834, 13},
        {"Lewis reference set", lewis, 110, 1, 12.132211516709845, 13},
        {"Lewis reference set", lewis, 120, 1, 9.024913483457836, 13},
    };
    std::printf("## 1. Semi-analytic price against reference values\n\n"
                "Call prices, S0 = 100. Reference values are printed to the digits quoted; where each comes from is in docs/DESIGN.md R4.\n\n"
                "| Source | K | T | Reference | This code | Difference |\n|---|---|---|---|---|---|\n");
    for (const Ref& r : refs) {
        const double v = heston_price(OptionType::Call, r.p, r.K, r.T);
        std::printf("| %s | %g | %g | %.*f | %.*f | %.1e |\n", r.source, r.K, r.T, r.digits,
                    r.published, r.digits, v, v - r.published);
    }
    std::printf("\nBlack-Scholes limit (S0=100, K=100, T=2, r=3%%, q=1%%, v0=theta=0.04, kappa=1.5, "
                "rho=-0.7): Heston minus Black-Scholes(20%%).\n\n| sigma_v | Difference |\n|---|---|\n");
    const double bs = analytic::black_scholes(OptionType::Call, {100, 100, 0.03, 0.01, 0.2, 2.0}).price;
    for (const double s : {0.1, 0.01, 0.001, 0.0001, 0.0})
        std::printf("| %g | %+.2e |\n", s,
                    heston_price(OptionType::Call, {100, 0.03, 0.01, 0.04, 1.5, 0.04, s, -0.7}, 100, 2.0) - bs);
    std::printf("\n");
}

// --------------------------------------------------------------------- 2. bias
struct Row {
    std::size_t steps;
    double bias, se;  // control-variate estimate minus reference, and its standard error
    double sd;        // per-path standard deviation of the plain discounted payoff
};

// A bias counts as measured only above this many standard errors; below it
// the row is a bound. Used for the ratio column and for the order fits.
constexpr double kResolved = 5.0;

// Weighted least squares for bias = c1 dt + c2 dt^2 over the rows finer than
// the one with the largest |bias| (every such row, resolved or not: the fit is
// linear in the signed bias, so noisy rows are weighted down, not selected).
// One power law cannot represent a first-order term with a small constant
// under a larger second-order term; this can.
void two_term_fit(const std::vector<Row>& rows, double T) {
    const auto worst = std::max_element(rows.begin(), rows.end(), [](const Row& a, const Row& b) {
        return std::abs(a.bias) < std::abs(b.bias);
    });
    double a11 = 0, a12 = 0, a22 = 0, b1 = 0, b2 = 0;
    int n = 0;
    for (auto it = worst + 1; it != rows.end(); ++it, ++n) {
        const double x = T / static_cast<double>(it->steps), w = 1.0 / (it->se * it->se);
        a11 += w * x * x, a12 += w * x * x * x, a22 += w * x * x * x * x;
        b1 += w * x * it->bias, b2 += w * x * x * it->bias;
    }
    if (n < 3) return;
    const double det = a11 * a22 - a12 * a12;
    const double c1 = (b1 * a22 - b2 * a12) / det, c2 = (a11 * b2 - a12 * b1) / det;
    double chi2 = 0;
    for (auto it = worst + 1; it != rows.end(); ++it) {
        const double x = T / static_cast<double>(it->steps);
        const double r = (it->bias - c1 * x - c2 * x * x) / it->se;
        chi2 += r * r;
    }
    std::printf("Two-term fit over the %d rows after the largest bias: bias = c1 dt + c2 dt^2 with "
                "c1 = %.4g +/- %.2g, c2 = %.4g +/- %.2g, chi-square %.1f on %d degrees of freedom. "
                "The dt^2 term is the larger one for dt > %.3g.\n\n",
                n, c1, std::sqrt(a22 / det), c2, std::sqrt(a11 / det), chi2, n - 2, std::abs(c1 / c2));
}

template <class Scheme>
std::vector<Row> bias_table(const char* scheme, const Case& c) {
    const double ref = heston_price(OptionType::Call, c.p, c.K, c.T);
    const double fwd = c.p.spot0 * std::exp((c.p.rate - c.p.div) * c.T);
    McConfig cfg;
    cfg.n_paths = paths(c.log2_paths);
    cfg.seed = 5;
    std::vector<Row> rows;
    double secs = 0.0;
    for (const std::size_t m : c.steps) {
        cfg.n_steps = m;
        const Estimate e = price_cv(Scheme{c.p}, EuropeanCall{c.K},
                                    Control<Forward>{Forward{0.0}, fwd, 0}, c.T, cfg);
        rows.push_back({m, e.controlled.price - ref, e.controlled.std_error,
                        e.plain.std_error * std::sqrt(static_cast<double>(cfg.n_paths))});
        secs += e.controlled.wall_seconds;
    }
    std::printf("**%s, set %s** (N = %llu paths per row, %.0f s total)\n\n"
                "| Steps | dt | Price | Bias | Std error | Bias / SE | Bias ratio to next row |\n"
                "|---|---|---|---|---|---|---|\n",
                scheme, c.name, ull(cfg.n_paths), secs);
    for (std::size_t i = 0; i < rows.size(); ++i) {
        const Row& r = rows[i];
        const bool resolved = i + 1 < rows.size() && std::abs(r.bias) > kResolved * r.se &&
                              std::abs(rows[i + 1].bias) > kResolved * rows[i + 1].se;
        std::printf("| %zu | %.5g | %.5f | %+.5f | %.5f | %+.1f | ", r.steps,
                    c.T / static_cast<double>(r.steps), ref + r.bias, r.bias, r.se, r.bias / r.se);
        if (resolved) std::printf("%.2f |\n", r.bias / rows[i + 1].bias);
        else std::printf("n/a |\n");
    }
    std::printf("\n");
    return rows;
}

// ------------------------------------------------------------------- 3. budget
// Least-squares fit |bias| = c * steps^-p over the rows where the bias is
// resolved (more than kResolved standard errors), starting at the row with the
// largest |bias| (coarser rows are not yet in the asymptotic regime).
struct Fit {
    double p = 0.0, c = 0.0;
    int n = 0;
};
Fit fit_order(const std::vector<Row>& rows) {
    double sx = 0, sy = 0, sxx = 0, sxy = 0;
    int n = 0;
    const auto first = std::max_element(rows.begin(), rows.end(), [](const Row& a, const Row& b) {
        return std::abs(a.bias) < std::abs(b.bias);
    });
    for (auto it = first; it != rows.end(); ++it) {
        const Row& r = *it;
        if (std::abs(r.bias) <= kResolved * r.se) continue;
        const double x = std::log(static_cast<double>(r.steps)), y = std::log(std::abs(r.bias));
        sx += x, sy += y, sxx += x * x, sxy += x * y, ++n;
    }
    if (n < 2) return {0.0, 0.0, n};
    const double slope = (n * sxy - sx * sy) / (n * sxx - sx * sx);
    return {-slope, std::exp((sy - slope * sx) / n), n};
}

// For each budget B = paths x steps: the model RMSE sqrt(bias^2 + sd^2/N)
// built from the section 2 measurements, and the RMSE actually observed over
// `reps` independent runs (plain estimator, seeds 1000..).
template <class Scheme>
void budget_table(const char* scheme, const Case& c, const std::vector<Row>& rows,
                  const std::vector<int>& log2_budgets, int reps) {
    const double ref = heston_price(OptionType::Call, c.p, c.K, c.T);
    const Fit fit = fit_order(rows);
    std::printf("**%s, set %s.** ", scheme, c.name);
    if (fit.n >= 2)
        std::printf("Fit over the %d resolved rows of section 2: |bias| = %.3g x steps^(-%.2f), "
                    "so theory puts the optimum at steps ~ budget^(1/%.2f) = budget^%.3f.\n\n",
                    fit.n, fit.c, fit.p, 2.0 * fit.p + 1.0, 1.0 / (2.0 * fit.p + 1.0));
    else
        std::printf("Fewer than two rows of section 2 have a resolved bias, so no order is "
                    "fitted: the optimum is the coarsest grid.\n\n");

    std::printf("| Budget (path-steps) | Steps | Paths | Bias (sec. 2) | sd/sqrt(N) | Model RMSE | "
                "Observed RMSE (%d runs) | Observed mean error |\n|---|---|---|---|---|---|---|---|\n",
                reps);
    std::vector<std::string> summary;
    for (const int lb : log2_budgets) {
        const u64 budget = paths(lb);
        double best_model = 1e300, best_obs = 1e300, sd_at_best = rows[0].sd;
        std::size_t arg_model = 0, arg_obs = 0;
        for (const Row& r : rows) {
            const u64 n = budget / r.steps;
            if (n < 64) continue;
            const double se = r.sd / std::sqrt(static_cast<double>(n));
            const double model = std::hypot(r.bias, se);

            McConfig cfg;
            cfg.n_paths = n;
            cfg.n_steps = r.steps;
            cfg.n_threads = budget < (u64{1} << 18) ? 1 : 0;  // thread start-up dominates tiny runs
            double sum = 0.0, sum_sq = 0.0;
            for (int k = 0; k < reps; ++k) {
                cfg.seed = 1000 + static_cast<u64>(k);
                const double err = price(Scheme{c.p}, EuropeanCall{c.K}, c.T, cfg).price - ref;
                sum += err;
                sum_sq += err * err;
            }
            const double obs = std::sqrt(sum_sq / reps);
            std::printf("| 2^%d | %zu | %llu | %+.4f | %.4f | %.4f | %.4f | %+.4f |\n",
                        lb - g_shift, r.steps, ull(n), r.bias, se, model, obs, sum / reps);
            if (model < best_model) best_model = model, arg_model = r.steps, sd_at_best = r.sd;
            if (obs < best_obs) best_obs = obs, arg_obs = r.steps;
        }
        char buf[256];
        if (fit.n >= 2) {
            const double m_star = std::pow(2.0 * fit.p * fit.c * fit.c * static_cast<double>(budget) /
                                               (sd_at_best * sd_at_best),
                                           1.0 / (2.0 * fit.p + 1.0));
            std::snprintf(buf, sizeof buf, "| 2^%d | %zu | %zu | %.1f | %.4f |", lb - g_shift,
                          arg_model, arg_obs, m_star, best_obs);
        } else {
            std::snprintf(buf, sizeof buf, "| 2^%d | %zu | %zu | n/a | %.4f |", lb - g_shift,
                          arg_model, arg_obs, best_obs);
        }
        summary.emplace_back(buf);
    }
    std::printf("\n| Budget | Best steps, model | Best steps, observed | Theory optimum "
                "(2 p c^2 B / sd^2)^(1/(2p+1)) | Best observed RMSE |\n|---|---|---|---|---|\n");
    for (const std::string& s : summary) std::printf("%s\n", s.c_str());
    std::printf("\n");
}

// -------------------------------------------------------------------- 4. smile
void smile(const char* csv_path) {
    const double S = 100.0, r = 0.02, q = 0.0, T = 0.5, v0 = 0.04, kappa = 2.0, theta = 0.04;
    struct Set {
        double rho, sigma;
    };
    const Set sets[] = {{-0.7, 0.4}, {0.0, 0.4}, {0.7, 0.4}, {0.0, 0.2}, {0.0, 0.8}};
    McConfig cfg;
    cfg.n_paths = paths(22);
    cfg.n_steps = 32;
    cfg.seed = 7;

    std::ofstream csv(csv_path);
    if (!csv) {
        std::printf("Could not open %s for writing; smile CSV not written.\n\n", csv_path);
        return;
    }
    csv << "rho,sigma_v,strike,type,mc_price,mc_se,cf_price,iv_mc,iv_mc_lo,iv_mc_hi,iv_cf\n";

    std::printf("## 4. Implied-volatility smile from Monte Carlo prices\n\n"
                "S0=%g, T=%g, r=%g, q=%g, v0=theta=%g, kappa=%g. QE-M, %zu steps, N = %llu paths per "
                "strike (same seed for every strike). Strikes 70..130; the out-of-the-money option is "
                "priced at each strike (put below 100, call from 100 up) and inverted with the "
                "implied-vol solver. Skew = IV(90) - IV(110). Curvature = IV(80) + IV(120) - 2 IV(100). "
                "All in vol points. \"Max error\" compares the MC implied vol with the implied vol of "
                "the semi-analytic price, over the 13 strikes.\n\n"
                "| rho | sigma_v | IV(80) | IV(90) | IV(100) | IV(110) | IV(120) | Skew | Curvature | "
                "Max error (vol pts) | Max error / SE |\n|---|---|---|---|---|---|---|---|---|---|---|\n",
                S, T, r, q, v0, kappa, cfg.n_steps, ull(cfg.n_paths));
    for (const Set& s : sets) {
        const HestonParams p{S, r, q, v0, kappa, theta, s.sigma, s.rho};
        double iv_at[5] = {}, max_err = 0.0, max_z = 0.0;
        for (int k = 70; k <= 130; k += 5) {
            const double K = k;
            const OptionType type = K < S ? OptionType::Put : OptionType::Call;
            const McResult mc = type == OptionType::Put
                                    ? price(HestonQE{p}, EuropeanPut{K}, T, cfg)
                                    : price(HestonQE{p}, EuropeanCall{K}, T, cfg);
            const double cf = heston_price(type, p, K, T);
            const auto iv = [&](double px) {
                return 100.0 * analytic::implied_vol(type, px, {S, K, r, q, 0.0, T}).vol;
            };
            const double iv_mc = iv(mc.price), iv_cf = iv(cf);
            const double lo = iv(mc.ci_lo), hi = iv(mc.ci_hi);
            char line[256];
            std::snprintf(line, sizeof line, "%g,%g,%g,%s,%.8f,%.8f,%.8f,%.5f,%.5f,%.5f,%.5f\n",
                          s.rho, s.sigma, K, type == OptionType::Put ? "put" : "call", mc.price,
                          mc.std_error, cf, iv_mc, lo, hi, iv_cf);
            csv << line;
            if (k % 10 == 0 && k >= 80 && k <= 120) iv_at[(k - 80) / 10] = iv_mc;
            max_err = std::max(max_err, std::abs(iv_mc - iv_cf));
            max_z = std::max(max_z, std::abs(mc.price - cf) / mc.std_error);
        }
        std::printf("| %g | %g | %.2f | %.2f | %.2f | %.2f | %.2f | %+.2f | %+.2f | %.3f | %.1f |\n",
                    s.rho, s.sigma, iv_at[0], iv_at[1], iv_at[2], iv_at[3], iv_at[4],
                    iv_at[1] - iv_at[3], iv_at[0] + iv_at[4] - 2.0 * iv_at[2], max_err, max_z);
    }
    std::printf("\nCSV written to `%s` (implied vols in vol points; iv_mc_lo/hi invert the 95%% "
                "confidence bounds of the price).\n\n", csv_path);
}

}  // namespace

int main(int argc, char** argv) {
    const char* csv_path = "docs/results/heston_smile.csv";
    for (int i = 1; i < argc; ++i) {
        if (std::strcmp(argv[i], "--quick") == 0) g_shift = 4;
        else csv_path = argv[i];
    }
    const auto start = std::chrono::steady_clock::now();

    std::printf("# Heston results\n\nPrinted by `heston_study`%s. %u hardware threads.\n\n",
                g_shift ? " --quick (path counts divided by 16)" : "",
                std::thread::hardware_concurrency());
    references();

    std::printf("## 2. Discretisation bias against the number of time steps\n\n"
                "At-the-money call. Bias = Monte Carlo price minus the semi-analytic price. The "
                "estimator uses S(T) as a control variate (its mean is exact under both schemes), "
                "which lowers the standard error without touching the bias. \"Bias ratio\" is "
                "bias(steps) / bias(2 x steps): 2 means first order, 4 second order; it is shown only "
                "where both biases exceed 5 standard errors.\n\n");
    describe(kHard);
    const std::vector<Row> hard_eu = bias_table<HestonEuler>("Euler, full truncation", kHard);
    two_term_fit(hard_eu, kHard.T);
    const std::vector<Row> hard_qe = bias_table<HestonQE>("QE-M", kHard);
    describe(kMild);
    const std::vector<Row> mild_eu = bias_table<HestonEuler>("Euler, full truncation", kMild);
    two_term_fit(mild_eu, kMild.T);
    const std::vector<Row> mild_qe = bias_table<HestonQE>("QE-M", kMild);

    std::printf("## 3. Fixed compute budget: paths against time steps\n\n"
                "Budget = paths x steps. Plain estimator (no control variate). Model RMSE = "
                "sqrt(bias^2 + sd^2 / N) with the bias from section 2 and sd the per-path standard "
                "deviation. Observed RMSE = root mean square of (price - reference) over independent "
                "runs with different seeds; it has a relative sampling error of about "
                "1/sqrt(2 x runs).\n\n");
    const int reps = 200;
    budget_table<HestonEuler>("Euler, full truncation", kMild, mild_eu, {16, 19, 22, 25}, reps);
    budget_table<HestonQE>("QE-M", kMild, mild_qe, {16, 19, 22}, reps);
    budget_table<HestonEuler>("Euler, full truncation", kHard, hard_eu, {16, 19, 22}, reps);
    budget_table<HestonQE>("QE-M", kHard, hard_qe, {16, 19, 22}, reps);

    smile(csv_path);

    std::printf("Total run time %.0f s.\n",
                std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count());
    return 0;
}
