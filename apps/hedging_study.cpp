// hedging_study: measures every table in docs/results/hedging.md, prints them
// as markdown, and writes P&L samples as CSV for the notebook.
//
//   hedging_study [--quick] [samples.csv]
//
// --quick divides the path count by 16 (for trying the program out).
// Run from the repo root: the CSV defaults to docs/results/hedging_pnl.csv.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <span>
#include <string>
#include <thread>
#include <vector>

#include "mcp/analytic/black_scholes.hpp"
#include "mcp/analytic/heston.hpp"
#include "mcp/analytic/implied_vol.hpp"
#include "mcp/hedging/delta_hedge.hpp"
#include "mcp/models/gbm.hpp"
#include "mcp/models/heston.hpp"

namespace {

using namespace mcp;
using namespace mcp::hedging;
using analytic::black_scholes;
using analytic::OptionType;
using u64 = std::uint64_t;
using Samples = std::vector<HedgeSample>;

const double kS0 = 100.0, kRate = 0.03, kDiv = 0.0, kVol = 0.20, kT = 1.0;
const double kResolved = 5.0;  // |z| above this is a measurement, below it a bound (REVIEW F5)
const std::size_t kCsvPaths = 768;  // 13 labelled rows x 768 scenarios keeps the CSV under 1 MB

u64 g_paths = u64{1} << 19;
std::ofstream g_csv;

const auto pnl = [](const HedgeSample& x) { return x.pnl; };

HedgeSpec spec(double strike, double mark_vol, double hedge_vol, double cost = 0.0) {
    return {strike, kT, kRate, kDiv, mark_vol, hedge_vol, cost};
}

template <Model M>
Samples run(const M& model, const HedgeSpec& h, std::size_t n, u64 seed) {
    McConfig cfg;
    cfg.n_paths = g_paths;
    cfg.n_steps = n;
    cfg.seed = seed;
    cfg.block_size = 256;  // 4096 steps x 256 paths = 8 MB of stored path per worker
    return simulate_delta_hedge(model, h, cfg);
}

double call_price(double strike, double vol) {
    return black_scholes(OptionType::Call, {kS0, strike, kRate, kDiv, vol, kT}).price;
}

void to_csv(const char* experiment, const std::string& label, std::size_t n, const Samples& s) {
    for (std::size_t i = 0; i < std::min(kCsvPaths, s.size()); ++i) {
        char line[256];
        std::snprintf(line, sizeof line, "%s,%s,%zu,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g\n",
                      experiment, label.c_str(), n, s[i].pnl, s[i].gamma, s[i].theta, s[i].carry,
                      s[i].delta, s[i].cost, s[i].residual, s[i].gamma_dollar);
        g_csv << line;
    }
}

double quantile(std::vector<double>& sorted, double q) {
    return sorted[static_cast<std::size_t>(q * static_cast<double>(sorted.size() - 1))];
}

// Weighted least squares y = a + b x; returns b, its standard error and chi-square.
struct Fit {
    double slope, slope_se, chi2;
    std::size_t dof;
};
Fit fit_line(const std::vector<double>& x, const std::vector<double>& y,
             const std::vector<double>& sigma) {
    double sw = 0, sx = 0, sy = 0, sxx = 0, sxy = 0;
    for (std::size_t i = 0; i < x.size(); ++i) {
        const double w = 1.0 / (sigma[i] * sigma[i]);
        sw += w, sx += w * x[i], sy += w * y[i], sxx += w * x[i] * x[i], sxy += w * x[i] * y[i];
    }
    const double det = sw * sxx - sx * sx;
    const double b = (sw * sxy - sx * sy) / det, a = (sy - b * sx) / sw;
    double chi2 = 0;
    for (std::size_t i = 0; i < x.size(); ++i) {
        const double r = (y[i] - a - b * x[i]) / sigma[i];
        chi2 += r * r;
    }
    return {b, std::sqrt(sw / det), chi2, x.size() - 2};
}

const char* verdict(double z) { return std::abs(z) > kResolved ? "resolved" : "not resolved"; }

// ------------------------------------------------------------ (a) sigma_real = sigma_imp
void experiment_a() {
    std::printf("## (a) GBM, realised vol = implied vol = %g\n\n", kVol);
    const Gbm model{kS0, kRate, kDiv, kVol};
    const std::vector<std::size_t> steps{4, 8, 16, 32, 64, 128, 256, 512, 1024};
    for (const double K : {90.0, 100.0, 110.0}) {
        const auto bs0 = black_scholes(OptionType::Call, {kS0, K, kRate, kDiv, kVol, kT});
        std::printf("**K = %g.** Premium %.4f, vega %.4f.\n\n", K, bs0.price, bs0.vega);
        std::printf("| n | mean P&L | SE | z | std | SE of std | std x sqrt(n) | std / premium |\n");
        std::printf("|---:|---:|---:|---:|---:|---:|---:|---:|\n");
        std::vector<double> lx, ly, lsig;
        for (const std::size_t n : steps) {
            const Samples s = run(model, spec(K, kVol, kVol), n, 1000 + n);  // independent per n
            const Moments m = moments(std::span<const HedgeSample>(s), pnl);
            std::printf("| %zu | %+.5f | %.5f | %+.2f | %.5f | %.5f | %.4f | %.4f |\n", n, m.mean,
                        m.std_error, m.mean / m.std_error, m.std_dev, m.std_dev_error,
                        m.std_dev * std::sqrt(static_cast<double>(n)), m.std_dev / bs0.price);
            lx.push_back(std::log(static_cast<double>(n)));
            ly.push_back(std::log(m.std_dev));
            lsig.push_back(m.std_dev_error / m.std_dev);
            if (K == 110.0 && (n == 16 || n == 256)) to_csv("a", "gbm_K110", n, s);
        }
        std::printf("\n");
        for (const std::size_t skip : {std::size_t{0}, std::size_t{2}, std::size_t{5}}) {
            const auto tail = [skip](const std::vector<double>& v) {
                return std::vector<double>(v.begin() + static_cast<std::ptrdiff_t>(skip), v.end());
            };
            const Fit f = fit_line(tail(lx), tail(ly), tail(lsig));
            std::printf("Log-log fit of std against n, n >= %zu: slope %.4f +/- %.4f "
                        "(chi-square %.1f on %zu dof). Distance from -0.5: %+.1f SE.\n\n",
                        steps[skip], f.slope, f.slope_se, f.chi2, f.dof,
                        (f.slope + 0.5) / f.slope_se);
        }
        if (K == 100.0)
            std::printf("At the money the rule of thumb std ~ sqrt(pi/4) x vega x sigma / sqrt(n) "
                        "gives std x sqrt(n) = %.4f.\n\n",
                        std::sqrt(3.14159265358979323846 / 4.0) * bs0.vega * kVol);
    }
}

// ------------------------------------------------------------ attribution
void attribution() {
    std::printf("## Attribution: gamma, theta, carry, residual\n\n");
    std::printf("K = 110, n = 64. Means and standard deviations over the scenarios of each "
                "path-total term; `sum - pnl` is the largest absolute difference between the "
                "six terms added up and the P&L from the cash account.\n\n");
    std::printf("| case | | pnl | gamma | theta | carry | gamma+theta+carry | delta | cost | residual | max abs(sum - pnl) |\n");
    std::printf("|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|\n");
    const auto row = [](const char* name, const Samples& s) {
        const std::span<const HedgeSample> v(s);
        const Moments p = moments(v, pnl);
        const Moments g = moments(v, [](const HedgeSample& x) { return x.gamma; });
        const Moments t = moments(v, [](const HedgeSample& x) { return x.theta; });
        const Moments c = moments(v, [](const HedgeSample& x) { return x.carry; });
        const Moments gt = moments(v, [](const HedgeSample& x) { return x.gamma + x.theta + x.carry; });
        const Moments d = moments(v, [](const HedgeSample& x) { return x.delta; });
        const Moments k = moments(v, [](const HedgeSample& x) { return x.cost; });
        const Moments r = moments(v, [](const HedgeSample& x) { return x.residual; });
        double worst = 0;
        for (const HedgeSample& x : s) worst = std::max(worst, std::abs(x.attributed() - x.pnl));
        std::printf("| %s | mean | %+.4f | %+.4f | %+.4f | %+.4f | %+.4f | %+.4f | %+.4f | %+.4f | %.1e |\n",
                    name, p.mean, g.mean, t.mean, c.mean, gt.mean, d.mean, k.mean, r.mean, worst);
        std::printf("| | std | %.4f | %.4f | %.4f | %.4f | %.4f | %.4f | %.4f | %.4f | |\n",
                    p.std_dev, g.std_dev, t.std_dev, c.std_dev, gt.std_dev, d.std_dev, k.std_dev,
                    r.std_dev);
    };
    row("real 0.20, implied 0.20", run(Gbm{kS0, kRate, kDiv, 0.20}, spec(110, 0.20, 0.20), 64, 2001));
    row("real 0.25, implied 0.20", run(Gbm{kS0, kRate, kDiv, 0.25}, spec(110, 0.20, 0.20), 64, 2002));
    row("real 0.25, implied 0.20, hedge 0.25",
        run(Gbm{kS0, kRate, kDiv, 0.25}, spec(110, 0.20, 0.25), 64, 2003));
    row("real 0.20, implied 0.20, k = 0.002",
        run(Gbm{kS0, kRate, kDiv, 0.20}, spec(110, 0.20, 0.20, 0.002), 64, 2004));
    std::printf("\n");
}

// ------------------------------------------------------------ (b) sigma_real != sigma_imp
void experiment_b() {
    std::printf("## (b) GBM, realised vol different from implied vol %g\n\n", kVol);
    const double K = 110.0, imp = kVol;
    for (const double real : {0.25, 0.15}) {
        const Gbm model{kS0, kRate, kDiv, real};
        const double exact = std::exp(kRate * kT) * (call_price(K, imp) - call_price(K, real));
        std::printf("**Realised %g, K = %g.** Sold at %.4f, worth %.4f at the realised vol. "
                    "Exact mean P&L, e^{rT} (V_imp - V_real) = %+.4f.\n\n",
                    real, K, call_price(K, imp), call_price(K, real), exact);
        std::printf("Hedging at the implied vol. `predicted` is (imp^2 - real^2) x sum of "
                    "e^{r(T-t)} 1/2 Gamma S^2 dt along each path.\n\n");
        std::printf("| n | mean P&L | SE | z vs exact | mean predicted | SE | z vs exact | std P&L | std (P&L - predicted) | corr |\n");
        std::printf("|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|\n");
        const double dvar = imp * imp - real * real;
        const auto predicted = [dvar](const HedgeSample& x) { return dvar * x.gamma_dollar; };
        const auto error = [dvar](const HedgeSample& x) { return x.pnl - dvar * x.gamma_dollar; };
        for (const std::size_t n : {16u, 64u, 256u, 1024u}) {
            const Samples s = run(model, spec(K, imp, imp), n, 3000 + n);
            const std::span<const HedgeSample> v(s);
            const Moments p = moments(v, pnl), q = moments(v, predicted), e = moments(v, error);
            // Var(p - q) = Var p + Var q - 2 Cov
            const double corr = (p.std_dev * p.std_dev + q.std_dev * q.std_dev -
                                 e.std_dev * e.std_dev) / (2.0 * p.std_dev * q.std_dev);
            std::printf("| %zu | %+.4f | %.4f | %+.2f | %+.4f | %.4f | %+.2f | %.4f | %.4f | %.4f |\n",
                        static_cast<std::size_t>(n), p.mean, p.std_error,
                        (p.mean - exact) / p.std_error, q.mean, q.std_error,
                        (q.mean - exact) / q.std_error, p.std_dev, e.std_dev, corr);
            if (n == 256) to_csv("b", real > imp ? "real25_hedge_implied" : "real15_hedge_implied", n, s);
        }
        std::printf("\nHedging at the realised vol (the option is still sold and marked at the implied vol).\n\n");
        std::printf("| n | mean P&L | SE | z vs exact | std P&L | std x sqrt(n) |\n");
        std::printf("|---:|---:|---:|---:|---:|---:|\n");
        for (const std::size_t n : {16u, 64u, 256u, 1024u}) {
            const Samples s = run(model, spec(K, imp, real), n, 4000 + n);
            const Moments p = moments(std::span<const HedgeSample>(s), pnl);
            std::printf("| %zu | %+.4f | %.4f | %+.2f | %.4f | %.4f |\n",
                        static_cast<std::size_t>(n), p.mean, p.std_error,
                        (p.mean - exact) / p.std_error, p.std_dev,
                        p.std_dev * std::sqrt(static_cast<double>(n)));
            if (n == 256) to_csv("b", real > imp ? "real25_hedge_realised" : "real15_hedge_realised", n, s);
        }
        std::printf("\n");
    }
}

// ------------------------------------------------------------ (c) Heston dynamics
void distribution_header() {
    std::printf("| dynamics | K | implied vol | mean | SE | z | std | skew | excess kurtosis | 1%% | 5%% | median | 95%% | 99%% |\n");
    std::printf("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|\n");
}
void distribution_row(const char* name, double K, double iv, const Samples& s) {
    const Moments m = moments(std::span<const HedgeSample>(s), pnl);
    std::vector<double> x(s.size());
    for (std::size_t i = 0; i < s.size(); ++i) x[i] = s[i].pnl;
    std::sort(x.begin(), x.end());
    std::printf("| %s | %g | %.4f | %+.4f | %.4f | %+.2f | %.4f | %+.3f | %.2f | %+.3f | %+.3f | %+.3f | %+.3f | %+.3f |\n",
                name, K, iv, m.mean, m.std_error, m.mean / m.std_error, m.std_dev, m.skew,
                m.excess_kurtosis, quantile(x, 0.01), quantile(x, 0.05), quantile(x, 0.5),
                quantile(x, 0.95), quantile(x, 0.99));
}

void experiment_c() {
    // Set B of the Heston study: Feller satisfied.
    const HestonParams hp{kS0, kRate, kDiv, 0.04, 2.0, 0.04, 0.3, -0.7};
    std::printf("## (c) Heston dynamics, Black-Scholes delta at a fixed vol\n\n");
    std::printf("Heston: v0 = %g, kappa = %g, theta = %g, sigma_v = %g, rho = %g (QE-M scheme, "
                "one model step per rebalance). The option is sold at the semi-analytic Heston "
                "price and hedged at that price's implied vol, so the sale is fair. The GBM rows "
                "use the same implied vol as the true vol.\n\n",
                hp.v0, hp.kappa, hp.theta, hp.sigma, hp.rho);
    std::printf("n = 64:\n\n");
    distribution_header();
    for (const double K : {90.0, 100.0, 110.0}) {
        const double price = analytic::heston_price(OptionType::Call, hp, K, kT);
        const double iv =
            analytic::implied_vol(OptionType::Call, price, {kS0, K, kRate, kDiv, 0.2, kT}).vol;
        const Samples g = run(Gbm{kS0, kRate, kDiv, iv}, spec(K, iv, iv), 64, 5001);
        const Samples h = run(HestonQE{hp}, spec(K, iv, iv), 64, 5002);
        distribution_row("GBM", K, iv, g);
        distribution_row("Heston", K, iv, h);
        if (K == 100.0) to_csv("c", "gbm_K100", 64, g);
        to_csv("c", "heston_K" + std::to_string(static_cast<int>(K)), 64, h);
    }
    std::printf("\nK = 100, standard deviation of the P&L against n:\n\n");
    std::printf("| n | GBM std | Heston std | Heston mean | SE | z |\n|---:|---:|---:|---:|---:|---:|\n");
    const double price = analytic::heston_price(OptionType::Call, hp, 100.0, kT);
    const double iv =
        analytic::implied_vol(OptionType::Call, price, {kS0, 100.0, kRate, kDiv, 0.2, kT}).vol;
    for (const std::size_t n : {16u, 64u, 256u, 1024u}) {
        const Moments g = moments(
            std::span<const HedgeSample>(run(Gbm{kS0, kRate, kDiv, iv}, spec(100, iv, iv), n, 5100 + n)), pnl);
        const Moments h = moments(
            std::span<const HedgeSample>(run(HestonQE{hp}, spec(100, iv, iv), n, 5200 + n)), pnl);
        std::printf("| %zu | %.4f | %.4f | %+.4f | %.4f | %+.2f |\n", static_cast<std::size_t>(n),
                    g.std_dev, h.std_dev, h.mean, h.std_error, h.mean / h.std_error);
    }
    std::printf("\n");
}

// ------------------------------------------------------------ (d) transaction costs
void experiment_d() {
    const double K = 110.0;
    const Gbm model{kS0, kRate, kDiv, kVol};
    const double premium = call_price(K, kVol);
    std::printf("## (d) Transaction costs\n\n");
    std::printf("GBM, realised = implied = %g, K = %g, premium %.4f. A rebalance of x shares "
                "costs k S |x|; the setup trade and the unwind at expiry are free.\n\n",
                kVol, K, premium);
    const std::vector<std::size_t> steps{4, 16, 64, 256, 1024, 4096};
    for (const double k : {0.0005, 0.002}) {
        std::printf("**k = %g.** Sold and hedged at %g. `predicted mean` is "
                    "-sqrt(8/pi) k sigma / sqrt(dt) x mean of the gamma-dollar sum.\n\n", k, kVol);
        std::printf("| n | mean P&L | SE | predicted mean | std | RMS = sqrt(mean^2 + std^2) | mean / premium |\n");
        std::printf("|---:|---:|---:|---:|---:|---:|---:|\n");
        for (const std::size_t n : steps) {
            const Samples s = run(model, spec(K, kVol, kVol, k), n, 6000 + n);
            const std::span<const HedgeSample> v(s);
            const Moments m = moments(v, pnl);
            const double dt = kT / static_cast<double>(n);
            const double pred = -std::sqrt(8.0 / 3.14159265358979323846) * k * kVol / std::sqrt(dt) *
                                moments(v, [](const HedgeSample& x) { return x.gamma_dollar; }).mean;
            std::printf("| %zu | %+.4f | %.4f | %+.4f | %.4f | %.4f | %+.4f |\n", n, m.mean,
                        m.std_error, pred, m.std_dev,
                        std::sqrt(m.mean * m.mean + m.std_dev * m.std_dev), m.mean / premium);
            if (k == 0.002 && (n == 16 || n == 1024)) to_csv("d", "k0.002", n, s);
        }
        std::printf("\nLeland: sold and hedged at sigma_L = sigma sqrt(1 + sqrt(8/pi) k / (sigma sqrt(dt))).\n\n");
        std::printf("| n | sigma_L | premium at sigma_L | mean P&L | SE | z | verdict (5 SE) | std | mean / premium |\n");
        std::printf("|---:|---:|---:|---:|---:|---:|---|---:|---:|\n");
        for (const std::size_t n : steps) {
            const double vl = leland_vol(kVol, k, kT / static_cast<double>(n));
            const Samples s = run(model, spec(K, vl, vl, k), n, 7000 + n);
            const Moments m = moments(std::span<const HedgeSample>(s), pnl);
            std::printf("| %zu | %.4f | %.4f | %+.4f | %.4f | %+.2f | %s | %.4f | %+.4f |\n", n, vl,
                        call_price(K, vl), m.mean, m.std_error, m.mean / m.std_error,
                        verdict(m.mean / m.std_error), m.std_dev, m.mean / premium);
            if (k == 0.002 && n == 1024) to_csv("d", "k0.002_leland", n, s);
        }
        std::printf("\n");
    }
}

}  // namespace

int main(int argc, char** argv) {
    std::string csv_path = "docs/results/hedging_pnl.csv";
    for (int i = 1; i < argc; ++i) {
        if (std::strcmp(argv[i], "--quick") == 0) g_paths >>= 4;
        else csv_path = argv[i];
    }
    g_csv.open(csv_path);
    if (!g_csv) {
        std::fprintf(stderr, "cannot write %s (run from the repo root)\n", csv_path.c_str());
        return 1;
    }
    g_csv << "experiment,label,n,pnl,gamma,theta,carry,delta,cost,residual,gamma_dollar\n";

    const auto start = std::chrono::steady_clock::now();
    std::printf("S0 = %g, r = %g, q = %g, T = %g, call. %llu scenarios per row, %u threads. "
                "P&L is the option seller's, at expiry.\n\n",
                kS0, kRate, kDiv, kT, static_cast<unsigned long long>(g_paths),
                std::thread::hardware_concurrency());
    experiment_a();
    attribution();
    experiment_b();
    experiment_c();
    experiment_d();
    std::printf("Total run time %.0f s. Samples (first %zu scenarios of selected rows): %s\n",
                std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count(),
                kCsvPaths, csv_path.c_str());
    return 0;
}
