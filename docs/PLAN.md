# Roadmap

## Done

| Feature | Notes |
|---|---|
| Counter-based RNG (Philox4x32-10), addressed by (path, dimension) | Results bitwise-identical at any thread count |
| Exact GBM stepping; European call, put, forward, digital; Black-Scholes reference | CLT error bars, put-call parity |
| Deterministic parallel reduction | Fixed block decomposition, pairwise summation |
| Payoffs through templates/concepts and through virtual calls | Both paths agree to the bit |
| Implied-vol solver | Newton with Brent fallback, no-arbitrage bounds |
| Variance reduction | Antithetic variates; control variates with same-sample or pilot beta |
| Greeks | Pathwise, likelihood-ratio, bump-and-revalue with common random numbers |
| Path-dependent payoffs | Arithmetic Asian (geometric Asian control variate), up-and-out call |
| Heston model | Semi-analytic reference price; Euler full truncation and QE-M schemes; bias study |
| Heston smile | MC prices through the implied-vol solver |
| Delta-hedging simulator | Discrete rebalancing, transaction costs, Leland vol, Heston dynamics, P&L attribution |
| Build, tests, CI | CMake presets for MSVC, GCC, Clang, ASan/UBSan, TSan; Catch2 suite; GitHub Actions |
| Benchmark suite | Google Benchmark: dispatch, layout, scaling, RNG, reduction, hot path |

## Planned

| Feature | Notes |
|---|---|
| Published benchmark results | Run the suite and record machine and flags with every number |
| pybind11 bindings and a research notebook | Zero-copy NumPy views of path blocks |
| Longstaff-Schwartz American put | Binomial tree as reference |
| Quasi-Monte Carlo | Sobol sequences, Brownian bridge, randomized QMC error bars |
| Heston calibration | Levenberg-Marquardt on a synthetic surface, then market data |
