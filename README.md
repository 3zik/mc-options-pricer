# mc-options-pricer
![CI](https://github.com/3zik/mc-options-pricer/actions/workflows/ci.yml/badge.svg)

A header-only C++20 Monte Carlo engine for pricing options under Black-Scholes and Heston dynamics. It uses a counter-based Philox RNG and a fixed block decomposition with pairwise reduction, so for a given seed and binary the price and standard error are bitwise identical at any thread count. On top of the engine it has variance reduction (antithetic variates and control variates), three Greek estimators, an implied-vol solver, Asian and barrier payoffs, two Heston discretisation schemes checked against a semi-analytic price, and a delta-hedging P&L simulator. Every numerical feature is tested against an analytic or independent reference.

## Features

All numbers below are measured, and come from [`docs/results/`](docs/results/) or the test suite.

- **77 tests** (Catch2), all passing in the MSVC x64 Release build. They cover analytic references, bitwise reproducibility across thread counts, and fixed-seed regression pins.
- **Arithmetic Asian control variate:** with the geometric Asian as the control, the variance reduction factor is about 1,300 (1,342 / 1,378 / 1,389 at 12 / 52 / 252 monitoring dates), and the efficiency gain after the control's extra cost is about 1,100 ([tier1.md](docs/results/tier1.md), section 4).
- **Heston reference price:** the characteristic-function price matches Lewis's high-precision reference set to 13 decimals (largest difference 2.5e-14) and Broadie-Kaya's two values to 4 decimals ([heston.md](docs/results/heston.md)).
- **Hedging attribution:** the six-term per-step P&L attribution (gamma, theta, carry, delta mismatch, cost, residual) matches the cash-account P&L to 2.0e-13 or better on every path ([hedging.md](docs/results/hedging.md)).
- Also included: Black-Scholes prices and Greeks; pathwise, likelihood-ratio and bump-and-revalue Greeks with common random numbers; Newton/Brent implied vol; a discretely monitored up-and-out call with a continuous-barrier closed form; Euler full-truncation and QE-M Heston schemes with a bias-versus-steps study; a Heston smile; Leland's transaction-cost vol; a Google Benchmark suite.

## Build and test

Requires CMake 3.25+, Ninja and a C++20 compiler. Catch2 and Google Benchmark are fetched by CMake (pinned by SHA256).

### Windows (MSVC x64)

`scripts/build.ps1` loads the x64 Visual Studio developer environment, then configures, builds and runs the tests:

```powershell
powershell -NoProfile -ExecutionPolicy Bypass -File scripts/build.ps1                       # msvc-release
powershell -NoProfile -ExecutionPolicy Bypass -File scripts/build.ps1 -Preset msvc-debug
powershell -NoProfile -ExecutionPolicy Bypass -File scripts/build.ps1 -Configure            # force reconfigure
```

From an x64 Developer PowerShell you can also use the presets directly: `cmake --preset msvc-release`, `cmake --build --preset msvc-release`, `ctest --preset msvc-release`.

### Linux (GCC or Clang)

```sh
cmake --preset gcc-release          # or clang-release
cmake --build --preset gcc-release
ctest --preset gcc-release
```

Sanitizer presets: `asan-ubsan` (GCC) and `tsan` (Clang). Benchmarks: add `-DMCP_BUILD_BENCH=ON` (or use `msvc-bench` on Windows) and run `mcp_bench`. Skip the slow tests with `ctest --preset gcc-release -LE slow`.

## CLI example

Arithmetic Asian call, 52 weekly fixings, geometric Asian as control variate (MSVC Release, 16 threads):

```
> mcp_cli --type asian --steps 52 --cv
asian  S=100 K=100 r=0.05 q=0 sigma=0.2 T=1
paths=1000000 steps=52 seed=42 block=1024 dispatch=static

control variate     beta 1.034476 (same sample)  corr 0.999619  VRF 1311.1
  without control   5.836306 +/- 0.008095 (same paths)
Monte Carlo price   5.853733
  standard error    0.000224
  95% CI            [5.853295, 5.854171]
wall time           0.155 s  (6.5 M paths/s, 16 threads)
geometric Asian     5.637432  (closed form; a lower bound, and the control)
```

Run `mcp_cli --help` for all options (`--type call|put|digital|asian|upout`, `--antithetic`, `--cv`, `--greeks`, `--implied-vol`, ...).

## Repository layout

```
include/mcp/
  rng/        Philox4x32-10, inverse normal CDF, normal sources
  models/     GBM, Heston (Euler full truncation, QE-M)
  payoffs/    European, path-dependent (Asian, barrier), virtual interface
  engine/     path generation, block scheduler, pairwise reduction, estimators
  greeks/     pathwise and likelihood-ratio Greeks under GBM
  analytic/   Black-Scholes, Asian/barrier closed forms, Heston, implied vol
  hedging/    delta-hedging simulator
  util/       aligned buffers, row views
apps/         mcp_cli and the study programs that generate docs/results/
tests/        Catch2 test suite
bench/        Google Benchmark suite
scripts/      build.ps1 (Windows build helper)
docs/         DESIGN.md, REVIEW.md, PLAN.md (roadmap), results/
```

## Documentation

- [docs/DESIGN.md](docs/DESIGN.md): every non-obvious design choice, the alternatives and the tradeoffs.
- [docs/results/](docs/results/): variance reduction and Greeks ([tier1.md](docs/results/tier1.md)), Heston ([heston.md](docs/results/heston.md)), delta hedging ([hedging.md](docs/results/hedging.md)).
- [docs/REVIEW.md](docs/REVIEW.md): an independent review of the code and results, and what was fixed.
- [docs/PLAN.md](docs/PLAN.md): roadmap.

## License

MIT. See [LICENSE](LICENSE).
