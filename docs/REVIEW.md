# Independent review (2026-11-16)

Reviewer did not write this code. Scope: everything under `include/`, `apps/`, `tests/`; `docs/DESIGN.md` and `docs/results/*` checked against the code. Nothing in the repo was changed except this file.

## Status after the fix pass (same day)

The text below is the review as written, before any fix. The top 5 were then fixed; details and rationale are in `docs/DESIGN.md` R1 to R5.

| Finding | Status |
|---|---|
| F1 Euler correlation untested | **Fixed.** OTM tests for both schemes, plus a `rho > 0` QE-M test. |
| F2 NaN with standard error 0 | **Fixed.** `finalize` throws on a NaN sum. No per-model parameter validation was added. |
| F3 "within 5% in every cell" | **Fixed** in `heston.md` and DESIGN H5. |
| F4 Euler "order 1.7" | **Fixed.** `heston_study` prints a two-term fit; the write-up reports first order with a small constant. The 2^30-path rerun that would settle it was not done. |
| F5 3 SE against 5 SE | **Fixed.** One constant (`kResolved = 5`) in `heston_study`; study rerun; text aligned. |
| F6 set B "4.4 times" | **Fixed** in the write-up. |
| F7 benchmarks from memory | **Mostly resolved.** Lewis verified against his post; Broadie-Kaya confirmed second-hand; the two "Andersen" prices are **not in his paper** and are now labelled as recalled (DESIGN R4). |
| F8 VRF identity | **Fixed.** Test and wording. |
| Test table: pins, barrier | **Fixed.** Antithetic, pilot-CV and Heston pins; Brownian-bridge barrier test. |
| F9, F10, F11 | **Open.** Not in the top 5. |

## Verdict

**The maths and the engine are correct. I found no pricing bug.** Every formula in scope was re-derived by hand and, where possible, checked numerically against something independent. The real problems are of three kinds:

1. **Tests that cannot fail for the bug they appear to guard against.** The worst: deleting the spot-variance correlation from the Euler scheme passes the whole suite.
2. **Statements in the results and design notes that the data do not support**, mostly in the Heston study (one false "within 5% in every cell", an order fit that is an artifact, a headline ratio that rests on a cancellation the same document disowns).
3. **Silent failure on invalid inputs**: `HestonQE` with `sigma_v = 0` returns `NaN` with a standard error of exactly 0.

## What I ran

| Check | Result |
|---|---|
| `scripts/build.ps1` (MSVC 19.52 x64, `msvc-release`) | 64/64 pass |
| GCC 13.3 and Clang 18.1 (WSL Ubuntu 24.04), presets `gcc-release` / `clang-release` with `-DMCP_WARNINGS_AS_ERRORS=ON`, built in `/tmp` | **0 warnings, 64/64 pass on both.** The variance-reduction and Heston code is `-Werror` clean. |
| `asan-ubsan` (GCC) and `tsan` (Clang) presets, same way | TSan: 64/64 pass, no races. ASan+UBSan: the test binary run directly passes all 64 cases (13,171 assertions) with no report. `ctest --preset asan-ubsan` against my `/tmp` build dir reported "No tests were found" (discovery problem in my setup, cause not chased; it worked when the presets were set up). Watch that job on the first CI run. |
| Two scratch programs against the repo headers (not committed; sources quoted in the findings) | numbers below |
| The GitHub Actions workflow itself | **not run** (nothing pushed) |

## Findings, by severity

### High

**F1. The Euler scheme's correlation is untested. A scheme with `rho` dropped passes every test.**
- Where: `tests/test_heston.cpp:129-138` (the only Euler pricing test), `tests/test_heston.cpp:103-115` (martingale test).
- What: the Euler test prices one at-the-money call on set B with tolerance 4 SE + 0.01 (about 0.067). The ATM price barely depends on `rho`: semi-analytic 9.2425 at `rho = -0.7`, 9.2236 at `rho = 0`. The martingale test is blind to `rho` by construction (the forward is a martingale for any correlation). The QE-M check on set B has the same hole; only QE-M's set A check (13.08 vs 17.39 at `rho = 0`) sees correlation.
- Reproduce: price with `HestonEuler{kMild with rho = 0}` and compare with the reference at `rho = -0.7`, same config as the test (10^6 paths, seed 20261116, 2 threads). Measured: coarse error +0.1707 (needs > 0.0586: passes), fine error -0.0244 (limit 0.0672: passes), fine < coarse: passes. QE-M with `rho = 0`, set B, 16 steps: error -0.0391 against a limit of 0.0772: passes. A sign flip (`rho = +0.7`) is caught (-0.126).
- Why it is not a live bug: the study shows the code is right (Euler on set A converges to the `rho = -0.9` price; the QE-M smile matches at 65 strikes). But that evidence lives in a 20-minute program, not in the suite.
- Fix: add out-of-the-money strikes, which carry the skew. Under set B the K = 80 put is 1.3254 at `rho = -0.7` and 0.3683 at `rho = +0.7`. One K = 80 put and one K = 120 call per scheme at 4 SE closes it.

**F2. `HestonQE` returns `NaN` with standard error 0 for `sigma_v = 0`; no model validates its parameters.**
- Where: `include/mcp/models/heston.hpp:79-84` (divides by `sigma` and `kappa`), `include/mcp/engine/mc_engine.hpp:51` (`std::max(0.0, NaN)` returns 0, so the NaN is hidden in the error bar).
- What: `heston_price` accepts `sigma = 0` and the tests use it as the Black-Scholes limit, so a user will try the same parameters in the simulator. The header comment (`heston.hpp:72`, "use Gbm") and DESIGN H4 ("use the Euler scheme") disagree about what to do instead, and nothing enforces either. Same family: `|rho| > 1` gives NaN in Euler, `Gbm` with `vol <= 0` or `spot0 <= 0` is unchecked. Only `mcp_cli` validates.
- Reproduce: `price(HestonQE{{100, 0.03, 0, 0.04, 2.0, 0.04, 0.0, -0.7}}, EuropeanCall{100}, 1.0, cfg)` with 10,000 paths, 4 steps prints price `-nan(ind)`, standard error `0.000000`. `heston_price` gives 9.413403.
- Fix: validate once per `price()` call (a `validate()` on the model, or a check in `finalize` that throws on a non-finite sum). At minimum make `finalize` propagate NaN instead of clamping it away.

### Medium: statistical honesty in `docs/results` and `DESIGN.md`

**F3. "Model RMSE and observed RMSE agree within 5% in every cell" is false.**
- Where: `docs/results/heston.md:39`, `docs/DESIGN.md:823`, the original Heston summary.
- What: 5% is the one-sigma sampling error of an RMS over 200 runs. Several cells are 2 to 3 sigma out: Euler B 2^19/64 steps 0.1283 vs 0.1103 (-14%); QE-M B 2^22/16 steps 0.0227 vs 0.0262 (+15%); QE-M A 2^16/80 steps 0.4657 vs 0.4178 (-10%); Euler B 2^19/16 and 2^22/16 (+9%, +10%). Across about 95 cells a few 2.5 to 3 sigma deviations are expected, so the decomposition is fine; the sentence is not.
- Also: the 200 runs use seeds 1000..1199 for every scheme and budget (`apps/heston_study.cpp:202`), so Euler and QE-M cells are correlated (0.1103 and 0.1107 at 2^19/64 are the same normals). Good for comparing schemes, but the cells are not independent confirmations.
- Fix: say "within 2 to 3 sampling errors (5% each); largest deviation 15%", and note the shared seeds.

**F4. Euler's "order 1.7" on set B is a fitting artifact, not a finding** (a known open issue of the Heston study).
- Where: `apps/heston_study.cpp:148-163` (one power law through the rows above 3 SE), `docs/results/heston.md:23,33,38`, `docs/DESIGN.md:800,817,822`.
- Explanation: the fit forces `c * steps^-p` through a crossover. A two-term weak expansion `bias = c1 dt + c2 dt^2` fits the published rows from 4 to 128 steps with chi-square 4.6 on 4 degrees of freedom: `c1 = 0.038 +/- 0.009`, `c2 = 1.10 +/- 0.04` (from 8 steps: `c1 = 0.065 +/- 0.017`, chi-square 1.3 on 3). The repo's power law scores 19.5 on the same six rows. So the data are consistent with **first order with a small leading constant**, the `dt^2` term dominating for `dt` above roughly 0.03 to 0.08, which is exactly the range that was fitted. The power law predicts 0.00020 at 128 steps; the table shows 0.00110 +/- 0.00070.
- Likely mechanism (hypothesis, not measured): (a) `v0 = theta`, so the mean variance path is constant and Euler reproduces it exactly, removing one first-order term; (b) the truncation term dies faster than any power in this range: at `v = theta` the chance of a negative Euler step is Phi(-0.94) = 17% at `dt = 0.5`, 3% at `dt = 1/8`, 8e-5 at `dt = 1/32`. A term that vanishes super-polynomially on top of a small `O(dt)` term looks like order 1.7 between 2 and 32 steps.
- Consequences: "steps ~ budget^0.227" is pre-asymptotic and will drift to `budget^(1/3)`. The claim that the observed exponent 0.22 "matches the fitted 0.227" confirms the fit against the same four coarse grid points it came from.
- Reproduce: weighted least squares on the seven rows of `heston.md` section 2, Euler B (weights 1/SE^2).
- Fix: report it as "first order not yet reached; two-term fit gives c1 about 0.04 to 0.07". To settle it, rerun 64, 128, 256 steps at 2^30 paths (SE 0.00017, about 30 minutes at the measured 246M path-steps/s) or use `v0 != theta`.

**F5. Biases below 5 standard errors are used as measurements, against the document's own rule.**
- The rule is stated at `heston.md:25` and `DESIGN.md:802`. Violations:
  - `apps/heston_study.cpp:129-130,156`: the ratio column and the order fits use a **3 SE** threshold. Euler B's fit includes the 32-step row (3.3 SE). QE-M A's fit includes 80 and 160 steps (-4.1, -3.9 SE) and runs `log|bias|` across a sign change; the printed "ratios" there are -1.31 and 1.07.
  - `DESIGN.md:797`: "QE-M resolved down to 80 to 160 steps (0.008)". Those are the 4 SE rows.
  - `DESIGN.md:865` and `tests/test_heston.cpp:119`: "measured: 0.0005 and 0.009". The first is -0.8 SE (a bound of about 0.002), the second -4.1 SE.
  - `heston.md:17`, `DESIGN.md:795`, the original summary: "+0.0023 at 32 steps". Labelled 3.3 SE in one place, bare in the others.
- "Theory optimum" is then printed to three figures from those fits (QE-M: 14.0, 24.6, 43.4). The prose does say "rough".
- Fix: one threshold (5 SE) in the code and the text; print "< 2 SE bound" instead of a signed number below it; drop the QE-M order fits.

**F6. The "4.4 times lower RMSE on set B" rests on the one-step cancellation the same file calls "not accuracy".**
- Where: `heston.md:41` against `heston.md:24,42`; the original summary "3.5 to 4.9 times lower ... at equal path-step budget".
- What: 0.0261 / 0.0059 uses QE-M at one step, where the bias is -0.0018 by cancellation (two steps give -0.022). Without that row QE-M's best at 2^22 is 0.0166 (8 steps): **1.6 times**, not 4.4. The 3.5 to 4.9 range is set A and is sound, but it is per path-step; a QE-M step costs 1.5 Euler steps (single-run timing, control variate included), so at equal time it is smaller.
- Fix: quote set B as 1.6x (or "no clear winner at these budgets") and state the set A numbers at equal time.

**F7. Published Heston benchmarks were typed from memory** (a known open issue of the Heston study).
- Where: `apps/heston_study.cpp:70-81`, `tests/test_heston.cpp:50-74`, `DESIGN.md:657-667,676`, `heston.md:3,9`.
- What is and is not at risk:
  - The **digits** are almost certainly right. A semi-analytic price cannot match a misremembered 15-digit number to 3e-14, nor four separate 4 to 5 digit values, by accident.
  - The **attribution** is unverified: paper, table, "true option price", "exact". `test_heston.cpp:50` states "Table 1 and Table 2" as fact. DESIGN H1 says "three independent checks: published values from three sources" in an interview answer.
  - `heston.md:3` says "Nothing is typed in by hand". The reference column is.
  - I tried the third Andersen case from my own memory (sigma_v = 1, kappa = 1, rho = -0.3, T = 5, v0 = theta = 0.09, r = 0): the code gives 21.7953, which does not match the value I remember for that case either. My memory is no more independent than the original author's. Treat that case as unknown.
- Fix: open the three sources, record page and table next to each constant, then delete the "from memory" note. Until then say "values as I recall them, reproduced by the code" in any interview.

**F8. The control-variate "VRF = 1/(1 - rho^2)" test and claim are an algebraic identity.**
- Where: `tests/test_variance_reduction.cpp:100-113`; `docs/results/tier1.md` note 1 ("as theory says"); `DESIGN.md:372` ("Measured VRF matched ... to four digits").
- What: with same-sample beta, `rss = syy (1 - corr^2)` exactly (`estimate.hpp:100-106`), so `VRF (1 - corr^2) = (n-2)/(n-1)` for any data, including a useless control. The pilot case of the same test does carry information (it checks the pilot beta is near-optimal).
- Fix: keep the test for the pilot case; reword the claim as "by construction".

### Medium: tests with little or no power

For each important test, the bug it would **not** catch:

| Test | Would not catch |
|---|---|
| Heston martingale (`test_heston.cpp:103-115`) | QE **without** the martingale correction passes both set B checks (forward z = -0.92 at 1 step, -0.26 at 4 steps); only the set A check sees it (z = +9.6). And any consistent error in K1..K4 passes everywhere, because the correction is derived from whatever K's the code uses. |
| QE-M convergence (`:117-127`) | Correlation dropped on set B (F1); anything away from the money; `rho > 0`. |
| Euler convergence (`:129-138`) | Correlation (F1); the order. The 4 SE + 0.01 limit at 128 steps is 0.067, and the real bias is already 0.021 at 8 steps, so a scheme that stopped converging there passes. |
| Up-and-out limits + BGK (`test_path_dependent.cpp:71-105`) | An error under about 2% in the continuous formula. (The formula is right: see "Verified".) |
| Geometric Asian MC (`:34-42`) | A closed-form error below about 1.3% (4 SE at 200k paths). The m = 1 identity and the derivation cover it. |
| CV / antithetic price checks | Pilot paths overlapping the pricing paths (`estimate.hpp:231` with offset 0): the bias would be O(1/n) and invisible. Only the 200,000-run table in `tier1.md` section 2 shows the pilot is independent. |
| Regression pins (`test_regression.cpp`) | Any change to `estimate()` (record/replay, leg order) or to the Heston factor order. Only `price()` with GBM is pinned. |
| Greeks at 4 SE (`test_greeks.cpp`) | Errors under about 1 to 1.5% in the likelihood-ratio vega and gamma. Every estimator in a section shares seed 99, so a pass is one draw, not eight. |
| BS grid (`test_engine.cpp:42-93`) | Fine as is. |

Fixes: OTM strikes for both Heston schemes; one `rho > 0` QE-M case; a bitwise pin for one antithetic, one CV-with-pilot and one Heston QE-M configuration; the barrier integral below as a test.

### Low

**F9. QE-M fallback for an infinite moment (a known open issue of the Heston study): unreachable in practice, and not a repair when reached.**
- Where: `include/mcp/models/heston.hpp:100-102,109-115`; `DESIGN.md:759`.
- Reachability, from replicating the step's constants: with kappa = 1, theta = 0.04 the fallback first fires at `dt = 2` years per step with `rho = 0.9, sigma_v = 2` and a variance above 4.8 (220% vol); at `dt = 5` it needs a variance above 11.6 to 60.9. It never fires for `dt <= 1`. In seven simulated configurations with `rho` up to 0.9 and `sigma_v = 1` (4.2M paths, 1 to 8 steps) it fired on 0 of up to 33.5M path-steps.
- When it does fire, `E[exp(A v')]` is infinite, so the conditional mean of the next spot is infinite whatever drift constant is used. The fallback avoids a NaN; it does not keep the martingale property, and `S(T)` stops being a valid control.
- The sentence "Tested: the forward is repriced within 4 standard errors on both parameter sets" directly after the fallback paragraph (`DESIGN.md:759`) reads as if the fallback were tested. Both sets have `rho < 0`. No test anywhere uses `rho > 0`.
- Fix: a unit test that calls `step` once on a crafted state (v = 20, dt = 5, rho = 0.9, sigma_v = 1) and checks the output is finite; count fallbacks and surface the count; move the "Tested" sentence.

**F10. Claims in DESIGN.md or the results that the code does not support.**

| Claim | Where | Reality |
|---|---|---|
| Bumps "work for any Model and any Payoff" | `gbm_greeks.hpp:12`, `DESIGN.md:437`, V0 "Heston bumps later" | `bump_vega` writes `model.vol` (`gbm_greeks.hpp:82-90`), so it compiles only for `Gbm`. Delta and gamma bumps do work for Heston. |
| "Every number below was printed by `tier1_study` in one run" | `tier1.md:3` | Note 6's 30-seed check and 2^24 check, and DESIGN V7's "beta ~ 1.03", are not printed by the program. (Both hold: I got beta 1.0315 and, over seeds 1..12 with the CLI, plain-minus-CV z-scores between -1.5 and +1.4 except seed 11 at -3.4.) |
| "Nothing is typed in by hand" | `heston.md:3` | See F7. |
| "matches ... within 5% ... in every cell" | `DESIGN.md:823` | See F3. |
| "S(T) control: its mean is exact under both schemes" | `heston.md:84`, `DESIGN.md:787` | True for `rho <= 0`; not on a fallback path (F9). |
| Record cache is "`n_steps x block_size` doubles" | `DESIGN.md:340` | `n_steps x n_factors x block_size` (`estimate.hpp:181`). |
| Digital pathwise delta "z = +0.00" | `tier1.md:86,89` | `z_score` returns 0 when SE = 0 (`apps/tier1_study.cpp:42`), so a 100% wrong estimate is printed as a perfect one. The notes explain it; the cell should say "n/a". |
| Efficiency gains to 3 or 4 figures | `tier1.md` section 1 | Timings are 0.06 s wall-clock including the start of 16 threads. One or two figures. |

**F11. C++ notes.** No undefined behaviour, data race or `-Werror` failure found.
- `tests/test_heston.cpp:26,38` uses `std::uint64_t`, `std::size_t` and `std::numeric_limits` without `<cstdint>`, `<cstddef>`, `<limits>`. It compiles on all three compilers today through transitive includes.
- `run_blocks.hpp:59-61` starts `n_threads` workers even when there are fewer blocks, and each allocates a full `PathBlock`. The studies work around it by setting `n_threads = 1` for tiny runs. Cap at `min(n_threads, n_blocks)`.
- `gbm_greeks.hpp:41-63`: the method/greek branches sit inside the per-path loop, and the "no pathwise gamma" check throws from a worker on every block. Check once at construction and hoist the branch.
- `analytic/heston.hpp:56,74`: when the recursion depth or the 64-panel limit is hit the integral is returned without any signal. In my stress cases (T from 1e-4 to 30, K from 20 to 500) it used 270 to 585 evaluations and matched Black-Scholes to 3e-14, so this is theoretical.
- `apps/heston_study.cpp:283` divides by `mc.std_error` unguarded.
- `McResult::n_paths` counts pairs for antithetic runs, so `mcp_cli` prints pairs per second as "paths/s".
- Hot path: no accidental copies. `Leg<M>` copies the model once per call; the replay cache copy is the point of the design.

## Verified correct

Derived by hand; "numeric" means also checked against an independent computation.

| Item | Result |
|---|---|
| Discounting and control-mean conventions | `finalize` discounts once; `Control::mean` is undiscounted and every caller passes `geo / df` or `S0 e^{(r-q)T}`. Correct. |
| Time-step indexing | Monitoring dates are `t_1..t_m`, `S(0)` excluded, in the payoffs, the geometric closed form and the BGK `dt = T/m`. Consistent. Dimension = `step * n_factors + factor`; the carried half-pair logic is right for 1, 2 and (traced by hand) 3 factors. |
| Pathwise and LR Greeks | All five formulas match the lognormal score and `dS_T/d(theta)`. |
| Digital Greeks, Black-Scholes Greeks | Correct, including `d(d2)/d(sigma) = -d1/sigma`. |
| Geometric Asian | Mean and variance re-derived: `(m+1)/(2m)` and `(m+1)(2m+1)/(6m^2)`. Correct. |
| Continuous up-and-out call | **Numeric: matches a Brownian-bridge survival integral to 7e-15** on three parameter sets including `q > r` (1.1324921410, 0.9406758540, 0.1892872148). Closes an open issue from the path-dependent work. Integral: `e^{-rT} Int phi(z) (S_T - K) [1 - exp(-2 ln(B/S0) ln(B/S_T) / (sigma^2 T))] dz` over `K < S_T < B`. |
| BGK direction | Up barrier moved up, `+0.5826 sigma sqrt(T/m)`. Correct, and the residuals fall like 1/m. |
| Heston characteristic function | The `h = -(iz + z^2)/(beta + d)` rewrite, `g`, the log argument `1 + sigma^2 y` and its series are algebraically right. Lewis integrand right. Numeric: Black-Scholes at `sigma_v = 0` to 3e-14 over short expiries and far strikes. |
| QE-M | Moments, both sampling branches, K0..K4 and the corrected drift `-log M - K3 v / 2` are right. `A = (rho/sigma_v)(1 + kappa dt/2) - rho^2 dt/4`, so `A <= 0` for `rho <= 0` as claimed. Numeric: `rho = +0.7` smile set reprices forward and OTM options at 32 steps. |
| AS 241 and Philox constants | All 48 coefficients and the four Philox constants match the references. |
| Implied vol | Corrado-Miller, the Manaster-Koehler start and the Brent loop match the standard forms. |

**RNG addressing.** Streams cannot overlap inside a run: for one key Philox is a bijection on the counter `(path lo, path hi, dim/2, stream)`, so distinct (path, dimension pair) give distinct blocks while `dim/2 < 2^32`. Antithetic legs replay leg 0's recorded normals times -1 (exact; the exact-cancellation test proves pairs are never split). Bump legs replay the same cache, so CRN is by construction. Pilot paths are indices `[n, n + pilot)`: disjoint, correct, untested. Caveats: independence across seeds is assumed from the Philox literature and spot-checked on four pairs at 4 sigma; one seed reused across experiments makes them fully correlated (all strikes of a smile, all rows of a Greeks table, Euler against QE-M in the budget tables); the pilot of a run of N paths overlaps the pricing paths of a longer run with the same seed. The `stream` tag exists and nothing uses it; the pilot is the obvious customer.

**VRF and efficiency comparisons are fair.** Same N, same seed (so the same paths), same timing method within `tier1.md`, control cost charged to the method, antithetic counted as N pairs and stated. Two cautions: the Heston cost ratio (1.5x) comes from single runs, not fastest-of-3; and see F10 on significant figures.

## Top 5 fixes, in priority order

1. **Add OTM-strike tests for both Heston schemes and one `rho > 0` QE-M case** (F1, test table). Without them correlation in Euler is unguarded.
2. **Reject invalid model parameters and stop `finalize` hiding NaN** (F2).
3. **Correct the Heston write-up**: the 5% claim (F3), the order 1.7 story (F4), one 5 SE rule in code and text (F5), the set B ratio (F6). These are the numbers an interviewer will probe.
4. **Verify the published benchmark citations against the papers**, or label them as recalled (F7).
5. **Pin `estimate()` and Heston bitwise, add the barrier integral test, and reword the VRF identity** (F8, test table).

## The 10 questions an interviewer is most likely to ask

1. How do you get bitwise-identical prices at 1 and 64 threads, and why is `mt19937(seed + thread_id)` wrong?
2. Your standard error is 0.002. Is the price good to 0.002? (Bias against variance; the barrier at 252 dates; Euler at one step per year.)
3. Why does Euler break for the Heston variance, what does the Feller condition mean, and what does QE do differently?
4. You fitted order 1.7 for a first-order scheme. Explain. (F4: have the two-term answer ready.)
5. Why is the pathwise delta of a digital zero with zero standard error, and what are the fixes?
6. How do you pick a control variate, and is the estimate still unbiased when beta comes from the same sample?
7. How do you split a budget between paths and time steps? Derive `M* ~ B^(1/(2p+1))`.
8. What is the Heston trap, and how do you know your reference price is right? (F7: do not say "three published sources" until they are checked.)
9. Why does the implied-vol solver fail deep in the money, and why is that not a solver bug?
10. What does the virtual call cost, and where are your measurements? (At review time there were none: the benchmark suite had not been written. Say so.)

Follow-ups to expect: where 0.5826 comes from; why antithetic can hurt; why CRN matters for bumps; what your tests would miss (the table above is the answer).
