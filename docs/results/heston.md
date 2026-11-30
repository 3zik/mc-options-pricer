# Heston results

Everything below "Raw output" is printed by `build/msvc-release/heston_study.exe` (run from the repo root; it also writes `heston_smile.csv`). The only numbers typed by hand are the reference values in section 1, which are constants in the source; where each one comes from, and which are verified, is in `docs/DESIGN.md` R4.

**Machine and build.** AMD Ryzen 7 3700X (8 cores, 16 threads), Windows 11, MSVC 19.52 x64, `/O2 /fp:precise`, preset `msvc-release`. One run, 2026-11-16, 1282 s in total. All results are deterministic for this binary (fixed seeds). This is the second run of the day: after the review (`docs/REVIEW.md`) the "resolved" threshold went from 3 to 5 standard errors and a two-term fit was added. Prices, biases and RMSE cells are identical to the first run; the fits and timings changed.

**Rule used throughout.** A bias counts as measured only above 5 standard errors. Below that the row gives a bound (roughly |bias| + 2 SE), not a value. The program applies the same rule to the ratio column and to the order fits.

## What the tables show

**1. Reference price.** The characteristic-function price agrees with Lewis's reference set to 13 decimals (largest difference 2.5e-14) and with Broadie-Kaya's two values to 4 decimals. On Andersen's parameter sets I and II it gives 13.085 and 16.649; those two reference values are recalled, not taken from his paper. The gap to Black-Scholes is linear in sigma_v and 1e-14 at sigma_v = 0.

**2. Bias against time steps.**

| | Set A (Feller violated, price 13.08) | Set B (Feller satisfied, price 9.24) |
|---|---|---|
| Euler, coarsest grid | +6.38 at dt = 1 (49% of the price) | +0.17 at 1 step, +0.26 at 2 steps |
| Euler, convergence | ratio 1.7 rising to 2.0: first order, with a huge constant | ratio 3.4, 3.7, 2.8 over 2 to 16 steps: a second-order term dominates there (see below) |
| Euler, finest resolved grid | +0.064 at 1280 steps, still 30 standard errors | +0.0075 at 16 steps (10.7 SE); from 32 steps only a bound, under about 0.004 |
| QE-M, coarsest grid | +0.22 at dt = 1 (1.7%) | at most 0.022 in absolute value at any step count |
| QE-M, fine grids | +0.011 at 40 steps (5.4 SE); from 80 steps only a bound, under about 0.013 | -0.0044 at 8 steps (6.3 SE); from 16 steps only a bound, under about 0.002 |

- On set A, QE-M with 10 steps (bias 0.22) beats Euler with 320 steps (bias 0.26): about 30 times fewer steps for the same bias.
- Euler's bias is positive on both sets, as predicted in DESIGN.md H3 (the spot accumulates `v+ >= v`).
- **Euler on set B is first order with a small constant, not "order 1.7".** A single power law through the resolved rows gives p = 1.73, but that is a fit through a crossover. The two-term fit `bias = c1 dt + c2 dt^2` over the six rows from 4 to 128 steps gives c1 = 0.038 +/- 0.009, c2 = 1.10 +/- 0.04, chi-square 4.6 on 4 degrees of freedom: a first-order term that is real (4 standard errors) but small, under a second-order term that is larger for every dt above 0.034, i.e. for fewer than 30 steps. The power law predicts 0.0002 at 128 steps; the table shows 0.0011 +/- 0.0007. Likely reasons the first-order constant is small here (not tested): v0 = theta, so the mean variance path is constant and Euler reproduces it exactly; and the truncation is active on 17% of steps at dt = 0.5 but 0.008% at dt = 1/32, so its contribution dies faster than any power in this range. The fitted order would drift to 1 with more steps; resolving that needs about 16 times more paths at 64 to 256 steps.
- The same two-term fit does **not** describe set A (chi-square 76 on 5 degrees of freedom, negative c2): where Feller fails the bias is not a smooth expansion in dt. The ratio column is the better summary there.
- Euler on set B is not monotone at the start: 1 step (+0.17, which is just Black-Scholes minus Heston) is better than 2.
- QE-M's bias changes sign on both sets, so it has no well-defined order on these grids. The -0.0018 at one step on set B is a cancellation, not accuracy: 2 steps give -0.022.
- Cost, from the same tables: Euler 186 s and QE-M 295 s for set A (230 and 145 million path-steps per second, control variate included), 78 s and 115 s for set B. QE-M costs 1.5 to 1.6 times Euler per step. These are single runs, not best-of-3, so read them to one figure.

**3. Budget split.** MSE = bias^2 + variance. With bias = c x steps^-p and variance = sd^2 x steps / budget, the minimum is at steps* = (2 p c^2 budget / sd^2)^(1/(2p+1)).

| Scheme, set | Fitted p (rows above 5 SE) | Exponent 1/(2p+1) | Best steps as the budget grows 8x each time (observed) | Optimum from the fit |
|---|---|---|---|---|
| Euler, A | 0.96 (8 rows) | 0.342 | 160, 320, 640 | 160, 333, 684 |
| Euler, B | 1.73 (4 rows; a local slope, not an order) | 0.224 | 4, 8, 8, 16 | 4.9, 7.8, 12.5, 19.9 |
| QE-M, A | 2.14 (3 rows; not meaningful) | 0.189 | 20, 40, 40 | 16.5, 24.4, 36.1 |
| QE-M, B | 1.18 (3 rows; not meaningful) | 0.298 | 1, 1, 1 | 1.4, 2.7, 5.0 |

- Euler on set A is the textbook case: first-order bias, so the best step count doubles when the budget grows 8-fold (budget^(1/3)), and the best RMSE only halves (0.90, 0.45, 0.22): RMSE ~ budget^(-1/3), not the Monte Carlo budget^(-1/2).
- Euler on set B: the optimum moved from 4 to 16 steps over 512 times the budget. That agrees with the local power law because both come from the same coarse rows; it is not an independent confirmation, and by the two-term fit the exponent will rise toward 1/3 at larger budgets.
- **Model against observed RMSE.** The model RMSE (bias from section 2, variance sd^2/N) and the RMSE observed over 200 runs agree to within 2 to 3 sampling errors everywhere. One sampling error of an RMS over 200 runs is about 5%, and across the 102 cells the largest deviations are -14% (Euler B, 2^19, 64 steps: 0.1283 against 0.1103), +15% (QE-M B, 2^22, 16 steps: 0.0227 against 0.0262) and -10% (QE-M A, 2^16, 80 steps). That is what 102 draws look like, so the decomposition MSE = bias^2 + variance holds; it does not hold "within 5% in every cell". The 200 runs use the same seeds for both schemes and every budget, so Euler and QE-M cells with the same paths and steps share their noise (0.1103 and 0.1107 above): good for comparing schemes, not 102 independent checks.
- With too few steps the "observed mean error" column equals the section 2 bias and does not shrink as the budget grows: more paths cannot remove it.
- **QE-M against Euler at equal path-step budget.** Set A: RMSE 3.5, 4.0 and 4.9 times lower at 2^16, 2^19, 2^22. Set B: QE-M's best cell is always the one-step grid, which is the cancellation noted above; leaving that grid out, QE-M is 1.9, 1.5 and 1.6 times lower (0.0166 against 0.0261 at 2^22). With it, the ratio would read 4.4, which is not a property of the scheme. A QE-M step costs 1.5 to 1.6 Euler steps, so at equal time the set A advantage is somewhat smaller and the set B advantage is marginal.
- The QE-M fits are over 3 points; for set A they span the fall from 57 to 5 standard errors just before the sign change. Ignore p and the "optimum from the fit" for QE-M.

**4. Smile.**
- **rho controls the skew.** At sigma_v = 0.4: IV(90) - IV(110) = +5.09 vol points for rho = -0.7, +0.26 for rho = 0, -5.03 for rho = +0.7.
- **sigma_v controls the curvature.** At rho = 0: IV(80) + IV(120) - 2 IV(100) = 0.89, 3.05, 8.31 vol points for sigma_v = 0.2, 0.4, 0.8.
- The at-the-money vol falls as sigma_v rises (19.78, 19.20, 17.54 against sqrt(v0) = 20): an at-the-money option is roughly linear in vol, vol is the square root of variance, and the mean of a square root is below the square root of the mean.
- Monte Carlo implied vols are within 0.05 vol points of the semi-analytic ones at all 65 points, at most 1.8 standard errors. Each parameter set uses one seed for its 13 strikes, so this is 5 independent comparisons, not 65.

`heston_smile.csv` columns: `rho, sigma_v, strike, type` (the out-of-the-money option), `mc_price, mc_se, cf_price` (semi-analytic), `iv_mc, iv_mc_lo, iv_mc_hi` (the 95% price bounds inverted), `iv_cf`. Implied vols are in vol points. 5 parameter sets x 13 strikes.

## Raw output

Printed by `heston_study`. 16 hardware threads.

## 1. Semi-analytic price against reference values

Call prices, S0 = 100. Reference values are printed to the digits quoted; where each comes from is in docs/DESIGN.md R4.

| Source | K | T | Reference | This code | Difference |
|---|---|---|---|---|---|
| Broadie-Kaya (2006) | 100 | 1 | 6.8061 | 6.8061 | 1.3e-05 |
| Broadie-Kaya (2006) | 100 | 5 | 34.9998 | 34.9998 | -4.2e-05 |
| Andersen case I parameters (value recalled) | 100 | 10 | 13.085 | 13.085 | -3.3e-04 |
| Andersen case II parameters (value recalled) | 100 | 15 | 16.649 | 16.649 | 2.2e-04 |
| Lewis reference set | 80 | 1 | 26.7747587439989 | 26.7747587439988 | -2.5e-14 |
| Lewis reference set | 90 | 1 | 20.9333490005967 | 20.9333490005967 | -3.6e-15 |
| Lewis reference set | 100 | 1 | 16.0701549170288 | 16.0701549170289 | 2.5e-14 |
| Lewis reference set | 110 | 1 | 12.1322115167098 | 12.1322115167098 | 0.0e+00 |
| Lewis reference set | 120 | 1 | 9.0249134834578 | 9.0249134834579 | 1.6e-14 |

Black-Scholes limit (S0=100, K=100, T=2, r=3%, q=1%, v0=theta=0.04, kappa=1.5, rho=-0.7): Heston minus Black-Scholes(20%).

| sigma_v | Difference |
|---|---|
| 0.1 | -4.81e-02 |
| 0.01 | -4.88e-04 |
| 0.001 | -4.89e-06 |
| 0.0001 | -4.89e-08 |
| 0 | +1.42e-14 |

## 2. Discretisation bias against the number of time steps

At-the-money call. Bias = Monte Carlo price minus the semi-analytic price. The estimator uses S(T) as a control variate (its mean is exact under both schemes), which lowers the standard error without touching the bias. "Bias ratio" is bias(steps) / bias(2 x steps): 2 means first order, 4 second order; it is shown only where both biases exceed 5 standard errors.

**Set A (Feller violated).** S0=100, K=100, T=10, r=0, q=0, v0=0.04, kappa=0.5, theta=0.04, sigma_v=1, rho=-0.9. 2 kappa theta / sigma_v^2 = 0.04. Semi-analytic call price 13.084670.

**Euler, full truncation, set A (Feller violated)** (N = 16777216 paths per row, 186 s total)

| Steps | dt | Price | Bias | Std error | Bias / SE | Bias ratio to next row |
|---|---|---|---|---|---|---|
| 10 | 1 | 19.46111 | +6.37644 | 0.00404 | +1577.9 | 1.72 |
| 20 | 0.5 | 16.80001 | +3.71534 | 0.00308 | +1204.4 | 1.82 |
| 40 | 0.25 | 15.12570 | +2.04103 | 0.00257 | +794.7 | 1.93 |
| 80 | 0.125 | 14.14128 | +1.05661 | 0.00231 | +456.5 | 1.99 |
| 160 | 0.0625 | 13.61683 | +0.53216 | 0.00220 | +241.7 | 2.02 |
| 320 | 0.03125 | 13.34800 | +0.26333 | 0.00215 | +122.5 | 2.08 |
| 640 | 0.015625 | 13.21155 | +0.12688 | 0.00213 | +59.6 | 1.99 |
| 1280 | 0.0078125 | 13.14836 | +0.06369 | 0.00212 | +30.1 | n/a |

Two-term fit over the 7 rows after the largest bias: bias = c1 dt + c2 dt^2 with c1 = 8.804 +/- 0.015, c2 = -2.733 +/- 0.035, chi-square 76.2 on 5 degrees of freedom. The dt^2 term is the larger one for dt > 3.22.

**QE-M, set A (Feller violated)** (N = 16777216 paths per row, 295 s total)

| Steps | dt | Price | Bias | Std error | Bias / SE | Bias ratio to next row |
|---|---|---|---|---|---|---|
| 10 | 1 | 13.30710 | +0.22243 | 0.00192 | +115.8 | 1.90 |
| 20 | 0.5 | 13.20172 | +0.11705 | 0.00204 | +57.4 | 10.25 |
| 40 | 0.25 | 13.09609 | +0.01142 | 0.00209 | +5.4 | n/a |
| 80 | 0.125 | 13.07593 | -0.00874 | 0.00211 | -4.1 | n/a |
| 160 | 0.0625 | 13.07650 | -0.00817 | 0.00211 | -3.9 | n/a |
| 320 | 0.03125 | 13.08279 | -0.00188 | 0.00211 | -0.9 | n/a |
| 640 | 0.015625 | 13.07965 | -0.00502 | 0.00211 | -2.4 | n/a |
| 1280 | 0.0078125 | 13.08389 | -0.00078 | 0.00211 | -0.4 | n/a |

**Set B (Feller satisfied).** S0=100, K=100, T=1, r=0.03, q=0, v0=0.04, kappa=2, theta=0.04, sigma_v=0.3, rho=-0.7. 2 kappa theta / sigma_v^2 = 1.78. Semi-analytic call price 9.242521.

**Euler, full truncation, set B (Feller satisfied)** (N = 67108864 paths per row, 78 s total)

| Steps | dt | Price | Bias | Std error | Bias / SE | Bias ratio to next row |
|---|---|---|---|---|---|---|
| 1 | 1 | 9.41361 | +0.17109 | 0.00071 | +241.8 | 0.65 |
| 2 | 0.5 | 9.50503 | +0.26251 | 0.00072 | +362.4 | 3.35 |
| 4 | 0.25 | 9.32084 | +0.07832 | 0.00071 | +111.0 | 3.72 |
| 8 | 0.125 | 9.26356 | +0.02104 | 0.00070 | +30.1 | 2.81 |
| 16 | 0.0625 | 9.25000 | +0.00748 | 0.00070 | +10.7 | n/a |
| 32 | 0.03125 | 9.24482 | +0.00230 | 0.00070 | +3.3 | n/a |
| 64 | 0.015625 | 9.24389 | +0.00137 | 0.00070 | +2.0 | n/a |
| 128 | 0.0078125 | 9.24362 | +0.00110 | 0.00070 | +1.6 | n/a |

Two-term fit over the 6 rows after the largest bias: bias = c1 dt + c2 dt^2 with c1 = 0.03773 +/- 0.0085, c2 = 1.1 +/- 0.038, chi-square 4.6 on 4 degrees of freedom. The dt^2 term is the larger one for dt > 0.0343.

**QE-M, set B (Feller satisfied)** (N = 67108864 paths per row, 115 s total)

| Steps | dt | Price | Bias | Std error | Bias / SE | Bias ratio to next row |
|---|---|---|---|---|---|---|
| 1 | 1 | 9.24070 | -0.00182 | 0.00070 | -2.6 | n/a |
| 2 | 0.5 | 9.22004 | -0.02248 | 0.00069 | -32.4 | 1.72 |
| 4 | 0.25 | 9.22943 | -0.01309 | 0.00070 | -18.8 | 2.99 |
| 8 | 0.125 | 9.23814 | -0.00438 | 0.00070 | -6.3 | n/a |
| 16 | 0.0625 | 9.24199 | -0.00053 | 0.00070 | -0.8 | n/a |
| 32 | 0.03125 | 9.24168 | -0.00084 | 0.00070 | -1.2 | n/a |
| 64 | 0.015625 | 9.24243 | -0.00010 | 0.00070 | -0.1 | n/a |
| 128 | 0.0078125 | 9.24289 | +0.00037 | 0.00070 | +0.5 | n/a |

## 3. Fixed compute budget: paths against time steps

Budget = paths x steps. Plain estimator (no control variate). Model RMSE = sqrt(bias^2 + sd^2 / N) with the bias from section 2 and sd the per-path standard deviation. Observed RMSE = root mean square of (price - reference) over independent runs with different seeds; it has a relative sampling error of about 1/sqrt(2 x runs).

**Euler, full truncation, set B (Feller satisfied).** Fit over the 4 resolved rows of section 2: |bias| = 0.849 x steps^(-1.73), so theory puts the optimum at steps ~ budget^(1/4.46) = budget^0.224.

| Budget (path-steps) | Steps | Paths | Bias (sec. 2) | sd/sqrt(N) | Model RMSE | Observed RMSE (200 runs) | Observed mean error |
|---|---|---|---|---|---|---|---|
| 2^16 | 1 | 65536 | +0.1711 | 0.0551 | 0.1797 | 0.1747 | +0.1643 |
| 2^16 | 2 | 32768 | +0.2625 | 0.0695 | 0.2715 | 0.2735 | +0.2641 |
| 2^16 | 4 | 16384 | +0.0783 | 0.0928 | 0.1214 | 0.1243 | +0.0807 |
| 2^16 | 8 | 8192 | +0.0210 | 0.1292 | 0.1309 | 0.1348 | +0.0304 |
| 2^16 | 16 | 4096 | +0.0075 | 0.1818 | 0.1820 | 0.1797 | +0.0219 |
| 2^16 | 32 | 2048 | +0.0023 | 0.2568 | 0.2568 | 0.2550 | +0.0615 |
| 2^16 | 64 | 1024 | +0.0014 | 0.3629 | 0.3629 | 0.3558 | +0.0560 |
| 2^16 | 128 | 512 | +0.0011 | 0.5131 | 0.5131 | 0.5051 | +0.0965 |
| 2^19 | 1 | 524288 | +0.1711 | 0.0195 | 0.1722 | 0.1726 | +0.1714 |
| 2^19 | 2 | 262144 | +0.2625 | 0.0246 | 0.2637 | 0.2639 | +0.2626 |
| 2^19 | 4 | 131072 | +0.0783 | 0.0328 | 0.0849 | 0.0854 | +0.0778 |
| 2^19 | 8 | 65536 | +0.0210 | 0.0457 | 0.0503 | 0.0509 | +0.0215 |
| 2^19 | 16 | 32768 | +0.0075 | 0.0643 | 0.0647 | 0.0706 | +0.0134 |
| 2^19 | 32 | 16384 | +0.0023 | 0.0908 | 0.0908 | 0.0884 | +0.0050 |
| 2^19 | 64 | 8192 | +0.0014 | 0.1283 | 0.1283 | 0.1103 | +0.0064 |
| 2^19 | 128 | 4096 | +0.0011 | 0.1814 | 0.1814 | 0.1744 | +0.0096 |
| 2^22 | 1 | 4194304 | +0.1711 | 0.0069 | 0.1712 | 0.1721 | +0.1720 |
| 2^22 | 2 | 2097152 | +0.2625 | 0.0087 | 0.2627 | 0.2631 | +0.2630 |
| 2^22 | 4 | 1048576 | +0.0783 | 0.0116 | 0.0792 | 0.0783 | +0.0774 |
| 2^22 | 8 | 524288 | +0.0210 | 0.0161 | 0.0265 | 0.0261 | +0.0208 |
| 2^22 | 16 | 262144 | +0.0075 | 0.0227 | 0.0239 | 0.0262 | +0.0055 |
| 2^22 | 32 | 131072 | +0.0023 | 0.0321 | 0.0322 | 0.0303 | -0.0006 |
| 2^22 | 64 | 65536 | +0.0014 | 0.0454 | 0.0454 | 0.0460 | -0.0013 |
| 2^22 | 128 | 32768 | +0.0011 | 0.0641 | 0.0642 | 0.0624 | -0.0029 |
| 2^25 | 1 | 33554432 | +0.1711 | 0.0024 | 0.1711 | 0.1713 | +0.1712 |
| 2^25 | 2 | 16777216 | +0.2625 | 0.0031 | 0.2625 | 0.2627 | +0.2627 |
| 2^25 | 4 | 8388608 | +0.0783 | 0.0041 | 0.0784 | 0.0790 | +0.0789 |
| 2^25 | 8 | 4194304 | +0.0210 | 0.0057 | 0.0218 | 0.0226 | +0.0217 |
| 2^25 | 16 | 2097152 | +0.0075 | 0.0080 | 0.0110 | 0.0109 | +0.0068 |
| 2^25 | 32 | 1048576 | +0.0023 | 0.0113 | 0.0116 | 0.0115 | +0.0019 |
| 2^25 | 64 | 524288 | +0.0014 | 0.0160 | 0.0161 | 0.0165 | +0.0005 |
| 2^25 | 128 | 262144 | +0.0011 | 0.0227 | 0.0227 | 0.0231 | +0.0010 |

| Budget | Best steps, model | Best steps, observed | Theory optimum (2 p c^2 B / sd^2)^(1/(2p+1)) | Best observed RMSE |
|---|---|---|---|---|
| 2^16 | 4 | 4 | 4.9 | 0.1243 |
| 2^19 | 8 | 8 | 7.8 | 0.0509 |
| 2^22 | 16 | 8 | 12.5 | 0.0261 |
| 2^25 | 16 | 16 | 19.9 | 0.0109 |

**QE-M, set B (Feller satisfied).** Fit over the 3 resolved rows of section 2: |bias| = 0.0559 x steps^(-1.18), so theory puts the optimum at steps ~ budget^(1/3.36) = budget^0.298.

| Budget (path-steps) | Steps | Paths | Bias (sec. 2) | sd/sqrt(N) | Model RMSE | Observed RMSE (200 runs) | Observed mean error |
|---|---|---|---|---|---|---|---|
| 2^16 | 1 | 65536 | -0.0018 | 0.0460 | 0.0460 | 0.0503 | -0.0071 |
| 2^16 | 2 | 32768 | -0.0225 | 0.0643 | 0.0681 | 0.0656 | -0.0221 |
| 2^16 | 4 | 16384 | -0.0131 | 0.0907 | 0.0917 | 0.0946 | -0.0096 |
| 2^16 | 8 | 8192 | -0.0044 | 0.1283 | 0.1284 | 0.1376 | +0.0121 |
| 2^16 | 16 | 4096 | -0.0005 | 0.1814 | 0.1814 | 0.1794 | +0.0150 |
| 2^16 | 32 | 2048 | -0.0008 | 0.2565 | 0.2565 | 0.2545 | +0.0591 |
| 2^16 | 64 | 1024 | -0.0001 | 0.3628 | 0.3628 | 0.3597 | +0.0549 |
| 2^16 | 128 | 512 | +0.0004 | 0.5130 | 0.5130 | 0.5046 | +0.0961 |
| 2^19 | 1 | 524288 | -0.0018 | 0.0163 | 0.0164 | 0.0171 | -0.0016 |
| 2^19 | 2 | 262144 | -0.0225 | 0.0227 | 0.0320 | 0.0337 | -0.0228 |
| 2^19 | 4 | 131072 | -0.0131 | 0.0321 | 0.0346 | 0.0364 | -0.0145 |
| 2^19 | 8 | 65536 | -0.0044 | 0.0454 | 0.0456 | 0.0478 | -0.0045 |
| 2^19 | 16 | 32768 | -0.0005 | 0.0641 | 0.0641 | 0.0698 | +0.0040 |
| 2^19 | 32 | 16384 | -0.0008 | 0.0907 | 0.0907 | 0.0881 | +0.0014 |
| 2^19 | 64 | 8192 | -0.0001 | 0.1283 | 0.1283 | 0.1107 | +0.0046 |
| 2^19 | 128 | 4096 | +0.0004 | 0.1814 | 0.1814 | 0.1746 | +0.0090 |
| 2^22 | 1 | 4194304 | -0.0018 | 0.0058 | 0.0060 | 0.0059 | -0.0008 |
| 2^22 | 2 | 2097152 | -0.0225 | 0.0080 | 0.0239 | 0.0230 | -0.0219 |
| 2^22 | 4 | 1048576 | -0.0131 | 0.0113 | 0.0173 | 0.0185 | -0.0146 |
| 2^22 | 8 | 524288 | -0.0044 | 0.0160 | 0.0166 | 0.0166 | -0.0057 |
| 2^22 | 16 | 262144 | -0.0005 | 0.0227 | 0.0227 | 0.0262 | -0.0031 |
| 2^22 | 32 | 131072 | -0.0008 | 0.0321 | 0.0321 | 0.0309 | -0.0040 |
| 2^22 | 64 | 65536 | -0.0001 | 0.0453 | 0.0453 | 0.0468 | -0.0028 |
| 2^22 | 128 | 32768 | +0.0004 | 0.0641 | 0.0641 | 0.0625 | -0.0035 |

| Budget | Best steps, model | Best steps, observed | Theory optimum (2 p c^2 B / sd^2)^(1/(2p+1)) | Best observed RMSE |
|---|---|---|---|---|
| 2^16 | 1 | 1 | 1.4 | 0.0503 |
| 2^19 | 1 | 1 | 2.7 | 0.0171 |
| 2^22 | 1 | 1 | 5.0 | 0.0059 |

**Euler, full truncation, set A (Feller violated).** Fit over the 8 resolved rows of section 2: |bias| = 65.9 x steps^(-0.96), so theory puts the optimum at steps ~ budget^(1/2.92) = budget^0.342.

| Budget (path-steps) | Steps | Paths | Bias (sec. 2) | sd/sqrt(N) | Model RMSE | Observed RMSE (200 runs) | Observed mean error |
|---|---|---|---|---|---|---|---|
| 2^16 | 10 | 6553 | +6.3764 | 0.3643 | 6.3868 | 6.3673 | +6.3566 |
| 2^16 | 20 | 3276 | +3.7153 | 0.3670 | 3.7334 | 3.7636 | +3.7475 |
| 2^16 | 40 | 1638 | +2.0410 | 0.4181 | 2.0834 | 2.1540 | +2.1202 |
| 2^16 | 80 | 819 | +1.0566 | 0.5231 | 1.1790 | 1.1753 | +1.0670 |
| 2^16 | 160 | 409 | +0.5322 | 0.6967 | 0.8767 | 0.9037 | +0.5815 |
| 2^16 | 320 | 204 | +0.2633 | 0.9576 | 0.9931 | 0.9823 | +0.4587 |
| 2^16 | 640 | 102 | +0.1269 | 1.3356 | 1.3416 | 1.4525 | +0.2831 |
| 2^19 | 10 | 52428 | +6.3764 | 0.1288 | 6.3777 | 6.3775 | +6.3763 |
| 2^19 | 20 | 26214 | +3.7153 | 0.1297 | 3.7176 | 3.7294 | +3.7270 |
| 2^19 | 40 | 13107 | +2.0410 | 0.1478 | 2.0464 | 2.0715 | +2.0659 |
| 2^19 | 80 | 6553 | +1.0566 | 0.1849 | 1.0727 | 1.0743 | +1.0574 |
| 2^19 | 160 | 3276 | +0.5322 | 0.2462 | 0.5863 | 0.6076 | +0.5503 |
| 2^19 | 320 | 1638 | +0.2633 | 0.3379 | 0.4284 | 0.4522 | +0.2981 |
| 2^19 | 640 | 819 | +0.1269 | 0.4713 | 0.4881 | 0.5240 | +0.1440 |
| 2^19 | 1280 | 409 | +0.0637 | 0.6627 | 0.6657 | 0.6966 | +0.2094 |
| 2^22 | 10 | 419430 | +6.3764 | 0.0455 | 6.3766 | 6.3793 | +6.3791 |
| 2^22 | 20 | 209715 | +3.7153 | 0.0459 | 3.7156 | 3.7191 | +3.7188 |
| 2^22 | 40 | 104857 | +2.0410 | 0.0523 | 2.0417 | 2.0479 | +2.0472 |
| 2^22 | 80 | 52428 | +1.0566 | 0.0654 | 1.0586 | 1.0624 | +1.0605 |
| 2^22 | 160 | 26214 | +0.5322 | 0.0870 | 0.5392 | 0.5442 | +0.5365 |
| 2^22 | 320 | 13107 | +0.2633 | 0.1195 | 0.2892 | 0.3020 | +0.2755 |
| 2^22 | 640 | 6553 | +0.1269 | 0.1666 | 0.2094 | 0.2229 | +0.1493 |
| 2^22 | 1280 | 3276 | +0.0637 | 0.2342 | 0.2427 | 0.2421 | +0.0791 |

| Budget | Best steps, model | Best steps, observed | Theory optimum (2 p c^2 B / sd^2)^(1/(2p+1)) | Best observed RMSE |
|---|---|---|---|---|
| 2^16 | 160 | 160 | 160.0 | 0.9037 |
| 2^19 | 320 | 320 | 332.6 | 0.4522 |
| 2^22 | 640 | 640 | 684.0 | 0.2229 |

**QE-M, set A (Feller violated).** Fit over the 3 resolved rows of section 2: |bias| = 40.9 x steps^(-2.14), so theory puts the optimum at steps ~ budget^(1/5.28) = budget^0.189.

| Budget (path-steps) | Steps | Paths | Bias (sec. 2) | sd/sqrt(N) | Model RMSE | Observed RMSE (200 runs) | Observed mean error |
|---|---|---|---|---|---|---|---|
| 2^16 | 10 | 6553 | +0.2224 | 0.1545 | 0.2708 | 0.2686 | +0.2202 |
| 2^16 | 20 | 3276 | +0.1171 | 0.2287 | 0.2569 | 0.2581 | +0.1250 |
| 2^16 | 40 | 1638 | +0.0114 | 0.3283 | 0.3285 | 0.3078 | +0.0314 |
| 2^16 | 80 | 819 | -0.0087 | 0.4656 | 0.4657 | 0.4178 | +0.0239 |
| 2^16 | 160 | 409 | -0.0082 | 0.6590 | 0.6591 | 0.6821 | +0.0658 |
| 2^16 | 320 | 204 | -0.0019 | 0.9329 | 0.9329 | 0.8532 | +0.1264 |
| 2^16 | 640 | 102 | -0.0050 | 1.3188 | 1.3188 | 1.3868 | +0.0372 |
| 2^19 | 10 | 52428 | +0.2224 | 0.0546 | 0.2290 | 0.2306 | +0.2230 |
| 2^19 | 20 | 26214 | +0.1171 | 0.0808 | 0.1423 | 0.1455 | +0.1256 |
| 2^19 | 40 | 13107 | +0.0114 | 0.1161 | 0.1166 | 0.1128 | +0.0160 |
| 2^19 | 80 | 6553 | -0.0087 | 0.1646 | 0.1648 | 0.1636 | -0.0099 |
| 2^19 | 160 | 3276 | -0.0082 | 0.2329 | 0.2330 | 0.2328 | -0.0102 |
| 2^19 | 320 | 1638 | -0.0019 | 0.3292 | 0.3292 | 0.3129 | +0.0141 |
| 2^19 | 640 | 819 | -0.0050 | 0.4654 | 0.4654 | 0.4383 | +0.0117 |
| 2^19 | 1280 | 409 | -0.0008 | 0.6585 | 0.6585 | 0.6612 | +0.1107 |
| 2^22 | 10 | 419430 | +0.2224 | 0.0193 | 0.2233 | 0.2246 | +0.2235 |
| 2^22 | 20 | 209715 | +0.1171 | 0.0286 | 0.1205 | 0.1236 | +0.1201 |
| 2^22 | 40 | 104857 | +0.0114 | 0.0410 | 0.0426 | 0.0453 | +0.0112 |
| 2^22 | 80 | 52428 | -0.0087 | 0.0582 | 0.0588 | 0.0583 | -0.0079 |
| 2^22 | 160 | 26214 | -0.0082 | 0.0823 | 0.0827 | 0.0759 | +0.0005 |
| 2^22 | 320 | 13107 | -0.0019 | 0.1164 | 0.1164 | 0.1153 | +0.0013 |
| 2^22 | 640 | 6553 | -0.0050 | 0.1645 | 0.1646 | 0.1502 | +0.0106 |
| 2^22 | 1280 | 3276 | -0.0008 | 0.2327 | 0.2327 | 0.2188 | +0.0182 |

| Budget | Best steps, model | Best steps, observed | Theory optimum (2 p c^2 B / sd^2)^(1/(2p+1)) | Best observed RMSE |
|---|---|---|---|---|
| 2^16 | 20 | 20 | 16.5 | 0.2581 |
| 2^19 | 40 | 40 | 24.4 | 0.1128 |
| 2^22 | 40 | 40 | 36.1 | 0.0453 |

## 4. Implied-volatility smile from Monte Carlo prices

S0=100, T=0.5, r=0.02, q=0, v0=theta=0.04, kappa=2. QE-M, 32 steps, N = 4194304 paths per strike (same seed for every strike). Strikes 70..130; the out-of-the-money option is priced at each strike (put below 100, call from 100 up) and inverted with the implied-vol solver. Skew = IV(90) - IV(110). Curvature = IV(80) + IV(120) - 2 IV(100). All in vol points. "Max error" compares the MC implied vol with the implied vol of the semi-analytic price, over the 13 strikes.

| rho | sigma_v | IV(80) | IV(90) | IV(100) | IV(110) | IV(120) | Skew | Curvature | Max error (vol pts) | Max error / SE |
|---|---|---|---|---|---|---|---|---|---|---|
| -0.7 | 0.4 | 24.43 | 21.80 | 19.15 | 16.72 | 15.13 | +5.09 | +1.27 | 0.011 | 0.7 |
| 0 | 0.4 | 21.09 | 19.79 | 19.20 | 19.53 | 20.36 | +0.26 | +3.05 | 0.033 | 1.8 |
| 0.7 | 0.4 | 15.09 | 16.53 | 19.11 | 21.56 | 23.61 | -5.03 | +0.48 | 0.049 | 1.3 |
| 0 | 0.2 | 20.34 | 19.94 | 19.78 | 19.86 | 20.10 | +0.08 | +0.89 | 0.016 | 1.1 |
| 0 | 0.8 | 22.52 | 19.37 | 17.54 | 18.63 | 20.86 | +0.74 | +8.31 | 0.030 | 1.5 |

CSV written to `docs/results/heston_smile.csv` (implied vols in vol points; iv_mc_lo/hi invert the 95% confidence bounds of the price).

Total run time 1282 s.
