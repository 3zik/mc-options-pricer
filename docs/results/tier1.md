# Tier 1 / Tier 2 results: variance reduction, Greeks, path-dependent payoffs, implied vol

Every number below was printed by `apps/tier1_study.cpp` in one run on 2026-11-16. Nothing is copied from a paper or estimated by hand. Regenerate with `build/msvc-release/tier1_study.exe`.

**Machine and build.** AMD Ryzen 7 3700X (8 cores / 16 threads), Windows 11. MSVC 19.52 (cl.exe, x64), CMake preset `msvc-release`: `/O2 /Ob2 /DNDEBUG /fp:precise`, C++20. All 16 hardware threads, block size 1024. Timings are wall-clock for the whole call (thread start-up included), fastest of 3 runs; at 0.06 s per run they move by a few percent between runs, so read efficiency gains to about two significant figures. Prices and standard errors are deterministic for a given seed.

**How to read it.** Sections 1, 2, 4: `docs/DESIGN.md` V1-V3 and V7. Section 3: V4-V5. Section 5: V8. Section 6: V6. Notes on what the numbers show are at the end.

---
Hardware threads used: 16.

## 1. Variance reduction, European call

S=100, r=0.05, q=0.02, sigma=0.2, T=1, N = 2^24 = 16777216 samples, 1 step.
VRF = (plain SE / method SE)^2 at equal N. Efficiency gain = (SE^2 x time) of plain / (SE^2 x time) of the method.
An antithetic sample is a pair, so it costs two payoff evaluations.

**K = 90** (Black-Scholes 15.12371)

| Method | Price | Std error | z vs BS | VRF | Time (s) | Efficiency gain |
|---|---|---|---|---|---|---|
| Plain | 15.12622 | 0.004059 | +0.62 | 1.00 | 0.058 | 1.00 |
| Antithetic (N pairs) | 15.12361 | 0.001546 | -0.06 | 6.89 | 0.069 | 5.83 |
| Control S(T), beta same sample | 15.12351 | 0.001076 | -0.19 | 14.24 | 0.060 | 13.70 |
| Control S(T), beta from 2^16 pilot paths | 15.12351 | 0.001076 | -0.18 | 14.24 | 0.062 | 13.36 |

beta = 0.8095, corr(payoff, S(T)) = 0.9642, 1/(1 - corr^2) = 14.24

**K = 100** (Black-Scholes 9.22701)

| Method | Price | Std error | z vs BS | VRF | Time (s) | Efficiency gain |
|---|---|---|---|---|---|---|
| Plain | 9.22916 | 0.003377 | +0.64 | 1.00 | 0.059 | 1.00 |
| Antithetic (N pairs) | 9.22718 | 0.001779 | +0.10 | 3.60 | 0.070 | 3.06 |
| Control S(T), beta same sample | 9.22703 | 0.001387 | +0.02 | 5.93 | 0.061 | 5.75 |
| Control S(T), beta from 2^16 pilot paths | 9.22704 | 0.001387 | +0.02 | 5.93 | 0.062 | 5.68 |

beta = 0.6369, corr(payoff, S(T)) = 0.9118, 1/(1 - corr^2) = 5.93

**K = 120** (Black-Scholes 2.71178)

| Method | Price | Std error | z vs BS | VRF | Time (s) | Efficiency gain |
|---|---|---|---|---|---|---|
| Plain | 2.71199 | 0.001919 | +0.11 | 1.00 | 0.058 | 1.00 |
| Antithetic (N pairs) | 2.71143 | 0.001273 | -0.27 | 2.27 | 0.070 | 1.91 |
| Control S(T), beta same sample | 2.71102 | 0.001321 | -0.57 | 2.11 | 0.061 | 2.02 |
| Control S(T), beta from 2^16 pilot paths | 2.71103 | 0.001321 | -0.57 | 2.11 | 0.063 | 1.96 |

beta = 0.2878, corr(payoff, S(T)) = 0.7251, 1/(1 - corr^2) = 2.11

## 2. Bias from estimating beta on the pricing sample

Call K=120 (Black-Scholes 2.71178), control S(T). Each row averages 200000 independent
runs of n paths (seeds 1..200000). "Pilot" estimates beta on n separate paths.

| n per run | beta from | Mean of estimates | Std error of mean | Bias | Bias / SE |
|---|---|---|---|---|---|
| 10 | same sample | 1.97929 | 0.00392 | -0.73248 | -186.8 |
| 10 | pilot | 2.71313 | 0.00458 | +0.00135 | +0.3 |
| 100 | same sample | 2.63536 | 0.00123 | -0.07641 | -62.1 |
| 100 | pilot | 2.71195 | 0.00124 | +0.00018 | +0.1 |
| 1000 | same sample | 2.70405 | 0.00038 | -0.00772 | -20.2 |
| 1000 | pilot | 2.71163 | 0.00038 | -0.00015 | -0.4 |

## 3. Greeks

S=100, K=100, r=0.05, q=0.02, sigma=0.2, T=1, N = 2^22 = 4194304 paths. z = (estimate - closed form) / std error.

### European call

| Greek | Estimator | Estimate | Std error | Closed form | z |
|---|---|---|---|---|---|
| Delta | pathwise | 0.586820 | 0.000280 | 0.586851 | -0.11 |
| Delta | likelihood ratio | 0.586797 | 0.000677 | 0.586851 | -0.08 |
| Delta | bump CRN, h = 0.1 | 0.586831 | 0.000280 | 0.586851 | -0.07 |
| Vega | pathwise | 37.900302 | 0.035841 | 37.901158 | -0.02 |
| Vega | likelihood ratio | 37.884414 | 0.127922 | 37.901158 | -0.13 |
| Vega | bump CRN, h = 0.001 | 37.900188 | 0.035841 | 37.901158 | -0.03 |
| Gamma | likelihood ratio | 0.018942 | 0.000064 | 0.018951 | -0.13 |
| Gamma | bump CRN, h = 1 | 0.018885 | 0.000053 | 0.018951 | -1.25 |

### Digital call (pays 1 if S(T) > K), closed-form price 0.494581

| Greek | Estimator | Estimate | Std error | Closed form | z |
|---|---|---|---|---|---|
| Delta | pathwise | 0.000000 | 0.000000 | 0.018951 | +0.00 |
| Delta | likelihood ratio | 0.018950 | 0.000014 | 0.018951 | -0.01 |
| Delta | bump CRN, h = 1 | 0.018891 | 0.000045 | 0.018951 | -1.31 |
| Vega | pathwise | 0.000000 | 0.000000 | -0.473764 | +0.00 |
| Vega | likelihood ratio | -0.473798 | 0.002166 | -0.473764 | -0.02 |
| Vega | bump CRN, h = 0.01 | -0.473403 | 0.002305 | -0.473764 | +0.16 |
| Gamma | likelihood ratio | -0.000237 | 0.000001 | -0.000237 | -0.02 |
| Gamma | bump CRN, h = 2 | -0.000197 | 0.000033 | -0.000237 | +1.23 |
| Delta | pathwise on ramp, eps = 2 | 0.018893 | 0.000031 | 0.018951 | -1.85 |
| Delta | pathwise on ramp, eps = 0.5 | 0.018891 | 0.000065 | 0.018951 | -0.93 |

### Digital delta by bump: bias against variance

The exact value of the central difference of the closed-form price is the
estimator's true mean, so (that - delta) is its bias.

| h | Estimate | Std error | Bias of the difference quotient | Bias / SE |
|---|---|---|---|---|
| 8 | 0.018504 | 0.000013 | -4.43e-04 | -32.96 |
| 2 | 0.018898 | 0.000031 | -2.80e-05 | -0.89 |
| 0.5 | 0.018886 | 0.000065 | -1.75e-06 | -0.03 |
| 0.125 | 0.018835 | 0.000130 | -1.09e-07 | -0.00 |
| 0.01 | 0.019175 | 0.000466 | -7.01e-10 | -0.00 |

### Call delta: likelihood-ratio variance against pathwise as T shrinks

| T | K | Pathwise std error | Likelihood-ratio std error | Variance ratio LR / pathwise |
|---|---|---|---|---|
| 1.0000 | 100 | 0.000280 | 0.000677 | 5.8 |
| 1.0000 | 90 | 0.000244 | 0.000803 | 10.9 |
| 0.2500 | 100 | 0.000263 | 0.000613 | 5.4 |
| 0.2500 | 90 | 0.000177 | 0.000894 | 25.4 |
| 0.0192 | 100 | 0.000249 | 0.000565 | 5.1 |
| 0.0192 | 90 | 0.000014 | 0.001912 | 18203.1 |
| 0.0027 | 100 | 0.000246 | 0.000553 | 5.0 |
| 0.0027 | 90 | 0.000005 | 0.004724 | 853770.6 |

## 4. Arithmetic Asian call, geometric Asian as control

S=100, K=100, r=0.05, q=0.02, sigma=0.2, T=1, N = 2^20 = 1048576 paths, m monitoring dates.
"Plain" is a separate run without the control (its time excludes the control's cost).

| m | Plain price | Plain SE | Plain time (s) | CV price | CV SE | CV time (s) | corr | VRF | Efficiency gain | Geometric (closed form) |
|---|---|---|---|---|---|---|---|---|---|---|
| 4 | 6.18602 | 0.008853 | 0.011 | 6.19969 | 0.000249 | 0.014 | 0.999605 | 1267 | 975 | 6.01611 |
| 12 | 5.49298 | 0.007857 | 0.031 | 5.52018 | 0.000214 | 0.039 | 0.999627 | 1342 | 1061 | 5.32771 |
| 52 | 5.24061 | 0.007495 | 0.131 | 5.25778 | 0.000202 | 0.163 | 0.999637 | 1378 | 1106 | 5.06456 |
| 252 | 5.19093 | 0.007413 | 0.641 | 5.19489 | 0.000199 | 0.790 | 0.999640 | 1389 | 1126 | 5.00202 |

## 5. Discretely monitored up-and-out call

S=100, K=100, B=120, r=0.05, q=0.02, sigma=0.2, T=1, N = 2^22 = 4194304 paths.
Continuous-monitoring closed form: 1.13249. BGK = the same formula with the barrier at B exp(0.5826 sigma sqrt(T/m)).

| m | MC (discrete) | Std error | MC - continuous | in SE | Relative bias | BGK formula | MC - BGK | in SE |
|---|---|---|---|---|---|---|---|---|
| 4 | 2.17795 | 0.00220 | +1.04546 | +475.3 | +92.3% | 2.52441 | -0.34646 | -157.5 |
| 12 | 1.77132 | 0.00197 | +0.63882 | +324.4 | +56.4% | 1.87999 | -0.10867 | -55.2 |
| 52 | 1.44782 | 0.00175 | +0.31533 | +179.7 | +27.8% | 1.46943 | -0.02161 | -12.3 |
| 252 | 1.27308 | 0.00162 | +0.14059 | +86.6 | +12.4% | 1.28012 | -0.00704 | -4.3 |
| 1008 | 1.20333 | 0.00157 | +0.07083 | +45.1 | +6.3% | 1.20515 | -0.00182 | -1.2 |

## 6. Implied vol round trip: sigma -> price -> implied vol

Calls, S=100, r=0.05, q=0.02. Each cell is the worst case over sigma in {0.1, 0.2, 0.5, 1.0}:
the largest relative error |iv - sigma| / sigma, or how many of the 4 prices had no time value left in double precision
(price <= lower bound, reported as BelowLowerBound) or underflowed to 0.

| T \ K/S | 0.25 | 0.5 | 0.8 | 0.95 | 1 | 1.05 | 1.25 | 2 | 4 |
|---|---|---|---|---|---|---|---|---|---|
| 0.0027 | all lost | all lost | 3e-12 (3 lost) | 3e-09 (1 lost) | 2e-14 | 1e-13 | 3e-13 (1 lost) | 1e-13 (2 lost) | 1e-13 (3 lost) |
| 0.0192 | all lost | 7e-10 (3 lost) | 4e-13 (2 lost) | 2e-11 | 2e-14 | 3e-14 | 2e-13 | 9e-14 (1 lost) | 8e-15 (2 lost) |
| 0.2500 | 1e-08 (2 lost) | 6e-05 (1 lost) | 6e-11 | 1e-14 | 2e-15 | 4e-15 | 5e-15 | 7e-15 | 8e-14 |
| 1.0000 | 4e-05 (1 lost) | 7e-04 | 1e-13 | 1e-15 | 2e-15 | 1e-15 | 1e-15 | 2e-14 | 4e-14 |
| 5.0000 | 1e-04 | 7e-13 | 3e-15 | 2e-15 | 4e-16 | 1e-15 | 1e-15 | 2e-15 | 8e-16 |

Solved 146 points; 19 needed the Brent fallback; at most 60 Black-Scholes evaluations for one point.

---

## Notes on the numbers

1. **Control variate vs antithetic (section 1).** The VRF of the control equals 1/(1 - corr^2) to the digits shown. For the same-sample row that is algebra, not a test of the theory: the residual variance of a regression is (1 - corr^2) times the total by construction. The pilot row is the informative one (beta estimated on other paths gives the same VRF). Both methods fade as the call goes out of the money: the payoff is zero on most paths, so it is less linear in S(T) (corr falls from 0.96 to 0.73) and less monotone-symmetric. At K = 120 antithetic's efficiency gain is 1.9, i.e. barely worth it.
2. **Antithetic cost.** A pair costs 0.070 s against 0.058 s for a single path, not twice as much, because the normals (Philox + inverse CDF) are drawn once and replayed negated. So the efficiency gain is VRF / 1.2, not VRF / 2.
3. **Same-sample beta is biased, O(1/n) (section 2).** The bias is -0.73, -0.076, -0.0077 at n = 10, 100, 1000: a clean factor of 10 each time. It is 27% of the price at n = 10. Relative to one run's own standard error it is about 0.4, 0.14 and 0.05 standard errors (bias / (SE of mean x sqrt(200000))), so a single large run cannot see it; it shows only when many small runs are averaged, because averaging shrinks noise but not bias. The pilot-sample version shows no bias at any n.
4. **Digital: pathwise is confidently wrong (section 3).** Estimate 0 with standard error 0, against a true delta of 0.01895. Likelihood ratio is unbiased and here also the most precise (SE 1.4e-5). The bump estimator works but trades bias for variance: at h = 8 it is 33 standard errors off, at h = 0.01 it is unbiased but 36 times noisier than at h = 8. The standard error grows like 1/sqrt(h): 0.000031, 0.000065, 0.000130 at h = 2, 0.5, 0.125.
5. **Likelihood-ratio variance and maturity (section 3, last table).** I expected the LR delta to blow up as T -> 0 for every option. It does not for the at-the-money call (variance ratio stays near 5): the payoff itself shrinks like sigma sqrt(T), cancelling the 1/(sigma sqrt(T)) in the score. It does for the in-the-money call (K = 90), whose payoff does not shrink: ratio 11 at T = 1, 18,000 at one week, 850,000 at one day.
6. **Asian control variate (section 4).** VRF about 1,300 at every monitoring frequency; the control's extra cost (m logarithms per path) takes about 20% off, leaving an efficiency gain near 1,100. The plain price at m = 12 sits 3.5 plain standard errors below the controlled one. I checked that this is seed 11 being unlucky and not a bias: over seeds 1..30 at the same N the plain z-scores against 5.5202 were ordinary (largest other |z| = 2.01), and at N = 2^24 plain and controlled agree within one standard error for seeds 5, 6, 7 and 11.
7. **Barrier (section 5).** Discrete monitoring overprices against the continuous formula by 92% at m = 4 and still by 6.3% at m = 1008. The bias halves when m quadruples (0.315 -> 0.141 -> 0.071 for m = 52 -> 252 -> 1008), i.e. it is O(1/sqrt(m)). The BGK shift removes most of it: the residual is 1.5% of the price at m = 52, 0.6% at m = 252, 0.15% (1.2 standard errors) at m = 1008. BGK is an asymptotic result, and with only 4 or 12 dates it over-corrects badly (-16%, -6% of the price); it is still several times better than no correction.
8. **Implied vol (section 6).** Near the money the round trip is exact to 1e-13 or better for every expiry. Out of the money (K/S > 1) it stays at 1e-13 until the price underflows to zero. In the money (K/S < 1) accuracy decays (7e-4 at K/S = 0.5, T = 1) and then the price equals intrinsic value exactly and the solver reports BelowLowerBound. That asymmetry is conditioning, not the algorithm: see DESIGN.md V6. Quote the out-of-the-money option.
