# Delta-hedging P&L study

Every table and every "Log-log fit" line below was printed by `hedging_study` in one run (Ryzen 7 3700X, MSVC 19.52 x64 `/O2`, 2026-11-16); the paragraphs headed "Reading" are commentary and quote only numbers from those tables. Derivations are in `docs/DESIGN.md` D1 to D5.

Setup: sell one European call at the Black-Scholes price for the implied vol, hold the Black-Scholes delta in shares, rebalance at n equally spaced times, cash at r. `z` is mean / SE. A mean is called a measurement only above 5 SE.

Paths are simulated under the risk-neutral drift r - q. Under that drift the mean P&L is e^{rT} (sale price - true value) for any hedge ratio at all, so the means below test the bookkeeping, and the standard deviations test the hedge.

S0 = 100, r = 0.03, q = 0, T = 1, call. 524288 scenarios per row, 16 threads. P&L is the option seller's, at expiry.

## (a) GBM, realised vol = implied vol = 0.2

**K = 90.** Premium 15.4292, vega 29.5038.

| n | mean P&L | SE | z | std | SE of std | std x sqrt(n) | std / premium |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | -0.00863 | 0.00359 | -2.40 | 2.60049 | 0.00380 | 5.2010 | 0.1685 |
| 8 | -0.00243 | 0.00261 | -0.93 | 1.88648 | 0.00275 | 5.3358 | 0.1223 |
| 16 | +0.00069 | 0.00188 | +0.37 | 1.36324 | 0.00197 | 5.4530 | 0.0884 |
| 32 | +0.00119 | 0.00135 | +0.88 | 0.97783 | 0.00142 | 5.5314 | 0.0634 |
| 64 | -0.00002 | 0.00096 | -0.02 | 0.69746 | 0.00102 | 5.5797 | 0.0452 |
| 128 | +0.00121 | 0.00069 | +1.77 | 0.49623 | 0.00073 | 5.6142 | 0.0322 |
| 256 | +0.00008 | 0.00049 | +0.16 | 0.35350 | 0.00052 | 5.6560 | 0.0229 |
| 512 | +0.00014 | 0.00035 | +0.41 | 0.25064 | 0.00037 | 5.6713 | 0.0162 |
| 1024 | -0.00047 | 0.00025 | -1.90 | 0.17802 | 0.00027 | 5.6965 | 0.0115 |

Log-log fit of std against n, n >= 4: slope -0.4847 +/- 0.0003 (chi-square 390.9 on 7 dof). Distance from -0.5: +55.8 SE.

Log-log fit of std against n, n >= 16: slope -0.4899 +/- 0.0004 (chi-square 36.1 on 5 dof). Distance from -0.5: +25.1 SE.

Log-log fit of std against n, n >= 128: slope -0.4933 +/- 0.0010 (chi-square 2.0 on 2 dof). Distance from -0.5: +7.0 SE.

**K = 100.** Premium 9.4134, vega 38.6668.

| n | mean P&L | SE | z | std | SE of std | std x sqrt(n) | std / premium |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | -0.01048 | 0.00449 | -2.33 | 3.25021 | 0.00420 | 6.5004 | 0.3453 |
| 8 | -0.00414 | 0.00324 | -1.28 | 2.34520 | 0.00302 | 6.6332 | 0.2491 |
| 16 | +0.00493 | 0.00233 | +2.12 | 1.68679 | 0.00217 | 6.7472 | 0.1792 |
| 32 | -0.00013 | 0.00167 | -0.08 | 1.21017 | 0.00159 | 6.8458 | 0.1286 |
| 64 | -0.00068 | 0.00119 | -0.57 | 0.86409 | 0.00114 | 6.9127 | 0.0918 |
| 128 | +0.00058 | 0.00085 | +0.68 | 0.61385 | 0.00082 | 6.9449 | 0.0652 |
| 256 | -0.00086 | 0.00060 | -1.43 | 0.43643 | 0.00058 | 6.9829 | 0.0464 |
| 512 | -0.00003 | 0.00043 | -0.08 | 0.30971 | 0.00042 | 7.0079 | 0.0329 |
| 1024 | -0.00014 | 0.00030 | -0.45 | 0.21927 | 0.00030 | 7.0166 | 0.0233 |

Log-log fit of std against n, n >= 4: slope -0.4866 +/- 0.0002 (chi-square 359.7 on 7 dof). Distance from -0.5: +54.5 SE.

Log-log fit of std against n, n >= 16: slope -0.4909 +/- 0.0004 (chi-square 67.4 on 5 dof). Distance from -0.5: +25.1 SE.

Log-log fit of std against n, n >= 128: slope -0.4950 +/- 0.0009 (chi-square 2.4 on 2 dof). Distance from -0.5: +5.7 SE.

At the money the rule of thumb std ~ sqrt(pi/4) x vega x sigma / sqrt(n) gives std x sqrt(n) = 6.8535.

**K = 110.** Premium 5.2934, vega 38.8835.

| n | mean P&L | SE | z | std | SE of std | std x sqrt(n) | std / premium |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | -0.01090 | 0.00466 | -2.34 | 3.37732 | 0.00491 | 6.7546 | 0.6380 |
| 8 | -0.00632 | 0.00337 | -1.87 | 2.44084 | 0.00342 | 6.9037 | 0.4611 |
| 16 | +0.00337 | 0.00242 | +1.39 | 1.75347 | 0.00243 | 7.0139 | 0.3313 |
| 32 | -0.00119 | 0.00174 | -0.69 | 1.25700 | 0.00176 | 7.1107 | 0.2375 |
| 64 | -0.00108 | 0.00124 | -0.87 | 0.89830 | 0.00125 | 7.1864 | 0.1697 |
| 128 | -0.00033 | 0.00088 | -0.38 | 0.63893 | 0.00090 | 7.2287 | 0.1207 |
| 256 | +0.00022 | 0.00063 | +0.35 | 0.45410 | 0.00064 | 7.2655 | 0.0858 |
| 512 | -0.00004 | 0.00044 | -0.09 | 0.32139 | 0.00046 | 7.2722 | 0.0607 |
| 1024 | -0.00002 | 0.00031 | -0.06 | 0.22749 | 0.00033 | 7.2796 | 0.0430 |

Log-log fit of std against n, n >= 4: slope -0.4870 +/- 0.0003 (chi-square 344.0 on 7 dof). Distance from -0.5: +48.9 SE.

Log-log fit of std against n, n >= 16: slope -0.4913 +/- 0.0004 (chi-square 79.1 on 5 dof). Distance from -0.5: +22.6 SE.

Log-log fit of std against n, n >= 128: slope -0.4968 +/- 0.0009 (chi-square 2.5 on 2 dof). Distance from -0.5: +3.5 SE.

**Reading (a).**
- Mean: no row is resolved from zero (largest |z| is 2.40, at n = 4, over 27 rows).
- Scaling: `std x sqrt(n)` is nearly flat, so the error falls like 1/sqrt(n): quadrupling n halves it. Each step leaves an error 1/2 Gamma S^2 sigma^2 dt (1 - Z^2), which has mean zero and size proportional to dt. The n steps are uncorrelated, so the variance of the sum is n x dt^2, proportional to 1/n.
- The fitted slope is not exactly -0.5, and over n >= 16 the difference is resolved (22.6 to 25.1 SE): -0.4899 to -0.4913. Over n >= 128 it moves to -0.4933 to -0.4968 (7.0, 5.7 and 3.5 SE from -0.5; the last is not resolved). `std x sqrt(n)` is still creeping up towards its limit (K = 110: 7.2655, 7.2722, 7.2796 at n = 256, 512, 1024), so 1/sqrt(n) is the leading term and the measured local slope approaches -0.5 from above. The chi-squares of the wide fits (36.1 to 390.9) say the same thing: one power law does not describe small n.
- At the money the rule of thumb gives 6.8535 against a measured 7.0166 at n = 1024. It is an r = 0, at-the-money approximation, quoted from memory (Derman and Kamal); treat it as a sanity check on the size, not a reference.
- In premium terms: daily-ish hedging (n = 256) leaves a standard deviation of 2.3% of the premium for K = 90 and 8.6% for K = 110. The out-of-the-money option is the harder one to hedge per unit of premium.

## Attribution: gamma, theta, carry, residual

K = 110, n = 64. Means and standard deviations over the scenarios of each path-total term; `sum - pnl` is the largest absolute difference between the six terms added up and the P&L from the cash account.

| case | | pnl | gamma | theta | carry | gamma+theta+carry | delta | cost | residual | max abs(sum - pnl) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| real 0.20, implied 0.20 | mean | -0.0018 | -3.9530 | +5.0334 | -1.0885 | -0.0081 | +0.0000 | +0.0000 | +0.0063 | 1.7e-13 |
| | std | 0.8956 | 1.8356 | 2.1467 | 0.7138 | 0.8838 | 0.0000 | 0.0000 | 0.1755 | |
| real 0.25, implied 0.20 | mean | -2.0201 | -5.5446 | +4.6599 | -1.1476 | -2.0323 | +0.0000 | +0.0000 | +0.0121 | 1.9e-13 |
| | std | 1.4952 | 2.7516 | 2.1292 | 0.7908 | 1.4938 | 0.0000 | 0.0000 | 0.2782 | |
| real 0.25, implied 0.20, hedge 0.25 | mean | -2.0241 | -5.5425 | +4.6554 | -1.1961 | -2.0833 | +0.0478 | +0.0000 | +0.0113 | 2.0e-13 |
| | std | 1.1325 | 2.7537 | 2.1304 | 0.7242 | 1.4719 | 0.9466 | 0.0000 | 0.2768 | |
| real 0.20, implied 0.20, k = 0.002 | mean | -0.5061 | -3.9503 | +5.0343 | -1.0963 | -0.0123 | +0.0000 | -0.5002 | +0.0064 | 1.8e-13 |
| | std | 0.9449 | 1.8315 | 2.1429 | 0.7152 | 0.8846 | 0.0000 | 0.2178 | 0.1752 | |

**Reading the attribution.** Per step, with Black-Scholes Greeks at the implied vol taken at the start of the step: gamma = -1/2 Gamma dS^2, theta = -Theta dt, carry = interest on the cash plus dividends, delta = (hedge delta - marked delta) dS, cost = fees paid, residual = what is left of the step's mark-to-model P&L.
- The six terms are accumulated from the option's marked value; the P&L column comes from the cash account. They agree to 2.0e-13 or better on every path, which is rounding on numbers of size 100.
- With realised = implied the seller pays 3.9530 in gamma, collects 5.0334 in theta and pays 1.0885 in carry: net -0.0081. Gamma against theta-net-of-carry is the whole trade.
- With realised 0.25 the gamma bill rises to 5.5446 while theta barely moves (4.6599): theta is set by the vol you sold at, gamma by the vol that happens. The net, -2.0323, is the loss.
- The residual is not negligible at n = 64: mean +0.0063 but standard deviation 0.1755 against 0.8956 for the P&L. It is the third-order (speed, dGamma/dt) part of the option's move over a step that a start-of-step gamma misses.
- Hedging at 0.25 instead of 0.20 leaves the mean alone (-2.0241 against -2.0201) and moves risk into the `delta` term (standard deviation 0.9466), which partly cancels the gamma noise: total 1.1325 against 1.4952.

## (b) GBM, realised vol different from implied vol 0.2

**Realised 0.25, K = 110.** Sold at 5.2934, worth 7.2558 at the realised vol. Exact mean P&L, e^{rT} (V_imp - V_real) = -2.0221.

Hedging at the implied vol. `predicted` is (imp^2 - real^2) x sum of e^{r(T-t)} 1/2 Gamma S^2 dt along each path.

| n | mean P&L | SE | z vs exact | mean predicted | SE | z vs exact | std P&L | std (P&L - predicted) | corr |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 16 | -2.0207 | 0.0034 | +0.44 | -2.0359 | 0.0012 | -11.07 | 2.4375 | 2.4925 | 0.1236 |
| 64 | -2.0209 | 0.0021 | +0.60 | -2.0259 | 0.0013 | -2.87 | 1.4979 | 1.2872 | 0.5233 |
| 256 | -2.0241 | 0.0016 | -1.27 | -2.0250 | 0.0013 | -2.14 | 1.1274 | 0.6539 | 0.8156 |
| 1024 | -2.0227 | 0.0014 | -0.43 | -2.0235 | 0.0013 | -1.01 | 1.0108 | 0.3297 | 0.9454 |

Hedging at the realised vol (the option is still sold and marked at the implied vol).

| n | mean P&L | SE | z vs exact | std P&L | std x sqrt(n) |
|---:|---:|---:|---:|---:|---:|
| 16 | -2.0198 | 0.0031 | +0.75 | 2.2183 | 8.8730 |
| 64 | -2.0212 | 0.0016 | +0.62 | 1.1356 | 9.0848 |
| 256 | -2.0224 | 0.0008 | -0.29 | 0.5729 | 9.1657 |
| 1024 | -2.0223 | 0.0004 | -0.46 | 0.2881 | 9.2202 |

**Realised 0.15, K = 110.** Sold at 5.2934, worth 3.3812 at the realised vol. Exact mean P&L, e^{rT} (V_imp - V_real) = +1.9705.

Hedging at the implied vol. `predicted` is (imp^2 - real^2) x sum of e^{r(T-t)} 1/2 Gamma S^2 dt along each path.

| n | mean P&L | SE | z vs exact | mean predicted | SE | z vs exact | std P&L | std (P&L - predicted) | corr |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 16 | +1.9723 | 0.0021 | +0.86 | +1.9555 | 0.0010 | -15.59 | 1.4991 | 1.1436 | 0.6824 |
| 64 | +1.9709 | 0.0014 | +0.32 | +1.9663 | 0.0010 | -3.96 | 1.0178 | 0.5672 | 0.8357 |
| 256 | +1.9722 | 0.0012 | +1.51 | +1.9713 | 0.0011 | +0.82 | 0.8463 | 0.2823 | 0.9432 |
| 1024 | +1.9721 | 0.0011 | +1.46 | +1.9715 | 0.0011 | +0.99 | 0.7962 | 0.1410 | 0.9842 |

Hedging at the realised vol (the option is still sold and marked at the implied vol).

| n | mean P&L | SE | z vs exact | std P&L | std x sqrt(n) |
|---:|---:|---:|---:|---:|---:|
| 16 | +1.9718 | 0.0018 | +0.76 | 1.2826 | 5.1302 |
| 64 | +1.9712 | 0.0009 | +0.80 | 0.6565 | 5.2517 |
| 256 | +1.9703 | 0.0005 | -0.38 | 0.3316 | 5.3057 |
| 1024 | +1.9705 | 0.0002 | +0.14 | 0.1669 | 5.3392 |

**Reading (b).**
- Sign: the seller's P&L is the integral of 1/2 Gamma S^2 (implied^2 - realised^2) dt. Short gamma, so realised above implied loses: -2.0221 at realised 0.25, +1.9705 at realised 0.15.
- Mean P&L matches e^{rT} (V_imp - V_real) at every n and for both hedges (largest |z| 1.51 over 16 rows). That is expected for any hedge under the risk-neutral drift, so it is a bookkeeping check.
- The gamma integral, evaluated along each path with the gamma actually seen, has the same mean once n is large (|z| at most 2.14 at n = 256 and 1024). At n = 16 its mean is off by -11.07 and -15.59 SE: that is the error of a 16-point left-endpoint sum for the integral, not of the identity.
- Hedging at the implied vol: the P&L is path-dependent. Its standard deviation stops falling (2.4375, 1.4979, 1.1274, 1.0108 for realised 0.25): more rebalancing removes the discrete-hedging noise but not the spread of the gamma integral across paths, which depends on whether the spot spends its time near the strike. The path-by-path gap between P&L and prediction does keep falling (std 0.3297 at n = 1024, correlation 0.9454).
- Hedging at the realised vol: the standard deviation falls like 1/sqrt(n) with no floor (`std x sqrt(n)` flat near 9.2 and 5.3). In the limit every path earns the same e^{rT} (V_imp - V_real). The price of that certainty is a noisy mark-to-market along the way (the `delta` term in the attribution table) and needing to know the realised vol in advance.

## (c) Heston dynamics, Black-Scholes delta at a fixed vol

Heston: v0 = 0.04, kappa = 2, theta = 0.04, sigma_v = 0.3, rho = -0.7 (QE-M scheme, one model step per rebalance). The option is sold at the semi-analytic Heston price and hedged at that price's implied vol, so the sale is fair. The GBM rows use the same implied vol as the true vol.

n = 64:

| dynamics | K | implied vol | mean | SE | z | std | skew | excess kurtosis | 1% | 5% | median | 95% | 99% |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| GBM | 90 | 0.2108 | -0.0013 | 0.0010 | -1.22 | 0.7469 | -0.271 | 2.40 | -2.121 | -1.241 | +0.009 | +1.205 | +1.936 |
| Heston | 90 | 0.2108 | +0.0001 | 0.0020 | +0.04 | 1.4616 | -1.331 | 3.98 | -4.835 | -2.776 | +0.301 | +1.869 | +2.843 |
| GBM | 100 | 0.1956 | -0.0005 | 0.0012 | -0.40 | 0.8437 | -0.194 | 1.64 | -2.297 | -1.388 | +0.006 | +1.366 | +2.129 |
| Heston | 100 | 0.1956 | -0.0016 | 0.0024 | -0.65 | 1.7466 | -0.817 | 2.18 | -5.249 | -3.055 | +0.175 | +2.521 | +3.560 |
| GBM | 110 | 0.1817 | -0.0006 | 0.0011 | -0.52 | 0.8074 | -0.242 | 2.14 | -2.266 | -1.338 | +0.009 | +1.309 | +2.079 |
| Heston | 110 | 0.1817 | -0.0027 | 0.0025 | -1.09 | 1.7824 | -0.536 | 2.17 | -5.207 | -2.913 | -0.064 | +2.856 | +3.953 |

K = 100, standard deviation of the P&L against n:

| n | GBM std | Heston std | Heston mean | SE | z |
|---:|---:|---:|---:|---:|---:|
| 16 | 1.6500 | 2.3097 | +0.0020 | 0.0032 | +0.62 |
| 64 | 0.8444 | 1.7471 | +0.0005 | 0.0024 | +0.21 |
| 256 | 0.4258 | 1.5618 | +0.0010 | 0.0022 | +0.48 |
| 1024 | 0.2148 | 1.5128 | -0.0023 | 0.0021 | -1.10 |

**Reading (c).**
- The sale is fair, so the mean is zero under both dynamics (no Heston row resolved; largest |z| 1.10).
- Risk roughly doubles at n = 64 (K = 100: 1.7466 against 0.8437) and, unlike GBM, does not go away with more rebalancing: 1.5128 at n = 1024 where GBM is at 0.2148. A delta hedge in the stock cannot remove variance risk; the floor is the vega exposure.
- Skew: the Heston P&L is skewed to the left at every strike (-1.331, -0.817, -0.536 against -0.271, -0.194, -0.242 for GBM). With rho = -0.7 a falling spot comes with rising variance, and the seller is short gamma exactly when gamma costs most. The median is above the mean for K = 90 and K = 100 (+0.301, +0.175): many small gains, occasional large losses.
- Tails: the 1% quantile is -4.835 to -5.249 under Heston against -2.121 to -2.297 under GBM. In units of its own standard deviation the picture is less uniform: excess kurtosis is clearly higher only for K = 90 (3.98 against 2.40); for K = 110 it is the same (2.17 against 2.14). No standard errors were computed for skew and kurtosis, so read them to one figure. Note that GBM itself has excess kurtosis near 2 at n = 64: discrete hedging error is already non-normal.
- Caveat: one QE-M step per rebalance, so n = 16 also means a 16-step discretisation of the model. The Heston means not moving from zero at any n says the scheme's bias is below these error bars.

## (d) Transaction costs

GBM, realised = implied = 0.2, K = 110, premium 5.2934. A rebalance of x shares costs k S |x|; the setup trade and the unwind at expiry are free.

**k = 0.0005.** Sold and hedged at 0.2. `predicted mean` is -sqrt(8/pi) k sigma / sqrt(dt) x mean of the gamma-dollar sum.

| n | mean P&L | SE | predicted mean | std | RMS = sqrt(mean^2 + std^2) | mean / premium |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | -0.0330 | 0.0047 | -0.0320 | 3.3741 | 3.3743 | -0.0062 |
| 16 | -0.0596 | 0.0024 | -0.0639 | 1.7571 | 1.7581 | -0.0113 |
| 64 | -0.1265 | 0.0013 | -0.1280 | 0.9065 | 0.9153 | -0.0239 |
| 256 | -0.2545 | 0.0007 | -0.2559 | 0.4729 | 0.5371 | -0.0481 |
| 1024 | -0.5121 | 0.0004 | -0.5117 | 0.3254 | 0.6067 | -0.0967 |
| 4096 | -1.0238 | 0.0006 | -1.0238 | 0.4676 | 1.1256 | -0.1934 |

Leland: sold and hedged at sigma_L = sigma sqrt(1 + sqrt(8/pi) k / (sigma sqrt(dt))).

| n | sigma_L | premium at sigma_L | mean P&L | SE | z | verdict (5 SE) | std | mean / premium |
|---:|---:|---:|---:|---:|---:|---|---:|---:|
| 4 | 0.2008 | 5.3244 | +0.0068 | 0.0047 | +1.46 | not resolved | 3.3791 | +0.0013 |
| 16 | 0.2016 | 5.3552 | +0.0042 | 0.0024 | +1.73 | not resolved | 1.7578 | +0.0008 |
| 64 | 0.2032 | 5.4166 | +0.0027 | 0.0012 | +2.13 | not resolved | 0.9036 | +0.0005 |
| 256 | 0.2063 | 5.5381 | +0.0015 | 0.0006 | +2.42 | not resolved | 0.4601 | +0.0003 |
| 1024 | 0.2124 | 5.7762 | -0.0005 | 0.0003 | -1.49 | not resolved | 0.2339 | -0.0001 |
| 4096 | 0.2241 | 6.2346 | +0.0001 | 0.0002 | +0.50 | not resolved | 0.1202 | +0.0000 |

**k = 0.002.** Sold and hedged at 0.2. `predicted mean` is -sqrt(8/pi) k sigma / sqrt(dt) x mean of the gamma-dollar sum.

| n | mean P&L | SE | predicted mean | std | RMS = sqrt(mean^2 + std^2) | mean / premium |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | -0.1099 | 0.0047 | -0.1279 | 3.3908 | 3.3925 | -0.0208 |
| 16 | -0.2438 | 0.0025 | -0.2556 | 1.7771 | 1.7938 | -0.0461 |
| 64 | -0.5077 | 0.0013 | -0.5120 | 0.9483 | 1.0756 | -0.0959 |
| 256 | -1.0213 | 0.0009 | -1.0236 | 0.6544 | 1.2130 | -0.1929 |
| 1024 | -2.0469 | 0.0013 | -2.0466 | 0.9371 | 2.2512 | -0.3867 |
| 4096 | -4.0953 | 0.0025 | -4.0952 | 1.8125 | 4.4785 | -0.7737 |

Leland: sold and hedged at sigma_L = sigma sqrt(1 + sqrt(8/pi) k / (sigma sqrt(dt))).

| n | sigma_L | premium at sigma_L | mean P&L | SE | z | verdict (5 SE) | std | mean / premium |
|---:|---:|---:|---:|---:|---:|---|---:|---:|
| 4 | 0.2032 | 5.4166 | +0.0257 | 0.0047 | +5.49 | resolved | 3.3945 | +0.0049 |
| 16 | 0.2063 | 5.5381 | +0.0114 | 0.0025 | +4.66 | not resolved | 1.7748 | +0.0022 |
| 64 | 0.2124 | 5.7762 | +0.0050 | 0.0013 | +3.89 | not resolved | 0.9211 | +0.0009 |
| 256 | 0.2241 | 6.2346 | +0.0019 | 0.0007 | +2.83 | not resolved | 0.4781 | +0.0004 |
| 1024 | 0.2458 | 7.0905 | -0.0010 | 0.0003 | -2.98 | not resolved | 0.2524 | -0.0002 |
| 4096 | 0.2843 | 8.6173 | -0.0007 | 0.0002 | -3.86 | not resolved | 0.1393 | -0.0001 |

**Reading (d).**
- Cost grows like sqrt(n): each fourfold increase in n doubles the mean loss (k = 0.002: -0.5077, -1.0213, -2.0469, -4.0953 from n = 64 to 4096). A rebalance trades about Gamma S sigma sqrt(dt) |Z| shares, so the cost per step falls like sqrt(dt) while the number of steps grows like 1/dt. The first-order formula built from the measured gamma-dollar sum predicts the mean to the third decimal at large n (-4.0952 against -4.0953) and overstates it at small n (-0.1279 against -0.1099 at n = 4).
- The tradeoff: hedging error falls like 1/sqrt(n), cost rises like sqrt(n), so the root-mean-square P&L has a minimum. On this grid it is at n = 256 for k = 0.0005 (0.5371) and at n = 64 for k = 0.002 (1.0756). Four times the cost moves the best frequency down by about four, as a/n + b k^2 n predicts. At n = 4096 with k = 0.002 the mean loss is 77% of the premium.
- The standard deviation itself turns up at large n (k = 0.002: 0.6544 at n = 256, 1.8125 at n = 4096). The cost is random too: it is proportional to the path's gamma, so it is large on paths that stay near the strike.
- Leland: selling and hedging at sigma_L removes the mean loss to within these error bars at most n. Of 12 rows one is resolved from zero (n = 4, k = 0.002: +0.0257, z = +5.49), and for k = 0.002 the z values drift from positive at small n to negative at large n (+4.66 down to -3.86), so there is a small remaining bias that these runs only bound. In size it is at most 0.5% of the premium, against losses of 2% to 77% of the premium without the adjustment at k = 0.002.
- With the adjustment the standard deviation keeps falling with n (0.1393 at n = 4096 for k = 0.002), because hedging at sigma_L makes the gamma income track the cost path by path. But the price is the premium: 8.6173 at n = 4096 against 5.2934. As n grows sigma_L grows without bound and the "hedge" turns into charging the buyer for the stock. Leland fixes the mean; it does not make frequent rebalancing free.
- Not charged: the setup trade and the unwind at expiry. Both are independent of n.

## Samples

`docs/results/hedging_pnl.csv`: the first 768 scenarios of selected rows. Columns `experiment, label, n, pnl, gamma, theta, carry, delta, cost, residual, gamma_dollar`. `pnl = gamma + theta + carry + delta + cost + residual`; `gamma_dollar` is the sum of e^{r(T-t)} 1/2 Gamma S^2 dt.

| experiment | label | n |
|---|---|---|
| a | `gbm_K110` | 16, 256 |
| b | `real25_hedge_implied`, `real25_hedge_realised`, `real15_hedge_implied`, `real15_hedge_realised` | 256 |
| c | `gbm_K100`, `heston_K90`, `heston_K100`, `heston_K110` | 64 |
| d | `k0.002` | 16, 1024 |
| d | `k0.002_leland` | 1024 |

To reproduce: `build\msvc-release\hedging_study.exe` from the repo root (`--quick` for 1/16 of the scenarios).
