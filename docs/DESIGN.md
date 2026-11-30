# Design notes

Each part of the project records its decisions here. Format per decision: the choice, the alternatives, the tradeoff, and a likely interview question with a short answer.

---

# Core engine (2026-11-16)

## 0. Map of the code

```
NormalSource ──z──▶ Model.step ──state──▶ PathBlock ──PathView──▶ Payoff ──samples──▶ BlockStats
(PhiloxNormal)      (Gbm)                 (SoA scratch)           (EuropeanCall…)        │
                                                                                         ▼
       run_blocks: workers claim block indices, slot b gets block b's stats ──▶ pairwise_reduce ──▶ McResult
```

| File | What it holds |
|---|---|
| `rng/philox.hpp` | `philox4x32_10(counter, key)`, `to_open_unit` |
| `rng/inverse_normal.hpp` | `inverse_normal_cdf` (Wichura AS 241) |
| `rng/normal_source.hpp` | `NormalSource` concept, `PhiloxNormal` |
| `models/model.hpp`, `models/gbm.hpp` | `Model` concept, `Gbm` |
| `payoffs/payoff.hpp` | `Payoff` concept, `PathView` |
| `payoffs/european.hpp` | `EuropeanCall`, `EuropeanPut`, `Forward` (static dispatch) |
| `payoffs/virtual_payoff.hpp` | `IPayoff`, `VirtualPayoff` adapter, per-path and per-block virtual payoffs |
| `engine/path_block.hpp` | `PathBlock`: one worker's scratch memory |
| `engine/path_generator.hpp` | `generate_paths`: normals → model steps → spots, for one block |
| `engine/accumulator.hpp` | `BlockStats`, `pairwise_reduce` |
| `engine/run_blocks.hpp` | `run_blocks`: the deterministic block scheduler |
| `engine/mc_engine.hpp` | `McConfig`, `McResult`, `price(model, payoff, maturity, cfg)` |
| `analytic/black_scholes.hpp` | price and Greeks, `normal_cdf` |
| `util/rows.hpp`, `util/aligned_buffer.hpp` | SoA view, aligned allocation |

## 1. Architecture: five small pieces behind concepts

**Choice.** The engine is a function template `price<Model M, Payoff P>`. It is built from three reusable parts that know nothing about pricing: `generate_paths` (one block of paths), `run_blocks` (run any per-block function on all blocks, results in block order) and `pairwise_reduce` (combine per-block results in a fixed tree). Models and payoffs operate on a whole block of paths per call, not one path.

**Alternatives.** (a) A classic object-oriented design: `Model`, `Payoff`, `Engine` base classes, one virtual call per path per step. (b) One monolithic templated loop with everything inlined by hand.

**Tradeoff.** Block-level interfaces cost a little generality (a payoff sees arrays, not a single path object) but make the inner loops plain loops over contiguous doubles, and make the dispatch mechanism (static or virtual) nearly irrelevant to speed. Splitting out `run_blocks` and `generate_paths` means more files, but later features reuse them instead of editing the engine.

**How later features plug in.**

| Feature | Where it goes | Core change |
|---|---|---|
| Antithetic variates | New block function: evaluate the payoff on `z` and on `−z`, average each pair, then accumulate. Needs a `NormalSource` wrapper or a negated second pass in a variant of `generate_paths`. | none |
| Control variates | New stats type with Σy, Σy², Σxy and its own `merge`; `run_blocks<CvStats>` + `pairwise_reduce` work unchanged. | none |
| Pathwise / likelihood-ratio Greeks | Payoff-like functionals that write extra sample columns; one `BlockStats` per column. | none |
| Bump-and-revalue Greeks | Call `price` twice with the same seed. Path *i* gets the same normals in both runs, so common random numbers are automatic. | none |
| Asian, barrier | Payoff returns `requires_path() == true` and reads `PathView::at(t)`. | none |
| Heston | New `Model` with `n_factors = 2`, `n_state = 2`. | none |
| Hedging simulator | Uses `generate_paths` and `run_blocks` directly. | none |
| pybind11 | A non-template wrapper around `price` using `VirtualPayoff`; `PathBlock` rows are contiguous doubles that NumPy can view. | none |
| Sobol | New `NormalSource`; `generate_paths` is already templated on it, `price` needs a source parameter. | done: `price(model, payoff, T, cfg, source)` (see C5) |

**Interview question.** *Why template the engine on the model and payoff instead of using base classes?*
The compiler sees the concrete types, so it can inline the payoff and model step into the block loops and vectorise them. I still have a virtual interface (`IPayoff`) for the Python bindings, but it plugs in through an adapter that satisfies the same concept, so there is one engine code path. And because the interface is per block, not per path, even the virtual version makes one indirect call per 1024 paths.

## 2. RNG: Philox4x32-10, addressed by (path, dimension)

**Choice.** A hand-written Philox4x32-10 (Salmon et al., SC'11; standardised as `std::philox4x32` in C++26). It is a keyed bijection `output = f(counter, key)` with no state. Mapping:

- key = the 64-bit seed
- counter = (path index low 32 bits, path index high 32 bits, dimension / 2, stream tag)
- one call returns 128 bits = two uniforms = two normals, for dimensions 2k and 2k+1
- dimension = step × n_factors + factor

So the normal for (seed, path, dimension) is a pure function. No thread, block, or draw order is involved, which is the whole reason results are bitwise identical across thread counts.

**Alternatives.**
- `std::mt19937(seed + thread_id)`: wrong for three reasons. The answer changes when the thread count changes, and even at a fixed thread count it changes with which thread happens to pick up which paths. Nothing guarantees streams from adjacent seeds are independent or non-overlapping (MT's seeding expands a 32-bit seed through a simple recurrence). And each generator carries 2.5 KB of state.
- Jump-ahead generators (PCG streams, xoshiro `jump()`, MT jump polynomials): these can be made correct by giving each block its own sub-stream. But they are stateful and sequential within a stream, so you cannot ask for "path 1,234,567, step 40" without generating everything before it.
- One stream per path block (what PLAN.md sketched): also reproducible across threads, but the draws then depend on the block size. Keying by path removes that dependence at no cost.

**Tradeoff.** Philox costs more per output than xoshiro or PCG (10 rounds of two 32×32 multiplies per 128 bits). In exchange: no state, random access, free common random numbers for Greeks, and the same (index, dimension) addressing that Sobol uses. Relative cost against the inverse CDF and `exp` is a question for the benchmark suite (`bench/bench_rng.cpp`).

**Verification.** `tests/test_philox.cpp` checks the three `philox4x32 10` known-answer vectors from Random123's `kat_vectors` file and the C++26 check value (10000th output of a default-constructed `std::philox4x32` is 1955073260).

**Interview question.** *How do you get the same price on 1 thread and 64 threads?*
Two things have to be independent of the thread count: the random numbers and the order of floating-point additions. I use a counter-based generator, so each path's normals are a pure function of (seed, path index, dimension). Then I sum per fixed-size block and combine the block sums in a fixed tree. Threads only decide who computes which block, and that leaves no trace in the result.

**Follow-up.** *What's wrong with `mt19937(seed + thread_id)`?*
The estimate becomes a function of the thread count and the scheduler, so a run cannot be reproduced on another machine or even reliably on the same one. There is also no guarantee that streams seeded with consecutive integers are statistically independent.

## 3. Bits to uniforms: 52 bits, centred, never 0 or 1

**Choice.** `u = (m + 0.5) · 2⁻⁵²` where `m` is the top 52 bits of a 64-bit word.

**Alternatives.** The common `m · 2⁻⁵³` with 53 bits gives `[0, 1)` and can return exactly 0, where the inverse normal CDF is −∞. My first version used `(m + 0.5) · 2⁻⁵³` with 53 bits.

**Tradeoff.** The 53-bit centred version is wrong, and the tests caught it: `m + 0.5` needs 54 significant bits when `m ≥ 2⁵²`, so it rounds, and the largest `m` rounds up to give `u = 1.0` exactly (an infinite normal with probability 2⁻⁵³ per draw, which a billion-path run would hit about once in ten million runs, i.e. a bug you would never reproduce). With 52 bits `m + 0.5` is exact, `u` lies in `[2⁻⁵³, 1 − 2⁻⁵³]`, and both `u` and `1 − u` are exactly representable. The cost is one bit of resolution, which is far below anything a Monte Carlo estimate can see.

**Interview question.** *How do you turn random bits into a uniform double?*
Take the top bits (the high bits of most generators are the best ones), scale by a power of two so the conversion is exact, and offset by half a bin so 0 and 1 are excluded. The number of bits has to leave room for the half-bin offset in the 53-bit mantissa, which is why I use 52.

## 4. Normals: inverse CDF, Wichura AS 241

**Choice.** `z = Φ⁻¹(u)` with Wichura's AS 241 (PPND16), about 1e-16 relative accuracy.

**Alternatives.**
- Box-Muller: exact, but it maps two uniforms to two normals through `log`, `sqrt`, `sin`, `cos`. It is not monotone in either input, and it mixes two dimensions, which destroys the low-discrepancy structure of Sobol points.
- Ziggurat / Marsaglia polar: rejection methods. Fast, but they consume a random number of uniforms per normal, which breaks the fixed (path, dimension) addressing and cannot be used with QMC at all.
- Acklam's approximation: simpler, but only about 1e-9 relative accuracy unless followed by a Newton/Halley refinement step using `erfc`.

**Tradeoff.** AS 241 is three rational functions with 16 coefficients each, so it is longer than Box-Muller. In the central region (|u − 0.5| ≤ 0.425, which is 85% of draws) it is polynomial arithmetic only; the tails need one `log` and one `sqrt`. The branch makes the loop harder to vectorise; the benchmark suite can measure whether that matters.

**Properties the tests check.** Round trip `Φ(Φ⁻¹(p)) = p` for p from 1e-300 to 0.999 within a few ulps of x (this validates every coefficient in all three branches against an independent `erfc`-based CDF). Exact oddness `Φ⁻¹(1 − u) = −Φ⁻¹(u)`, which antithetic sampling will rely on.

**Interview question.** *Why inverse CDF instead of Box-Muller?*
Inverse CDF is monotone and uses exactly one uniform per normal. That is required for quasi-Monte Carlo, where each coordinate of a Sobol point must map to one normal without mixing coordinates, and it makes antithetic sampling exact (`1 − u` gives `−z`). Box-Muller is fine for plain pseudo-random Monte Carlo but would have to be replaced when QMC arrives.

## 5. Memory layout: per-worker structure-of-arrays blocks

**Choice.** Each worker constructs one `PathBlock` before it starts and reuses it for every block it processes. It holds 64-byte-aligned arrays: `z` (n_factors rows), `carry` (1 row), `state` (n_state rows), `spot` (1 row, or n_steps + 1 rows for path-dependent payoffs), `samples` (1 row). A row is one quantity for all paths in the block, stored contiguously. Default block size is 1024 paths. Nothing is allocated inside the block loop.

**Alternatives.** Array-of-structures (`struct Path { double logS, z, payoff; }`); a `std::vector<double>` per path; allocating scratch per block.

**Tradeoff.** With SoA every inner loop (`x[i] += drift + diffusion * z[i]`, `out[i] = exp(x[i])`, `out[i] = max(s[i] − K, 0)`) is a unit-stride loop over doubles, which is the shape auto-vectorisers handle. AoS would interleave unrelated fields in each cache line. The block size trades cache footprint against per-block overhead: at 1024 the European working set is 5 arrays × 8 KB = 40 KB (L1/L2), and a 252-step path-dependent block is about 2 MB (L2/L3). 1024 is a reasoned default, not a tuned one; `bench/bench_layout.cpp` is where to sweep it.

**Detail: the `carry` row.** One Philox call yields the normals for dimensions 2k and 2k+1. With one factor per step, those belong to two consecutive steps, so the second half waits in `carry` for the next step instead of being recomputed or thrown away. The last dimension of a run with an odd dimension count uses `fill` (one normal) so no unused inverse CDF is computed.

**Interview question.** *Why structure-of-arrays?*
The hot loops each touch one or two quantities for every path. SoA puts those in contiguous arrays, so every cache line fetched is fully used and the compiler can vectorise the loop. With AoS the same loop would stride over fields it does not need.

## 6. Parallelism and deterministic reduction

**Choice.** `run_blocks` cuts the run into fixed blocks: block *b* is paths `[b·B, min((b+1)·B, N))`. `std::jthread` workers take block indices from an atomic counter (`fetch_add`, relaxed) and write block *b*'s `BlockStats` into slot *b* of a preallocated vector. After the workers join, `pairwise_reduce` combines the slots in a binary tree whose shape depends only on the number of blocks. Within a block, values are summed in path order.

**Why summation order matters.** Floating-point addition is not associative: `(a + b) + c` and `a + (b + c)` can differ in the last bit. If each thread summed "its" paths and the thread sums were then added, the grouping would depend on the thread count and on scheduling, and so would the last bits of the price. That is enough to break bitwise regression tests, and bump-and-revalue Greeks divide a price difference by a small bump, which amplifies that noise.

**Alternatives.**
- Static partition (thread *t* gets a contiguous range) with per-thread sums: fast and simple, not reproducible across thread counts.
- A thread pool: avoids re-spawning threads per run. Spawn cost is microseconds against runs of milliseconds or more, so I did not build one. Worth revisiting if a later feature makes thousands of tiny runs.
- Neumaier (improved Kahan) compensated summation: more accurate than pairwise, but it does not by itself fix the ordering problem; you still need a fixed order. Pairwise needs no extra state, its tree maps directly onto the blocks, and its rounding error grows like O(log n) instead of O(n) for a running sum.
- OpenMP `parallel for reduction`: reduction order is unspecified, so not reproducible.

**Tradeoff.** Storing one `BlockStats` (24 bytes) per block costs memory proportional to N / B: 24 MB for a billion paths at B = 1024. Dynamic scheduling through one atomic means a shared cache line is touched once per block, which is negligible against the ~1024 paths of work per block.

**Honest note on accuracy.** For Monte Carlo the rounding error of even a naive sum is orders of magnitude below the statistical error. The fixed tree is there for determinism, not accuracy.

**What is guaranteed.** For fixed (seed, n_paths, n_steps, block_size) and one binary: bitwise identical price and standard error for any thread count (tested at 1, 2, 4, 8). Changing the block size changes only summation rounding (tested: relative difference < 1e-12), never the draws. Different compilers or math libraries may differ in the last bits because `exp` and `log` are not correctly rounded everywhere.

**Shortcut to fix later** *(fixed, see C4)*. An exception inside a worker thread calls `std::terminate`. The only realistic source is `bad_alloc` when a worker allocates its `PathBlock`. It can be forwarded with `std::exception_ptr`.

**Interview question.** *Why can a parallel sum give different answers on different runs?*
Because floating-point addition is not associative and a naive parallel reduction groups the terms by thread. I fix the grouping: sums are formed per fixed-size block, and block sums are combined in a tree that depends only on the block count. Which thread computed which block does not matter.

## 7. Payoff dispatch: one concept, three ways to satisfy it

**Choice.** The engine requires the `Payoff` concept: `requires_path()` and `operator()(PathView, span<double> out)` for a whole block. Three implementations of the same call payoff exist:

1. `EuropeanCall`: a plain struct, statically dispatched and inlined.
2. `VirtualCall`: derives from `IPayoff`, overrides `value(double)`. The base-class `evaluate_block` loops over paths making one virtual call each.
3. `VirtualBlockCall`: overrides `evaluate_block` itself, so there is one virtual call per block with the loop inside.

`VirtualPayoff` adapts any `IPayoff` to the concept, so 2 and 3 go through exactly the same engine code as 1. A test checks all three give bitwise identical prices, so a benchmark compares only the dispatch mechanism.

**Alternatives.** CRTP (same effect as the concept, noisier syntax); `std::function` (type-erased, per-call overhead similar to virtual plus possible allocation); `std::variant` + `std::visit` (closed set of payoffs).

**Tradeoff.** Templates mean the engine is instantiated per (model, payoff) pair: more compile time and code size, and payoffs must be known at compile time. Virtual dispatch allows runtime-chosen payoffs (needed for Python) at the cost of an indirect call and, more importantly, the loss of inlining and vectorisation when the call is per path.

**Not measured yet.** I expect the gap to be small for European payoffs because the RNG, inverse CDF and `exp` dominate the per-path cost, and I expect per-block virtual to be indistinguishable from static. Those are predictions; `bench/bench_dispatch.cpp` measures them.

**Interview question.** *Virtual functions versus templates: what does the virtual call actually cost?*
The indirect branch itself is cheap when it is well predicted. The real cost is that the compiler cannot inline through it, so a per-element virtual call blocks vectorisation of the surrounding loop. If you move the loop inside the virtual function, one call per batch, the overhead is amortised away. That is why my interface is per block, and why I benchmark per-path virtual, per-block virtual, and static separately.

## 8. GBM: exact log-space stepping

**Choice.** State is `log S`. Each step does `log S += (r − q − σ²/2)·dt + σ·√dt·Z`; `exp` is applied only when a spot observation is needed (once for terminal-only payoffs).

**Alternatives.** Euler on S (`S += (r−q)·S·dt + σ·S·√dt·Z`) or Milstein.

**Tradeoff.** The log-space update is the exact solution of the SDE, so there is no discretisation bias for any step size and one step suffices for European payoffs. Euler has O(dt) weak error and can produce negative prices. Multi-step is implemented now because path-dependent payoffs need the intermediate observations; a test checks 1, 2, 3, 16 and 63 steps all agree with Black-Scholes.

A dividend yield `q` is included in `Gbm` and Black-Scholes. This went beyond the original scope; it costs one subtraction and avoids an API change later.

**Interview question.** *Why is there a −σ²/2 in the drift?*
Itô's lemma applied to log S: `d(log S) = (μ − σ²/2) dt + σ dW`. The second-derivative term of the log contributes −σ²/2. Equivalently, E[exp(σW)] = exp(σ²T/2), so without the correction the expected stock price would grow faster than the risk-free rate and discounted prices would not be martingales.

## 9. Floating-point flags

**Choice.** `-ffp-contract=off` on GCC/Clang, `/fp:precise` on MSVC, and never `-ffast-math` / `/fp:fast`.

**Alternatives.** Default GCC settings allow fusing `a*b + c` into an FMA instruction when the target supports it; `-ffast-math` additionally allows reassociation.

**Tradeoff.** Fast-math would let the compiler reorder the sums, which defeats section 6 outright. FMA contraction is deterministic for a given binary, but whether a particular expression is fused can differ between the vectorised body of a loop and its scalar remainder, or between compilers, so turning it off removes one source of cross-build differences. The cost is some speed in the polynomial evaluation of the inverse CDF. Not measured.

**Interview question.** *Why not `-ffast-math`? It's free speed.*
It permits the compiler to treat floating-point addition as associative and to assume no NaNs or infinities. Reassociation changes results from build to build and makes compensated or ordered summation meaningless. I keep strict IEEE semantics and get speed from layout and vectorisable loops instead.

## 10. The estimator and its error bar

**Choice.** Price = `e^{−rT} · mean(payoff)`. Standard error = `e^{−rT} · s / √N` with the unbiased sample variance `s² = (Σx² − (Σx)²/N) / (N − 1)`. 95% CI = price ± 1.96 standard errors. Per-block statistics are (n, Σx, Σx²).

**Alternatives.** Welford's online mean/variance update with Chan's formula for merging blocks.

**Tradeoff.** Σx² − (Σx)²/N suffers cancellation when the standard deviation is tiny relative to the mean. For option payoffs the two are the same order of magnitude, so the loss is a few bits out of 53, and sums are trivially mergeable. Welford is more robust but needs a division per sample and a more complicated merge. If the variance comes out slightly negative (all payoffs identical), it is clamped to zero. A NaN sum is not clamped: it throws (R2).

**Limitation found by the tests.** The CLT error bar is only meaningful when enough paths finish in the money. For the K = 80, T = 0.25, σ = 10% put, about 0.02 of 200,000 paths are expected to pay; the MC price is 0 with standard error 0 while the true price is 2e-6. The grid test therefore applies the 4-standard-error check only where at least 100 in-the-money paths are expected, and requires that at least 50 of the 54 grid points qualify. Pricing such options properly needs importance sampling.

**Interview question.** *Your Monte Carlo price has a standard error of zero. Is it exact?*
No. It means no sampled path had a non-zero payoff, so the sample variance is zero. The CLT confidence interval assumes the sample variance is a good estimate of the true variance, which fails for rare-event payoffs. The fix is importance sampling: shift the drift so paths land in the money and reweight by the likelihood ratio.

## 11. Black-Scholes reference

**Choice.** `Φ(x) = ½·erfc(−x/√2)`. One formula for calls and puts using a sign (`+1` call, `−1` put). Degenerate inputs (T ≤ 0 or σ ≤ 0) return the discounted intrinsic value of the forward. Vega is per 1.00 of vol, theta per year.

**Alternatives.** `Φ(x) = ½·(1 + erf(x/√2))`; polynomial approximations such as Abramowitz-Stegun 26.2.17 (about 1e-7 accuracy).

**Tradeoff.** The `1 + erf` form cancels catastrophically for x < −6 or so and returns exactly 0 by x = −9, so deep out-of-the-money prices lose all relative accuracy. `erfc` keeps full relative accuracy in the lower tail; the test checks Φ(−10) = 7.62e-24 to 1e-13 relative. The reference has to be much more accurate than the Monte Carlo it validates, otherwise test failures are ambiguous.

**Verification.** Textbook prices; put-call parity to 1e-11; every Greek against a central finite difference of the price.

**Interview question.** *How would you compute N(x) for x = −10?*
Not as `0.5 * (1 + erf(x / sqrt(2)))`: `erf` returns a value within one ulp of −1 there, so the sum is zero or garbage. Use `0.5 * erfc(-x / sqrt(2))`, because `erfc` is computed directly for large arguments and keeps full relative precision.

---

# Build system, tests, CI (2026-11-16)

Numbered C1, C2, … so they don't collide with the core engine's sections.

## C1. CMake: what is a usage requirement and what is not

**Choice.** `mcp` is an `INTERFACE` library (alias `mcp::mcp`) carrying the include path, C++20, `Threads::Threads` and the floating-point flags (`-ffp-contract=off` / `/fp:precise`). Warnings live on a separate `mcp_warnings` interface target that only this project's own executables link. `mcp_cli`, `mcp_tests`, `mcp_bench` and the Python module are switched by `MCP_BUILD_CLI/TESTS/BENCH/PYTHON`. `MCP_WARNINGS_AS_ERRORS` (off by default, on in CI) adds `/WX` or `-Werror`. Configure fails unless `CMAKE_SIZEOF_VOID_P == 8`.

**Alternatives.** (a) Warnings on `mcp` itself, as before: they would leak to anyone who links the library, and `-Werror` would then break a consumer's build on a newer compiler. (b) The global `CMAKE_CXX_FLAGS`: these also hit Catch2 and Google Benchmark, which we don't own. (c) CMake's own `CMAKE_COMPILE_WARNING_AS_ERROR` (3.24): it also applies to the FetchContent targets.

**Why the FP flags are different.** Bitwise reproducibility (C7) is part of what the library promises, and since the library is header-only, the code is compiled inside the consumer's translation units. So the flags have to travel with the headers, which is exactly what `INTERFACE` compile options do.

**Why x64 only.** The first MSVC build accidentally used the x86 toolchain. There `size_t` is 32 bits, which raised C4244 in `mcp_cli` (`--steps`, `--block` parsed with `stoull`, now cast explicitly) and would cap `n_steps`/`block_size` at 2^32. Nothing in the project needs 32-bit, so configure now refuses it, and the MSVC presets ask for an x64 environment (`"architecture": {"value": "x64", "strategy": "external"}`).

**Interview question.** *What's the difference between PUBLIC, PRIVATE and INTERFACE in `target_link_libraries`?*
PRIVATE is used to build this target only. INTERFACE is used only by targets that link this one. PUBLIC is both. A header-only library has nothing to build, so everything about it is INTERFACE. Warnings are a property of how I build my code, not of my API, so they don't belong in its usage requirements.

## C2. Dependencies: FetchContent pinned by URL + SHA256

**Choice.** Catch2 v3.7.1 and Google Benchmark v1.9.1 come from GitHub release tarballs pinned by SHA256, declared `SYSTEM` so their headers don't trigger our `-Wconversion`/`/W4`.

**Alternatives.** A git tag (`GIT_TAG v3.7.1`, what the first version used): tags can be moved, it needs a git clone, and it is slower. A commit hash pins as well as SHA256 does but still clones. vcpkg/Conan: more machinery than two dependencies justify, and PLAN.md says FetchContent.

**Tradeoff.** If GitHub ever regenerated a tarball the hash check would fail loudly. That is the failure mode we want.

## C3. Tests: CTest discovery, `[slow]`, and the regression pins

**CTest.** `catch_discover_tests(... DISCOVERY_MODE PRE_TEST)` registers every `TEST_CASE` as its own CTest test. A failure then names the test case, and `ctest -j` runs them in parallel. Discovery runs twice with disjoint specs (`~[slow]`, and `[slow]` with `PROPERTIES LABELS slow`), so `ctest -LE slow` is the quick run. Catch2 3.7.1's discovery script has no tags-to-labels option. PRE_TEST lists the tests when ctest starts rather than as a post-build step, so a build never fails because the test binary crashed while listing (useful under sanitizers).

**`[slow]`.** These are the four statistical tests that run millions of paths: the BS grid, multi-step GBM, put-call parity, and stream correlation. In Release (GCC 13, `-O3`) they took 0.34, 0.14, 0.12 and 0.15 s, and together they are most of the suite's time. The thread-count reproducibility test (0.18 s) is not tagged, because it is the one ThreadSanitizer most needs to see.

**Regression pins (`tests/test_regression.cpp`).** The test pins the exact bits of the price and standard error for three configurations at 1 and 3 threads: a one-step call, a seven-step put (odd step count, so the carried half of each Philox pair is used, plus a short last block), and a two-step forward (seed above 2^32, block size 64). There is also a check that passing `PhiloxNormal(seed)` explicitly gives the same bits as the default. The statistical tests can't see a change to the RNG, the dimension numbering, the block decomposition or the reduction order, because the answer stays within 4 standard errors. The pins see it at once. The values were captured from the original engine *before* any change in this section, so passing them also proves C4–C6 changed no output.

**Why one value has two pins.** GCC 13 and Clang 18 on glibc agree on every bit, at -O0 and -O3. MSVC (UCRT) agrees on all three prices but differs by **2 ulps** on the seven-step put's standard error (`0x3facd467ada7394e` on glibc, `0x3facd467ada73950` on MSVC). That was measured, not assumed. The test pins both values, keyed on `_MSC_VER`. See C7.

**Interview question.** *Your MC tests are statistical. How do you notice an unintended change that keeps the answer statistically right?*
With a golden-value test. With a fixed seed the output is a deterministic function of the code, so I pin the exact bits. Any change to the random stream or the summation order flips them, even when the price only moves by 1e-15. When a change is intentional I update the pins and record why.

## C4. Worker exceptions: `exception_ptr` per worker

**Choice.** Each worker's body (scratch allocation included) runs inside `try { … } catch (...)`, which stores `std::current_exception()` in that worker's own slot and sets the block counter to `n_blocks`, so the other workers stop after their current block. Once every `jthread` has joined, the exception of the lowest-numbered failed worker is rethrown on the caller's thread, with its original type. Tested with a payoff that throws on the 1st and the 51st block (1 and 4 threads; the run stops early), plus one that throws on every block (8 threads).

**Alternatives.** (a) Letting it escape, which was the original behaviour: an exception leaving a thread function calls `std::terminate`. (b) One shared `exception_ptr` behind a mutex or `std::once_flag`: it saves a few bytes, but needs a lock. Per-worker slots need no synchronisation of their own, because `join()` already orders the writes before the read. (c) `std::async`/futures: they forward exceptions automatically, but they would replace the scheduler for a feature that is only an error path.

**Which exception wins.** When several workers fail, the lowest worker index wins. Which worker hit the bad block depends on scheduling anyway, so no rule here is fully deterministic. The lowest index is simple and doesn't need a timestamp.

**Interview question.** *What happens if a `std::thread` function throws?*
`std::terminate`, because there is nowhere for the exception to go. You catch it in the thread, store it as an `exception_ptr`, join, and `rethrow_exception` on the thread that can handle it. That is how `std::async` works under the hood.

## C5. The normal source is a parameter of `price()`

**Choice.** The core overload is `price(model, payoff, T, cfg, const S& normals)` with `S` constrained by `rng::NormalSource`. The old four-argument `price(model, payoff, T, cfg)` remains and forwards `rng::PhiloxNormal(cfg.seed)`, so Philox is the default and no caller changed. The five-argument form ignores `cfg.seed`, because the source carries its own seed (or, for Sobol, its scramble).

**Alternatives.** A defaulted template parameter `template <…, class S = PhiloxNormal>` with the engine doing `S(cfg.seed)`. That forces every source to be constructible from just a seed. A Sobol source also needs a dimension count and direction numbers, so it would not fit. Passing the object costs nothing and fits any source.

**No behaviour change.** Verified bitwise by the regression pins (C3).

## C6. Observation 0 is S0 exactly

**Bug fixed.** With full-path storage, observation 0 was computed as `spot(init(state))`, i.e. `exp(log(S0))`. For most spot values that round trip is not exact: in a glibc scan of S0 = 1.0, 1.1, …, 199.9, 1482 of 1990 values changed, 3.7 among them. Any payoff that reads S(0), for example an Asian average that includes it or a barrier checked at t = 0, would have seen a value one ulp off. The `Model` concept now requires `spot0`, and `generate_paths` writes it directly. European prices are unchanged because they only read the terminal value. The full-path test now uses S0 = 3.7 and compares exactly.

## C7. Reproducibility: what is and is not promised

**Promised.** For one binary and fixed (seed, n_paths, n_steps, block_size): bitwise-identical price and standard error at any thread count, on every run. That is the core engine's fixed block decomposition and fixed reduction tree, and it is tested at 1/2/4/8 threads and by the regression pins.

**Not promised: identical bits across compilers or platforms.** Two things can differ:
1. **FMA contraction.** By default, GCC (and Clang in some modes) may compile `a*b + c` into one fused multiply-add, which rounds once instead of twice. Whether it does depends on the target ISA (`-march`), the optimisation level, and even whether a loop iteration runs in the vectorised body or the scalar remainder. `-ffp-contract=off` (GCC/Clang) and `/fp:precise` (MSVC) forbid it, so the arithmetic we write is the arithmetic that runs. This removes the compiler-side differences.
2. **The math library.** `std::exp` and `std::log` come from the platform's libm. IEEE 754 requires `sqrt` to be correctly rounded, but not `exp` or `log`. glibc and the MSVC UCRT use different algorithms, so they can return different last bits for the same input. No compiler flag fixes that. Measured: the seven-step put pin differs by 2 ulps in its standard error between glibc and MSVC, while all three prices agree. GCC and Clang on the same glibc agree on every bit.

**How you would get full cross-platform bitwise reproducibility, and why I don't.** You would need your own correctly rounded (or at least deterministic) `exp`/`log` (CORE-MATH, CRlibm, or a fixed polynomial), plus `-ffp-contract=off`. That is real work and is slower, for a guarantee nobody needs here. The statistical answer is identical across platforms, and the per-binary guarantee is what makes regression tests and common-random-number Greeks work.

**Interview question.** *Your results are bitwise reproducible across thread counts. Are they across machines?*
Across machines running the same binary and libm, yes. Across compilers, not quite. I turn off FMA contraction so the compiler can't fuse operations differently, but `exp` and `log` aren't required to be correctly rounded, and glibc and Microsoft's CRT differ in the last bit. I measured a 2-ulp difference in one standard error. Fixing that would mean shipping my own math library. The thread-count guarantee is the one that matters for testing and Greeks.

## C8. CI and sanitizers

**Matrix.** Ubuntu 24.04 with GCC 13 and Clang 18, and Windows Server 2022 with MSVC x64, all in Release, with warnings as errors and the smoke benchmark built. Two more Linux jobs run sanitizers: `asan-ubsan` (GCC, `-fsanitize=address,undefined -fno-sanitize-recover=all`, so any UB report fails the test) and `tsan` (Clang, `-fsanitize=thread`). Both use RelWithDebInfo: optimised, so data races and UB that only show up after optimisation still surface, but with line numbers in reports. Each job runs the whole suite, including `[slow]`. Locally, under sanitizers, it takes a few seconds.

**Why ASan and TSan are separate jobs.** They can't be combined in one binary: both replace the allocator and use incompatible shadow-memory layouts.

**Caching.** `FETCHCONTENT_BASE_DIR` points at `.fetchcontent/`, cached per job and keyed on `CMakeLists.txt`, whose content includes the pinned SHA256s. Ubuntu 24.04 runners also need `vm.mmap_rnd_bits=28` before any sanitizer binary will start.

**Interview question.** *What does ThreadSanitizer actually prove?*
Nothing in general. It reports data races on the interleavings it actually observed, using happens-before tracking. Our design makes that a strong check anyway: the only shared mutable state is the block counter (atomic), disjoint result slots, and now disjoint per-worker exception slots. So any race TSan found would be a real design error, not a rare interleaving.

---

# Variance reduction, Greeks, implied vol, path-dependent payoffs (2026-11-16)

Numbered V0, V1, ... Measured numbers quoted here are from `docs/results/tier1.md` (Ryzen 7 3700X, MSVC 19.52 `/O2`, 16 threads).

## V0. What was added and what was not changed

| File | What it holds |
|---|---|
| `engine/estimate.hpp` | `CvStats`, `Leg`, `Control`, `estimate()` (the multi-leg driver), `price_antithetic`, `price_cv`, `price_legs` |
| `greeks/gbm_greeks.hpp` | `GbmGreek` (pathwise and likelihood-ratio functionals), `bump_delta`, `bump_vega`, `bump_gamma` |
| `payoffs/european.hpp` | added `dvalue()` to call/put; `DigitalCall`, `SmoothedDigitalCall` |
| `payoffs/path_dependent.hpp` | `ArithmeticAsianCall`, `GeometricAsianCall`, `UpAndOutCall` |
| `analytic/exotics.hpp` | `digital_call`, `geometric_asian_call`, `up_and_out_call`, `bgk_barrier` |
| `analytic/implied_vol.hpp` | `implied_vol` |
| `apps/tier1_study.cpp` | prints every table in `docs/results/tier1.md` |

Nothing in the core engine was modified. `price()`, `generate_paths`, `run_blocks` and `pairwise_reduce` are used as they were, and the regression pins still pass.

**Choice: one driver, "legs".** Antithetic variates, control variates and bump-and-revalue all need the same thing: several evaluations of the *same path index* combined into one sample before any statistics are taken. `estimate()` does exactly that. Per path *i* the sample is

    Y_i = sum_k w_k * payoff(path i under leg k's model, with +Z or -Z)

| Method | Legs |
|---|---|
| Antithetic | (model, 1/2, +Z), (model, 1/2, -Z) |
| Central delta bump | (S0 + h, +1/(2h)), (S0 - h, -1/(2h)) |
| Gamma bump | (S0 + h, 1/h^2), (S0, -2/h^2), (S0 - h, 1/h^2) |
| Control variate | one leg, plus a second payoff X evaluated on the same paths |

**Alternatives.** (a) The core engine's original sketch: a `NormalSource` wrapper that negates, and "call `price` twice with the same seed" for bumps. Two separate `price` calls give the right difference but no standard error for it, because the error of a difference needs the per-path covariance. (b) A separate block function per method: three near-copies of the same loop.

**Tradeoff.** Legs are restricted to one model type and linear combinations. That covers everything in this section and Heston bumps later; it would not cover, say, a ratio estimator.

**Normals are drawn once per path, not once per leg.** Leg 0 records the block's normals into a per-worker cache as `generate_paths` asks for them; later legs replay the cache (times -1 for an antithetic leg). Measured: an antithetic pair costs 1.2x a single path, not 2x. Negating `z` is exact, and `1.0 * z` is bitwise `z`, so replay cannot perturb results. The cache is `n_steps x block_size` doubles per worker, the same order as the stored path.

**Interview question.** *How do you get a standard error for a bump-and-revalue Greek?*
Not from the two prices' standard errors: those ignore the correlation that common random numbers create, and would overstate the error by orders of magnitude. I form the difference path by path, since path *i* uses the same normals in both legs, and take the sample standard deviation of those differences.

## V1. Antithetic variates

**Estimator.** `Y_i = (f(Z_i) + f(-Z_i)) / 2`, price = `e^{-rT} mean(Y_i)`, standard error from the sample variance of the *pair averages* `Y_i`.

**Unbiased?** Always. `-Z` has the same law as `Z`, so each half is an unbiased sample and so is their average. No condition on `f`.

**Variance.** `Var(Y) = (sigma^2 / 2)(1 + rho)`, `rho = Corr(f(Z), f(-Z))`. Against 2N independent paths (the same number of payoff evaluations) antithetic wins iff `rho < 0`. That is guaranteed when `f` is monotone in `Z` (calls, puts, digitals under GBM). It can lose for symmetric payoffs: for a straddle struck at the forward, `f(Z) ~ f(-Z)`, `rho ~ +1`, and the variance per evaluation doubles.

**Reproducibility: pairs cannot be split.** A "pair" is not two adjacent path indices. It is one path index evaluated twice inside the same block function call. Block boundaries, block size and thread count therefore cannot separate the halves; there is nothing to get wrong. Tests: bitwise equality at 1/2/4/8 threads, and a driftless model with payoff `log(S_T/S0)`, for which each pair cancels to exactly 0 (block size 37, 5 steps, 3 threads; the mean is 0 to 1e-14).

**Why the standard error must use pair averages.** The 2N values are not independent, so `s / sqrt(2N)` over all 2N is wrong (too large when `rho < 0`). The N pair averages are i.i.d., so the usual formula applies to them.

**Measured.** VRF at equal N: 6.9 (K=90), 3.6 (K=100), 2.3 (K=120). Efficiency gain 5.8, 3.1, 1.9.

**Interview questions.**
- *When does antithetic sampling hurt?* When the payoff is close to even in the driving normal, e.g. a straddle or a butterfly around the forward: `f(Z)` and `f(-Z)` are positively correlated, so you spend two evaluations for barely more information than one.
- *What exactly is negated in a multi-step path?* Every normal of the path, which reflects the whole Brownian path. Negating only some steps is still unbiased but gives up most of the negative correlation.
- *Is a VRF of 2 good?* It is break-even if a pair costs two paths. Here a pair costs 1.2 paths because the normals are reused, so break-even is VRF = 1.2. I report variance x time for that reason.

## V2. Control variates

**Estimator.** With a control `X` whose mean `mu_X` is known:

    Y_cv = mean(Y) - beta * (mean(X) - mu_X),     beta* = Cov(X, Y) / Var(X)

For Europeans `X = S_T` with `mu_X = S0 e^{(r-q)T}`. This is the discounted underlying: discounting `X` multiplies it by a constant, which rescales `beta` and leaves the estimator unchanged. Statistics per block are `(n, Sy, Syy, Sx, Sxx, Sxy)`, merged in the same fixed tree as `BlockStats`.

**Variance.** With the optimal beta, `Var = Var(Y)(1 - rho^2) / n`. So VRF = `1 / (1 - rho^2)`: rho = 0.9 gives 5, rho = 0.99 gives 50, rho = 0.9996 (Asian) gives 1,300. With beta from the pricing sample the reported VRF equals `(n-2)/(n-1) x 1/(1 - rho^2)` by algebra (the residual sum of squares is `Syy (1 - rho^2)` exactly), so the four-digit match in the results is an identity, not a confirmation; only the pilot-beta row tests anything. The reported standard error is the residual standard deviation of the regression of Y on X, over sqrt(n).

**Unbiased? Not when beta comes from the same sample.** For a *fixed* beta the estimator is unbiased for any beta, since `E[mean(X) - mu_X] = 0`. But `beta_hat` computed from the pricing sample is a random variable correlated with `mean(X)`, so

    E[beta_hat (mean(X) - mu_X)] = Cov(beta_hat, mean(X)) != 0 in general.

To first order the bias is `-E[(X - mu_X)^2 eps] / (n Var(X))`, where `eps` is the residual of the linear regression of Y on X. So:
- it is `O(1/n)`, while the standard error is `O(1/sqrt(n))`: bias / SE ~ `1/sqrt(n)`;
- it vanishes if `E[Y | X]` is linear in X (then eps is uncorrelated with every function of X), and is largest when the payoff is strongly convex in the control, e.g. an out-of-the-money call against `S_T`;
- its sign here is negative: large `|X - mu|` goes with positive residuals for a convex payoff.

**Measured** (call K=120, 200,000 independent runs per row): bias -0.73 at n=10, -0.076 at n=100, -0.0077 at n=1000, against a price of 2.71. That is 0.4, 0.14 and 0.05 of one run's standard error.

**When it matters.** (1) Small n, e.g. each node of a nested simulation or each batch of a batched estimator: averaging many small biased runs shrinks the noise but not the bias, which is exactly how the table above exposes it. (2) Many controls: with k controls the bias and the lost degrees of freedom scale with k/n. (3) It does not matter for one large run: at n = 10^6 the bias is about 1e-5 against a standard error of 5e-3.

**Fix: pilot sample.** `Control::pilot_paths > 0` estimates beta on extra paths with indices past the pricing sample (independent normals from the same seed, thanks to counter-based addressing), then holds it fixed. Unbiased for any n. The cost is a slightly sub-optimal beta: variance is inflated by a factor about `1 + 1/n_pilot`. Measured: no detectable bias at n = 10, 100, 1000, and the same VRF as same-sample beta with 2^16 pilot paths.

**Alternatives.** Splitting the sample in halves and cross-fitting (unbiased, no extra paths, more code); a jackknife bias correction. The pilot run is the simplest thing that is exactly unbiased.

**Interview questions.**
- *What makes a good control variate?* High correlation with the payoff and a mean known exactly. VRF is `1/(1 - rho^2)`, so the gain is very nonlinear: going from rho 0.9 to 0.99 is a 10x improvement. It must also be cheap, because the measure that matters is variance x time.
- *Why not just set beta = 1?* `Var(Y - beta X)` is a parabola in beta with minimum at `Cov/Var`. beta = 1 is only optimal when X is nearly Y itself (the Asian case: beta = 1.03). For a call against `S_T` the optimal beta is the option's average delta-like slope (0.29 to 0.81 here); beta = 1 would add variance for the K=120 call.
- *You estimate beta from the same paths. Is the price still unbiased?* No, there is an O(1/n) bias because beta_hat and the sample mean of X are dependent. It is negligible next to the O(1/sqrt(n)) noise for a large run, and I can remove it with a pilot sample. I measured it: -27% of the price at n=10, scaling exactly as 1/n.

## V3. Variance-reduction factor and efficiency

**Definitions used everywhere.** `VRF = (SE_plain / SE_method)^2` at the same number of samples N. `Efficiency gain = (SE_plain^2 x t_plain) / (SE_method^2 x t_method)`. `SE^2 x t` is independent of N for any Monte Carlo estimator (SE^2 ~ 1/N, t ~ N), so it is the right figure of merit: it is the time needed to reach a given accuracy, up to a constant.

**Why both.** VRF alone flatters methods that do more work per sample. Antithetic: VRF 3.6 but gain 3.1. Asian with geometric control: VRF 1,342 but gain 1,061, because the control costs m logarithms per path. A control variate on a European is nearly free (gain ~ VRF).

**Honest-measurement details.** The "plain" time is a separate run without the control, so the control's cost is charged to the method. Timings are fastest-of-3 wall-clock including thread start-up; at 0.06 s they are good to a few percent.

## V4. Greeks: pathwise, likelihood ratio, bump

Notation: `S_T = S0 exp((r - q - sigma^2/2)T + sigma sqrt(T) Z)`, `f` the payoff, `D = e^{-rT}`.

**Pathwise (differentiate the payoff along the path).**

    delta = D E[ f'(S_T) S_T / S0 ]
    vega  = D E[ f'(S_T) S_T (sqrt(T) Z - sigma T) ]

- Unbiased iff derivative and expectation can be swapped, which needs `f` Lipschitz (continuous, kinks allowed). Call and put: yes. Digital: no.
- Lowest variance of the three when it applies. No tuning parameter.
- No pathwise gamma for a call: `f'` is a step, `f''` a Dirac mass. `GbmGreek` throws if asked.

**Likelihood ratio (differentiate the density, not the payoff).**

    Greek = D E[ f(S_T) * score ],   score = d log p(S_T; theta) / d theta
    delta score = Z / (S0 sigma sqrt(T))
    vega  score = (Z^2 - 1)/sigma - Z sqrt(T)
    gamma score = (Z^2 - Z sigma sqrt(T) - 1) / (S0^2 sigma^2 T)

- Unbiased for any payoff with finite variance, discontinuous or not, because `f` is never differentiated. It needs the transition density, which is why it is easy for GBM and hard for most other models.
- Variance is higher than pathwise (measured, call K=100: delta 5.8x, vega 12.7x) because the score multiplies the whole payoff by a mean-zero weight. The score has a `1/(sigma sqrt(T))` factor, so it blows up for short maturities **when the payoff does not shrink with T**: K=90 call delta, variance ratio 11 at T=1, 18,000 at one week, 850,000 at one day. For the at-the-money call it stays near 5, because the payoff itself is O(sigma sqrt(T)). I expected the blow-up everywhere; the measurement corrected me.
- For a multi-step path the score with respect to S0 lives entirely in the first step (`Z_1 / (S0 sigma sqrt(dt))`), so its variance grows like `1/dt`. Since these payoffs depend only on `S_T`, I use the terminal density instead, which is valid for any step count.

**Implementation choice.** Both are `Payoff` functionals of `S_T` (`GbmGreek`), so they run through the unchanged `price()`; `Z` is recovered from `S_T` as `(log(S_T/S0) - mu T)/(sigma sqrt(T))`. Alternative: expose `Z` to payoffs. That would change the `Payoff` concept for a quantity that is a function of `S_T` anyway.

**Bump-and-revalue with common random numbers.**

    delta ~ D mean[ (f(S_T(S0 + h)) - f(S_T(S0 - h))) / (2h) ]     same Z in both legs

- Biased: it estimates the central difference of the price, off by `h^2 V'''/6`. Unbiased only as h -> 0.
- With CRN and a Lipschitz payoff the per-path difference is O(h), so the variance stays bounded as h -> 0 and converges to the pathwise variance (measured: bump delta SE 0.000280 = pathwise SE to three digits). Without CRN the variance would be `2 Var(f) / (4 h^2)`, exploding as h -> 0.
- For a discontinuous payoff or a second difference (gamma) the per-path difference is O(1) with probability O(h), so variance ~ `1/h`: a genuine bias-variance trade-off, optimal `h ~ N^{-1/5}`.
- Works for any model and payoff with no derivation, which is why it is the industry default. Cost: 2 to 3 path constructions per sample (normals reused).

**Tests.** Calls and puts at K = 90, 100, 115: all eight estimators within 4 standard errors of Black-Scholes (bump sizes chosen so the h^2 bias is far below one standard error).

**Interview questions.**
- *Why do common random numbers matter for bump Greeks?* `Var(A - B) = Var(A) + Var(B) - 2 Cov(A, B)`. With independent runs the covariance is zero and the variance of the difference quotient is `O(1/h^2)`. With the same normals, A and B are almost perfectly correlated and the variance is O(1). Counter-based RNG makes this trivial: path i, dimension d is the same number in every run.
- *Pathwise or likelihood ratio?* Pathwise whenever the payoff is continuous: lower variance. Likelihood ratio when the payoff is discontinuous (digitals, barriers) or when you want one simulation to give Greeks of many payoffs, since the score does not depend on the payoff. In practice people also mix them (pathwise for the smooth part, LR for the jump).
- *How do you choose the bump size?* For delta/vega of a continuous payoff with CRN: small, e.g. 0.1% of spot; variance does not grow, and the bias is O(h^2). For gamma or a digital it is a trade-off, bias O(h^2) against variance O(1/h), so h shrinks slowly with N, like N^{-1/5}. And never below the point where floating-point cancellation in the difference shows.

## V5. The digital: where pathwise fails

**Payoff.** `1{S_T > K}`. Closed form: price `D N(d2)`, delta `D phi(d2) / (S sigma sqrt(T))`, gamma `-D phi(d2) d1 / (S^2 sigma^2 T)`, vega `-D phi(d2) d1 / sigma`.

**Why pathwise is wrong.** `f'(S_T) = 0` for every `S_T != K`, and `S_T = K` has probability zero. So the pathwise sample is 0 on every path: estimate 0, standard error 0 (measured, exactly), against a true delta of 0.01895. The interchange `d/dS0 E[f] = E[df/dS0]` fails because `f` is not continuous: all of the sensitivity is the probability mass crossing K, a Dirac term `delta(S_T - K)` that sampling can never hit. The dangerous part is the zero error bar: nothing in the output warns you.

**What works** (4.2M paths, true delta 0.018951):

| Estimator | Estimate | Std error | Bias |
|---|---|---|---|
| Likelihood ratio | 0.018950 | 0.000014 | none |
| Bump, CRN, h = 2 | 0.018898 | 0.000031 | -2.8e-5 (h^2) |
| Bump, CRN, h = 0.125 | 0.018835 | 0.000130 | -1e-7 |
| Pathwise on a ramp, eps = 2 | 0.018893 | 0.000031 | O(eps^2) |
| Pathwise on a ramp, eps = 0.5 | 0.018891 | 0.000065 | O(eps^2) |

- **Likelihood ratio** never differentiates the payoff, so the jump is harmless. Unbiased, and here also the most precise.
- **Bump with a finite h** is a smoothed estimator: the central difference of an indicator is a box kernel of width 2h around K, i.e. a kernel density estimate. Bias O(h^2), variance O(1/h) (SE doubles when h falls 4x: measured 0.000031 -> 0.000065 -> 0.000130).
- **Payoff smoothing** (`SmoothedDigitalCall`): replace the jump by a linear ramp over [K - eps, K + eps]. That is exactly the call spread `(C(K - eps) - C(K + eps)) / (2 eps)`, which is how a desk actually hedges a digital. The ramp is Lipschitz, so pathwise applies. Its pathwise delta sample is `1{|S_T - K| < eps} S_T / (2 eps S0)`: the same box kernel as the bump, which is why the two rows with eps = h = 2 have the same standard error.

**Tests.** Pathwise digital delta is exactly 0 while the closed form exceeds 0.01. LR delta, vega, gamma within 4 SE of the closed form. Bump within 4 SE of the *exact finite difference* of the closed-form price, and that finite difference within 0.1% of the delta, so noise and bias are tested separately. Smoothed pathwise within 4 SE of the exact call-spread delta.

**Interview questions.**
- *Your pathwise delta for a digital came out as zero with zero standard error. What happened?* The payoff's derivative is zero almost everywhere; the true sensitivity is a point mass at the strike that no path lands on. Pathwise needs a continuous payoff. A zero standard error means every sample was identical, not that the answer is exact.
- *How would you fix it?* Likelihood ratio (differentiate the density), or smooth the payoff into a call spread and accept an O(eps^2) bias, or use a finite-difference bump that is deliberately not tiny. The last two are the same kernel estimator in disguise.
- *How is a digital hedged in practice, and how does that relate?* As a tight call spread, over-hedged on the conservative side. That is the ramp payoff: the trader's smoothing and the numerical smoothing are the same idea, and the spread width trades hedging error against gamma blow-up exactly as eps trades bias against variance.

## V6. Implied volatility solver

**Problem.** Solve `BS(sigma) = price` for sigma. `BS` is strictly increasing in sigma (vega > 0), so the root is unique if it exists.

**Step 1: no-arbitrage bounds first.** A solution exists iff `max(+-(S e^{-qT} - K e^{-rT}), 0) < price < S e^{-qT}` (call) or `K e^{-rT}` (put). Outside that the solver returns `BelowLowerBound` / `AboveUpperBound` immediately instead of iterating to nonsense. The bounds also give a guaranteed bracket for free: `BS(0+)` is the lower bound and `BS(sigma sqrt(T) = 100)` equals the upper bound in double precision.

**Step 2: initial guess. Corrado-Miller, else the inflection point.**
- Brenner-Subrahmanyam, `sigma ~ sqrt(2 pi / T) C / S`, is exact only at the money.
- Corrado-Miller (1996) extends it with a quadratic correction and is good to a few vol points over a wide band around the money. It is what makes the at-the-money case converge in 3-4 evaluations.
- Far from the money Corrado-Miller's square root has a negative argument. There I start from `sqrt(2 |log(F/K)| / T)` (Manaster-Koehler 1982). That is the inflection point of `BS(sigma)`: the price is convex below it and concave above, so Newton started there moves monotonically toward the root and cannot overshoot out of the domain.
- Alternative: a rational approximation such as Jaeckel's "Let's Be Rational", which reaches machine precision in two iterations. Far more code than this project needs.

**Step 3: Newton, safeguarded.** `sigma <- sigma - (BS(sigma) - price) / vega`. Every evaluated point tightens the bracket by the sign of the residual. Newton is abandoned, and Brent takes over on the current bracket, if
- vega < `eps * (S e^{-qT} + K e^{-rT})`: a change of 1.00 in sigma would move the price by less than its own rounding error, so `residual / vega` is noise;
- the step lands outside the bracket;
- 50 steps did not converge.

Convergence: relative step below 1e-12.

**Step 4: Brent.** Inverse quadratic interpolation and secant steps with a bisection fallback; guaranteed to converge on a bracket, superlinear when the function is smooth. Alternatives: plain bisection (about 50 evaluations every time), or Newton-bisection hybrid (`rtsafe`). Brent needs no derivative, which is the point when vega is unusable.

**Measured.** Over the 146 solvable points of the results grid, 19 needed Brent, and the worst case took 60 evaluations. The at-the-money test case takes at most 5.

**Where it degrades, and why it is not the algorithm.** The price determines sigma only up to `delta_sigma ~ delta_price / vega`, and a price computed in double precision carries an error of about `eps * max(S, K)`.
- **Near the money:** round-trip error 1e-13 or better at every expiry down to one day.
- **Out of the money:** the price is tiny but has 16 significant digits (it is computed from `erfc`, with no cancellation against a large number), so sigma is recovered to ~1e-13 until the price underflows to zero. A call at K = 3S with price below 1e-6 round-trips to 1e-9.
- **In the money:** price = intrinsic + time value, and the time value is what carries sigma. Once it falls below about `1e-16 * S` it is rounded away: the price equals the lower bound exactly and the solver correctly reports `BelowLowerBound`. Just before that point the error is large (measured 7e-4 relative at K/S = 0.5, T = 1, sigma = 0.1).
- **Very short expiry, away from the money:** both effects at once. At one day, only K/S = 1 and 1.05 survive for all four test vols.

No root-finder can fix this: the information is not in the input. The practical fix is the market convention of quoting the out-of-the-money option (use put-call parity on the *inputs* before they are rounded). Converting inside the solver would not help, since the subtraction that loses the digits has already happened.

**Tests.** 450-point grid (calls and puts; K/S from 0.25 to 4; T from one day to 5 years; sigma from 5% to 300%). Wherever the solver says Ok: `price -> iv -> price` reproduces the price to 64 eps, and `sigma -> price -> iv` is within `1e-9 sigma + 64 eps max(S, K) / vega`, the conditioning bound. Every non-Ok point must be `BelowLowerBound` with vega < 1e-9. Bounds rejections and the at-the-money evaluation count are tested separately.

**Interview questions.**
- *Why not just Newton?* Newton has no global convergence guarantee. In the wings vega is tiny, the step `residual/vega` is huge, and the iterate leaves the domain or oscillates. I keep Newton for its quadratic convergence where it is safe and fall back to a bracketing method when vega is too small or a step leaves the bracket.
- *Your solver returns a wildly wrong vol for a deep in-the-money option. Bug?* Probably not. The price is intrinsic value plus a time value that is below the rounding error of the price, so the vol is not determined by the input. I check the bounds first and report when there is no time value left. Use the out-of-the-money option at the same strike.
- *Why is implied vol used at all?* It is a change of units: it removes the trivial dependence on spot, strike and expiry so options can be compared. The smile is then the statement that one Black-Scholes sigma does not fit all strikes, i.e. the risk-neutral distribution is not lognormal.

## V7. Asian options: arithmetic average with a geometric control

**Payoffs.** Monitoring dates `t_i = i T / m`, i = 1..m (S(0) is not in the average). Arithmetic: `max(A - K, 0)`, `A = (1/m) sum S(t_i)`. Geometric: `max(G - K, 0)`, `G = (prod S(t_i))^{1/m}`.

**Derivation of the geometric closed form.** Under GBM, `log S(t_i) = log S0 + (r - q - sigma^2/2) t_i + sigma W(t_i)`. So

    log G = (1/m) sum_i log S(t_i)
          = log S0 + (r - q - sigma^2/2) * tbar + (sigma/m) sum_i W(t_i),     tbar = (1/m) sum t_i = T (m+1) / (2m)

A sum of jointly normal variables is normal, so `log G ~ N(mu_G, v_G)` with

    mu_G = log S0 + (r - q - sigma^2/2) T (m+1) / (2m)
    v_G  = (sigma^2 / m^2) sum_i sum_j Cov(W(t_i), W(t_j)) = (sigma^2 / m^2) sum_i sum_j min(t_i, t_j)

Using `sum_{i,j=1..m} min(i, j) = m(m+1)(2m+1)/6` and `t_i = iT/m`:

    v_G = sigma^2 T (m+1)(2m+1) / (6 m^2)

G is lognormal, so the call is the Black-Scholes formula for a lognormal with those parameters:

    C_geo = e^{-rT} [ exp(mu_G + v_G/2) N(d1) - K N(d2) ],   d1 = (mu_G - log K + v_G) / sqrt(v_G),   d2 = d1 - sqrt(v_G)

Checks: m = 1 gives `tbar = T`, `v_G = sigma^2 T`, i.e. Black-Scholes (tested to 1e-12). As m -> infinity, `tbar -> T/2` and `v_G -> sigma^2 T / 3`, the continuous-average result. MC of the geometric payoff agrees at 4 SE for m = 2, 12, 50.

**Estimator.** Control variate (V2) with `Y` = arithmetic payoff, `X` = geometric payoff on the same path, `mu_X = C_geo / e^{-rT}`.

**Unbiased?** The simulation has no discretisation error (GBM is stepped exactly, and the option is defined on the discrete dates). The only bias is the O(1/n) from same-sample beta (V2), or none with a pilot sample.

**Variance.** `rho = 0.9996` at every m, so VRF ~ 1,300: measured 1,267 / 1,342 / 1,378 / 1,389 for m = 4 / 12 / 52 / 252, beta ~ 1.03. The control costs m `log` calls per path, 20-25% more time, so the efficiency gain is about 1,000-1,100. To match that with plain Monte Carlo would take 1,000x the paths.

**Why it works so well.** A and G are averages of the same m prices; by AM-GM `A >= G`, and they differ only at second order in the dispersion of the prices along the path (`A - G ~ (1/2) Var_path(S) / mean`). The same reason gives a free sanity bound: arithmetic price > geometric price (tested).

**Alternatives.** `S_T` or a European call as the control: a much weaker correlation (not measured here). Moment-matching approximations (Levy, Turnbull-Wakeman): biased with no error bar; better used as controls than as answers.

**Interview questions.**
- *Why is there a closed form for the geometric Asian but not the arithmetic?* A product of lognormals is lognormal; a sum of lognormals is not anything tractable.
- *Why is the geometric Asian such a good control?* Both payoffs are the same function of two averages of the same prices, and the arithmetic and geometric means differ only at second order in the path's dispersion, so the correlation is about 0.9996 and VRF = 1/(1 - rho^2) is over a thousand.
- *The Asian's volatility is lower than the European's. By how much?* For continuous averaging the effective variance is `sigma^2 T / 3`, so vol is divided by sqrt(3), and the effective drift is halved. Averaging kills two thirds of the variance.

## V8. Discrete barrier and the Broadie-Glasserman-Kou correction

**Payoff.** Up-and-out call monitored at `t_1..t_m`: `max(S_T - K, 0) * 1{max_i S(t_i) < B}`.

**Two different errors.** Statistical error is O(1/sqrt(N)) and shrinks with paths. Monitoring bias is the difference between the discretely monitored contract and the continuously monitored formula; it is O(1/sqrt(m)) and no number of paths removes it. Here the simulation of the *discrete* contract is exact (GBM is stepped exactly at the monitoring dates), so "bias" means using the continuous formula for a discrete contract, or equivalently using m simulation steps to price a continuous barrier.

**Continuous closed form** (Reiner-Rubinstein, in Haug's notation, K < B, no rebate): `A - B + C - D` with `mu = (r - q - sigma^2/2)/sigma^2`, `lambda = sigma sqrt(T)`,

    x1 = log(S/K)/lambda + (1+mu) lambda        x2 = log(S/B)/lambda + (1+mu) lambda
    y1 = log(B^2/(S K))/lambda + (1+mu) lambda  y2 = log(B/S)/lambda + (1+mu) lambda
    A = S e^{-qT} N(x1) - K e^{-rT} N(x1 - lambda)
    B = S e^{-qT} N(x2) - K e^{-rT} N(x2 - lambda)
    C = S e^{-qT} (B/S)^{2(mu+1)} N(-y1) - K e^{-rT} (B/S)^{2 mu} N(-y1 + lambda)
    D = S e^{-qT} (B/S)^{2(mu+1)} N(-y2) - K e^{-rT} (B/S)^{2 mu} N(-y2 + lambda)

C and D are the reflection-principle image terms. I did not have an independent table to check it against, so it is validated two ways: limits (B -> infinity gives Black-Scholes to 1e-10; S -> B gives 0; B <= K gives 0), and convergence of the Monte Carlo discrete price to the BGK-shifted formula as m grows (below), which would not happen with a wrong formula.

**BGK correction.** The discretely monitored price with barrier B is approximately the continuous price with the barrier moved away from the spot:

    V_discrete(B) ~ V_continuous(B exp(+- beta sigma sqrt(T/m))),   beta = -zeta(1/2)/sqrt(2 pi) ~ 0.5826

`+` for an up barrier, `-` for a down barrier; error o(1/sqrt(m)). Intuition: between monitoring dates the path can cross the barrier and come back unobserved, so the discrete barrier behaves like a continuous one that is further away. The constant is the expected overshoot of a Gaussian random walk past a level, in units of its step standard deviation.

**Measured** (B = 120, continuous price 1.1325, SE ~ 0.002):

| m | Discrete MC | Bias vs continuous | Residual after BGK |
|---|---|---|---|
| 4 | 2.178 | +92% | -16% |
| 12 | 1.771 | +56% | -6.1% |
| 52 | 1.448 | +28% | -1.5% |
| 252 | 1.273 | +12% | -0.55% |
| 1008 | 1.203 | +6.3% | -0.15% (1.2 SE) |

The uncorrected bias halves when m quadruples: O(1/sqrt(m)), so daily monitoring is still 12% off. After BGK the residual falls faster (about 3-4x per 4x in m). With very few dates BGK over-corrects, because it is an asymptotic expansion in `sigma sqrt(T/m)` and at m = 4 the shift moves the barrier from 120 to 127.

**Test.** For m = 10, 50, 250: the discrete price exceeds the continuous formula by more than 4 SE and the gap shrinks with m; for m >= 50 the BGK formula is within 4 SE + 2% of the price (the measured BGK error, stated in the test).

**Not done.** A Brownian-bridge crossing probability between dates would price the *continuous* barrier without bias from a coarse grid; variance reduction for the barrier (a vanilla call control). Neither was in scope.

**Interview questions.**
- *You price a continuously monitored barrier with daily steps and a million paths. The standard error is tiny. Is the price right?* No. The error bar measures only sampling noise. Checking the barrier at 252 dates misses crossings between them, so the knock-out price is biased high by about 12% here, tens of standard errors. Bias and variance are separate; MSE = bias^2 + variance.
- *How does the bias scale, and what do you do about it?* O(1/sqrt(m)), so brute force is hopeless: 16x the steps for a quarter of the bias. Use the BGK shift (barrier times exp(+-0.5826 sigma sqrt(dt))) or sample the crossing between steps with a Brownian bridge.
- *Where does 0.5826 come from?* It is `-zeta(1/2)/sqrt(2 pi)`: the mean overshoot of a Gaussian random walk when it first crosses a level, in units of the step's standard deviation. The discrete walk crosses "late" by that much on average, so shifting the barrier by it matches the continuous problem to first order.

---

# Heston model and the discretisation study (2026-11-16)

Numbered H0, H1, ... Measured numbers are from `docs/results/heston.md` (Ryzen 7 3700X, MSVC 19.52 `/O2`, 16 threads).

## H0. What was added and what was not changed

| File | What it holds |
|---|---|
| `models/heston.hpp` | `HestonParams` (parameters, `init`, `spot`, `discount_factor`), `HestonEuler`, `HestonQE` |
| `analytic/heston.hpp` | `integrate`, `integrate_to_infinity` (adaptive Gauss-Kronrod), `heston_cf`, `heston_price` |
| `apps/heston_study.cpp` | prints every table in `docs/results/heston.md`, writes `docs/results/heston_smile.csv` |
| `tests/test_heston.cpp` | reference values (published and recalled), Black-Scholes limit, martingale property, convergence of both schemes |

The engine is untouched. Heston is a `Model` with `n_factors = 2`, `n_state = 2` (rows: log S, v), exactly as the core engine's table predicted. `price()`, `price_cv()`, `generate_paths` and the regression pins are unchanged.

**Choice: the scheme is the model type.** `HestonEuler` and `HestonQE` both derive from the aggregate `HestonParams` and add only `step()`. `HestonQE{params}` and `HestonEuler{params}` are two types, so the engine template inlines each `step`.

**Alternatives.** One `Heston` struct with an `enum Scheme` and a branch in `step` (a runtime branch per block, and the two schemes share almost no code); a template parameter `Heston<Scheme>` (the same thing with more syntax).

Notation below: variance `v`, mean reversion `kappa`, long-run variance `theta`, vol of variance `sigma_v` (`sigma` in code), correlation `rho`, step `dt`.

    dS = (r - q) S dt + sqrt(v) S dW_s
    dv = kappa (theta - v) dt + sigma_v sqrt(v) dW_v,      d<W_s, W_v> = rho dt

## H1. Semi-analytic reference price

**Why it exists.** A discretisation study measures bias = E[scheme] - truth, with biases down to 1e-3 on a price of 10. The truth therefore has to be good to 1e-6 or better, and independent of simulation.

**Characteristic function, "little Heston trap" form.** For `X_T = log(S_T / F)`, `F = S0 e^{(r-q)T}`, and complex `z`:

    beta = kappa - i rho sigma_v z
    d    = sqrt(beta^2 + sigma_v^2 (i z + z^2))          principal root, Re d > 0
    g    = (beta - d) / (beta + d)
    log phi(z) = (kappa theta / sigma_v^2) [ (beta - d) T - 2 log( (1 - g e^{-dT}) / (1 - g) ) ]
               + (v0 / sigma_v^2) (beta - d) (1 - e^{-dT}) / (1 - g e^{-dT})

**What the trap is.** Heston's 1993 paper writes the same function with `1/g` and `e^{+dT}`. The two are algebraically identical, but a computer evaluates the complex logarithm on its principal branch (imaginary part in (-pi, pi]). In the original form the argument of the log spirals around the origin as `u` grows, and each time it crosses the negative real axis the principal log jumps by `2 pi i`. That multiplies `phi` by `exp(-4 pi i kappa theta / sigma_v^2)`, which equals 1 only when `2 kappa theta / sigma_v^2` is an integer. So the integrand is discontinuous, the quadrature converges to a wrong number, and it happens mostly for long maturities, which is why it went unnoticed for years. In the form above `|g e^{-dT}| < 1`, the argument of the log stays away from the negative real axis, and the principal branch is the correct branch for every `u` (Albrecher, Mayer, Schoutens, Tistaert 2007; proved in general by Lord and Kahl 2010).

**Alternatives to the trap form.** Tracking the branch by hand (count crossings and add `2 pi i` each time: Kahl-Jaeckel's rotation-count algorithm) works but is stateful and fragile. Choosing the algebraic form in which the problem cannot occur costs nothing.

**One more rewrite, mine: `h = (beta - d) / sigma_v^2 = -(i z + z^2) / (beta + d)`.** The identity is `beta^2 - d^2 = -sigma_v^2 (i z + z^2)`. As written in the papers, `beta - d` is a difference of two nearly equal numbers when `sigma_v` is small, then divided by `sigma_v^2`: relative error about `eps kappa / sigma_v^2`. With `h` there is no subtraction and no division by `sigma_v^2`; the log term uses a three-term series when its argument is within 1e-4 of 1. The formula is then accurate for every `sigma_v`, including `sigma_v = 0` (deterministic variance). Measured: at `sigma_v = 0` the price equals Black-Scholes to 1e-14.

**Pricing integral: Lewis (2001).** With `k = log(F / K)`:

    call = S0 e^{-qT} - sqrt(S0 K) e^{-(r+q)T/2} / pi * Integral_0^inf Re[ e^{i u k} phi(u - i/2) ] / (u^2 + 1/4) du

It comes from Parseval's identity applied to the payoff transform along the line Im z = -1/2 in the strip where both transforms exist. Put by parity. Sanity check by hand: with no volatility `phi = 1`, the integral is `pi e^{-|k|/2}`, and the formula gives `S0 e^{-qT} - K e^{-rT}` for F > K.

**Alternatives.**
- Heston's original `call = S P1 - K e^{-rT} P2`: two integrals, each with a `1/(i u)` factor, so the integrands decay only like `|phi|/u` and need care at `u = 0`. Lewis is one integral, bounded at 0, with an extra `u^-2` of decay.
- Carr-Madan FFT: prices a whole strike grid in one transform, needs a damping parameter and a grid/truncation choice. Right for calibration (planned), unnecessary for one reference price.
- COS method (Fang-Oosterlee): very fast, but needs a truncation range from cumulants. Same remark.

**Quadrature: adaptive Gauss-Kronrod (G7, K15), not Gauss-Laguerre.**
- The integrand's shape changes with the parameters. Its envelope decays on a scale of roughly `1/sqrt(v T)`, so a one-week option needs `u` up to several hundred and a ten-year option only a few. It also oscillates with frequency `k = log(F/K)`.
- Gauss-Laguerre uses fixed nodes for a weight `e^{-u}`: one decay scale, built in. 32 nodes that are perfect for T = 1 at the money are too coarse for short expiries or far strikes, and the rule gives no error estimate, so nothing tells you when that happens.
- Gauss-Kronrod gives an error estimate for free: the 15 Kronrod nodes contain the 7 Gauss nodes, so `|K15 - G7|` costs no extra evaluations. An interval whose estimate is too large is bisected. Nodes go where the integrand needs them.
- The half-line is cut into panels `[0,1], [1,2], [2,4], [4,8], ...` and the sum stops when two consecutive panels each contribute less than the tolerance (two, because an oscillating integrand can cancel on one panel by accident).
- Tradeoff: more evaluations than a tuned fixed rule. Irrelevant for a reference price; a calibration loop would want a fixed rule or COS, validated against this.
- `|K15 - G7|` is the error of the 7-point rule, so it overstates the error of the value actually returned. QUADPACK rescales it with `(200 |K - G|)^1.5`. I kept the pessimistic version: it only costs evaluations.

**Validation.** (1) Reference values, table in `docs/results/heston.md` section 1. The provenance of each row was checked afterwards and is recorded in R4; the two Andersen rows are in a separate table because their prices are not citations (Andersen's paper gives the parameter sets but does not print 13.085 or 16.649).

| Source | Case | Published | This code |
|---|---|---|---|
| Broadie and Kaya (2006), *Operations Research* 54(2) | S=K=100, T=1, r=3.19%, v0=0.010201, kappa=6.21, theta=0.019, sigma_v=0.61, rho=-0.70 | 6.8061 | 6.8061 |
| Broadie and Kaya (2006) | S=K=100, T=5, r=5%, v0=theta=0.09, kappa=2, sigma_v=1, rho=-0.30 | 34.9998 | 34.9998 |
| Alan Lewis, "Heston model reference prices" (financepress.com blog; first posted on the Wilmott forum) | S=100, T=1, r=1%, q=2%, v0=0.04, kappa=4, theta=0.25, sigma_v=1, rho=-0.5, K = 80, 90, 100, 110, 120 | 26.774758743998854, 20.933349000596710, 16.070154917028834, 12.132211516709845, 9.024913483457836 | all five within 3e-14 |

| Parameter set | Case | Reference (recalled, unverified) | This code |
|---|---|---|---|
| Andersen case I parameters | S=K=100, T=10, r=0, v0=theta=0.04, kappa=0.5, sigma_v=1, rho=-0.9 | 13.085 | 13.085 |
| Andersen case II parameters | S=K=100, T=15, r=0, v0=theta=0.04, kappa=0.3, sigma_v=0.9, rho=-0.5 | 16.649 | 16.649 |

**Honest note on the citations.** The values were first entered from memory. They were checked against sources on 2026-11-16 (R4): Lewis's digits are confirmed, Broadie-Kaya's through a secondary source, and the two "Andersen" prices turned out not to be in Andersen's paper at all (only the parameter sets are his). A third Andersen case, half-remembered, did not reproduce, so it is not in the table or the tests.

(2) Black-Scholes limit: with `v0 = theta` the difference to Black-Scholes is linear in `sigma_v` (-4.9e-2, -4.9e-4, -4.9e-6, -4.9e-8 for sigma_v = 0.1 ... 1e-4 with rho = -0.7) and 1e-14 at `sigma_v = 0`. With `v0 != theta` and `sigma_v = 0` the variance is deterministic and the price equals Black-Scholes with the time-averaged variance `theta + (v0 - theta)(1 - e^{-kappa T})/(kappa T)` to 1e-10 (tested). (3) The quadrature tables are tested on their own: the 15-point rule integrates `x^22` exactly.

**Limitation.** Absolute accuracy is about 1e-12 x S0. The formula returns the call as a difference, so a far out-of-the-money price near 1e-10 has few significant digits. Fine as a Monte Carlo reference; not fine for implied vols in the extreme wings.

**Interview questions.**
- *What is the "Heston trap"?* The textbook characteristic function contains a complex logarithm whose argument winds around the origin as the Fourier variable grows. Evaluated on the principal branch it jumps by `2 pi i`, the integrand becomes discontinuous, and long-dated prices come out wrong. Rewriting it with `e^{-dT}` and the reciprocal `g` keeps the argument off the branch cut, so no branch tracking is needed.
- *Why not Gauss-Laguerre with 32 nodes like everyone's first implementation?* Fixed nodes assume one decay scale. The Heston integrand's scale depends on maturity and vol, and it oscillates with log-moneyness. A fixed rule is silently wrong for short expiries and far strikes. Adaptive Gauss-Kronrod has an error estimate and refines where needed. For calibration speed I would move to a fixed rule or COS and validate it against the adaptive one.
- *How do you know your reference price is right?* Three independent checks: Lewis's published 15-digit reference prices (checked against his post) plus Broadie-Kaya's two values; the analytic limit to Black-Scholes as vol-of-vol goes to zero; and both Monte Carlo schemes converge to it, in the wings as well as at the money.

## H2. Euler with full truncation

**Scheme** (Lord, Koekkoek, van Dijk 2010). With `v+ = max(v, 0)`, `Z_v`, `Z_2` independent standard normals and `Z_s = rho Z_v + sqrt(1 - rho^2) Z_2`:

    log S(t+dt) = log S(t) + (r - q - v+/2) dt + sqrt(v+ dt) Z_s
    v(t+dt)     = v(t) + kappa (theta - v+) dt + sigma_v sqrt(v+ dt) Z_v

The stored `v` is allowed to go negative. Only `v+` enters the drift and the diffusion.

**Alternatives: what to do when Euler makes v negative.**

| Fix | Rule | Problem |
|---|---|---|
| Absorption | `v <- max(v, 0)` | adds mass at 0 and pushes the mean of v up |
| Reflection | `v <- abs(v)` | pushes the mean up even more |
| Partial truncation | `v+` in the diffusion only | drift still pulls a negative v up faster than it should |
| Full truncation | `v+` in drift and diffusion | when v < 0 the process is deterministic, `dv = kappa theta dt`, until it is positive again |

Lord et al. compare these and find full truncation has the smallest bias. I implemented only that one; the comparison is theirs.

**Why log S, not S.** Conditional on `v+`, the log step is exact for GBM with that variance, so `E[S(t+dt) | S, v] = S e^{(r-q) dt}` exactly: the discounted spot is a martingale under the scheme at any step size (tested with a forward at 1 and 4 steps). All of the scheme's bias is in the law of the variance path. That is also what makes `S(T)` a valid control variate in the bias study.

**Correlated normals.** Factor 0 drives the variance, factor 1 is the independent part of the spot: a 2x2 Cholesky factor written out by hand. Dimension numbering is the engine's (`step * 2 + factor`), so both normals of a step come from one Philox call.

## H3. The Feller condition, and why Euler breaks for the CIR process

**What the condition says.** `2 kappa theta >= sigma_v^2` if and only if the variance process never reaches zero. Exactly: `v(t+dt)` given `v(t)` is a scaled noncentral chi-square with `d = 4 kappa theta / sigma_v^2` degrees of freedom. A squared Bessel process of dimension `d` hits zero iff `d < 2`.

**Physically.** At `v = 0` the noise term vanishes (it is proportional to `sqrt(v)`) and only the drift `kappa theta` is left, pushing up. Near zero it is a race between that upward push and the noise `sigma_v sqrt(v)`. If the push is strong enough (`kappa theta >= sigma_v^2 / 2`) the process is turned back before it arrives. If not, it reaches zero, is instantly reflected, and comes back again and again. The stationary law is Gamma with shape `2 kappa theta / sigma_v^2`: when the shape is below 1 the density is infinite at zero. For set A the shape is 0.04, so the variance sits near zero almost all of the time and occasionally bursts. Markets calibrate to this regime routinely (equity and FX smiles need a large vol of vol), so it is the normal case, not a corner case.

**Why Euler breaks.**
1. *It can go negative at any step size.* The Euler increment is Gaussian, so `P(v(t+dt) < 0 | v(t)) = Phi(-(v + kappa(theta - v) dt) / (sigma_v sqrt(v dt))) > 0`. The true transition density has no mass below zero.
2. *The convergence theory does not apply.* Euler's weak order 1 is proved for Lipschitz coefficients. `sqrt(v)` has an infinite derivative at 0. If the process stays away from 0 (Feller holds) that hardly matters; if it lives at 0, the scheme is being used exactly where its assumptions fail.
3. *The Gaussian step is the wrong shape near zero.* The true conditional law near `v = 0` with `d < 2` is strongly skewed: a spike at zero and a long right tail. A symmetric Gaussian with the same mean and variance puts a large part of its mass below zero, and every fix (truncate, reflect, absorb) then distorts the distribution of the integrated variance, which is what the option price depends on.
4. *Direction of the bias.* The spot sees `v+ >= v`. The stored `v` has roughly the right mean, so the variance the spot actually accumulates, the integral of `v+`, is too large. Calls come out too expensive (measured, H5).

**What goes wrong when Feller fails, in one sentence.** The exact process spends most of its time at or near zero, which is exactly where the Euler step is least accurate, so the bias constant is enormous even where the rate still looks like first order.

**Interview questions.**
- *Why does Euler break for the CIR variance process?* The Euler step is Gaussian, so it puts mass below zero, where the square root is undefined. The fixes keep it running but the convergence proofs need a Lipschitz diffusion and `sqrt(v)` is not Lipschitz at zero. When the Feller condition fails the true process sits near zero most of the time, so the scheme is wrong most of the time.
- *What does the Feller condition mean physically?* Whether mean reversion can keep the variance off zero. At zero there is no noise, only the drift `kappa theta`. If `2 kappa theta >= sigma_v^2` the drift wins and zero is never reached; otherwise the variance touches zero and bounces. It is the dimension-2 threshold of a squared Bessel process.
- *Is a model that violates Feller broken?* No. The process is still well defined and non-negative; zero is just reachable. Calibrated equity parameters usually violate it. What breaks is naive simulation, not the model.
- *Does full truncation make Euler correct?* It makes it usable. It is still a biased scheme whose bias constant explodes as `2 kappa theta / sigma_v^2` falls.

## H4. Andersen's QE scheme with martingale correction (QE-M)

**Idea.** Do not discretise the SDE for `v`. Sample `v(t+dt)` from a simple distribution that matches the exact conditional mean and variance of the CIR process and has the right shape, including near zero.

**Step 1: exact conditional moments.** With `E = e^{-kappa dt}`:

    m   = theta + (v - theta) E
    s^2 = v sigma_v^2 E (1 - E) / kappa + theta sigma_v^2 (1 - E)^2 / (2 kappa)
    psi = s^2 / m^2

**Step 2: sample v' = v(t+dt).** `psi` measures how far the law is from Gaussian-like.
- `psi <= psi_c = 1.5` (variance well away from zero): a squared shifted normal, which is what a noncentral chi-square looks like for a large noncentrality.

      b^2 = 2/psi - 1 + sqrt(2/psi) sqrt(2/psi - 1),   a = m / (1 + b^2),   v' = a (b + Z_v)^2

- `psi > psi_c` (variance near zero): a point mass at zero plus an exponential tail, which is what the true density looks like there.

      p = (psi - 1)/(psi + 1),   beta = (1 - p)/m,   v' = 0 if U <= p,  else  log((1 - p)/(1 - U)) / beta

Both branches reproduce `m` and `s^2` exactly, and `v' >= 0` always. The quadratic branch is valid for `psi <= 2`, the exponential for `psi >= 1`; any switch point in [1, 2] works and Andersen reports the choice hardly matters.

**Step 3: the spot.** Integrate the variance SDE to remove `dW_v` from the spot equation and approximate the time integral of `v` by the trapezoid rule (`gamma1 = gamma2 = 1/2`):

    log S' = log S + (r - q) dt + K0 + K1 v + K2 v' + sqrt(K3 v + K4 v') Z_2
    K1 = (dt/2)(kappa rho / sigma_v - 1/2) - rho / sigma_v
    K2 = (dt/2)(kappa rho / sigma_v - 1/2) + rho / sigma_v
    K3 = K4 = (dt/2)(1 - rho^2)
    K0 = -rho kappa theta dt / sigma_v

The correlation enters through `K2 v'`: a move in the variance moves the spot directly, with no correlated normal needed. `Z_2` is independent of `Z_v`.

**Step 4: martingale correction.** With the plain `K0`, `E[S' | S, v] != S e^{(r-q)dt}`: the discounted spot drifts, by a small amount per step. QE-M replaces `K0` by the value that makes it exact, using the moment generating function of `v'`, which is known in closed form for both branches. With `A = K2 + K4/2`:

    K0* = -log M - (K1 + K3/2) v,      M = E[e^{A v'} | v]
    quadratic:    M = exp(A b^2 a / (1 - 2 A a)) / sqrt(1 - 2 A a)        needs A < 1/(2a)
    exponential:  M = p + beta (1 - p) / (beta - A)                       needs A < beta

For `rho <= 0`, `A <= 0` and both conditions always hold. For `rho > 0` and a large step `M` can be infinite (a real moment explosion of the scheme); on those paths the code falls back to the plain `K0`. That fallback only avoids a NaN: the conditional mean of the spot is infinite there whatever the drift constant. It needs `dt` of 2 years or more per step and a variance above about 5 to fire (REVIEW.md F9) and has no test. Tested: the forward is repriced within 4 standard errors on both parameter sets (`rho < 0`) and on a `rho = +0.7` set, where `A > 0`.

**Implementation choices.**
- **`U = Phi(Z_v)`.** The exponential branch needs a uniform, the engine supplies normals. `Phi(Z)` is exactly uniform, so the scheme still uses two normals per step and the `Model` concept and the dimension numbering are unchanged. I use `1 - U = Phi(-Z_v)` computed with `erfc`, which is accurate in the tail where the large values of `v'` come from. Alternative: add a uniform draw to `NormalSource` (a core change for one model). Cost: one `erfc` per path-step in the exponential branch.
- **The branch is per path.** The loop is not vectorisable as written. Not measured against a branch-free version.
- **`sigma_v > 0` and `kappa > 0` are required** (the constants divide by them). For `sigma_v = 0` use the Euler scheme. A violation produces NaN, which the engine turns into a `std::domain_error` (R2).

**Alternatives.**
- Broadie-Kaya exact simulation: no bias at all, but each step samples the integrated variance by numerically inverting a characteristic function containing Bessel functions. Far slower per path, and the bias-free property is lost anyway if the inversion is truncated for speed.
- Andersen's TG (truncated Gaussian) scheme: similar accuracy, needs a tabulated root.
- Milstein or implicit Milstein on `v`: better strong order where Feller holds, same problems at zero.
- Glasserman-Kim gamma expansion: near-exact, more machinery.

QE is the usual default because it is nearly as cheap as Euler and its bias is small at a few steps per year.

**Interview questions.**
- *How does QE differ from Euler in one sentence?* Euler approximates the SDE's increments; QE approximates the transition distribution, matching its first two moments exactly and its shape near zero, so nothing ever goes negative.
- *What is the martingale correction for?* A discretised spot generally does not satisfy `E[S_T] = F`: forwards are mispriced and put-call parity fails inside the simulation. QE-M adjusts the drift constant per step using the known moment generating function of the sampled variance so the discounted spot is exactly a martingale. That also lets me use `S_T` as a control variate with an exact mean.
- *Why does the scheme switch at psi = 1.5?* The quadratic form can only match moments for psi <= 2 and the exponential form for psi >= 1. Anything between works; the result is insensitive to it.

## H5. Bias against variance, and how to split a compute budget

**Two errors.** A discretised Monte Carlo price has a bias (from the time step; more paths do not touch it) and a statistical error (from the sample; more steps do not touch it):

    MSE = bias^2 + variance,     bias ~ c M^-p,     variance = s^2 / N

with M steps, N paths, weak order p, per-path standard deviation s. The reported standard error estimates only the second term.

**Measuring a bias.** bias = E[scheme] - reference, so it needs (a) a reference far more accurate than the bias (H1) and (b) a standard error well below the bias. For (b) the study uses up to 2^26 paths and `S(T)` as a control variate through the existing `price_cv`. The control is legitimate only because `E[S(T)] = F` holds exactly under both schemes (H2, H4), so it removes noise and cannot shift the mean. Same-sample beta has an O(1/N) bias (V2), about 1e-7 here.

**Measured** (`docs/results/heston.md` section 2; set A = Andersen case I, Feller ratio 0.04; set B = Feller ratio 1.78).

| | Set A, price 13.08 | Set B, price 9.24 |
|---|---|---|
| Euler at the coarsest grid | +6.38 (dt = 1) | +0.26 (2 steps) |
| Euler bias ratio per doubling of steps | 1.7 to 2.1 | 2.8 to 3.7 |
| Euler at the finest resolved grid | +0.064 at 1280 steps | +0.0075 at 16 steps; from 32 steps a bound (under about 0.004) |
| QE-M at the coarsest grid | +0.22 (dt = 1) | 0.022 at worst |
| QE-M resolved (above 5 SE) down to | 40 steps (0.011) | 8 steps (0.004) |

- QE-M at 10 steps on set A has a smaller bias than Euler at 320.
- Euler on set B: a single power law through the resolved rows gives p = 1.73, but that is a fit through a crossover, not an order. `bias = c1 dt + c2 dt^2` fits the rows from 4 to 128 steps (chi-square 4.6 on 4 degrees of freedom) with c1 = 0.038 +/- 0.009 and c2 = 1.10 +/- 0.04: first order with a small constant, the second-order term being larger for fewer than about 30 steps. See R3.
- QE-M's bias changes sign on both sets, so no clean order can be read off. On set B the one-step bias (-0.0018) is smaller than the two-step bias (-0.022): a cancellation, not accuracy.
- Rows where the bias is under about 5 standard errors bound the bias; they do not measure it. They are listed in the results file. Resolving them needs about 100 times more paths or a better control.

**Optimal split for a fixed budget B = N x M path-steps.** Substitute N = B / M:

    MSE(M) = c^2 M^-2p + s^2 M / B
    dMSE/dM = 0   =>   M* = (2 p c^2 B / s^2)^(1/(2p+1)),     N* = B / M*
    at the optimum:  bias^2 / variance = 1 / (2p),     RMSE ~ B^(-p/(2p+1))

For p = 1: M* ~ B^(1/3), RMSE ~ B^(-1/3), and the squared bias should be half the variance. The convergence rate is worse than the B^(-1/2) of unbiased Monte Carlo: a biased scheme is taxed twice.

**Shown empirically** (section 3). For each budget and each step count the study runs 200 independent simulations with N = B / M paths and takes the root mean square of (price - reference). That is the MSE measured directly, with no model.

| Scheme, set | Fitted p | Predicted exponent | Best steps observed, budget x8 each time |
|---|---|---|---|
| Euler, A | 0.96 | 0.342 | 160, 320, 640 |
| Euler, B | 1.73 (local slope, see R3) | 0.224 | 4, 8, 8, 16 |
| QE-M, A | 2.14 (3 rows, not meaningful) | 0.189 | 20, 40, 40 |
| QE-M, B | 1.18 (rough) | 0.298 | 1, 1, 1 |

- Euler, set A: the optimum doubles for every 8-fold budget, i.e. B^(1/3), and the best RMSE halves (0.90, 0.45, 0.22), i.e. B^(-1/3). The continuous formula predicts 160, 333, 684.
- Euler, set B: 512 times the budget moves the optimum from 4 to 16 steps, exponent 0.22 against the fitted 0.224. Both come from the same coarse rows, so this is consistency, not confirmation; the exponent should rise toward 1/3 at larger budgets (R3).
- The model RMSE sqrt(bias^2 + s^2/N) built from the section 2 numbers matches the observed RMSE to within 2 to 3 of the latter's sampling errors (5% each) across 102 cells; the largest deviations are -14% and +15%. The runs share seeds across schemes and budgets, so the cells are not independent.
- QE-M reaches an RMSE 3.5 to 4.9 times lower than Euler at equal path-step budget on set A. On set B the figure is 1.5 to 1.9 once the one-step grid is left out (its small bias is a cancellation; with it the ratio reads 4.4). A QE-M step costs 1.5 to 1.6 Euler steps (single-run timing), which the path-step budget ignores.
- The grid is powers of two, so "best steps" is only located to a factor of two. The exponents are consistent with theory; they are not a precise fit.

**Alternatives not built.** Richardson extrapolation (combine M and 2M steps to cancel the leading bias term: raises p, needs a clean expansion, which QE-M on these sets does not show); multilevel Monte Carlo (Giles: spend most paths on coarse grids and correct with coupled fine-coarse differences, bringing the cost back to about eps^-2). Both are natural follow-ups and both need the bias order measured first, which is what this study does.

**Interview questions.**
- *How would you choose time steps versus paths?* Balance the two errors. With weak order p the bias is c M^-p and the variance s^2/N. For a budget B = N M the MSE is minimised at M* proportional to B^(1/(2p+1)), where squared bias is 1/(2p) of the variance. For a first-order scheme that is M ~ B^(1/3): eight times the budget means twice the steps and four times the paths. I measure c and p from a pilot bias study against a reference, then check the optimum directly. For Euler on a Feller-violating set the measured optimum went 160, 320, 640 steps as the budget went up 8x each time.
- *Your standard error is 0.002. Is the price good to 0.002?* Only if the bias is smaller. The standard error measures sampling noise for the discretised model, not the distance to the true model. Euler at one step per year had a standard error of 0.004 and a bias of 6.4.
- *How do you measure a discretisation bias at all?* Against an independent reference (here the Fourier price), with enough paths and a control variate that the standard error is well below the bias, and I say so where it is not.
- *What is the convergence rate of a first-order scheme in total work?* RMSE ~ work^(-1/3), against work^(-1/2) for an exact scheme. Multilevel Monte Carlo recovers the -1/2.
- *Why not just use a tiny time step?* Cost is paths times steps. At a fixed budget every extra step is paid for in paths, so past M* the variance grows faster than the bias falls. In the table, 128 steps is 2 to 5 times worse in RMSE than the optimum.

## H6. The smile from Monte Carlo prices

**Pipeline.** For each strike: QE-M price (32 steps, 2^22 paths) -> `implied_vol` (V6) -> implied vol. The out-of-the-money option is priced at each strike (put below spot, call from spot up), because its implied vol is better conditioned (V6). The same seed is used at every strike, so the smile is smooth in the strike: errors move the curve as a whole instead of adding independent noise to each point. Error bars are the 95% price bounds pushed through the solver. Output: `docs/results/heston_smile.csv` for plotting.

**Why rho < 0 gives skew.** With negative correlation a falling spot comes with rising variance. Down moves are amplified and up moves damped, so the risk-neutral distribution of log S has a fat left tail and a thin right tail. Out-of-the-money puts are worth more than a lognormal with the at-the-money vol says, calls less; expressed as implied vol, low strikes are high and high strikes low. To first order the slope of the smile at the money is proportional to `rho sigma_v`. Measured at sigma_v = 0.4: IV(90) - IV(110) = +5.09, +0.26, -5.03 vol points for rho = -0.7, 0, +0.7.

**Why sigma_v gives curvature.** With rho = 0, conditional on the variance path the price is Black-Scholes with the realised average variance, so the Heston price is an average of Black-Scholes prices over a random variance (Hull-White mixing). Away from the money the Black-Scholes price is convex in the variance, so by Jensen the average exceeds the price at the average variance: both wings rise, and more so the more the variance moves. That is excess kurtosis. Measured at rho = 0: curvature 0.89, 3.05, 8.31 vol points for sigma_v = 0.2, 0.4, 0.8. At the money the price is concave in variance, so the at-the-money vol falls: 19.78, 19.20, 17.54 against sqrt(v0) = 20.

**The other parameters.** `v0` sets the level at short maturity, `theta` the level at long maturity, `kappa` how fast the smile flattens with maturity (and it trades off against sigma_v, which is why calibration is poorly identified).

**Accuracy.** Monte Carlo implied vols are within 0.05 vol points of the semi-analytic ones at all 65 points, at most 1.8 standard errors.

**Interview questions.**
- *Why is there a skew in equity options?* Empirically, vol rises when the market falls (leverage, and demand for downside protection). In Heston that is rho < 0: the left tail is fatter than lognormal, so low strikes carry a higher implied vol. rho sets the slope, vol-of-vol the curvature, and the product rho sigma_v the at-the-money skew.
- *What does a smile mean under rho = 0?* A symmetric (in log-moneyness) smile from the mixing of Black-Scholes prices over random variance: fat tails on both sides, kurtosis without skewness.
- *Why does Heston struggle with short-dated skew?* A diffusion needs time to build skewness: the skew it generates goes to a finite limit as T -> 0, while market short-dated skews keep steepening roughly like T^(-1/2). Matching them forces a huge vol of vol, which is why calibrated parameters violate Feller. Jumps or rough volatility fix that. (Standard result; not measured in this project.)
- *Why invert the out-of-the-money option?* In the money, the price is intrinsic value plus a small time value, and the time value is what carries the vol. The same absolute Monte Carlo error is a much larger relative error on the time value.

## H7. Tests and their tolerances

| Test | Checks | Tolerance |
|---|---|---|
| Gauss-Kronrod | one 15-point panel integrates x^22 exactly; adaptive on a peak and on a half-line oscillating integrand | 1e-15, 1e-10, 1e-12 |
| Published values | Broadie-Kaya x2, Andersen I and II, Lewis x5 calls and one put | half the last printed digit; 1e-10 for Lewis |
| Black-Scholes limit | sigma_v = 0 equals Black-Scholes; error falls 10x when sigma_v does; deterministic-variance case | 1e-10 |
| Martingale | forward repriced by both schemes at 1 and 4 steps, and by QE-M on set A | 4 SE |
| QE-M convergence `[slow]` | set B at 16 steps, set A at 80 steps, 10^6 paths | 4 SE + 0.02 |
| Euler convergence `[slow]` | set B: bias visible at 2 steps (more than 4 SE), gone at 128 | 4 SE + 0.01 |

The additive allowances are for the remaining step bias. They are above what the bias study allows for it (QE-M: under about 0.002 on B at 16 steps and about 0.01 on A at 80 steps; Euler B at 128 steps: under about 0.003; all three are below 5 standard errors there, so these are bounds, not measurements) and far below a wrong scheme: Euler at the same 80 steps on set A is off by 1.06. The standard error in these tests is about 0.01 to 0.02, so 4 SE dominates the tolerance.

**Not tested.** Euler convergence on set A (it needs thousands of steps to get inside any reasonable tolerance, which is the finding, not a test); the QE-M fallback branch for an infinite moment. Out-of-the-money strikes, `rho > 0` and Heston regression pins were added after the review: see R1 and R5.

---

# Fixes after the independent review (2026-11-16)

Numbered R1, R2, ... One section per fix in `docs/REVIEW.md`'s top 5. Findings are referred to by their REVIEW.md number (F1, F2, ...).

## R1. Heston tests that can see the correlation (F1)

**Problem.** Every Heston pricing test used an at-the-money call. On set B that price is 9.2425 at `rho = -0.7` and 9.2236 at `rho = 0`, inside the test tolerance, and the martingale test cannot see `rho` at all. The review showed that the Euler scheme with the correlation deleted passed the whole suite.

**Choice.** Two new `[slow]` tests in `tests/test_heston.cpp`:
- Set B, K = 80 put and K = 120 call, Euler at 128 steps and QE-M at 16 steps, 10^6 paths. Tolerance 4 SE (about 0.02) plus the same step-bias allowance as the existing tests (0.01 Euler, 0.02 QE-M). With `rho = 0` the reference prices are 0.90 instead of 1.33 and 2.70 instead of 1.84, twenty times the tolerance.
- QE-M with `rho = +0.7` (the smile set, T = 0.5, 32 steps): forward at 4 SE, K = 90 put and K = 120 call at 4 SE + 0.01. No earlier test had `rho > 0`, where the martingale correction uses `A > 0`.

**Measured when written** (seed 20261116): Euler errors -0.011 and -0.006 (SE 0.005); QE-M +0.002 and -0.004; `rho = +0.7`: forward z = -0.75, errors +0.001 and -0.007.

**Alternatives.** Testing an implied-vol skew (IV(90) - IV(110)) directly: closer to what the model is for, but it pulls the solver into a scheme test. A higher-order moment of log S: needs its own closed form. Two wing prices against the existing reference need nothing new.

**Not done.** A test for the QE-M infinite-moment fallback (F9). It cannot fire below `dt = 2` years per step.

**Interview question.** *Your Heston test passes. What would it miss?* Before this fix: the correlation, because at-the-money prices barely depend on it. A test has power only against bugs that move the quantity it checks, so I test the wings, where `rho` moves the price by 30 to 50%.

## R2. NaN results throw (F2)

**Problem.** `HestonQE` divides by `sigma_v` and `kappa`. With `sigma_v = 0` every path was NaN, and `finalize` reported price NaN with standard error 0, because `std::max(0.0, NaN)` is 0.

**Choice.** `finalize` throws `std::domain_error` when the payoff sum is NaN (`engine/mc_engine.hpp`). It is the one place every estimator goes through (`price`, `estimate`, pilot runs), so one check covers all models and payoffs, present and future. `finalize` and `finalize_cv` are no longer `noexcept`. No result bit changes; the regression pins pass.

**Alternatives.** (a) A `validate()` member required by the `Model` concept: clearer messages, but every model and every future model has to get it right, and it changes the concept. (b) Checking parameters inside `step`: it is `noexcept` and runs once per block per step. (c) Making QE-M handle `sigma_v = 0`: a different formula for a case the Euler scheme already covers.

**Tradeoff.** The message cannot name the bad parameter; it says to check the model parameters and gives the QE-M requirements. Parameters that are wrong but produce finite numbers (a negative `Gbm::vol`, which gives the same law as its absolute value) are not caught.

**Test.** `HestonQE` with `sigma_v = 0` throws; `HestonEuler` with the same parameters does not.

**Interview question.** *Why did a NaN price come with a standard error of zero?* The variance was clamped at zero with `max(0, x)` to absorb rounding, and every comparison with NaN is false, so `max` returned 0. A guard meant for a one-ulp negative variance hid a total failure. NaN has to be checked for explicitly; it does not propagate through `max`, `min` or comparisons.

## R4. Where the Heston reference values come from (F7)

Checked on 2026-11-16 against what could be opened online.

| Rows | Status | Evidence |
|---|---|---|
| Lewis, 5 calls and 1 put | **Verified.** | Alan Lewis's post "Heston - Reference Prices", Wilmott forum, December 2015 (`forum.wilmott.com/viewtopic.php?p=775463`): r = 1/100, q = 2/100, S0 = 100, T = 1, V0 = 4/100, and in his notation a = 1, b = 4, c = 1, rho = -1/2 (so kappa = 4, theta = a/b = 0.25, sigma_v = 1). All six values match to the 16 or 17 digits typed here. |
| Broadie-Kaya, 6.8061 and 34.9998 | **Confirmed through a secondary source.** | A 2025 paper (arXiv:2504.06942) lists both parameter sets and both prices and attributes them to Broadie and Kaya (2006). The original (*Operations Research* 54(2), 217-231) was downloaded, but its tables could not be read by machine here, so the table numbers are not confirmed. |
| "Andersen" 13.085 and 16.649 | **Parameters verified; the prices are not citations.** | Table 1 of Andersen's working paper ("Efficient Simulation of the Heston Stochastic Volatility Model", December 2006 version) gives cases I, II, III: vol of vol 1, 0.9, 1; kappa 0.5, 0.3, 1; rho -0.9, -0.5, -0.3; T = 10, 15, 5; V(0) = theta = 4%, 4%, 9%; X(0) = 100. That paper tabulates biases, and neither 13.085 nor 16.649 appears in its text. They are recalled values that this code reproduces to three decimals. The published journal version was not checked (paywalled). |

**Consequences.** The study table's column is now "Reference", and the two rows are labelled "Andersen case I/II parameters (value recalled)". The test comments say the same. The claim "reproduces published values from three sources" is replaced by: one verified 15-digit source, one source confirmed second-hand, and two self-consistent values on Andersen's parameters.

**Why the reference price is still trustworthy.** Six values agreeing with an independent author to 3e-14 cannot happen with a wrong characteristic function or quadrature. The Black-Scholes limit and the two simulation schemes are independent of all of this.

**Interview question.** *Where do your benchmark numbers come from?* Lewis's high-precision reference prices, which I checked digit by digit against his post, and Broadie-Kaya's two test prices. I also use Andersen's two hard parameter sets, but the prices I compare with there are not from his paper, and I say so.

## R5. Pins for the estimators and Heston, an independent barrier check, and the VRF identity (F8, test table)

**Pins.** `tests/test_regression.cpp` gains: an antithetic price and a control-variate price with a pilot sample (GBM, 3 steps so the carried half-pair is replayed, block size 1000, 1 and 3 threads), pinned to the bit; and Heston Euler and QE-M on set A at `dt = 1` (both QE-M branches in use). GCC 13, Clang 18 and MSVC agree on every bit of the GBM pins.

**Why the Heston pins are not exact.** Under MSVC the last bit of the QE-M price and standard error differed between two builds of the same source with the same flags (a scratch program and the test binary): price `...955` against `...956`, standard error `...984` against `...985`. I did not chase the cause; the likely one is the auto-vectoriser choosing a vector `exp` in one translation unit and the scalar one in the other. A bit-exact pin would then fail when unrelated code in the test file changed. The Heston pins compare to 1e-13 relative instead. Any real change (stream, factor order, branch) moves the price by 1e-3 or more, so nothing is lost. This also qualifies C7: "bitwise identical for one binary" stands, but two MSVC binaries built from the same source are not guaranteed to agree.

**Barrier.** The continuous up-and-out formula had only limit checks and a 2% Monte Carlo comparison. New test: given `S_T`, a Brownian bridge in log space crosses `log B` with probability `exp(-2 ln(B/S0) ln(B/S_T) / (sigma^2 T))` whatever the drift, so the price is a one-dimensional integral of `phi(z) (S_T - K) (1 - that)` over `K < S_T < B`. It uses the existing adaptive Gauss-Kronrod and shares nothing with the reflection formula. Agreement to 1e-12 on three parameter sets, including `q > r`.

**VRF identity.** With beta from the pricing sample, `VRF (1 - corr^2) = (n-2)/(n-1)` for any data, so the old "variance reduced as 1/(1 - rho^2)" check could not fail. It now runs only for the pilot beta, where it tests that the pilot estimate is near-optimal. V2 and `tier1.md` note 1 say so.

**Interview question.** *How do you test a closed form you have no table for?* With a second derivation that shares no step with the first. For the barrier that is conditioning on the terminal value and using the bridge crossing probability, which turns the price into an integral I can compute to 1e-13.

## R3. The Heston write-up: one threshold, a two-term fit, corrected claims (F3 to F6)

(Out of numerical order: it was written last, after the study was rerun.)

**One threshold.** `heston_study` has a single constant `kResolved = 5`. The ratio column and the order fits use it, and the text uses the same rule: above 5 standard errors a bias is a measurement, below it a bound. Before, the text said 5 and the code used 3, so a 3.3 SE row fed a fit and a ratio was printed between two 4 SE rows of opposite sign. Alternative: keep 3 SE and say so. At 3 SE one in a few hundred pure-noise rows passes, and a log-log fit is sensitive to exactly those rows.

**Two-term fit.** For Euler the study now also fits `bias = c1 dt + c2 dt^2` by weighted least squares over the rows finer than the one with the largest bias. It is linear in the signed bias, so unresolved rows can be included with their weights instead of being selected by size (selection on |bias| > k SE biases a fit upward). Result on set B: c1 = 0.038 +/- 0.009, c2 = 1.10 +/- 0.04, chi-square 4.6 on 4 degrees of freedom. Result on set A: chi-square 76 on 5, so no smooth expansion describes that regime, which is itself the point of H3.

**Why "order 1.7" was wrong.** `c steps^-p` has one term. When a small first-order term sits under a larger second-order one, the fitted p is whatever local slope the chosen rows have, here 1.7 between 2 and 32 steps. It is not a property of the scheme and it does not extrapolate: the power law predicts a bias of 0.0002 at 128 steps where the table shows 0.0011 +/- 0.0007. The power-law fit is kept in the output because the budget formula needs a (c, p) pair, but it is labelled a local slope.

**Corrected claims.** "Within 5% in every cell" became "within 2 to 3 sampling errors; largest deviations -14% and +15%", with the note that the 200 runs share seeds across schemes and budgets. "QE-M 4.4 times lower RMSE on set B" became 1.5 to 1.9, because the 4.4 used the one-step grid whose small bias is a cancellation. This section and `heston.md` supersede the earlier wording.

**Not done.** The run that would resolve Euler B's first-order constant directly: 64, 128, 256 steps at 2^30 paths, about 30 minutes. The two-term fit is evidence for first order, not proof.

**Interview questions.**
- *You measured order 1.7 for a first-order scheme. What happened?* I fitted one power law across a crossover. The bias is c1 dt + c2 dt^2 with a small c1, so on coarse grids the second-order term dominates and the local slope is between 1 and 2. A two-term fit gives a first-order constant about four standard errors from zero and fits all rows; the single power law does not.
- *When is a measured bias a measurement?* When it is several standard errors from zero. I use 5. Below that I quote a bound, and I do not take logs or ratios of it.

---

# Delta-hedging simulator (2026-11-16)

Numbered D0, D1, ... Every number quoted is from `docs/results/hedging.md` (524,288 scenarios per row). Convention throughout: P&L is the option **seller's**, measured at expiry; S0 = 100, r = 0.03, T = 1.

## D0. What was added and what was not changed

| File | What it holds |
|---|---|
| `hedging/delta_hedge.hpp` | `HedgeSpec`, `HedgeSample`, `simulate_delta_hedge`, `leland_vol`, `moments` |
| `apps/hedging_study.cpp` | prints every table in `docs/results/hedging.md`, writes `docs/results/hedging_pnl.csv` |
| `tests/test_hedging.cpp` | attribution identity, thread independence, mean, 1/sqrt(n) slope, path dependence, Leland |

The engine is untouched. The simulator is `generate_paths` (full path stored) inside `run_blocks`, as the core engine's table said it would be.

**Choice: the hedger's beliefs are separate from the world.** `HedgeSpec` holds what the hedger uses (strike, r, q, the vol the option is sold and marked at, the vol inside the delta, the cost rate). The `Model` that generates paths is a separate argument. Experiment (a) is `Gbm{vol = mark_vol}`, (b) is `Gbm` with another vol, (c) is `HestonQE`: model misspecification is just passing a different model, with no special code path. `mark_vol` and `hedge_vol` are separate so "hedge at implied" and "hedge at realised" are both expressible.

**Choice: return every sample, in path order.** The result is `std::vector<HedgeSample>` with element i = path i. Each block returns its own vector and the blocks are concatenated in block order, so the output is identical for any thread count and block size (tested bitwise). Alternative: reduce to `BlockStats` as `price()` does. That gives mean and standard error only, and this study needs skew, kurtosis, quantiles, per-path differences and a CSV. Cost: 64 bytes per scenario (34 MB at 524,288), and one vector allocation per block.

**Choice: an event loop per path, path-major.** For each path the loop walks time with five scalars (spot, cash, shares, the marked option, the discount to expiry). Alternative: time-major over the block, like the models. The work per step is one or two Black-Scholes evaluations (`erfc`, `exp`, `log`), which do not vectorise anyway, and the path-major loop is the one that reads like a trading day. Not measured against the alternative.

**`PathView` exposes only spots** (noted in the Heston section). That is all a Black-Scholes delta hedger sees, so nothing had to change. A hedger who used the Heston variance (a Heston delta, or a vega hedge) would need the state row exposed.

**Shortcuts, stated.** Calls only. One model step per rebalance, so under Heston n is also the discretisation (hedging.md (c) notes it). Costs are charged on rebalances only, not on the setup trade or the unwind (both independent of n). Paths use the risk-neutral drift; a real-world drift can be simulated by giving the model a different `rate` from the spec's, which nothing tests.

## D1. The bookkeeping, and the gamma-theta identity

**Accounts.** Sell the call for V, hold Delta shares, the rest in cash B. Marked to model, the book is worth

    Pi = B + Delta S - V(S, t; sigma_imp),        Pi(0) = 0,   Pi(T) = terminal P&L

because at expiry V is the payoff. Over one step, before the rebalance (which moves value between cash and shares and changes nothing):

    dPi = r B dt + q Delta S dt   +   Delta dS   -   dV
          (carry)                     (hedge)        (option)

**Taylor-expand the option** (Ito in the limit): `dV = Theta dt + Delta dS + 1/2 Gamma dS^2 + ...`. The Delta dS terms cancel. That is what "delta-hedged" means, and it leaves

    dPi = carry - Theta dt - 1/2 Gamma dS^2

**Use the Black-Scholes PDE at the implied vol** to turn theta into gamma. With Pi = 0 the cash is B = V - Delta S, so carry = (r V - (r - q) S Delta) dt, and the PDE

    Theta + (r - q) S Delta + 1/2 sigma_imp^2 S^2 Gamma - r V = 0

says carry - Theta dt = 1/2 sigma_imp^2 S^2 Gamma dt. Therefore

    dPi = 1/2 Gamma S^2 ( sigma_imp^2 dt - (dS/S)^2 )

This is the identity. Theta (net of carry) is the rent the seller collects, priced at the vol the option was sold at; gamma is what the seller pays, at the squared move that actually happens. Replacing (dS/S)^2 by sigma_real^2 dt and carrying each step's P&L to expiry:

    P&L(T) = integral_0^T  e^{r (T - t)}  1/2 Gamma(S_t, t; sigma_imp) S_t^2 (sigma_imp^2 - sigma_real^2) dt

**Sign for a short option.** Gamma > 0 for the option, the seller is short it, so the seller earns when implied > realised and loses when realised > implied. Checked: realised 0.25 against implied 0.20 gives -2.0221; realised 0.15 gives +1.9705.

**What the code computes.** `HedgeSample::pnl` is cash + shares - payoff, from the cash account alone. Separately, each step's dPi is split into `gamma` (-1/2 Gamma dS^2), `theta` (-Theta dt), `carry` (actual interest and dividends), `delta` ((hedge delta - marked delta) dS, zero for the standard hedge), `cost`, and `residual` (the step's dPi minus the others: the third-order terms of the Taylor expansion). Greeks are at the start of the step, at the implied vol. The telescoped sum must equal `pnl`: measured difference at most 2.0e-13, tested at 1e-10 on every path with every feature switched on.

**Alternative.** Report only `pnl` and compute gamma P&L after the fact from the path. Accumulating inside the loop costs nothing (the Greeks are already there from the mark) and makes the identity a test of the cash bookkeeping instead of an assertion.

**Honest point about `residual`.** Defining the residual as "the rest" makes the per-step split add up by construction. What is *not* by construction is that the sum of steps equals the cash-account P&L: that needs Pi(0) = 0, every rebalance to be value-neutral except for the fee, interest and dividends to be credited once, and V(T) to be the payoff. A fee charged but not deducted, or a dividend credited to both accounts, breaks it.

**Interview questions.**
- *Why do you lose money hedging a short option when realised vol is above implied?* Because delta hedging turns the option into a bet on variance. After the delta terms cancel, each step's P&L is 1/2 Gamma S^2 times (implied variance x dt minus the squared return). Theta pays me at the implied variance rate; gamma charges me the realised squared move. Being short gamma means I rebalance by buying after rises and selling after falls, and each round trip costs in proportion to the move squared. If the stock moves more than I was paid for, the charges exceed the rent. In my run, selling at 20 vol and realising 25 lost 2.02 on a 5.29 premium, exactly e^{rT} times the price difference between the two vols.
- *Is that loss the same on every path?* Only on average. The integrand is weighted by dollar gamma, Gamma S^2, which is large when the spot is near the strike close to expiry and near zero far from it. A path that drifts away from the strike early loses little; one that sits on the strike loses a lot. So the vol bet's payoff is path-dependent, unlike a variance swap, whose weighting is constant.
- *Where does theta come from in that story?* The Black-Scholes PDE: Theta = -1/2 sigma^2 S^2 Gamma + carry terms. Theta is not an independent Greek; it is gamma priced at the implied vol.

## D2. The mean cannot test the hedge; hedging at implied against realised vol

**The mean is hedge-independent.** Paths are simulated under the risk-neutral drift, where the discounted stock (with dividends) is a martingale. The gain from any trading strategy in it has zero expectation, so

    E[P&L] = e^{rT} ( V(sigma_imp) - V(sigma_real) )     for every hedge ratio, every n

A simulator with the wrong delta, a delta of zero, or a delta lagged by a step passes any test on the mean. The test file says so next to the mean tests. What the hedge controls is the **spread**, so the tests that see the delta are the 1/sqrt(n) slope and the path-dependence test.

**Hedging at the implied vol** (the trader's default: it is the delta of the model the book is marked with). The P&L is the gamma integral above, path by path. To check that, the simulator accumulates `gamma_dollar` = sum of e^{r(T-t)} 1/2 Gamma S^2 dt, and the study compares `pnl` with `(imp^2 - real^2) x gamma_dollar` on each path: correlation 0.52, 0.82, 0.95 at n = 64, 256, 1024 (realised 0.25), the gap shrinking like 1/sqrt(n). But the P&L's own standard deviation stops near 1.0: it is the spread of the gamma integral across paths and no amount of rebalancing removes it.

**Hedging at the realised vol** (if you knew it). Then the hedge replicates the option's true value V_real exactly, and what is left is a fixed amount: the premium received minus the true value, grown at r. The standard deviation falls like 1/sqrt(n) with no floor (0.2881 at n = 1024 against 1.0108). The catch is the mark-to-market: the book is marked at implied but hedged at realised, so the marked delta is not hedged and the daily P&L swings with the spot (the `delta` column, standard deviation 0.95 at n = 64) even though the total at expiry is nearly certain.

**The Riemann-sum caveat.** The discrete `gamma_dollar` uses the gamma at the start of each step. At n = 16 its mean is 11 to 16 SE away from the exact value; from n = 256 it is within 2.2 SE. The P&L itself has the exact mean at every n.

**Interview questions.**
- *You are short an option, implied is 20, you believe realised will be 25. Which vol do you put in your delta?* Either gives the same expected P&L. Hedging at realised locks in the difference in option values, with certainty at expiry, but the daily mark-to-market is noisy because the desk's marked delta is unhedged. Hedging at implied gives smooth daily P&L, 1/2 Gamma S^2 (implied^2 - realised^2) dt each day with a known sign, but the total depends on the path. Desks usually hedge at implied because the book is marked at implied and because nobody knows realised in advance.
- *Does the drift of the stock matter for the hedged P&L?* Not in continuous time for a correct hedge: the delta cancels the dS term whatever its drift. With discrete hedging or a wrong vol in the delta, the drift enters at second order. My study uses the risk-neutral drift only.

## D3. Discrete hedging error scales like 1/sqrt(n)

**Why.** With realised = implied = sigma, one step's P&L is 1/2 Gamma S^2 sigma^2 dt (1 - Z^2) with Z standard normal: mean zero, standard deviation proportional to dt. Steps are uncorrelated (each has conditional mean zero given the past). So

    Var(P&L) ~ sum over n steps of 1/2 (Gamma S^2 sigma^2)^2 dt^2  =  (sigma^4 dt / 2) integral E[(Gamma S^2)^2] dt   ~  1/n

and the standard deviation is proportional to 1/sqrt(n): four times the trading for half the risk.

**Measured.** `std x sqrt(n)` is flat to a few percent from n = 16 to 1024 at all three strikes. A log-log fit gives -0.490 to -0.491 over n >= 16 and -0.493 to -0.497 over n >= 128. These differ from -0.5 by more than the error bars (0.0004 to 0.0010): the constant is still converging from below, so the local slope approaches -0.5 without being there at n = 1024. I report the fitted numbers and the reason, not "-0.5".

**The test** fits n = 16, 64, 256, 1024 at K = 90 and K = 110 with 16,384 scenarios each and requires the slope within 0.03 of -0.5. The tolerance covers the 0.01 pre-asymptotic offset plus the fit's own noise. A hedge with the wrong vol in the delta has a floor (D2) and fails it: in the (b) table, hedging at 0.20 in a 0.25 world takes the standard deviation only from 2.44 to 1.01 over n = 16 to 1024, where 1/sqrt(n) would divide it by 8. Not checked: how small a delta error the test still catches.

**Interview question.** *How much does hedging twice as often help?* It divides the standard deviation of the hedging error by sqrt(2). The error per step is a mean-zero term of size dt, there are 1/dt of them and they are uncorrelated, so the variance is of order dt. For a one-year at-the-money call at 20 vol, weekly hedging leaves roughly 10% of the premium as one standard deviation and daily about 5%.

## D4. Heston dynamics with a Black-Scholes hedge

**Setup.** The world is Heston (set B: v0 = theta = 0.04, kappa = 2, sigma_v = 0.3, rho = -0.7). The hedger sells at the Heston price, which is a fair price, and hedges with the Black-Scholes delta at that price's implied vol, held fixed. The comparison is GBM at the same implied vol, so the two rows differ only in the dynamics.

**What it shows.** The mean is zero in both (fair sale, D2). Under Heston the standard deviation at n = 64 is about double (1.75 against 0.84 at K = 100) and has a floor: 1.51 at n = 1024, where GBM has fallen to 0.21. The distribution is skewed left at every strike (-1.33, -0.82, -0.54 against about -0.2), and the 1% quantile is about -5 against about -2.2.

**Why.** Apply D1 with the instantaneous variance v_t in place of sigma_real^2: the P&L is the integral of 1/2 Gamma S^2 (sigma_imp^2 - v_t) dt plus the error of using the wrong delta. Two things follow. The integral of v_t is random, so even continuous hedging leaves risk: the option has vega and the stock cannot hedge it. And with rho < 0 the variance is high when the spot has fallen, so the large losses (v_t well above sigma_imp^2) cluster on down moves: left skew. A Black-Scholes delta also ignores that vol moves with spot; with rho < 0 the "right" delta for a call is lower than the Black-Scholes one.

**Not done.** Hedging with the Heston delta, a minimum-variance delta, or adding a second option to hedge vega. Each needs the variance state, which `PathView` does not expose.

**Interview question.** *You hedge with Black-Scholes but the world has stochastic vol. What goes wrong?* On average nothing, if the price was fair. But the risk no longer goes to zero as I hedge more often, because I am short vega and the stock does not hedge vol. And the P&L is skewed against me: with negative spot-vol correlation, vol rises when the market falls, which is when my short gamma costs the most. In my run the 1% worst outcome was more than twice as bad as under GBM, with the same premium and the same hedging frequency.

## D5. Transaction costs and Leland's volatility

**Cost model.** A rebalance of x shares at spot S costs k S |x| (k is one-way, proportional). 

**Cost grows like sqrt(n).** Over a step the delta changes by about Gamma dS, so the trade is Gamma S sigma sqrt(dt) |Z| shares and its expected cost is

    k S x Gamma S sigma sqrt(dt) x E|Z|  =  sqrt(2/pi) k sigma Gamma S^2 sqrt(dt)

per step, with 1/dt steps: total proportional to 1/sqrt(dt) = sqrt(n). Measured: the mean loss doubles each time n quadruples, and this formula with the measured dollar gamma matches the mean to within 0.0004 from n = 1024 (and overstates it at n = 4: -0.128 against -0.110).

**The tradeoff.** Hedging error variance ~ a/n (D3); squared cost ~ b k^2 n. Their sum is smallest at n* ~ sqrt(a/b)/k: there is a best rebalancing frequency and it falls as costs rise. Measured root-mean-square P&L is smallest at n = 256 for k = 0.0005 and n = 64 for k = 0.002 (grid of factors of 4). At n = 4096 with k = 0.002 the expected loss is 77% of the premium. Continuous rebalancing is not the ideal that costs slightly spoil; with any k > 0 its cost is infinite, because Brownian paths have infinite total variation.

**Leland (1985).** Charge for the costs through the vol. Hedging at sigma_L earns extra gamma income 1/2 Gamma S^2 (sigma_L^2 - sigma^2) dt per step; set it equal to the expected cost above:

    sigma_L^2 = sigma^2 ( 1 + sqrt(8/pi) k / (sigma sqrt(dt)) )

(Leland writes it with a round-trip cost; with one-way k the constant is sqrt(8/pi).) Sell *and* hedge at sigma_L, so the gamma in the income and the gamma in the trades are the same function.

**Measured.** It removes the mean loss to within the error bars in 11 of 12 rows; the largest remaining mean is +0.5% of the premium (n = 4, k = 0.002, the one resolved row), against losses of 2% to 77% unadjusted. For k = 0.002 the z-values drift from positive at small n to negative at large n, so a small bias remains that these runs bound but do not measure. So: approximately yes, to first order. The standard deviation also keeps falling with n under Leland, because the gamma income and the cost are both proportional to the path's dollar gamma and offset path by path.

**What Leland does not fix.** The price. sigma_L rises without bound as dt falls: 0.2843 at n = 4096 with k = 0.002, premium 8.62 against 5.29. In the limit the call is priced at the stock price and the hedge is to buy one share and hold it. The adjustment tells you what frequent hedging costs; it does not make it cheap. Also: the formula is a first-order expansion in the step, it assumes the cost stays small relative to sigma sqrt(dt), and for an option *buyer* the sign flips (sigma^2 (1 - ...)), which can go negative. As I recall it, Kabanov and Safarian showed that Leland's replication claim does not hold in the limit for a fixed k; I have not opened that paper.

**Alternatives not built.** Move-based rebalancing (trade only when the delta is off by more than a band), which is what the optimal policy looks like (Whalley-Wilmott); fixed costs per trade.

**Interview questions.**
- *What happens as the rebalancing frequency goes to infinity with transaction costs?* The hedging error goes to zero like 1/sqrt(n), but the cost goes to infinity like sqrt(n). Each rebalance trades an amount proportional to the stock's move, about sqrt(dt), and there are 1/dt of them, so the total traded is of order 1/sqrt(dt). That is the infinite variation of Brownian motion showing up as a bill. So there is an interior optimum where the marginal reduction in risk equals the marginal cost, and it moves to less frequent hedging as costs rise. In practice people hedge on bands, not on a clock.
- *How do you price an option when hedging is costly?* Leland's answer is to raise the vol for a seller so that the extra gamma income pays the expected rebalancing cost: sigma^2 times (1 + sqrt(8/pi) k / (sigma sqrt(dt))) with one-way cost k. I checked it: it brings the mean P&L from a loss of 19% of the premium at daily-ish hedging with 20 bp costs back to zero within my error bars. But the adjusted vol depends on the hedging frequency and blows up as dt goes to zero, which is the same tradeoff in price form.

## D6. Tests and what they would not catch

| Test | Tolerance | Would not catch |
|---|---|---|
| Attribution adds up (GBM with q > 0, three vols and costs; plain GBM; Heston; K = 90 and 110) | 1e-10 per path | An error that is consistent between the cash account and the mark, e.g. a wrong Black-Scholes price used for both the sale and the mark. The mean tests see that one. |
| Thread and block-size independence | bitwise | Nothing known. |
| Mean zero at the true vol (K = 90, 110) | 4 SE, and SE < 1% of premium | **Any error in the delta** (D2). |
| Mean against e^{rT}(V_imp - V_real), both signs | 4 SE; sign at 5 SE | Any error in the delta. |
| Slope of std against n | within 0.03 of -0.5 | A delta error whose floor is below the n = 1024 hedging error (about 4% of premium at K = 110); a slope wrong by less than 0.03. |
| Path dependence | std(P&L - prediction) and std(hedged at realised) both under half of std(P&L), n = 1024 | A `gamma_dollar` wrong by a constant factor near 1: the bound is loose. The study's z-columns are the sharp check. |
| Leland | adjusted mean under 20% of the unadjusted loss | A wrong constant in `leland_vol` within about 20%. The study table is the sharp check. |
