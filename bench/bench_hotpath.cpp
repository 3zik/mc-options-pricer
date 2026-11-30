// Before/after benchmarks for the hot-path fixes. Results are written to stdout.
#include <cstdint>

#include "common.hpp"
#include "mcp/engine/mc_engine.hpp"
#include "mcp/hedging/delta_hedge.hpp"
#include "mcp/payoffs/european.hpp"

namespace {

using namespace mcp;

// Small pricing runs, as bump Greeks, pilot samples and tests make them.
// Args: paths, threads requested.
void BM_SmallRun(benchmark::State& st) {
    McConfig cfg;
    cfg.n_paths = static_cast<std::uint64_t>(st.range(0));
    cfg.n_threads = static_cast<unsigned>(st.range(1));
    const EuropeanCall payoff{bench::kStrike};
    for (auto _ : st)
        benchmark::DoNotOptimize(price(bench::kModel, payoff, bench::kMaturity, cfg));
    st.SetItemsProcessed(bench::items(st, static_cast<std::size_t>(cfg.n_paths)));
}
BENCHMARK(BM_SmallRun)->ArgNames({"paths", "threads"})
    ->ArgsProduct({{1024, 4096, 16384, 65536}, {1, 16}})
    ->UseRealTime()->Unit(benchmark::kMicrosecond);

// Delta-hedging simulator. Args: rebalances per path, threads. Items are path-steps.
void BM_Hedge(benchmark::State& st) {
    McConfig cfg;
    cfg.n_paths = std::uint64_t{1} << 16;
    cfg.n_steps = static_cast<std::size_t>(st.range(0));
    cfg.n_threads = static_cast<unsigned>(st.range(1));
    const hedging::HedgeSpec spec{.strike = 100.0, .maturity = 1.0, .rate = 0.05, .div = 0.0,
                                  .mark_vol = 0.2, .hedge_vol = 0.2};
    for (auto _ : st) benchmark::DoNotOptimize(simulate_delta_hedge(bench::kModel, spec, cfg));
    st.SetItemsProcessed(bench::items(st, static_cast<std::size_t>(cfg.n_paths * cfg.n_steps)));
}
BENCHMARK(BM_Hedge)->ArgNames({"steps", "threads"})->ArgsProduct({{1, 4, 64}, {1, 16}})
    ->UseRealTime()->Unit(benchmark::kMillisecond);

}  // namespace
