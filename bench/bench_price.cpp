// Smoke benchmark: proves the Google Benchmark wiring builds and runs.
// The detailed benchmarks (dispatch, layout, scaling, RNG) are in the other bench/ files.
#include <benchmark/benchmark.h>

#include <cstdint>

#include "mcp/engine/mc_engine.hpp"
#include "mcp/models/gbm.hpp"
#include "mcp/payoffs/european.hpp"

static void BM_PriceEuropeanCall(benchmark::State& state) {
    const mcp::Gbm model{100.0, 0.05, 0.0, 0.2};
    mcp::McConfig cfg;
    cfg.n_paths = static_cast<std::uint64_t>(state.range(0));
    cfg.n_threads = 1;
    for (auto _ : state) {
        benchmark::DoNotOptimize(mcp::price(model, mcp::EuropeanCall{100.0}, 1.0, cfg));
    }
    state.SetItemsProcessed(state.iterations() * state.range(0));
}
BENCHMARK(BM_PriceEuropeanCall)->Arg(1 << 16);
