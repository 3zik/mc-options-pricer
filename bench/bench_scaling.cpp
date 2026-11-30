// (c) Thread scaling of the whole engine. Wall-clock time: the calling thread
// only waits, so its CPU time means nothing.
#include <cstdint>

#include "common.hpp"
#include "mcp/engine/mc_engine.hpp"
#include "mcp/payoffs/european.hpp"
#include "mcp/payoffs/path_dependent.hpp"

namespace {

using namespace mcp;

template <class P>
void run(benchmark::State& st, const P& payoff, std::uint64_t n_paths, std::size_t n_steps,
         std::size_t block_size) {
    McConfig cfg;
    cfg.n_paths = n_paths;
    cfg.n_steps = n_steps;
    cfg.block_size = block_size;
    cfg.n_threads = static_cast<unsigned>(st.range(0));
    for (auto _ : st)
        benchmark::DoNotOptimize(price(bench::kModel, payoff, bench::kMaturity, cfg));
    st.SetItemsProcessed(bench::items(st, static_cast<std::size_t>(n_paths * n_steps)));
}

// European call, one step: 40 KB of scratch per worker, never leaves L1/L2.
void BM_Scaling_European(benchmark::State& st) {
    run(st, EuropeanCall{bench::kStrike}, std::uint64_t{1} << 24, 1, 1024);
}
BENCHMARK(BM_Scaling_European)->Apply(bench::thread_args)->UseRealTime()
    ->Unit(benchmark::kMillisecond);

// 252-step arithmetic Asian with the whole path stored. Items are path-steps.
// Block 1024: 2.1 MB per worker, more than a core's 512 KB L2.
void BM_Scaling_Asian252_Block1024(benchmark::State& st) {
    run(st, ArithmeticAsianCall{bench::kStrike}, std::uint64_t{1} << 17, 252, 1024);
}
BENCHMARK(BM_Scaling_Asian252_Block1024)->Apply(bench::thread_args)->UseRealTime()
    ->Unit(benchmark::kMillisecond);

// Block 64: 131 KB per worker, inside L2.
void BM_Scaling_Asian252_Block64(benchmark::State& st) {
    run(st, ArithmeticAsianCall{bench::kStrike}, std::uint64_t{1} << 17, 252, 64);
}
BENCHMARK(BM_Scaling_Asian252_Block64)->Apply(bench::thread_args)->UseRealTime()
    ->Unit(benchmark::kMillisecond);

}  // namespace
