// (b) Structure-of-arrays vs array-of-structures, and per-path vs block generation.
//
// The SoA kernels call the engine's own code (Gbm::step, Gbm::spot,
// EuropeanCall, BlockStats::of) on precomputed normals, so they are the
// engine minus the random numbers. The AoS and fused versions do the same
// arithmetic in the same order.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <span>
#include <vector>

#include "common.hpp"
#include "mcp/engine/accumulator.hpp"
#include "mcp/engine/mc_engine.hpp"
#include "mcp/payoffs/european.hpp"
#include "mcp/payoffs/path_dependent.hpp"
#include "mcp/rng/inverse_normal.hpp"
#include "mcp/rng/philox.hpp"
#include "mcp/util/aligned_buffer.hpp"

namespace {

using namespace mcp;

// PathBlock's five per-path quantities, interleaved.
struct PathAos {
    double z, carry, x, spot, sample;
};

const double kDrift = (bench::kModel.rate - bench::kModel.div -
                       0.5 * bench::kModel.vol * bench::kModel.vol) * bench::kMaturity;
const double kDiffusion = bench::kModel.vol * std::sqrt(bench::kMaturity);

std::vector<PathAos> make_aos(std::size_t n) {
    const std::vector<double> z = bench::normals(n);
    std::vector<PathAos> p(n);
    for (std::size_t i = 0; i < n; ++i) p[i] = {z[i], 0.0, 0.0, 0.0, 0.0};
    return p;
}

// --- the GBM step alone: x += drift + diffusion * z ---------------------------
// 1024 paths stay in L1. 2^20 paths are 16 MB (SoA: the two arrays the loop
// reads) or 40 MB (AoS: every field comes along), so the loop runs at the
// speed of memory.

void BM_Step_SoA(benchmark::State& st) {
    const auto n = static_cast<std::size_t>(st.range(0));
    const std::vector<double> src = bench::normals(n);
    AlignedBuffer z(n), x(n);
    std::copy(src.begin(), src.end(), z.data());
    for (auto _ : st) {
        bench::kModel.step(MutRows{x.data(), n, n}, ConstRows{z.data(), n, n}, bench::kMaturity);
        benchmark::DoNotOptimize(x.data());
        benchmark::ClobberMemory();
    }
    st.SetItemsProcessed(bench::items(st, n));
}
BENCHMARK(BM_Step_SoA)->Arg(1024)->Arg(1 << 20);

void BM_Step_AoS(benchmark::State& st) {
    const auto n = static_cast<std::size_t>(st.range(0));
    std::vector<PathAos> p = make_aos(n);
    for (auto _ : st) {
        for (PathAos& a : p) a.x += kDrift + kDiffusion * a.z;
        benchmark::DoNotOptimize(p.data());
        benchmark::ClobberMemory();
    }
    st.SetItemsProcessed(bench::items(st, n));
}
BENCHMARK(BM_Step_AoS)->Arg(1024)->Arg(1 << 20);

// --- one block, normals to statistics: step, exp, payoff, ordered sum ---------

void BM_Block_SoA(benchmark::State& st) {
    const std::size_t n = bench::kBlock;
    const std::vector<double> src = bench::normals(n);
    AlignedBuffer z(n), x(n), s(n), out(n);
    std::copy(src.begin(), src.end(), z.data());
    const EuropeanCall payoff{bench::kStrike};
    for (auto _ : st) {
        const MutRows state{x.data(), n, n};
        bench::kModel.init(state);
        bench::kModel.step(state, ConstRows{z.data(), n, n}, bench::kMaturity);
        bench::kModel.spot(state, std::span<double>(s.data(), n));
        payoff(PathView{ConstRows{s.data(), n, n}, 1}, std::span<double>(out.data(), n));
        benchmark::DoNotOptimize(BlockStats::of(std::span<const double>(out.data(), n)));
    }
    st.SetItemsProcessed(bench::items(st, n));
}
BENCHMARK(BM_Block_SoA);

// Same arithmetic, one fused loop over an array of structs.
void BM_Block_AoS(benchmark::State& st) {
    std::vector<PathAos> p = make_aos(bench::kBlock);
    const double x0 = std::log(bench::kModel.spot0);
    for (auto _ : st) {
        BlockStats stats;
        for (PathAos& a : p) {
            a.x = x0;
            a.x += kDrift + kDiffusion * a.z;
            a.spot = std::exp(a.x);
            a.sample = std::max(a.spot - bench::kStrike, 0.0);
            stats.sum += a.sample;
            stats.sum_sq += a.sample * a.sample;
        }
        benchmark::DoNotOptimize(stats);
        benchmark::DoNotOptimize(p.data());
    }
    st.SetItemsProcessed(bench::items(st, bench::kBlock));
}
BENCHMARK(BM_Block_AoS);

// --- per-path vs block generation, whole engine, one thread -------------------

constexpr std::uint64_t kPaths = std::uint64_t{1} << 20;

// The textbook loop: one path at a time, everything in registers, no arrays.
// It draws the same normals and sums in the same order as the engine does
// with a single block.
void BM_Naive_PerPathLoop(benchmark::State& st) {
    const rng::Key key{42u, 0u};
    const double x0 = std::log(bench::kModel.spot0);
    for (auto _ : st) {
        BlockStats stats;
        for (std::uint64_t i = 0; i < kPaths; ++i) {
            const rng::Counter r = rng::philox4x32_10(
                {static_cast<std::uint32_t>(i), static_cast<std::uint32_t>(i >> 32), 0u, 0u}, key);
            const double z = rng::inverse_normal_cdf(rng::to_open_unit(r[0], r[1]));
            double x = x0;
            x += kDrift + kDiffusion * z;
            const double v = std::max(std::exp(x) - bench::kStrike, 0.0);
            stats.sum += v;
            stats.sum_sq += v * v;
        }
        benchmark::DoNotOptimize(stats);
    }
    st.SetItemsProcessed(bench::items(st, kPaths));
}
BENCHMARK(BM_Naive_PerPathLoop)->Unit(benchmark::kMillisecond);

// The engine at block sizes from 1 (per-path generation) upwards.
void BM_Engine_BlockSize(benchmark::State& st) {
    McConfig cfg;
    cfg.n_paths = kPaths;
    cfg.n_threads = 1;
    cfg.block_size = static_cast<std::size_t>(st.range(0));
    const EuropeanCall payoff{bench::kStrike};
    for (auto _ : st)
        benchmark::DoNotOptimize(price(bench::kModel, payoff, bench::kMaturity, cfg));
    st.SetItemsProcessed(bench::items(st, kPaths));
}
BENCHMARK(BM_Engine_BlockSize)->RangeMultiplier(8)->Range(1, 1 << 18)->Arg(1024)
    ->Unit(benchmark::kMillisecond);

// 64-step arithmetic Asian: the block stores the whole path, 69 arrays of
// block_size doubles (35 KB at 64 paths, 565 KB at 1024, 9 MB at 16384).
void BM_Engine_BlockSize_Asian64(benchmark::State& st) {
    McConfig cfg;
    cfg.n_paths = std::uint64_t{1} << 16;
    cfg.n_steps = 64;
    cfg.n_threads = 1;
    cfg.block_size = static_cast<std::size_t>(st.range(0));
    const ArithmeticAsianCall payoff{bench::kStrike};
    for (auto _ : st)
        benchmark::DoNotOptimize(price(bench::kModel, payoff, bench::kMaturity, cfg));
    st.SetItemsProcessed(bench::items(st, static_cast<std::size_t>(cfg.n_paths * cfg.n_steps)));
}
BENCHMARK(BM_Engine_BlockSize_Asian64)->RangeMultiplier(4)->Range(16, 1 << 14)
    ->Unit(benchmark::kMillisecond);

}  // namespace
