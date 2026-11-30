// (e) What the deterministic reduction costs, against the reductions people
// write first. Every variant simulates the same paths with the engine's own
// block code; only where the samples are summed differs.
#include <atomic>
#include <cmath>
#include <cstdint>
#include <span>
#include <vector>

#include "common.hpp"
#include "mcp/engine/accumulator.hpp"
#include "mcp/engine/mc_engine.hpp"
#include "mcp/payoffs/european.hpp"

namespace {

using namespace mcp;
using bench::kBlock;

constexpr std::uint64_t kPaths = std::uint64_t{1} << 22;

struct Scratch {
    PathBlock blk;
    unsigned worker;
};

// Simulates kPaths European call samples on `threads` workers and hands each
// block's samples to sink(worker index, samples).
template <class Sink>
void simulate(unsigned threads, Sink&& sink) {
    const rng::PhiloxNormal normals(42);
    const EuropeanCall payoff{bench::kStrike};
    std::atomic<unsigned> next_worker{0};
    const auto make_scratch = [&] {
        return Scratch{PathBlock(kBlock, 1, 1, 1), next_worker.fetch_add(1)};
    };
    const auto block_fn = [&](Scratch& s, std::uint64_t first, std::size_t n) {
        const PathView paths =
            generate_paths(bench::kModel, normals, bench::kMaturity, 1, false, first, n, s.blk);
        const std::span<double> samples = s.blk.samples(n);
        payoff(paths, samples);
        sink(s.worker, std::span<const double>(samples));
        return char{};
    };
    run_blocks<char>(kPaths, kBlock, threads, make_scratch, block_fn);
}

// The sum every variant must reproduce (to rounding).
double reference_sum() {
    static const double sum = [] {
        double s = 0.0;
        simulate(1, [&](unsigned, std::span<const double> x) { s += BlockStats::of(x).sum; });
        return s;
    }();
    return sum;
}

void finish(benchmark::State& st, double sum) {
    if (!(std::abs(sum / reference_sum() - 1.0) < 1e-9)) st.SkipWithError("wrong sum");
    st.SetItemsProcessed(bench::items(st, static_cast<std::size_t>(kPaths)));
}

// The engine: one slot per block, pairwise tree. Bitwise reproducible.
void BM_Reduce_Deterministic(benchmark::State& st) {
    McConfig cfg;
    cfg.n_paths = kPaths;
    cfg.n_threads = static_cast<unsigned>(st.range(0));
    const EuropeanCall payoff{bench::kStrike};
    for (auto _ : st)
        benchmark::DoNotOptimize(price(bench::kModel, payoff, bench::kMaturity, cfg));
    st.SetItemsProcessed(bench::items(st, static_cast<std::size_t>(kPaths)));
}

struct alignas(64) PaddedSums {
    double sum = 0.0, sum_sq = 0.0;
    char pad[48] = {};  // explicit, so MSVC does not warn (C4324) about padding
};

// One private accumulator per thread, each on its own cache line, added up at
// the end. Fast, but the grouping of the additions depends on the schedule.
void BM_Reduce_PerThread(benchmark::State& st) {
    const auto threads = static_cast<unsigned>(st.range(0));
    double sum = 0.0;
    for (auto _ : st) {
        std::vector<PaddedSums> acc(threads);
        simulate(threads, [&](unsigned w, std::span<const double> x) {
            const BlockStats b = BlockStats::of(x);
            acc[w].sum += b.sum;
            acc[w].sum_sq += b.sum_sq;
        });
        sum = 0.0;
        for (const PaddedSums& a : acc) sum += a.sum;
        benchmark::DoNotOptimize(sum);
    }
    finish(st, sum);
}

// Shared atomics, one fetch_add per block.
void BM_Reduce_AtomicPerBlock(benchmark::State& st) {
    const auto threads = static_cast<unsigned>(st.range(0));
    double result = 0.0;
    for (auto _ : st) {
        std::atomic<double> sum{0.0}, sum_sq{0.0};
        simulate(threads, [&](unsigned, std::span<const double> x) {
            const BlockStats b = BlockStats::of(x);
            sum.fetch_add(b.sum, std::memory_order_relaxed);
            sum_sq.fetch_add(b.sum_sq, std::memory_order_relaxed);
        });
        result = sum.load();
        benchmark::DoNotOptimize(result);
    }
    finish(st, result);
}

// Shared atomics, one fetch_add per path: the naive version.
void BM_Reduce_AtomicPerPath(benchmark::State& st) {
    const auto threads = static_cast<unsigned>(st.range(0));
    double result = 0.0;
    for (auto _ : st) {
        std::atomic<double> sum{0.0}, sum_sq{0.0};
        simulate(threads, [&](unsigned, std::span<const double> x) {
            for (const double v : x) {
                sum.fetch_add(v, std::memory_order_relaxed);
                sum_sq.fetch_add(v * v, std::memory_order_relaxed);
            }
        });
        result = sum.load();
        benchmark::DoNotOptimize(result);
    }
    finish(st, result);
}

// Per-thread accumulators updated in memory once per path. `volatile` makes
// every update a real load and store, which is what `sums[tid] += x` compiles
// to when the compiler cannot prove the array does not alias the samples.
// Packed: 16 bytes each, four threads' accumulators share a cache line.
// Padded: one cache line each. The code is otherwise identical.
struct PackedVolatile {
    volatile double sum = 0.0, sum_sq = 0.0;
};
struct alignas(64) PaddedVolatile {
    volatile double sum = 0.0, sum_sq = 0.0;
    char pad[48] = {};
};

template <class Acc>
void per_path_in_memory(benchmark::State& st) {
    const auto threads = static_cast<unsigned>(st.range(0));
    double sum = 0.0;
    for (auto _ : st) {
        std::vector<Acc> acc(threads);
        simulate(threads, [&](unsigned w, std::span<const double> x) {
            Acc& a = acc[w];
            for (const double v : x) {
                a.sum = a.sum + v;
                a.sum_sq = a.sum_sq + v * v;
            }
        });
        sum = 0.0;
        for (const Acc& a : acc) sum += a.sum;
        benchmark::DoNotOptimize(sum);
    }
    finish(st, sum);
}
void BM_Reduce_PerThreadPerPath_Packed(benchmark::State& st) {
    per_path_in_memory<PackedVolatile>(st);
}
void BM_Reduce_PerThreadPerPath_Padded(benchmark::State& st) {
    per_path_in_memory<PaddedVolatile>(st);
}

void reduce_args(benchmark::internal::Benchmark* b) {
    const unsigned hw = std::max(1u, std::thread::hardware_concurrency());
    b->ArgName("threads")->Arg(1);
    if (hw / 2 > 1) b->Arg(hw / 2);
    if (hw > 1) b->Arg(hw);
    b->UseRealTime()->Unit(benchmark::kMillisecond);
}
BENCHMARK(BM_Reduce_Deterministic)->Apply(reduce_args);
BENCHMARK(BM_Reduce_PerThread)->Apply(reduce_args);
BENCHMARK(BM_Reduce_AtomicPerBlock)->Apply(reduce_args);
BENCHMARK(BM_Reduce_AtomicPerPath)->Apply(reduce_args);
BENCHMARK(BM_Reduce_PerThreadPerPath_Packed)->Apply(reduce_args);
BENCHMARK(BM_Reduce_PerThreadPerPath_Padded)->Apply(reduce_args);

// --- the summation itself, single thread --------------------------------------

// The engine's in-block sum: one addition chain, in path order.
void BM_Sum_Ordered(benchmark::State& st) {
    const std::vector<double> x = bench::spots(kBlock);
    for (auto _ : st) benchmark::DoNotOptimize(BlockStats::of(x));
    st.SetItemsProcessed(bench::items(st, kBlock));
}
BENCHMARK(BM_Sum_Ordered);

// Four interleaved chains. Still a fixed order, so still reproducible, but a
// different order: adopting it would change the last bits of every price.
void BM_Sum_FourLanes(benchmark::State& st) {
    const std::vector<double> x = bench::spots(kBlock);
    for (auto _ : st) {
        double s[4] = {}, q[4] = {};
        for (std::size_t i = 0; i + 4 <= x.size(); i += 4) {
            for (std::size_t k = 0; k < 4; ++k) {
                s[k] += x[i + k];
                q[k] += x[i + k] * x[i + k];
            }
        }
        BlockStats b{x.size(), (s[0] + s[1]) + (s[2] + s[3]), (q[0] + q[1]) + (q[2] + q[3])};
        benchmark::DoNotOptimize(b);
    }
    st.SetItemsProcessed(bench::items(st, kBlock));
}
BENCHMARK(BM_Sum_FourLanes);

// Combining the per-block statistics of a 2^24-path run (16384 blocks).
std::vector<BlockStats> block_stats() {
    const std::vector<double> x = bench::spots(16384);
    std::vector<BlockStats> b(x.size());
    for (std::size_t i = 0; i < b.size(); ++i) b[i] = {1024, x[i], x[i] * x[i]};
    return b;
}

void BM_Combine_Pairwise(benchmark::State& st) {
    const std::vector<BlockStats> b = block_stats();
    for (auto _ : st)
        benchmark::DoNotOptimize(pairwise_reduce(std::span<const BlockStats>(b)));
    st.SetItemsProcessed(bench::items(st, b.size()));
}
BENCHMARK(BM_Combine_Pairwise)->Unit(benchmark::kMicrosecond);

void BM_Combine_Linear(benchmark::State& st) {
    const std::vector<BlockStats> b = block_stats();
    for (auto _ : st) {
        BlockStats total;
        for (const BlockStats& s : b) total = merge(total, s);
        benchmark::DoNotOptimize(total);
    }
    st.SetItemsProcessed(bench::items(st, b.size()));
}
BENCHMARK(BM_Combine_Linear)->Unit(benchmark::kMicrosecond);

}  // namespace
