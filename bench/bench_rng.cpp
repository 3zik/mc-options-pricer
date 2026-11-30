// (d) RNG throughput: Philox4x32-10 vs std::mt19937_64, and the stages that
// turn bits into a terminal spot. Everything works on 1024-element buffers.
#include <cmath>
#include <cstdint>
#include <random>
#include <span>
#include <vector>

#include "common.hpp"
#include "mcp/rng/inverse_normal.hpp"
#include "mcp/rng/normal_source.hpp"
#include "mcp/rng/philox.hpp"

namespace {

using namespace mcp;
using bench::kBlock;

// --- raw 64-bit words ---------------------------------------------------------

void BM_Bits_Philox(benchmark::State& st) {
    const rng::Key key{42u, 0u};
    std::uint32_t i = 0;
    for (auto _ : st) {
        std::uint64_t acc = 0;
        for (std::size_t k = 0; k < kBlock / 2; ++k) {  // one call = two 64-bit words
            const rng::Counter r = rng::philox4x32_10({i++, 0u, 0u, 0u}, key);
            acc ^= (std::uint64_t{r[1]} << 32 | r[0]) ^ (std::uint64_t{r[3]} << 32 | r[2]);
        }
        benchmark::DoNotOptimize(acc);
    }
    st.SetItemsProcessed(bench::items(st, kBlock));
}
BENCHMARK(BM_Bits_Philox);

void BM_Bits_Mt19937_64(benchmark::State& st) {
    std::mt19937_64 gen(42);
    for (auto _ : st) {
        std::uint64_t acc = 0;
        for (std::size_t k = 0; k < kBlock; ++k) acc ^= gen();
        benchmark::DoNotOptimize(acc);
    }
    st.SetItemsProcessed(bench::items(st, kBlock));
}
BENCHMARK(BM_Bits_Mt19937_64);

// --- standard normals ---------------------------------------------------------

// Both halves of each Philox call used (multi-step and two-factor paths).
void BM_Normals_Philox_Pair(benchmark::State& st) {
    const rng::PhiloxNormal src(42);
    std::vector<double> z0(kBlock / 2), z1(kBlock / 2);
    std::uint64_t first = 0;
    for (auto _ : st) {
        src.fill_pair(first, 0, z0, z1);
        first += kBlock / 2;
        benchmark::DoNotOptimize(z0.data());
        benchmark::DoNotOptimize(z1.data());
        benchmark::ClobberMemory();
    }
    st.SetItemsProcessed(bench::items(st, kBlock));
}
BENCHMARK(BM_Normals_Philox_Pair);

// One normal per Philox call (what a one-step European run does).
void BM_Normals_Philox_Single(benchmark::State& st) {
    const rng::PhiloxNormal src(42);
    std::vector<double> z(kBlock);
    std::uint64_t first = 0;
    for (auto _ : st) {
        src.fill(first, 0, z);
        first += kBlock;
        benchmark::DoNotOptimize(z.data());
        benchmark::ClobberMemory();
    }
    st.SetItemsProcessed(bench::items(st, kBlock));
}
BENCHMARK(BM_Normals_Philox_Single);

// mt19937_64 through the same bits -> uniform -> inverse CDF as Philox.
void BM_Normals_Mt19937_64_InverseCdf(benchmark::State& st) {
    std::mt19937_64 gen(42);
    std::vector<double> z(kBlock);
    for (auto _ : st) {
        for (double& v : z) {
            const std::uint64_t bits = gen();
            v = rng::inverse_normal_cdf(rng::to_open_unit(static_cast<std::uint32_t>(bits),
                                                          static_cast<std::uint32_t>(bits >> 32)));
        }
        benchmark::DoNotOptimize(z.data());
        benchmark::ClobberMemory();
    }
    st.SetItemsProcessed(bench::items(st, kBlock));
}
BENCHMARK(BM_Normals_Mt19937_64_InverseCdf);

// What most code does: the standard library's distribution.
void BM_Normals_Mt19937_64_StdNormal(benchmark::State& st) {
    std::mt19937_64 gen(42);
    std::normal_distribution<double> dist;
    std::vector<double> z(kBlock);
    for (auto _ : st) {
        for (double& v : z) v = dist(gen);
        benchmark::DoNotOptimize(z.data());
        benchmark::ClobberMemory();
    }
    st.SetItemsProcessed(bench::items(st, kBlock));
}
BENCHMARK(BM_Normals_Mt19937_64_StdNormal);

// --- stage costs --------------------------------------------------------------

// Inverse normal CDF alone, on uniforms that already exist.
void BM_Stage_InverseCdf(benchmark::State& st) {
    std::mt19937_64 gen(42);
    std::vector<double> u(kBlock), z(kBlock);
    for (double& v : u) {
        const std::uint64_t bits = gen();
        v = rng::to_open_unit(static_cast<std::uint32_t>(bits),
                              static_cast<std::uint32_t>(bits >> 32));
    }
    for (auto _ : st) {
        for (std::size_t i = 0; i < kBlock; ++i) z[i] = rng::inverse_normal_cdf(u[i]);
        benchmark::DoNotOptimize(z.data());
        benchmark::ClobberMemory();
    }
    st.SetItemsProcessed(bench::items(st, kBlock));
}
BENCHMARK(BM_Stage_InverseCdf);

// exp over one block of log-spots (Gbm::spot).
void BM_Stage_Exp(benchmark::State& st) {
    std::vector<double> x = bench::normals(kBlock), s(kBlock);
    for (double& v : x) v = 4.6 + 0.2 * v;
    for (auto _ : st) {
        bench::kModel.spot(ConstRows{x.data(), kBlock, kBlock}, std::span<double>(s));
        benchmark::DoNotOptimize(s.data());
        benchmark::ClobberMemory();
    }
    st.SetItemsProcessed(bench::items(st, kBlock));
}
BENCHMARK(BM_Stage_Exp);

}  // namespace
