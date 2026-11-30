// (a) Static vs virtual payoff dispatch.
//
// Kernel benchmarks evaluate the payoff alone on one block of 1024 terminal
// spots that stays in L1. Price benchmarks run the whole engine, where the
// payoff is a small part of the per-path cost.
#include <cstdint>
#include <memory>
#include <random>
#include <span>
#include <vector>

#include "common.hpp"
#include "mcp/engine/mc_engine.hpp"
#include "mcp/payoffs/european.hpp"
#include "mcp/payoffs/virtual_payoff.hpp"

namespace {

using namespace mcp;
using bench::kBlock;

PathView view(const std::vector<double>& s) {
    return {ConstRows{s.data(), s.size(), s.size()}, 1};
}

// The kind is a run-time value, so the compiler cannot know the dynamic type
// at the call site and cannot devirtualise.
std::unique_ptr<IPayoff> make_payoff(std::int64_t kind) {
    switch (kind) {
        case 0: return std::make_unique<VirtualCall>(bench::kStrike);
        case 1: return std::make_unique<VirtualBlockCall>(bench::kStrike);
        default: return std::make_unique<VirtualPut>(bench::kStrike);
    }
}

template <class P>
void run_kernel(benchmark::State& st, const P& payoff) {
    const std::vector<double> s = bench::spots(kBlock);
    std::vector<double> out(kBlock);
    for (auto _ : st) {
        payoff(view(s), std::span<double>(out));
        benchmark::DoNotOptimize(out.data());
        benchmark::ClobberMemory();
    }
    st.SetItemsProcessed(bench::items(st, kBlock));
}

void BM_Kernel_Static(benchmark::State& st) { run_kernel(st, EuropeanCall{bench::kStrike}); }
BENCHMARK(BM_Kernel_Static);

// Arg 0: one virtual call per path. Arg 1: one virtual call per block.
void BM_Kernel_Virtual(benchmark::State& st) {
    const std::unique_ptr<IPayoff> p = make_payoff(st.range(0));
    run_kernel(st, VirtualPayoff(*p));
}
BENCHMARK(BM_Kernel_Virtual)->Arg(0)->ArgName("per_block")->Arg(1);

// Per-path virtual, but the object is a local whose type the compiler can see.
// If this matches BM_Kernel_Static the compiler devirtualised and inlined it.
void BM_Kernel_VirtualPerPath_TypeVisible(benchmark::State& st) {
    const VirtualCall c{bench::kStrike};
    run_kernel(st, VirtualPayoff(c));
}
BENCHMARK(BM_Kernel_VirtualPerPath_TypeVisible);

// One payoff object per path, called through its own pointer.
// Arg 0: every pointer is the same call (the branch target never changes).
// Arg 1: call, put, call, put, ... (a pattern the predictor can learn).
// Arg 2: call or put at random (the indirect branch mispredicts half the time).
void BM_Kernel_VirtualPerPath_Targets(benchmark::State& st) {
    const std::vector<double> s = bench::spots(kBlock);
    std::vector<double> out(kBlock);
    const VirtualCall call{bench::kStrike};
    const VirtualPut put{bench::kStrike};
    std::vector<const IPayoff*> ps(kBlock, &call);
    std::mt19937 gen(7);
    for (std::size_t i = 0; i < kBlock; ++i) {
        if (st.range(0) == 1 && i % 2 == 1) ps[i] = &put;
        if (st.range(0) == 2 && gen() % 2 == 1) ps[i] = &put;
    }
    for (auto _ : st) {
        for (std::size_t i = 0; i < kBlock; ++i) out[i] = ps[i]->value(s[i]);
        benchmark::DoNotOptimize(out.data());
        benchmark::ClobberMemory();
    }
    st.SetItemsProcessed(bench::items(st, kBlock));
}
BENCHMARK(BM_Kernel_VirtualPerPath_Targets)->ArgName("mix")->Arg(0)->Arg(1)->Arg(2);

// --- whole engine, one thread ------------------------------------------------

constexpr std::uint64_t kPricePaths = std::uint64_t{1} << 18;

template <class P>
void run_price(benchmark::State& st, const P& payoff) {
    McConfig cfg;
    cfg.n_paths = kPricePaths;
    cfg.n_threads = 1;
    for (auto _ : st)
        benchmark::DoNotOptimize(price(bench::kModel, payoff, bench::kMaturity, cfg));
    st.SetItemsProcessed(bench::items(st, kPricePaths));
}

void BM_Price_Static(benchmark::State& st) { run_price(st, EuropeanCall{bench::kStrike}); }
BENCHMARK(BM_Price_Static)->Unit(benchmark::kMillisecond);

void BM_Price_Virtual(benchmark::State& st) {
    const std::unique_ptr<IPayoff> p = make_payoff(st.range(0));
    run_price(st, VirtualPayoff(*p));
}
BENCHMARK(BM_Price_Virtual)->ArgName("per_block")->Arg(0)->Arg(1)->Unit(benchmark::kMillisecond);

}  // namespace
