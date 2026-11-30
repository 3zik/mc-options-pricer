// Shared fixtures for the benchmark suite. Results are written to stdout; see bench/.
#pragma once

#include <benchmark/benchmark.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <thread>
#include <vector>

#include "mcp/models/gbm.hpp"
#include "mcp/rng/normal_source.hpp"

namespace bench {

inline constexpr mcp::Gbm kModel{100.0, 0.05, 0.0, 0.2};
inline constexpr double kStrike = 100.0;  // at the money: about half the paths pay
inline constexpr double kMaturity = 1.0;
inline constexpr std::size_t kBlock = 1024;  // the engine's default block size

// n standard normals, the same on every run.
inline std::vector<double> normals(std::size_t n) {
    std::vector<double> z(n);
    mcp::rng::PhiloxNormal(42).fill(0, 0, z);
    return z;
}

// n terminal spots of kModel at kMaturity.
inline std::vector<double> spots(std::size_t n) {
    std::vector<double> s = normals(n);
    for (double& v : s) v = 100.0 * std::exp(0.03 + 0.2 * v);
    return s;
}

inline std::int64_t items(const benchmark::State& st, std::size_t per_iteration) {
    return static_cast<std::int64_t>(st.iterations()) * static_cast<std::int64_t>(per_iteration);
}

// Thread counts 1, 2, 4, 8, ... up to and including the hardware thread count.
inline void thread_args(benchmark::internal::Benchmark* b) {
    const unsigned hw = std::max(1u, std::thread::hardware_concurrency());
    for (unsigned t = 1; t < hw; t *= 2) b->Arg(t);
    b->Arg(hw);
}

}  // namespace bench
