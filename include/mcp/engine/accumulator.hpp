// Per-block statistics and their deterministic reduction.
#pragma once

#include <cstddef>
#include <cstdint>
#include <span>

namespace mcp {

// Sufficient statistics for a sample mean and its standard error.
struct BlockStats {
    std::uint64_t n = 0;
    double sum = 0.0;
    double sum_sq = 0.0;

    // Summed in path order. No -ffast-math, so the compiler may not reorder.
    static BlockStats of(std::span<const double> x) noexcept {
        BlockStats s;
        s.n = x.size();
        for (const double v : x) {
            s.sum += v;
            s.sum_sq += v * v;
        }
        return s;
    }

    friend BlockStats merge(const BlockStats& a, const BlockStats& b) noexcept {
        return {a.n + b.n, a.sum + b.sum, a.sum_sq + b.sum_sq};
    }
};

// Pairwise (cascade) reduction of xs in index order, using merge(a, b).
//
// The reduction tree is a function of xs.size() only. Floating-point addition
// is not associative, so fixing the tree is what makes the total independent
// of how many threads produced the elements. Pairwise also keeps rounding
// error growth at O(log n) instead of the O(n) of a running sum.
// Requires xs non-empty.
template <class T>
T pairwise_reduce(std::span<const T> xs) {
    if (xs.size() == 1) return xs[0];
    const std::size_t half = xs.size() / 2;
    return merge(pairwise_reduce(xs.first(half)), pairwise_reduce(xs.subspan(half)));
}

}  // namespace mcp
