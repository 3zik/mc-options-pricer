// Deterministic block scheduler.
//
// The run of n_paths is cut into fixed-size blocks: block b covers paths
// [b * block_size, min((b + 1) * block_size, n_paths)). That decomposition
// depends only on (n_paths, block_size). Workers pull block indices from an
// atomic counter and write the result for block b into slot b, so *which*
// thread computed a block, and in what order, leaves no trace in the output.
#pragma once

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <thread>
#include <vector>

namespace mcp {

// make_scratch()               -> per-worker scratch (called once per worker)
// block_fn(scratch, first, n)  -> R for paths [first, first + n)
// Returns the per-block results in block order.
//
// Exceptions: a worker that throws (from make_scratch or block_fn) records
// the exception in its own slot and makes the other workers stop at their
// next block. After all workers have joined, the exception of the
// lowest-numbered failed worker is rethrown on the calling thread.
template <class R, class MakeScratch, class BlockFn>
std::vector<R> run_blocks(std::uint64_t n_paths, std::size_t block_size, unsigned n_threads,
                          MakeScratch&& make_scratch, BlockFn&& block_fn) {
    const std::uint64_t n_blocks = (n_paths + block_size - 1) / block_size;
    std::vector<R> results(static_cast<std::size_t>(n_blocks));
    std::atomic<std::uint64_t> next_block{0};
    std::vector<std::exception_ptr> errors(std::max(1u, n_threads));

    const auto worker = [&](unsigned w) {
        try {
            auto scratch = make_scratch();
            for (;;) {
                // relaxed: the counter only hands out unique indices; nothing
                // else is synchronised through it.
                const std::uint64_t b = next_block.fetch_add(1, std::memory_order_relaxed);
                if (b >= n_blocks) break;
                const std::uint64_t first = b * block_size;
                const auto n = static_cast<std::size_t>(
                    std::min<std::uint64_t>(block_size, n_paths - first));
                results[static_cast<std::size_t>(b)] = block_fn(scratch, first, n);
            }
        } catch (...) {
            errors[w] = std::current_exception();
            // No block index left to hand out: the others finish their current block and exit.
            next_block.store(n_blocks, std::memory_order_relaxed);
        }
    };

    if (n_threads <= 1) {
        worker(0);
    } else {
        std::vector<std::jthread> threads;
        threads.reserve(n_threads);
        for (unsigned i = 0; i < n_threads; ++i) threads.emplace_back(worker, i);
    }  // jthread destructors join here; join() synchronises-with the writes to errors
    for (const std::exception_ptr& e : errors) {
        if (e) std::rethrow_exception(e);
    }
    return results;
}

}  // namespace mcp
