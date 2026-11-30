// Fixed-size, 64-byte-aligned array of doubles. Allocated once per worker,
// before the hot loop starts. 64 bytes is one cache line and is enough
// alignment for AVX-512 loads.
#pragma once

#include <cstddef>
#include <new>

namespace mcp {

class AlignedBuffer {
public:
    static constexpr std::size_t kAlignment = 64;

    explicit AlignedBuffer(std::size_t n)
        : data_(static_cast<double*>(
              ::operator new(n * sizeof(double), std::align_val_t{kAlignment}))),
          size_(n) {
        for (std::size_t i = 0; i < n; ++i) data_[i] = 0.0;
    }
    ~AlignedBuffer() { ::operator delete(data_, std::align_val_t{kAlignment}); }

    AlignedBuffer(const AlignedBuffer&) = delete;
    AlignedBuffer& operator=(const AlignedBuffer&) = delete;

    double* data() noexcept { return data_; }
    const double* data() const noexcept { return data_; }
    std::size_t size() const noexcept { return size_; }

private:
    double* data_;
    std::size_t size_;
};

}  // namespace mcp
