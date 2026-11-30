// Rows<T>: non-owning view of a structure-of-arrays buffer.
//
// The buffer holds several equal-length arrays back to back. Row k starts at
// data + k * stride and has `size` live elements (size <= stride; the last
// block of a run is usually short). Each row is contiguous across paths, so a
// loop over one row is a unit-stride loop the compiler can vectorise.
#pragma once

#include <cstddef>
#include <span>
#include <type_traits>

namespace mcp {

template <class T>
struct Rows {
    T* data = nullptr;
    std::size_t stride = 0;  // allocated elements per row (block capacity)
    std::size_t size = 0;    // live elements per row (paths in this block)

    std::span<T> row(std::size_t k) const noexcept { return {data + k * stride, size}; }

    // Mutable view -> read-only view.
    template <class U = T>
        requires(!std::is_const_v<U>)
    operator Rows<const U>() const noexcept {
        return {data, stride, size};
    }
};

using ConstRows = Rows<const double>;
using MutRows = Rows<double>;

}  // namespace mcp
