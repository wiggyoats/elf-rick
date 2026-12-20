// An allocator for the physics integration's field copies (Fld::r): managed memory on a CUDA build, so that a
// physics kernel with a device runner reads and writes the fields in place; the ordinary heap otherwise.
#pragma once

#include <Kokkos_Core.hpp>

#include <cstddef>
#include <new>

namespace lfric::physics {

template <class T>
struct ManagedAllocator {
  using value_type = T;
  ManagedAllocator() = default;
  template <class U>
  ManagedAllocator(const ManagedAllocator<U>&) noexcept {}
  T* allocate(std::size_t n) {
#ifdef KOKKOS_ENABLE_CUDA
    void* p = nullptr;
    if (cudaMallocManaged(&p, n * sizeof(T) + 1) != cudaSuccess) throw std::bad_alloc();  // (+1: never zero bytes)
    return static_cast<T*>(p);
#else
    return static_cast<T*>(::operator new(n * sizeof(T)));
#endif
  }
  void deallocate(T* p, std::size_t) noexcept {
#ifdef KOKKOS_ENABLE_CUDA
    cudaFree(p);
#else
    ::operator delete(p);
#endif
  }
  template <class U>
  bool operator==(const ManagedAllocator<U>&) const noexcept { return true; }
  template <class U>
  bool operator!=(const ManagedAllocator<U>&) const noexcept { return false; }
};

}  // namespace lfric::physics
