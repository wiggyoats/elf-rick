// Per-thread free-list allocator for the small, short-lived work arrays of the physics kernels (the
// segment-sized std::vectors of the large-scale precipitation). std::vector still value-initialises its
// elements, so contents are exactly those of the default allocator; only malloc/free (and their lock traffic
// between threads) are avoided. Blocks are binned by power-of-two size and recycled on the freeing thread.
#pragma once
#include <cstddef>
#include <cstdlib>
#include <new>
#include <vector>

namespace lfric::physics {

namespace scratch_detail {
constexpr int kMinShift = 5;   // 32 bytes
constexpr int kMaxShift = 16;  // 64 KiB; larger blocks go to malloc
struct FreeBlock {
  FreeBlock* next;
};
struct Bins {
  FreeBlock* head[kMaxShift + 1] = {};
};
inline Bins& bins() {
  static thread_local Bins b;
  return b;
}
inline int shift_for(std::size_t bytes) {
  int s = kMinShift;
  while ((std::size_t(1) << s) < bytes) ++s;
  return s;
}
}  // namespace scratch_detail

template <class T>
struct ScratchAlloc {
  using value_type = T;
  ScratchAlloc() = default;
  template <class U>
  ScratchAlloc(const ScratchAlloc<U>&) noexcept {}
  T* allocate(std::size_t n) {
    using namespace scratch_detail;
    const std::size_t bytes = n * sizeof(T);
    const int s = shift_for(bytes);
    if (s > kMaxShift) {
      void* p = std::malloc(bytes);
      if (!p) throw std::bad_alloc();
      return static_cast<T*>(p);
    }
    FreeBlock*& h = bins().head[s];
    if (h) {
      FreeBlock* b = h;
      h = b->next;
      return reinterpret_cast<T*>(b);
    }
    void* p = std::malloc(std::size_t(1) << s);
    if (!p) throw std::bad_alloc();
    return static_cast<T*>(p);
  }
  void deallocate(T* p, std::size_t n) noexcept {
    using namespace scratch_detail;
    const int s = shift_for(n * sizeof(T));
    if (s > kMaxShift) {
      std::free(p);
      return;
    }
    FreeBlock* b = reinterpret_cast<FreeBlock*>(p);
    b->next = bins().head[s];
    bins().head[s] = b;
  }
  template <class U>
  bool operator==(const ScratchAlloc<U>&) const noexcept {
    return true;
  }
  template <class U>
  bool operator!=(const ScratchAlloc<U>&) const noexcept {
    return false;
  }
};

template <class T>
using svec = std::vector<T, ScratchAlloc<T>>;

}  // namespace lfric::physics
