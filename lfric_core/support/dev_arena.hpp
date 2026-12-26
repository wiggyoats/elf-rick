// Per-thread scratch memory for physics code that runs one column per CUDA thread (CUDA builds only).
//
// The translated physics keeps its work arrays in std::vector (host) or svec (host, free-list allocator). Device code
// cannot use either, and device malloc is slow, so the device copy of the code (generated, see
// lfric_apps/tools/gen_mphys_device.py) uses dvec: a small vector whose storage is a bump arena of the thread: a slice of
// one managed-memory buffer, picked by the global thread index of the launch (column_launch below). Allocations are
// returned in reverse order of their creation in practice (locals), so a free of the newest block gives it back; any
// other free is a no-op until the thread's call ends (the arena is reset at the start of every column).
//
// An arena that runs out traps the kernel (cudaErrorLaunchFailure), it never silently overwrites.
#pragma once

#include <Kokkos_Core.hpp>

#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <stdexcept>
#include <string>

#ifdef KOKKOS_ENABLE_CUDA

namespace lfric::physics::devarena {

namespace detail {
// One TU defines the device physics (the kernel file), so these live in that TU only.
namespace {
__constant__ char* c_base;
__constant__ std::size_t c_slice;
}  // namespace

KOKKOS_INLINE_FUNCTION std::size_t round16(std::size_t b) { return (b + 15) & ~std::size_t(15); }

// Slice layout: a 32-byte header {top, last block, peak}, then blocks, each a 16-byte header {previous block, freed flag}
// followed by its data. A freed block is marked; the arena then pops every freed block from the top, so blocks may be freed in
// any order and the memory still comes back as soon as the blocks above them are gone.
#ifdef __CUDA_ARCH__
struct SliceHead {
  std::size_t top, last, peak, pad;
};
struct BlockHead {
  std::size_t prev, freed;
};
__device__ inline char* slice_base() {
  const std::size_t tid = std::size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  return c_base + tid * c_slice;
}
__device__ inline void* alloc(std::size_t bytes) {
  char* s = slice_base();
  SliceHead& h = *reinterpret_cast<SliceHead*>(s);
  const std::size_t need = sizeof(BlockHead) + round16(bytes);
  if (h.top + need > c_slice) __trap();
  BlockHead& b = *reinterpret_cast<BlockHead*>(s + h.top);
  b.prev = h.last;
  b.freed = 0;
  void* p = s + h.top + sizeof(BlockHead);
  h.last = h.top;
  h.top += need;
  if (h.top > h.peak) h.peak = h.top;
  return p;
}
__device__ inline void release(void* p, std::size_t) {
  char* s = slice_base();
  SliceHead& h = *reinterpret_cast<SliceHead*>(s);
  reinterpret_cast<BlockHead*>(static_cast<char*>(p) - sizeof(BlockHead))->freed = 1;
  while (h.top > sizeof(SliceHead)) {
    BlockHead& b = *reinterpret_cast<BlockHead*>(s + h.last);
    if (!b.freed) break;
    h.top = h.last;
    h.last = b.prev;
  }
}
__device__ inline void reset() {
  SliceHead& h = *reinterpret_cast<SliceHead*>(slice_base());
  h.top = sizeof(SliceHead);
  h.last = 0;
  h.peak = 0;
}
__device__ inline void note_peak() {}
#else
inline void* alloc(std::size_t) { Kokkos::abort("devarena: device code only"); return nullptr; }
inline void release(void*, std::size_t) {}
inline void reset() {}
inline void note_peak() {}
#endif
}  // namespace detail

// Stops the kernel: the code reached something the device copy does not support (the host checks before it launches).
KOKKOS_INLINE_FUNCTION void fail() {
#ifdef __CUDA_ARCH__
  __trap();
#else
  Kokkos::abort("devarena: unsupported option reached in the device code");
#endif
}

template <class T>
class dvec {
 public:
  KOKKOS_INLINE_FUNCTION dvec() {}
  KOKKOS_INLINE_FUNCTION explicit dvec(std::size_t n, T v = T()) { assign(n, v); }
  dvec(const dvec&) = delete;
  dvec& operator=(const dvec&) = delete;
  KOKKOS_INLINE_FUNCTION ~dvec() { free_(); }
  KOKKOS_INLINE_FUNCTION void assign(std::size_t n, T v) {
    free_();
    n_ = n;
    if (n > 0) {
      p_ = static_cast<T*>(detail::alloc(n * sizeof(T)));
      for (std::size_t i = 0; i < n; ++i) p_[i] = v;
    }
  }
  KOKKOS_INLINE_FUNCTION T* data() { return p_; }
  KOKKOS_INLINE_FUNCTION const T* data() const { return p_; }
  KOKKOS_INLINE_FUNCTION T& operator[](std::size_t i) { return p_[i]; }
  KOKKOS_INLINE_FUNCTION const T& operator[](std::size_t i) const { return p_[i]; }
  KOKKOS_INLINE_FUNCTION std::size_t size() const { return n_; }
  KOKKOS_INLINE_FUNCTION bool empty() const { return n_ == 0; }

 private:
  KOKKOS_INLINE_FUNCTION void free_() {
    if (p_) detail::release(p_, n_ * sizeof(T));
    p_ = nullptr;
    n_ = 0;
  }
  T* p_ = nullptr;
  std::size_t n_ = 0;
};

// Throws when a CUDA call or kernel launch before this point failed. A launch reports a failure (no device memory for the threads'
// stacks, say) only through cudaGetLastError: waiting for the stream does not, and the kernel's outputs would stay unwritten
// without a word. Call it right after a launch, before another call can replace or clear the error.
inline void check_launch(const char* what) {
  const cudaError_t err = cudaGetLastError();
  if (err != cudaSuccess) throw std::runtime_error(std::string("CUDA kernel launch failed (") + what + "): " + cudaGetErrorString(err));
}

// Debug aid, LFRIC_POISON_SCRATCH=1: before each launch the arena and the threads' stacks are filled with 0xff bytes (a NaN as a
// double, -1 as an int), so that a kernel that reads scratch memory before writing it shows it on every run.
inline bool poison_scratch() {
  static const bool on = std::getenv("LFRIC_POISON_SCRATCH") != nullptr;
  return on;
}
namespace {
__global__ void poison_stack_kernel() {
  volatile unsigned char junk[12288];
  for (int i = 0; i < 12288; ++i) junk[i] = 0xff;
  if (junk[threadIdx.x] != 0xff) __trap();
}
}  // namespace
inline void poison(void* arena, const std::size_t bytes, const cudaStream_t stream) {
  if (!poison_scratch()) return;
  if (cudaMemsetAsync(arena, 0xff, bytes, stream) != cudaSuccess) throw std::runtime_error("LFRIC_POISON_SCRATCH: memset");
  poison_stack_kernel<<<2048, 64, 0, stream>>>();
  check_launch("poison_stack_kernel");
}

// Calls f(i) for i in [0, n), one column per thread, each with its own arena slice. `arena` is a managed buffer of at least
// n * slice bytes. Asynchronous on Kokkos's stream; wait with devphys::wait().
template <class F>
__global__ void column_kernel(F f, int n) {
  const int i = int(blockIdx.x) * blockDim.x + threadIdx.x;
  if (i >= n) return;
  detail::reset();
  f(i);
  detail::note_peak();
}

template <class F>
void column_launch(const F& f, int n, void* arena, std::size_t slice) {
  if (n <= 0) return;
  cudaStream_t stream = Kokkos::DefaultExecutionSpace().cuda_stream();
  char* base = static_cast<char*>(arena);
  cudaMemcpyToSymbolAsync(detail::c_base, &base, sizeof(base), 0, cudaMemcpyHostToDevice, stream);
  cudaMemcpyToSymbolAsync(detail::c_slice, &slice, sizeof(slice), 0, cudaMemcpyHostToDevice, stream);
  constexpr int block = 64;
  check_launch("before column_launch");
  poison(arena, std::size_t(n) * slice, stream);
  column_kernel<<<(n + block - 1) / block, block, 0, stream>>>(f, n);
  check_launch("column_launch");
}

}  // namespace lfric::physics::devarena

#endif  // KOKKOS_ENABLE_CUDA
