// Column storage for physics code that runs one column per CUDA thread, laid out for the hardware (CUDA builds only). An option
// beside dev_arena.hpp, which is unchanged: a generated kernel uses either dvec (dev_arena.hpp) or the types below.
//
// dvec keeps every work array in a contiguous slice of global memory per thread. The 32 threads of a warp then touch 32
// different cache lines at every access, and each allocation and release reads and writes the slice's headers, also in global
// memory. The microphysics allocates several hundred one-element arrays per level, so that dominated. Here instead:
//
//   pvec<T, N>  a work array whose length is a small constant (one point per thread: 1, or 2 for the 1-based lists). It lives in the
//               object, so in the thread's registers, or its stack, which the hardware interleaves between threads.
//   lvec<T>     a work array over the levels, in an arena whose threads are interleaved: element i of the 32 threads of a warp is
//               one contiguous 256-byte row, so a warp in step reads it with one access. Allocation moves one counter; lvecs are
//               locals, destroyed in reverse order, so a release sets the counter back. No header per block.
//   lptr<T>     the pointer to such an array (stride column_lanes), with the operations the translated code uses on double*.
//   ColumnScope the arena counter of a function: on return everything allocated since goes back (for farray_column.hpp's arrays,
//               which can be members of structs and so need not be destroyed in reverse order).
//
// The storage changes no arithmetic: the same values are computed in the same order. An arena that runs out traps the kernel.
//
// The arena is device memory (cudaMalloc, DeviceBuffer), not managed: the host never needs it, so its pages never migrate.
#pragma once

#include <Kokkos_Core.hpp>

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

// LFRIC_DEV_COLUMN_EMULATE: tests/dev_column_lanes.cpp compiles the arena for the host, with stand-ins for the CUDA names (and for
// dev_arena.hpp's fail()), and leaves out what launches kernels.
#ifndef LFRIC_DEV_COLUMN_EMULATE
#include "support/dev_arena.hpp"
#endif

#ifdef KOKKOS_ENABLE_CUDA

namespace lfric::physics::devarena {

constexpr std::size_t column_lanes = 32;  // threads interleaved together: a warp

// Every element has an 8-byte word of its own, in its thread's lane, whatever its type. The threads of a warp may allocate differently
// (land beside sea), so a thread's row n and its neighbour's are different arrays: 32 ints packed into half a row would lie in other
// threads' words. element_stride: the elements of T from one element of an array to the next, a row of 32 words.
template <class T>
constexpr std::size_t element_stride = column_lanes * (8 / sizeof(T));

// Marks an lvec whose elements are not set on creation (the code writes each one before it reads it).
enum NoFill { no_fill };  // (an enumerator: device code may not refer to a constexpr object of class type)

template <class T>
class lptr {
  static_assert(sizeof(T) == 8, "lptr: the interleaved arena holds 8-byte elements");

 public:
  lptr() = default;
  KOKKOS_INLINE_FUNCTION lptr(std::nullptr_t) {}
  KOKKOS_INLINE_FUNCTION explicit lptr(T* p) : p_(p) {}
  template <class U, class = std::enable_if_t<std::is_same_v<const U, T>>>
  KOKKOS_INLINE_FUNCTION lptr(const lptr<U>& o) : p_(o.get()) {}  // to pointer to const
  KOKKOS_INLINE_FUNCTION T& operator[](std::size_t i) const { return p_[i * column_lanes]; }
  KOKKOS_INLINE_FUNCTION lptr operator+(std::size_t i) const { return lptr(p_ + i * column_lanes); }
  KOKKOS_INLINE_FUNCTION explicit operator bool() const { return p_ != nullptr; }
  KOKKOS_INLINE_FUNCTION T* get() const { return p_; }

 private:
  T* p_ = nullptr;
};

namespace detail {
namespace {
__constant__ char* c_col_base;
__constant__ std::size_t c_col_words;  // 8-byte words per column
}  // namespace

// Words 0 and 1 of a column: the next free word and the highest value it has had.
constexpr std::size_t col_header = 2;
#ifdef __CUDA_ARCH__
__device__ inline std::uint64_t* col_origin() {
  const std::size_t tid = std::size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  return reinterpret_cast<std::uint64_t*>(c_col_base) + (tid / column_lanes) * (c_col_words * column_lanes) + tid % column_lanes;
}
__device__ inline std::uint64_t* col_alloc(std::size_t n, std::uint64_t& start) {
  std::uint64_t* o = col_origin();
  start = o[0];
  const std::uint64_t top = start + n;
  if (top > c_col_words) __trap();
  o[0] = top;
  if (top > o[column_lanes]) o[column_lanes] = top;
  return o + start * column_lanes;
}
__device__ inline void col_release(std::uint64_t start) { col_origin()[0] = start; }
__device__ inline void col_reset() {
  std::uint64_t* o = col_origin();
  o[0] = col_header;
  o[column_lanes] = col_header;
}
#else
inline std::uint64_t* col_alloc(std::size_t, std::uint64_t&) { Kokkos::abort("dev_column: device code only"); return nullptr; }
inline void col_release(std::uint64_t) {}
inline void col_reset() {}
#endif
}  // namespace detail

// n elements of any type in whole words, interleaved like the rest: element i of this thread is p[i * column_lanes].
template <class T>
KOKKOS_INLINE_FUNCTION T* col_array(std::size_t n) {
  static_assert(8 % sizeof(T) == 0, "col_array: an element must divide a word");
#ifdef __CUDA_ARCH__
  std::uint64_t start;
  const std::uint64_t* o = detail::col_alloc((n * sizeof(T) + 7) / 8, start);
  const std::size_t lane = (std::size_t(blockIdx.x) * blockDim.x + threadIdx.x) % column_lanes;
  return reinterpret_cast<T*>(const_cast<std::uint64_t*>(o - lane)) + lane;
#else
  (void)n;
  Kokkos::abort("dev_column: device code only");
  return nullptr;
#endif
}

class ColumnScope {
 public:
#ifdef __CUDA_ARCH__
  __device__ ColumnScope() : top_(detail::col_origin()[0]) {}
  __device__ ~ColumnScope() { detail::col_release(top_); }
#else
  KOKKOS_INLINE_FUNCTION ColumnScope() {}
  KOKKOS_INLINE_FUNCTION ~ColumnScope() {}
#endif
  ColumnScope(const ColumnScope&) = delete;
  ColumnScope& operator=(const ColumnScope&) = delete;

 private:
  std::uint64_t top_ = 0;
};

template <class T>
class lvec {
 public:
  KOKKOS_INLINE_FUNCTION lvec(std::size_t n, NoFill) { create(n); }
  KOKKOS_INLINE_FUNCTION explicit lvec(std::size_t n, T v = T()) {
    create(n);
    const lptr<T> p = data();
    for (std::size_t i = 0; i < n; ++i) p[i] = v;
  }
  lvec(const lvec&) = delete;
  lvec& operator=(const lvec&) = delete;
  KOKKOS_INLINE_FUNCTION ~lvec() {
    if (p_) detail::col_release(start_);
  }
  KOKKOS_INLINE_FUNCTION lptr<T> data() { return lptr<T>(p_); }
  KOKKOS_INLINE_FUNCTION T& operator[](std::size_t i) { return p_[i * column_lanes]; }
  KOKKOS_INLINE_FUNCTION const T& operator[](std::size_t i) const { return p_[i * column_lanes]; }

 private:
  static_assert(sizeof(T) == 8, "lvec: the interleaved arena holds 8-byte elements");
  KOKKOS_INLINE_FUNCTION void create(std::size_t n) {
    if (n > 0) p_ = reinterpret_cast<T*>(detail::col_alloc(n, start_));
  }
  T* p_ = nullptr;
  std::uint64_t start_ = 0;
};

template <class T, int N>
class pvec {
 public:
  KOKKOS_INLINE_FUNCTION pvec() { fill(T()); }
  KOKKOS_INLINE_FUNCTION explicit pvec(std::size_t n, T v = T()) { assign(n, v); }
  pvec(const pvec&) = delete;
  pvec& operator=(const pvec&) = delete;
  KOKKOS_INLINE_FUNCTION void assign(std::size_t n, T v) {
    if (n > std::size_t(N)) fail();
    fill(v);
  }
  KOKKOS_INLINE_FUNCTION T* data() { return v_; }
  KOKKOS_INLINE_FUNCTION const T* data() const { return v_; }
  KOKKOS_INLINE_FUNCTION T& operator[](std::size_t i) { return v_[i]; }
  KOKKOS_INLINE_FUNCTION const T& operator[](std::size_t i) const { return v_[i]; }

 private:
  KOKKOS_INLINE_FUNCTION void fill(T v) {
    for (int i = 0; i < N; ++i) v_[i] = v;
  }
  T v_[N];
};

// ---- host side
#ifndef LFRIC_DEV_COLUMN_EMULATE

inline void cuda_check(const cudaError_t err, const char* what) {
  if (err != cudaSuccess) throw std::runtime_error(std::string("dev_column: ") + what + ": " + cudaGetErrorString(err));
}

// Device memory that only grows (never freed at the end: the process ends soon after the last use).
class DeviceBuffer {
 public:
  void* get(const std::size_t bytes) {
    if (bytes > cap_) {
      if (p_) cuda_check(cudaFree(p_), "cudaFree");  // (waits for the kernels that use it)
      p_ = nullptr;
      cap_ = 0;
      cuda_check(cudaMalloc(&p_, bytes), "cudaMalloc");
      cap_ = bytes;
    }
    return p_;
  }

 private:
  void* p_ = nullptr;
  std::size_t cap_ = 0;
};

// Copies host variables to their __constant__ replicas, only those whose value has changed since the last time. The calls between
// begin() and end() must be the same ones in the same order every time.
class ConstantCache {
 public:
  void begin(const cudaStream_t stream) {
    stream_ = stream;
    pos_ = 0;
  }
  template <class D, class H>
  void update(const D& symbol, const H& host) {
    static_assert(sizeof(D) == sizeof(H));
    const std::size_t at = pos_;
    pos_ += sizeof(H);
    if (!filled_) shadow_.resize(pos_);
    else if (std::memcmp(shadow_.data() + at, &host, sizeof(H)) == 0) return;
    cuda_check(cudaMemcpyToSymbolAsync(symbol, &host, sizeof(H), 0, cudaMemcpyHostToDevice, stream_), "constant upload");
    std::memcpy(shadow_.data() + at, &host, sizeof(H));
  }
  void end() { filled_ = true; }

 private:
  cudaStream_t stream_{};
  std::vector<unsigned char> shadow_;
  std::size_t pos_ = 0;
  bool filled_ = false;
};

// Bytes of arena for n columns of `words` 8-byte words each.
inline std::size_t interleaved_bytes(const int n, const std::size_t words) {
  return (std::size_t(n) + column_lanes - 1) / column_lanes * column_lanes * words * 8;
}

// Calls f(i) for i in [0, n), one column per thread, with the interleaved arena at `arena` (device memory of at least
// interleaved_bytes(n, words)). Asynchronous on Kokkos's stream. One warp per block: with few columns they then spread over as many
// of the device's multiprocessors as there are warps.
template <class F>
__global__ void column_kernel_interleaved(F f, int n) {
  const int i = int(blockIdx.x) * blockDim.x + threadIdx.x;
  if (i >= n) return;
  detail::col_reset();
  f(i);
}

template <class F>
void column_launch_interleaved(const F& f, const int n, void* arena, const std::size_t words) {
  if (n <= 0) return;
  cudaStream_t stream = Kokkos::DefaultExecutionSpace().cuda_stream();
  char* base = static_cast<char*>(arena);
  cuda_check(cudaMemcpyToSymbolAsync(detail::c_col_base, &base, sizeof(base), 0, cudaMemcpyHostToDevice, stream), "arena base");
  cuda_check(cudaMemcpyToSymbolAsync(detail::c_col_words, &words, sizeof(words), 0, cudaMemcpyHostToDevice, stream), "arena size");
  constexpr int block = int(column_lanes);
  column_kernel_interleaved<<<(n + block - 1) / block, block, 0, stream>>>(f, n);
}

// The highest number of words any of the n columns of the last launch used (waits for it).
inline std::size_t interleaved_peak(const void* arena, const int n, const std::size_t words) {
  const std::size_t groups = (std::size_t(n) + column_lanes - 1) / column_lanes, row = column_lanes * 8;
  std::vector<std::uint64_t> peaks(groups * column_lanes);
  cudaStream_t stream = Kokkos::DefaultExecutionSpace().cuda_stream();
  cuda_check(cudaStreamSynchronize(stream), "device kernel");
  cuda_check(cudaMemcpy2D(peaks.data(), row, static_cast<const char*>(arena) + row, words * row, row, groups, cudaMemcpyDeviceToHost),
             "arena peak");
  std::size_t peak = 0;
  for (int i = 0; i < n; ++i) peak = peaks[i] > peak ? peaks[i] : peak;
  return peak;
}

#endif  // LFRIC_DEV_COLUMN_EMULATE

}  // namespace lfric::physics::devarena

#endif  // KOKKOS_ENABLE_CUDA
