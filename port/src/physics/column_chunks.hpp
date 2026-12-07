// Host threading of the "domain" physics kernels (one call for all the columns of the process).
//
// The Fortran threads the column loops inside these kernels with OpenMP (the PSyclone transmute scripts and
// the directives in the UM and JULES sources). The port threads the same work one level up: the columns are
// split into contiguous chunks and the kernel code is called once per chunk, each call on its own thread.
// This is valid for a kernel whose columns are independent and whose call tree writes no shared state.
//
// The chunk size is fixed. It does not depend on the number of threads, so a run does the same arithmetic on
// any thread count.
#pragma once

#include <algorithm>
#include <exception>
#include <mutex>

#include <Kokkos_Core.hpp>

namespace lfric::physics {

inline constexpr int column_chunk_size = 32;

namespace detail {
inline thread_local bool in_host_loop = false;
}

// A host loop over [begin, end) with a dynamic schedule, f(i) on any thread. Kokkos does not nest dispatch on
// one execution-space instance (the inner dispatch waits for the instance's lock for ever), so a loop started
// from inside another of these loops runs serially on the calling thread. The first exception thrown by f is
// rethrown on the caller's thread once the loop has ended.
template <class F>
void host_parallel_for(const char* label, int begin, int end, F&& f) {
  if (detail::in_host_loop) {
    for (int i = begin; i < end; ++i) f(i);
    return;
  }
  std::exception_ptr error;
  std::mutex error_mutex;
  Kokkos::parallel_for(label,
                       Kokkos::RangePolicy<Kokkos::DefaultHostExecutionSpace, Kokkos::Schedule<Kokkos::Dynamic>>(begin, end),
                       [&](const int i) {
                         detail::in_host_loop = true;
                         try {
                           f(i);
                         } catch (...) {
                           const std::lock_guard<std::mutex> lock(error_mutex);
                           if (!error) error = std::current_exception();
                         }
                         detail::in_host_loop = false;
                       });
  if (error) std::rethrow_exception(error);
}

// Calls f(first, n) for each chunk of columns [first, first + n) of 0..ncol-1 (first is zero-based), the chunks
// in parallel.
template <class F>
void for_column_chunks(const char* label, int ncol, F&& f, int chunk = column_chunk_size) {
  if (chunk <= 0 || ncol <= chunk) {
    f(0, ncol);
    return;
  }
  host_parallel_for(label, 0, (ncol + chunk - 1) / chunk, [&](const int c) {
    const int first = c * chunk;
    f(first, std::min(chunk, ncol - first));
  });
}

}  // namespace lfric::physics
