// The device buffer behind column_scratch.hpp and the loops that hand it out (CUDA builds with
// LFRIC_DYNAMIC_COLUMN_SCRATCH only; included by invoke.hpp).
//
// One buffer per process, in device memory, grown to what the largest loop so far asked for, up to LFRIC_COLUMN_SCRATCH_MB
// (environment, default 64). A loop with more cells than fit is launched in batches, one after the other on the same stream,
// so a batch reuses the memory of the one before it without a fence. The cells of a device loop are independent of each
// other (a coloured loop's within a colour), so the batches do not change any result.
#pragma once

#if defined(LFRIC_DYNAMIC_COLUMN_SCRATCH) && defined(KOKKOS_ENABLE_CUDA)

#include <Kokkos_Core.hpp>

#include <algorithm>
#include <cstddef>
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <type_traits>

#include "infrastructure/column_scratch.hpp"
#include "infrastructure/mesh.hpp"
#include "infrastructure/psy.hpp"

namespace lfric::psy {

class ColumnPool {
 public:
  static ColumnPool& instance() {
    static ColumnPool pool;
    return pool;
  }
  char* data() const { return data_; }

  // Makes room for `columns` slices of `slice` bytes, or as many as the limit allows; returns how many fit.
  int reserve(const std::string& kernel, const std::size_t slice, const int columns) {
    if (columns <= 0) return 1;
    const std::size_t want = slice * static_cast<std::size_t>(columns);
    if (want > size_) grow(kernel, std::max(size_, std::min(want, limit())));
    const std::size_t fit = slice == 0 ? static_cast<std::size_t>(columns) : size_ / slice;
    if (fit == 0)
      throw std::runtime_error(kernel + ": one column needs " + std::to_string(slice) + " bytes of scratch, more than LFRIC_COLUMN_SCRATCH_MB allows");
    return static_cast<int>(std::min(fit, static_cast<std::size_t>(columns)));
  }

 private:
  static std::size_t limit() {
    static const std::size_t bytes = [] {
      const char* e = std::getenv("LFRIC_COLUMN_SCRATCH_MB");
      const long mb = e ? std::atol(e) : 64;
      if (mb <= 0) throw std::runtime_error("LFRIC_COLUMN_SCRATCH_MB must be a positive number of MB");
      return static_cast<std::size_t>(mb) << 20;
    }();
    return bytes;
  }
  void grow(const std::string& kernel, const std::size_t bytes) {
    if (bytes == size_) return;
    Kokkos::fence();  // nothing may still be using the old buffer
    release();
    try {
      data_ = static_cast<char*>(Kokkos::kokkos_malloc<Kokkos::CudaSpace>("lfric_column_scratch", bytes));
    } catch (const std::exception& e) {
      throw std::runtime_error(kernel + ": no device memory for " + std::to_string(bytes) +
                               " bytes of column scratch (LFRIC_COLUMN_SCRATCH_MB sets the limit): " + e.what());
    }
    size_ = bytes;
    static const bool hooked = [] {
      Kokkos::push_finalize_hook([] { instance().release(); });
      return true;
    }();
    (void)hooked;
  }
  void release() {
    if (data_) Kokkos::kokkos_free<Kokkos::CudaSpace>(data_);
    data_ = nullptr;
    size_ = 0;
  }
  char* data_ = nullptr;
  std::size_t size_ = 0;
};

// The bodies launched: body.run(cell, scratch) is the kernel on one column with its slice.
template <class Body>
struct ScratchCells {
  Body body;
  char* base;
  std::size_t slice;
  int first;
  KOKKOS_FUNCTION void operator()(const int cell) const {
    body.run(cell, ColumnScratch{base + static_cast<std::size_t>(cell - first) * slice, slice, 0});
  }
};
template <class Body, class Cells>
struct ScratchColourCells {
  Body body;
  Cells cells;
  int ncells;
  char* base;
  std::size_t slice;
  int first;
  KOKKOS_FUNCTION void operator()(const int i) const {
    const int cell = cells(i);
    if (cell < ncells) body.run(cell, ColumnScratch{base + static_cast<std::size_t>(i - first) * slice, slice, 0});
  }
};

// for_each_cell (cells [first_cell, ncells)) for a kernel with column scratch, on the device. The debug aids are for_each_cell's.
template <class Exec, class Body>
void for_each_cell_scratch(const std::string& label, const int first_cell, const int ncells, const std::size_t slice, const Body& body) {
  prof::Timer timer(label);
  if (host_accessible && serial_kernel(label)) {
    for (int cell = first_cell; cell < ncells; ++cell) body(cell);
    return;
  }
  ColumnPool& pool = ColumnPool::instance();
  int batch = pool.reserve(label, slice, ncells - first_cell);
  static const char* single = std::getenv("LFRIC_SINGLE_CELL_LAUNCHES");
  if (single && label == single) batch = 1;
  prof::DeviceTimer dt(label);
  for (int first = first_cell; first < ncells; first += batch)
    Kokkos::parallel_for(label, Kokkos::RangePolicy<Exec>(first, std::min(ncells, first + batch)),
                         ScratchCells<Body>{body, pool.data(), slice, first});
  dt.finish();
  fence_after_loop<Exec>();
}

// for_each_cell_coloured for a kernel with column scratch: in reference order it runs on the host, cell by cell.
template <class Exec, class Body>
void for_each_cell_coloured_scratch(const std::string& label, const Mesh& mesh, const int ncells, const std::size_t slice, const Body& body) {
  prof::Timer timer(label);
  if (options().reference_order) {
    require_host("Reference-order execution");
    for (int cell = 0; cell < ncells; ++cell) body(cell);
    return;
  }
  ColumnPool& pool = ColumnPool::instance();
  int widest = 0;
  for (int colour = 0; colour < mesh.ncolours(); ++colour)
    widest = std::max(widest, static_cast<int>(mesh.cells_in_colour(colour).extent(0)));
  const int batch = pool.reserve(label, slice, widest);
  prof::DeviceTimer dt(label);
  for (int colour = 0; colour < mesh.ncolours(); ++colour) {
    const auto cells = mesh.cells_in_colour(colour);
    const int n = static_cast<int>(cells.extent(0));
    for (int first = 0; first < n; first += batch)
      Kokkos::parallel_for(label, Kokkos::RangePolicy<Exec>(first, std::min(n, first + batch)),
                           ScratchColourCells<Body, std::remove_cv_t<decltype(cells)>>{body, cells, ncells, pool.data(), slice, first});
  }
  dt.finish();
  fence_after_loop<Exec>();
}

}  // namespace lfric::psy

#endif
