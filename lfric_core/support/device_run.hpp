// What the host does around a launch of a generated column kernel: the arguments' way to the device and back, and the timing of the
// parts (CUDA builds only). Used by the kernels over dev_column.hpp's storage (mphys, jules_exp, ...).
#pragma once

#include <Kokkos_Core.hpp>

#include <algorithm>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <vector>

#include "support/dev_column.hpp"
#include "support/device_physics.hpp"
#include "support/kcap.hpp"

#ifdef KOKKOS_ENABLE_CUDA

namespace lfric::physics::devrun {

// Where the time of a kernel's device path goes: with 1 in the environment variable `variable`, summed over the calls and printed to
// stderr at exit (2: each call too). It waits for the device after each part, so the parts do not overlap as they can without it.
class DeviceTiming {
 public:
  enum Part { upload, launch, kernel, copy_back, parts };
  DeviceTiming(const char* kernel, const char* variable) : kernel_(kernel) {
    const char* e = std::getenv(variable);
    level_ = e ? std::atoi(e) : 0;
  }
  ~DeviceTiming() {
    if (level_ > 0 && calls_ > 0) print("total", sum_, calls_, columns_);
  }
  bool on() const { return level_ > 0; }
  void start(const int columns) {
    if (!on()) return;
    for (double& x : now_) x = 0.0;
    now_columns_ = columns;
    last_ = clock::now();
  }
  // The time since the last mark (or start) belongs to `part`; wait: first let the device finish what it was given.
  void mark(const Part part, const bool wait) {
    if (!on()) return;
    if (wait) devphys::wait();
    const auto t = clock::now();
    now_[part] += std::chrono::duration<double>(t - last_).count();
    last_ = t;
  }
  void stop() {
    if (!on()) return;
    for (int i = 0; i < parts; ++i) sum_[i] += now_[i];
    ++calls_;
    columns_ += now_columns_;
    if (level_ > 1) print("call", now_, calls_, now_columns_);
  }

 private:
  using clock = std::chrono::steady_clock;
  void print(const char* what, const double* s, const long calls, const long columns) const {
    std::fprintf(stderr,
                 "%s device timing: %s %ld (%ld columns): upload %.6f s, launch %.6f s, kernel %.6f s, copy back %.6f s, sum %.6f s\n",
                 kernel_, what, calls, columns, s[upload], s[launch], s[kernel], s[copy_back],
                 s[upload] + s[launch] + s[kernel] + s[copy_back]);
  }
  const char* kernel_;
  int level_ = 0;
  double now_[parts] = {}, sum_[parts] = {};
  long calls_ = 0, columns_ = 0, now_columns_ = 0;
  clock::time_point last_;
};

// The kernel's array arguments on the device. By default each is copied to one block of device memory and the ones the kernel writes
// are copied back, so that the managed pages of the fields stay where they are. With staged = false the managed fields are used in place,
// moved to the device and back by prefetches (devphys::Mirror), for comparison.
class DeviceArrays {
 public:
  DeviceArrays(kcap::Record& r, const bool staged) : r_(r), staged_(staged) {}
  void in(const char* name, const double*& p) { add(name, p, r_.get(name).r8(), false); }
  void in(const char* name, const int32_t*& p) { add(name, p, r_.get(name).i4(), false); }
  // An array of the runner itself (not of the record), read by the kernel: n elements, alive until the kernel has finished.
  void in(const std::vector<double>& host, const double*& p) { push(const_cast<double*>(host.data()), host.size() * sizeof(double), p, false); }
  // Written by the kernel. Copied in too: the kernel sets only the elements of its columns and levels.
  void inout(const char* name, double*& p) { add(name, p, r_.get(name).r8(), true); }
  void inout(const char* name, int32_t*& p) { add(name, p, r_.get(name).i4(), true); }
  // Sets every pointer, and starts the copies (they are done before a kernel launched later on Kokkos's stream).
  void upload() {
    if (items_.empty()) return;
    static devarena::DeviceBuffer buffer;  // (one kernel runs at a time)
    base_ = static_cast<char*>(buffer.get(bytes_));
    for (const Item& a : items_) {
      a.bind(base_ + a.offset);
      copy(base_ + a.offset, a.host, a.bytes);
    }
  }
  // Starts the copies back; the values are on the host after devphys::wait().
  void copy_back() {
    for (const Item& a : items_)
      if (a.written) copy(a.host, base_ + a.offset, a.bytes);
    if (staged_) return;
    devphys::wait();
    for (std::size_t i = 0; i < mirrors_.size(); ++i) written_[i] ? mirrors_[i].out() : mirrors_[i].done();
  }

 private:
  struct Item {
    void* host;
    std::size_t bytes, offset;
    bool written;
    std::function<void(char*)> bind;
  };
  template <class P, class T>
  void add(const char* name, P*& p, T* host, const bool written) {
    // LFRIC_RESIDENT: a field held by reference is where the store has sent it, and is used in place
    if (r_.get(name).ext && devphys::fields_stay()) {
      p = host;
      return;
    }
    if (!staged_) {
      mirrors_.push_back(devphys::mirror(r_, name, int(mirrors_.size())));
      written_.push_back(written);
      p = mirrors_.back().ptr<T>();
      return;
    }
    push(host, r_.get(name).size_bytes(), p, written);
  }
  template <class P>
  void push(void* host, const std::size_t bytes, P*& p, const bool written) {
    items_.push_back({host, bytes, bytes_, written, [&p](char* d) { p = reinterpret_cast<P*>(d); }});
    bytes_ += (bytes + 255) / 256 * 256;
  }
  static void copy(void* to, const void* from, const std::size_t bytes) {
    if (bytes == 0) return;
    devarena::cuda_check(cudaMemcpyAsync(to, from, bytes, cudaMemcpyDefault, Kokkos::DefaultExecutionSpace().cuda_stream()),
                         "kernel argument copy");
  }
  kcap::Record& r_;
  bool staged_;
  std::vector<Item> items_;
  std::size_t bytes_ = 0;
  char* base_ = nullptr;
  std::vector<devphys::Mirror> mirrors_;
  std::vector<bool> written_;
};

// The arena of launch_columns: one for all the kernels that use it (one kernel runs at a time).
inline void* launch_arena(const std::size_t bytes) {
  static devarena::DeviceBuffer buffer;
  return buffer.get(bytes);
}

// Launches the columns [0, ncells) of the functor f over dev_column.hpp's interleaved arena, `words` 8-byte words a column, and copies the
// written arguments back; after it they are on the host. f.first is the first column of a launch: at most 8192 at a time, and at most
// 256 MB of arena. LFRIC_MDEV_PEAK=1 prints the most words
// any column used, to check `words`; it waits for each launch.
template <class F>
void launch_columns(const char* kernel, F& f, DeviceArrays& arrays, DeviceTiming& timing, const int ncells, const std::size_t words) {
  const std::size_t fit = (std::size_t(256) << 20) / (words * 8) / devarena::column_lanes * devarena::column_lanes;
  const int chunk = int(std::max<std::size_t>(devarena::column_lanes, std::min<std::size_t>(8192, fit)));
  void* arena = launch_arena(devarena::interleaved_bytes(std::min(chunk, ncells), words));
  const bool want_peak = std::getenv("LFRIC_MDEV_PEAK") != nullptr;
  std::size_t peak = 0;
  for (int first = 0; first < ncells; first += chunk) {
    f.first = first;
    const int columns = std::min(chunk, ncells - first);
    devarena::column_launch_interleaved(f, columns, arena, words);
    if (want_peak) peak = std::max(peak, devarena::interleaved_peak(arena, columns, words));
  }
  timing.mark(DeviceTiming::launch, false);
  timing.mark(DeviceTiming::kernel, true);
  if (want_peak) std::fprintf(stderr, "%s device: arena peak %zu of %zu words, %d columns\n", kernel, peak, words, ncells);
  arrays.copy_back();
  devphys::wait();
  timing.mark(DeviceTiming::copy_back, false);
  timing.stop();
}

// An environment switch: true when `variable` starts with `value`.
inline bool environment_is(const char* variable, const char value) {
  const char* e = std::getenv(variable);
  return e && e[0] == value;
}

}  // namespace lfric::physics::devrun

#endif  // KOKKOS_ENABLE_CUDA
