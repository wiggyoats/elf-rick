// Fields that stay on the device between kernels: which side, host or device, holds the latest values of an array, and the
// transfers that follow from it. Used by the physics integration's field store (atm_fields.hpp, Fld::r). Opt-in:
//
//   LFRIC_RESIDENT unset or 0   off. An array is a plain host array and every step is the one taken without this file.
//   LFRIC_RESIDENT=1            on (CUDA builds; it does nothing in a CPU build or with LFRIC_PHYS_DEVICE=0).
//   LFRIC_RESIDENT=check        the bookkeeping is proved instead of trusted, in any build: see "The check".
//   LFRIC_RESIDENT_BYTES=1      prints at exit what was sent each way per step, by field and by cause (2: each step too).
//
// THE RULES. Read them before touching an array outside its accessors.
//
//  1. The values can only be reached through the accessors of ResidentArray, and each accessor is the announcement:
//       host reads      the const members: data(), operator[], begin(), end(), and copying from the array
//       host writes     the non-const ones (they give a double* or double&, so they count as a write even if nothing is written:
//                       a needless transfer, never a wrong value), and assign()
//       device reads    device_read()
//       device writes   device_write() (and reads); device_overwrite() when every element will be written and none read
//     There is no member that gives a pointer without saying what for, so a new piece of host code needs to know nothing of this
//     file: the type does it. That is what covers, without a line of code in any of them: the halo exchange (Store::halo_exchange, host
//     loops through a model field), the diagnostics and XIOS (write_columns(id, f.r.data(), ...)), checkpoint and restart (the same, and
//     f.r[j] = ...), the IAU, the start dump and the ancillaries, stochastic physics, the coarse aerosol mesh (a second Store of
//     the same arrays) and the host loops of the physics driver. Nudging works on the model's own fields, not on these.
//  2. What the type cannot see is a pointer or reference KEPT from one accessor call and used after a device kernel or loop has run on
//     the same array. Do not keep one across a Store::call, a Store builtin, import_field or export_field. (By reading, none is
//     kept today: every one is taken and used within one loop nest.) The check finds such a use; see also rule 4.
//  3. A kernel announces its arguments in Store::call and Store::orographic_drag, before it starts, for each array it gets by
//     reference, from atm_access.inc: read only if the Fortran kernel's metadata says GH_READ and its dummy argument is intent(in), else read and
//     written (a kernel sets only its own cells and levels). The metadata alone is not enough: some kernels write what they declare GH_READ. Every kernel has finished on the device when its call returns (the runners wait), and so has every
//     device loop of the store: no host access has to wait for anything.
//  4. With LFRIC_RESIDENT=1 there is ONE copy of the values, in managed memory, which the CUDA driver keeps coherent. This
//     bookkeeping decides only where the pages are sent ahead of their use, and that a kernel's results are not sent home after it. So
//     a missed announcement costs time (the pages move on the fault) and cannot give an old value. The same holds for a kernel that
//     decides after the announcement to run on the host: it works on the same memory, wherever that is.
//     (No cudaMemAdviseSetReadMostly: it gave wrong results on a nearly full card, see device_mirror_cache.hpp. So an array that both
//     sides read between two writes moves on the page faults.)
//     This is the reason for managed memory here and not a buffer per side: with two buffers a slip would be a silent wrong answer.
//  5. Integer fields are not tracked: they stay on the host, and every call gets a copy in its record, as before.
//  6. Several threads may read or write one array on the host at the same time, as before (a transfer that the first of them causes is
//     made once, under a lock). Device accessors are for the one thread that drives the model.
//
// The check (LFRIC_RESIDENT=check) makes two copies after all, so that a mistake in the bookkeeping shows: the device kernels and loops get
// the second one. In a CPU build they run on the host's processor with that second copy (an emulated device), so the
// bookkeeping can be proved without a GPU; Store::call treats every kernel that has a device version as one.
//   * Both sides current: before a host or device read the two copies are compared bit for bit (for the host's operator[], once after
//     every kernel or loop, not for each element).
//   * One side current: the other copy is filled with a pattern no computation makes (poison). Before it is refreshed it must
//     still hold the pattern: if not, somebody wrote to it without an announcement. If somebody reads it, NaNs go into the results.
//   * Every field is looked at once a step and at the end of the run too (Store::check_residency).
// A difference stops the run with the field, what was running last and the first element (also from a loop on several threads). The run's results must also be the usual ones.
#pragma once

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include "support/managed_allocator.hpp"

namespace lfric::physics::resident {

enum class Mode { off, on, check };
Mode mode();
inline bool active() { return mode() != Mode::off; }

// What runs now, for messages and the count: "kernel bl_exp", "inc_X_plus_Y". Also marks that something ran since the last comparisons.
// (An empty name: the host code after it.)
void running(const std::string& what);

// The model takes another time step (for the count per step).
void next_step();

// Adds the arguments of a device kernel to the count of what launches would send that sent every argument and brought the written ones back
// (LFRIC_RESIDENT_BYTES, also without LFRIC_RESIDENT: the figure to compare with).
bool counting();
void count_arguments(const std::string& field, std::size_t bytes, bool written);

class ResidentArray {
 public:
  using Storage = std::vector<double, ManagedAllocator<double>>;

  ResidentArray() = default;
  ResidentArray(const ResidentArray& o) : host_(o.host_values()) {}
  ResidentArray(ResidentArray&& o) noexcept { take(o); }
  ResidentArray& operator=(const ResidentArray& o);
  ResidentArray& operator=(ResidentArray&& o) noexcept {
    if (this != &o) take(o);
    return *this;
  }

  std::size_t size() const { return host_.size(); }
  bool empty() const { return host_.empty(); }

  // Host reads.
  const double* data() const { host_read(); return host_.data(); }
  const double& operator[](std::size_t k) const { host_read(); return host_[k]; }
  const double* begin() const { return data(); }
  const double* end() const { return data() + size(); }

  // Host writes (and reads).
  double* data() { host_write(); return host_.data(); }
  double& operator[](std::size_t k) { host_write(); return host_[k]; }
  double* begin() { return data(); }
  double* end() { return data() + size(); }
  // n values, all v: the old ones are not read.
  void assign(std::size_t n, double v);
  // For a host loop that writes every element and reads none.
  double* host_overwrite();

  // The array for a kernel or loop on the device that only reads it, and for one that may change values too.
  const double* device_read() const { return device(false); }
  double* device_write() { return device(true); }
  // For a device loop that writes every element and reads none.
  double* device_overwrite();

  // Where a loop that can run on either side should run (Store's builtins).
  bool latest_on_device() const { return state() == at_device; }
  bool used_by_device() const { return device_user_; }
  void set_used_by_device(bool yes) { device_user_ = yes; }

  void set_name(const std::string& n) { name_ = n; }

  // With LFRIC_RESIDENT=check: that nothing was written unannounced since the last access.
  void check() const;

 private:
  double* device(bool written) const;
  enum State : int { at_host = 0, at_both = 1, at_device = 2 };  // where the current values are
  int state() const { return state_.load(std::memory_order_acquire); }
  void host_read() const {
    if (state() != at_host) host_read_slow();
  }
  void host_write() {
    if (state() != at_host) host_write_slow();
  }
  void host_read_slow() const;
  void host_write_slow();
  void bring_home() const;
  const Storage& host_values() const { host_read(); return host_; }
  void take(ResidentArray& o) noexcept;
  void make_second() const;       // check: the device's copy exists and has the size
  void compare(const char* reader) const;
  void must_be_poison(const Storage& stale, const char* side) const;
  [[noreturn]] void stop(const std::string& what, std::size_t k, double host, double device) const;

  mutable Storage host_;    // the values; with LFRIC_RESIDENT=1 the only copy (managed memory)
  mutable Storage second_;  // check: the device's copy
  mutable std::atomic<int> state_{at_host};
  mutable std::atomic<std::uint64_t> compared_{0};  // check: what had run when the copies were last compared
  mutable bool device_user_ = false;
  std::string name_ = "(unnamed)";
};

}  // namespace lfric::physics::resident
