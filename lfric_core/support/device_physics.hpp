// Support for physics kernels that run on the device (CUDA builds). A kernel keeps one body that both the host and the
// device call (KOKKOS_INLINE_FUNCTION, no heap, no module variables: the options travel in a struct passed by value),
// and registers its host runner as before; the runner takes the device path when devphys::enabled().
//
// The runners still receive the kcap::Record the integration builds (a copy of each field); the device path copies
// the arrays it needs into managed memory, launches one thread per column and copies the outputs back. LFRIC_PHYS_DEVICE=0
// turns the device path off.
#pragma once

#include <cstddef>
#include <cstdint>

#include "support/kcap.hpp"

namespace lfric::physics::devphys {

// True on a CUDA build unless LFRIC_PHYS_DEVICE=0.
bool enabled();

// A managed-memory buffer of at least `bytes` for slot `slot`, valid until the next call with that slot. Contents are
// unspecified. Slots are small integers; kernels run one at a time, so they may share them.
void* scratch(int slot, std::size_t bytes);

// A kernel's view of a record array in managed memory (copied in on creation; written back with out()).
struct Mirror {
  kcap::Array* array = nullptr;
  void* dev = nullptr;
  bool in_place = false;  // the record holds the array by reference in managed memory: no copy
  template <class T>
  T* ptr() const { return static_cast<T*>(dev); }
  // Copies the (possibly changed) values back to the record.
  void out() const;
  // For an input array: lets the host have it again (prefetch) when it is held in place.
  void done() const;
};
Mirror mirror(kcap::Record& r, const std::string& name, int slot);

// Moves managed memory to the device or the host ahead of its use (cudaMemPrefetchAsync on the default stream).
void prefetch(void* p, std::size_t bytes, bool to_device);

// Whether the caller keeps track of where the fields held by reference (put_r8_ref) are (support/resident.hpp, LFRIC_RESIDENT): it has
// sent them ahead, and a runner neither moves them nor sends its results home.
bool fields_stay();

// Managed memory that is read on both sides may have a copy of its pages on each (a hint: the values are the same either way).
void advise_read_mostly(void* p, std::size_t bytes, bool on);


// Waits for the device and rethrows a failed launch.
void wait();

}  // namespace lfric::physics::devphys
