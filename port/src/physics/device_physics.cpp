#include "physics/device_physics.hpp"

#include <Kokkos_Core.hpp>

#include <algorithm>
#include <cstdlib>
#include <cstring>
#include <map>
#include <stdexcept>
#include <string>

#include "physics/um/modules/qsat_data_real64_mod.hpp"

namespace lfric::physics::devphys {

bool enabled() {
#ifdef KOKKOS_ENABLE_CUDA
  static const bool on = [] {
    const char* e = std::getenv("LFRIC_PHYS_DEVICE");
    return !(e && std::strcmp(e, "0") == 0);
  }();
  return on;
#else
  return false;
#endif
}

#ifdef KOKKOS_ENABLE_CUDA
namespace {
struct Slot {
  void* p = nullptr;
  std::size_t cap = 0;
};
std::map<int, Slot>& slots() {
  static auto* s = new std::map<int, Slot>;  // never freed: the process ends soon after the last call
  return *s;
}
}  // namespace

void* scratch(const int slot, const std::size_t bytes) {
  Slot& s = slots()[slot];
  if (bytes > s.cap) {
    if (s.p) cudaFree(s.p);
    const std::size_t cap = std::max<std::size_t>(bytes, 1024);
    if (cudaMallocManaged(&s.p, cap) != cudaSuccess) throw std::runtime_error("devphys: cannot allocate managed memory");
    s.cap = cap;
  }
  return s.p;
}

const double* qsat_es_wat() {
  static const double* p = [] {
    constexpr std::size_t n = sizeof(qsat_data_real64_mod::es_wat) / sizeof(double);
    double* d = static_cast<double*>(scratch(1000, n * sizeof(double)));  // slot 1000 is kept for this table
    std::memcpy(d, qsat_data_real64_mod::es_wat, n * sizeof(double));
    return static_cast<const double*>(d);
  }();
  return p;
}

void prefetch([[maybe_unused]] void* p, [[maybe_unused]] std::size_t bytes, [[maybe_unused]] bool to_device) {
  cudaMemLocation loc;
  loc.type = to_device ? cudaMemLocationTypeDevice : cudaMemLocationTypeHost;
  loc.id = 0;
  cudaMemPrefetchAsync(p, bytes, loc, 0, Kokkos::DefaultExecutionSpace().cuda_stream());
}

void wait() {
  Kokkos::fence();
  const cudaError_t err = cudaGetLastError();
  if (err != cudaSuccess) throw std::runtime_error(std::string("CUDA kernel launch failed: ") + cudaGetErrorString(err));
}
#else
void* scratch(int, std::size_t) { throw std::runtime_error("devphys: no device"); }
const double* qsat_es_wat() { return qsat_data_real64_mod::es_wat; }
void prefetch(void*, std::size_t, bool) {}
void wait() {}
#endif

Mirror mirror(kcap::Record& r, const std::string& name, const int slot) {
  kcap::Array& a = r.get(name);
  Mirror m;
  m.array = &a;
  if (a.ext && a.ext_bytes > 0) {  // held by reference, in managed memory: used in place
    m.dev = a.ext;
    m.in_place = true;
    prefetch(a.ext, a.ext_bytes, true);
    return m;
  }
  const std::size_t bytes = a.bytes.size();
  m.dev = scratch(slot, bytes);
  std::memcpy(m.dev, a.bytes.data(), bytes);
  return m;
}

void Mirror::done() const {
  if (in_place) prefetch(array->ext, array->ext_bytes, false);
}

void Mirror::out() const {
  if (in_place) {
    prefetch(array->ext, array->ext_bytes, false);  // the host reads it next
    return;
  }
  std::memcpy(array->bytes.data(), dev, array->bytes.size());
}

}  // namespace lfric::physics::devphys
