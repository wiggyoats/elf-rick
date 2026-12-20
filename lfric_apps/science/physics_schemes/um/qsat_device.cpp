// devphys::qsat_es_wat: the UM's saturation table (qsat_data_real64_mod::es_wat) in managed memory for the kernels
// that run on the device. Kept with the UM physics so that the device support in lfric_core knows nothing of the UM.
#include "science/physics_schemes/um/qsat_device.hpp"

#include <Kokkos_Core.hpp>

#include <cstring>

#include "science/physics_schemes/um/modules/qsat_data_real64_mod.hpp"
#include "support/device_physics.hpp"

namespace lfric::physics::devphys {

#ifdef KOKKOS_ENABLE_CUDA
const double* qsat_es_wat() {
  static const double* p = [] {
    constexpr std::size_t n = sizeof(qsat_data_real64_mod::es_wat) / sizeof(double);
    double* d = static_cast<double*>(scratch(1000, n * sizeof(double)));  // slot 1000 is kept for this table
    std::memcpy(d, qsat_data_real64_mod::es_wat, n * sizeof(double));
    return static_cast<const double*>(d);
  }();
  return p;
}

#else
const double* qsat_es_wat() { return qsat_data_real64_mod::es_wat; }
#endif

}  // namespace lfric::physics::devphys
