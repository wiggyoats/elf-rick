// lfric::dlibm::sin and acos in single precision: the host's on the host and glibc's, ported (glibc_libm_sincosf.hpp), on a CUDA
// device. An addition to device_libm.hpp, whose templates reject float for these two: a call with a float argument picks the
// functions below (an exact match of a function that is not a template is preferred), any other argument the templates.
#pragma once

#include "support/device_libm.hpp"
#if defined(KOKKOS_ENABLE_CUDA)
#include "support/glibc_libm_sincosf.hpp"
#endif

namespace lfric::dlibm {

KOKKOS_INLINE_FUNCTION float sin(float x) {
#if defined(KOKKOS_ENABLE_CUDA) && defined(__CUDA_ARCH__)
  return lfric::glibc_libm::sinf(x);
#else
  return Kokkos::sin(x);
#endif
}

KOKKOS_INLINE_FUNCTION float acos(float x) {
#if defined(KOKKOS_ENABLE_CUDA) && defined(__CUDA_ARCH__)
  return lfric::glibc_libm::acosf(x);
#else
  return Kokkos::acos(x);
#endif
}

}  // namespace lfric::dlibm
