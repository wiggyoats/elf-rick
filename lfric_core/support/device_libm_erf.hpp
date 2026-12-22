// lfric::dlibm::erf: the host's erf on the host and glibc's, ported (glibc_libm_erf.hpp), on a CUDA device. Double only (the
// single-precision glibc erff is not ported). An addition to device_libm.hpp, which the code using it also includes.
#pragma once

#include "support/device_libm.hpp"
#include "support/glibc_libm_erf.hpp"

namespace lfric::dlibm {

template <class T>
KOKKOS_INLINE_FUNCTION auto erf(T x) {
  using P = detail::promote_t<T>;
#if defined(KOKKOS_ENABLE_CUDA) && defined(__CUDA_ARCH__)
  static_assert(!std::is_same_v<P, float>, "single-precision erf is not ported to the device (glibc's differs from CUDA's)");
  if constexpr (std::is_same_v<P, double>) return lfric::glibc_libm::erf(static_cast<double>(x));
  else return Kokkos::erf(static_cast<P>(x));
#else
  return Kokkos::erf(static_cast<P>(x));
#endif
}

}  // namespace lfric::dlibm
