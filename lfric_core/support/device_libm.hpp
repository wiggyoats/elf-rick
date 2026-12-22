// libm for kernel code that must give glibc's results bit for bit on every backend.
//
// On the host (every build) these call the C library's functions, exactly as before. On a CUDA device they call
// lfric::glibc_libm (glibc_libm.hpp), a port of glibc 2.43's own algorithms that matches the host libm bit for bit
// (checked in lfric_apps tests/libm). A kernel that uses only these runs on the device; CUDA's own exp, log, pow, sin, cos
// and acos differ from glibc's in the last bits and are never used.
//
// Covered: exp, log, log10, pow, sin, cos, tan, asin, acos, atan, atan2 in double (tanh and erf: device_libm_tanh.hpp,
// device_libm_erf.hpp), and exp, log, pow, tan in float. Other libm functions (cbrt, tanh, ...) must not
// be called from device kernels: CUDA's versions would differ from glibc's. Kernels reach maths only through the names in
// psy (kernel.hpp), which have no cbrt, sinh, cosh, tanh or erf, and the float versions of the unported functions are
// compile errors here; lfric_apps tools/check_device_libm.sh (ctest lint_device_libm) rejects kernel headers that name libm
// functions directly (Kokkos::tanh, std::erf, ...).
// Additions in their own headers: device_libm_tanh.hpp (tanh) and device_libm_sincosf.hpp (sin and acos in float).
#pragma once

#include <Kokkos_Core.hpp>

#include <type_traits>

#if defined(KOKKOS_ENABLE_CUDA)
#include "support/glibc_libm.hpp"
#endif

namespace lfric::dlibm {

namespace detail {
template <class T>
using promote_t = std::conditional_t<std::is_integral_v<T>, double, T>;
}  // namespace detail

#if defined(KOKKOS_ENABLE_CUDA) && defined(__CUDA_ARCH__)
// Single precision: glibc's expf, logf, powf and tanf are ported; no other float function may be called from device code
// (CUDA's would differ from glibc's).
#define LFRIC_DLIBM_DEVICE_PORT(name)                                                       \
  template <class T>                                                                         \
  KOKKOS_INLINE_FUNCTION auto name(T x) {                                                    \
    using P = detail::promote_t<T>;                                                          \
    static_assert(!std::is_same_v<P, float>, "single-precision " #name " is not ported to the device (glibc's differs from CUDA's)"); \
    if constexpr (std::is_same_v<P, double>) return lfric::glibc_libm::name(static_cast<double>(x)); \
    else return Kokkos::name(static_cast<P>(x));                                             \
  }
#define LFRIC_DLIBM_DEVICE_PORT_F(name)                                                      \
  template <class T>                                                                         \
  KOKKOS_INLINE_FUNCTION auto name(T x) {                                                    \
    using P = detail::promote_t<T>;                                                          \
    if constexpr (std::is_same_v<P, double>) return lfric::glibc_libm::name(static_cast<double>(x)); \
    else if constexpr (std::is_same_v<P, float>) return lfric::glibc_libm::name##f(static_cast<float>(x)); \
    else return Kokkos::name(static_cast<P>(x));                                             \
  }
#else
#define LFRIC_DLIBM_DEVICE_PORT(name) \
  template <class T>                  \
  KOKKOS_INLINE_FUNCTION auto name(T x) { return Kokkos::name(static_cast<detail::promote_t<T>>(x)); }
#define LFRIC_DLIBM_DEVICE_PORT_F(name) LFRIC_DLIBM_DEVICE_PORT(name)
#endif

LFRIC_DLIBM_DEVICE_PORT_F(exp)
LFRIC_DLIBM_DEVICE_PORT_F(log)
LFRIC_DLIBM_DEVICE_PORT(sin)
LFRIC_DLIBM_DEVICE_PORT(cos)
LFRIC_DLIBM_DEVICE_PORT(acos)
LFRIC_DLIBM_DEVICE_PORT_F(tan)
LFRIC_DLIBM_DEVICE_PORT(asin)
LFRIC_DLIBM_DEVICE_PORT(atan)
LFRIC_DLIBM_DEVICE_PORT(log10)

template <class T, class U>
KOKKOS_INLINE_FUNCTION auto pow(T x, U y) {
  using P = std::common_type_t<detail::promote_t<T>, detail::promote_t<U>>;
#if defined(KOKKOS_ENABLE_CUDA) && defined(__CUDA_ARCH__)
  if constexpr (std::is_same_v<P, double>) return lfric::glibc_libm::pow(static_cast<double>(x), static_cast<double>(y));
  else if constexpr (std::is_same_v<P, float>) return lfric::glibc_libm::powf(static_cast<float>(x), static_cast<float>(y));
  else return Kokkos::pow(static_cast<P>(x), static_cast<P>(y));
#else
  return Kokkos::pow(static_cast<P>(x), static_cast<P>(y));
#endif
}

template <class T, class U>
KOKKOS_INLINE_FUNCTION auto atan2(T y, U x) {
  using P = std::common_type_t<detail::promote_t<T>, detail::promote_t<U>>;
#if defined(KOKKOS_ENABLE_CUDA) && defined(__CUDA_ARCH__)
  static_assert(!std::is_same_v<P, float>, "single-precision atan2 is not ported to the device (glibc's differs from CUDA's)");
  if constexpr (std::is_same_v<P, double>) return lfric::glibc_libm::atan2(static_cast<double>(y), static_cast<double>(x));
  else return Kokkos::atan2(static_cast<P>(y), static_cast<P>(x));
#else
  return Kokkos::atan2(static_cast<P>(y), static_cast<P>(x));
#endif
}

}  // namespace lfric::dlibm
