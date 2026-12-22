// The four operations with the NaN results of the host's processor. A field has points no kernel sets, which hold the reference build's
// signalling NaN, and the port is compared with the Fortran bit for bit, NaNs included. x86 gives a NaN operand back made quiet, the first
// one if both are; and FFF8000000000000 for an invalid operation on numbers. A GPU gives a NaN of its own. On the host these are the
// plain operators. (With two NaN operands of different bits the host's result depends on the order the compiler gave them; the
// unset values all have the same.)
#pragma once

#include <Kokkos_Core.hpp>

#include <cstdint>

namespace lfric::physics::hostnan {

#ifdef __CUDA_ARCH__
KOKKOS_INLINE_FUNCTION double result(const double r, const double a, const double b) {
  if (r == r) return r;
  constexpr std::uint64_t quiet = 0x0008000000000000ULL;
  if (a != a) return Kokkos::bit_cast<double>(Kokkos::bit_cast<std::uint64_t>(a) | quiet);
  if (b != b) return Kokkos::bit_cast<double>(Kokkos::bit_cast<std::uint64_t>(b) | quiet);
  return Kokkos::bit_cast<double>(std::uint64_t(0xFFF8000000000000ULL));
}
#else
KOKKOS_INLINE_FUNCTION double result(const double r, double, double) { return r; }
#endif

KOKKOS_INLINE_FUNCTION double add(const double a, const double b) { return result(a + b, a, b); }
KOKKOS_INLINE_FUNCTION double subtract(const double a, const double b) { return result(a - b, a, b); }
KOKKOS_INLINE_FUNCTION double multiply(const double a, const double b) { return result(a * b, a, b); }
KOKKOS_INLINE_FUNCTION double divide(const double a, const double b) { return result(a / b, a, b); }

}  // namespace lfric::physics::hostnan
