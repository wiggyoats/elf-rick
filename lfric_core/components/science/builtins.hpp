// Point-wise field operations: LFRic's PSyclone "built-ins". Each is a DOF
// kernel with LFRic's built-in metadata, run by psy::invoke, which supplies
// the loop bounds and halo bookkeeping PSyclone generates for them: owned and
// annexed dofs, leaving halos stale (setval_c also fills the depth-1 halo, as
// LFRic's PSyclone script makes it), and owned dofs for reductions.
//
// Each works on fields of one precision, taking scalars in that precision.
// The reductions return 64-bit results whatever the field's precision, with
// each product formed in the field's precision first, as the generated
// Fortran does.
#pragma once

#include <Kokkos_Core.hpp>

#include <cstdlib>
#include <limits>
#include <utility>
#include <type_traits>

#include "infrastructure/constants.hpp"
#include "infrastructure/field.hpp"
#include "infrastructure/invoke.hpp"
#include "infrastructure/kernel.hpp"
#include "infrastructure/parallel.hpp"
#include "infrastructure/psy.hpp"

namespace lfric::builtins {

// A scalar argument in the field's precision. (Not used to deduce Real, so a
// 64-bit literal can be passed for a 32-bit field.)
template <class Real>
using Scalar = std::type_identity_t<Real>;

// x**n for an integer n, by the binary powering libgfortran uses
// (_gfortran_pow_r8_i4); for n = 2 it is x * x.
template <class Real>
KOKKOS_INLINE_FUNCTION Real fortran_powi(Real x, const int n) {
  Real pow = 1;
  if (n == 0) return pow;
  unsigned u;
  if (n < 0) {
    u = static_cast<unsigned>(-n);
    x = pow / x;
  } else {
    u = static_cast<unsigned>(n);
  }
  for (;;) {
    if (u & 1) pow *= x;
    u >>= 1;
    if (u)
      x *= x;
    else
      break;
  }
  return pow;
}

template <class Real>
struct setval_c_kernel {  // x = c
  static constexpr const char* name = "setval_c";
  static constexpr auto meta_args = psy::args(
      psy::field(psy::GH_REAL, psy::GH_WRITE, psy::ANY_SPACE(1)),
      psy::scalar(psy::GH_REAL, psy::GH_READ));
  static constexpr auto operates_on = psy::DOF;
  static constexpr int redundant_halo_depth = 1;  // LFRic's PSyclone script computes setval_c into the halo
  LFRIC_KERNEL void operator()(Real& x, const Real c) const { x = c; }
};
template <class Real>
void setval_c(const FieldT<Real>& x, const Scalar<Real> c) {
  psy::invoke(setval_c_kernel<Real>{}, x, c);
}

// int_setval_c: x = c for an integer field (computed into the halo like setval_c).
struct int_setval_c_kernel {
  static constexpr const char* name = "int_setval_c";
  static constexpr auto meta_args = psy::args(
      psy::field(psy::GH_INTEGER, psy::GH_WRITE, psy::ANY_SPACE(1)),
      psy::scalar(psy::GH_INTEGER, psy::GH_READ));
  static constexpr auto operates_on = psy::DOF;
  static constexpr int redundant_halo_depth = 1;
  LFRIC_KERNEL void operator()(int& x, const int c) const { x = c; }
};
inline void int_setval_c(const FieldT<int>& x, const int c) { psy::invoke(int_setval_c_kernel{}, x, c); }

template <class Real>
struct setval_X_kernel {  // x = y
  static constexpr const char* name = "setval_X";
  static constexpr auto meta_args = psy::args(
      psy::field(psy::GH_REAL, psy::GH_WRITE, psy::ANY_SPACE(1)),
      psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(1)));
  static constexpr auto operates_on = psy::DOF;
  LFRIC_KERNEL void operator()(Real& x, const Real y) const { x = y; }
};
template <class Real>
void setval_X(const FieldT<Real>& x, const FieldT<Real>& y) {
  psy::invoke(setval_X_kernel<Real>{}, x, y);
}

template <class Real>
struct inc_X_plus_Y_kernel {  // x = x + y
  static constexpr const char* name = "inc_X_plus_Y";
  static constexpr auto meta_args = psy::args(
      psy::field(psy::GH_REAL, psy::GH_READWRITE, psy::ANY_SPACE(1)),
      psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(1)));
  static constexpr auto operates_on = psy::DOF;
  LFRIC_KERNEL void operator()(Real& x, const Real y) const { x = x + y; }
};
template <class Real>
void inc_X_plus_Y(const FieldT<Real>& x, const FieldT<Real>& y) {
  psy::invoke(inc_X_plus_Y_kernel<Real>{}, x, y);
}

template <class Real>
struct inc_X_divideby_Y_kernel {  // x = x / y
  static constexpr const char* name = "inc_X_divideby_Y";
  static constexpr auto meta_args = psy::args(
      psy::field(psy::GH_REAL, psy::GH_READWRITE, psy::ANY_SPACE(1)),
      psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(1)));
  static constexpr auto operates_on = psy::DOF;
  LFRIC_KERNEL void operator()(Real& x, const Real y) const { x = x / y; }
};
template <class Real>
void inc_X_divideby_Y(const FieldT<Real>& x, const FieldT<Real>& y) {
  psy::invoke(inc_X_divideby_Y_kernel<Real>{}, x, y);
}

template <class Real>
struct X_divideby_Y_kernel {  // z = x / y
  static constexpr const char* name = "X_divideby_Y";
  static constexpr auto meta_args = psy::args(
      psy::field(psy::GH_REAL, psy::GH_WRITE, psy::ANY_SPACE(1)),
      psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(1)),
      psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(1)));
  static constexpr auto operates_on = psy::DOF;
  LFRIC_KERNEL void operator()(Real& z, const Real x, const Real y) const { z = x / y; }
};
template <class Real>
void X_divideby_Y(const FieldT<Real>& z, const FieldT<Real>& x, const FieldT<Real>& y) {
  psy::invoke(X_divideby_Y_kernel<Real>{}, z, x, y);
}

template <class Real>
struct inc_a_plus_X_kernel {  // x = a + x
  static constexpr const char* name = "inc_a_plus_X";
  static constexpr auto meta_args = psy::args(
      psy::scalar(psy::GH_REAL, psy::GH_READ),
      psy::field(psy::GH_REAL, psy::GH_READWRITE, psy::ANY_SPACE(1)));
  static constexpr auto operates_on = psy::DOF;
  LFRIC_KERNEL void operator()(const Real a, Real& x) const { x = a + x; }
};
template <class Real>
void inc_a_plus_X(const Scalar<Real> a, const FieldT<Real>& x) {
  psy::invoke(inc_a_plus_X_kernel<Real>{}, a, x);
}

template <class Real>
struct inc_aX_times_Y_kernel {  // x = a x y, formed as (a x) y
  static constexpr const char* name = "inc_aX_times_Y";
  static constexpr auto meta_args = psy::args(
      psy::scalar(psy::GH_REAL, psy::GH_READ),
      psy::field(psy::GH_REAL, psy::GH_READWRITE, psy::ANY_SPACE(1)),
      psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(1)));
  static constexpr auto operates_on = psy::DOF;
  LFRIC_KERNEL void operator()(const Real a, Real& x, const Real y) const { x = a * x * y; }
};
template <class Real>
void inc_aX_times_Y(const Scalar<Real> a, const FieldT<Real>& x, const FieldT<Real>& y) {
  psy::invoke(inc_aX_times_Y_kernel<Real>{}, a, x, y);
}

template <class Real>
struct inc_a_times_X_kernel {  // x = a x
  static constexpr const char* name = "inc_a_times_X";
  static constexpr auto meta_args = psy::args(
      psy::scalar(psy::GH_REAL, psy::GH_READ),
      psy::field(psy::GH_REAL, psy::GH_READWRITE, psy::ANY_SPACE(1)));
  static constexpr auto operates_on = psy::DOF;
  LFRIC_KERNEL void operator()(const Real a, Real& x) const { x = a * x; }
};
template <class Real>
void inc_a_times_X(const Scalar<Real> a, const FieldT<Real>& x) {
  psy::invoke(inc_a_times_X_kernel<Real>{}, a, x);
}

template <class Real>
struct inc_aX_plus_Y_kernel {  // x = a x + y
  static constexpr const char* name = "inc_aX_plus_Y";
  static constexpr auto meta_args = psy::args(
      psy::scalar(psy::GH_REAL, psy::GH_READ),
      psy::field(psy::GH_REAL, psy::GH_READWRITE, psy::ANY_SPACE(1)),
      psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(1)));
  static constexpr auto operates_on = psy::DOF;
  LFRIC_KERNEL void operator()(const Real a, Real& x, const Real y) const { x = a * x + y; }
};
template <class Real>
void inc_aX_plus_Y(const Scalar<Real> a, const FieldT<Real>& x, const FieldT<Real>& y) {
  psy::invoke(inc_aX_plus_Y_kernel<Real>{}, a, x, y);
}

template <class Real>
struct X_plus_Y_kernel {  // z = x + y
  static constexpr const char* name = "X_plus_Y";
  static constexpr auto meta_args = psy::args(
      psy::field(psy::GH_REAL, psy::GH_WRITE, psy::ANY_SPACE(1)),
      psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(1)),
      psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(1)));
  static constexpr auto operates_on = psy::DOF;
  LFRIC_KERNEL void operator()(Real& z, const Real x, const Real y) const { z = x + y; }
};
template <class Real>
void X_plus_Y(const FieldT<Real>& z, const FieldT<Real>& x, const FieldT<Real>& y) {
  psy::invoke(X_plus_Y_kernel<Real>{}, z, x, y);
}

template <class Real>
struct X_minus_Y_kernel {  // z = x - y
  static constexpr const char* name = "X_minus_Y";
  static constexpr auto meta_args = psy::args(
      psy::field(psy::GH_REAL, psy::GH_WRITE, psy::ANY_SPACE(1)),
      psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(1)),
      psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(1)));
  static constexpr auto operates_on = psy::DOF;
  LFRIC_KERNEL void operator()(Real& z, const Real x, const Real y) const { z = x - y; }
};
template <class Real>
void X_minus_Y(const FieldT<Real>& z, const FieldT<Real>& x, const FieldT<Real>& y) {
  psy::invoke(X_minus_Y_kernel<Real>{}, z, x, y);
}

template <class Real>
struct X_minus_bY_kernel {  // z = x - b y
  static constexpr const char* name = "X_minus_bY";
  static constexpr auto meta_args = psy::args(
      psy::field(psy::GH_REAL, psy::GH_WRITE, psy::ANY_SPACE(1)),
      psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(1)),
      psy::scalar(psy::GH_REAL, psy::GH_READ),
      psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(1)));
  static constexpr auto operates_on = psy::DOF;
  LFRIC_KERNEL void operator()(Real& z, const Real x, const Real b, const Real y) const { z = x - b * y; }
};
template <class Real>
void X_minus_bY(const FieldT<Real>& z, const FieldT<Real>& x, const Scalar<Real> b, const FieldT<Real>& y) {
  psy::invoke(X_minus_bY_kernel<Real>{}, z, x, b, y);
}

template <class Real>
struct aX_plus_Y_kernel {  // z = a x + y
  static constexpr const char* name = "aX_plus_Y";
  static constexpr auto meta_args = psy::args(
      psy::field(psy::GH_REAL, psy::GH_WRITE, psy::ANY_SPACE(1)),
      psy::scalar(psy::GH_REAL, psy::GH_READ),
      psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(1)),
      psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(1)));
  static constexpr auto operates_on = psy::DOF;
  LFRIC_KERNEL void operator()(Real& z, const Real a, const Real x, const Real y) const { z = a * x + y; }
};
template <class Real>
void aX_plus_Y(const FieldT<Real>& z, const Scalar<Real> a, const FieldT<Real>& x, const FieldT<Real>& y) {
  psy::invoke(aX_plus_Y_kernel<Real>{}, z, a, x, y);
}

template <class Real>
struct aX_plus_bY_kernel {  // z = a x + b y
  static constexpr const char* name = "aX_plus_bY";
  static constexpr auto meta_args = psy::args(
      psy::field(psy::GH_REAL, psy::GH_WRITE, psy::ANY_SPACE(1)),
      psy::scalar(psy::GH_REAL, psy::GH_READ),
      psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(1)),
      psy::scalar(psy::GH_REAL, psy::GH_READ),
      psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(1)));
  static constexpr auto operates_on = psy::DOF;
  LFRIC_KERNEL void operator()(Real& z, const Real a, const Real x, const Real b, const Real y) const { z = a * x + b * y; }
};
template <class Real>
void aX_plus_bY(const FieldT<Real>& z, const Scalar<Real> a, const FieldT<Real>& x, const Scalar<Real> b, const FieldT<Real>& y) {
  psy::invoke(aX_plus_bY_kernel<Real>{}, z, a, x, b, y);
}

template <class Real>
struct a_times_X_kernel {  // y = a x
  static constexpr const char* name = "a_times_X";
  static constexpr auto meta_args = psy::args(
      psy::field(psy::GH_REAL, psy::GH_WRITE, psy::ANY_SPACE(1)),
      psy::scalar(psy::GH_REAL, psy::GH_READ),
      psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(1)));
  static constexpr auto operates_on = psy::DOF;
  LFRIC_KERNEL void operator()(Real& y, const Real a, const Real x) const { y = a * x; }
};
template <class Real>
void a_times_X(const FieldT<Real>& y, const Scalar<Real> a, const FieldT<Real>& x) {
  psy::invoke(a_times_X_kernel<Real>{}, y, a, x);
}

template <class Real>
struct inc_X_minus_Y_kernel {  // x = x - y
  static constexpr const char* name = "inc_X_minus_Y";
  static constexpr auto meta_args = psy::args(
      psy::field(psy::GH_REAL, psy::GH_READWRITE, psy::ANY_SPACE(1)),
      psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(1)));
  static constexpr auto operates_on = psy::DOF;
  LFRIC_KERNEL void operator()(Real& x, const Real y) const { x = x - y; }
};
template <class Real>
void inc_X_minus_Y(const FieldT<Real>& x, const FieldT<Real>& y) {
  psy::invoke(inc_X_minus_Y_kernel<Real>{}, x, y);
}

template <class Real>
struct inc_min_aX_kernel {  // x = min(a, x)
  static constexpr const char* name = "inc_min_aX";
  static constexpr auto meta_args = psy::args(
      psy::scalar(psy::GH_REAL, psy::GH_READ),
      psy::field(psy::GH_REAL, psy::GH_READWRITE, psy::ANY_SPACE(1)));
  static constexpr auto operates_on = psy::DOF;
  LFRIC_KERNEL void operator()(const Real a, Real& x) const { x = a < x ? a : x; }
};
template <class Real>
void inc_min_aX(const Scalar<Real> a, const FieldT<Real>& x) {
  psy::invoke(inc_min_aX_kernel<Real>{}, a, x);
}

template <class Real>
struct inc_max_aX_kernel {  // x = max(a, x)
  static constexpr const char* name = "inc_max_aX";
  static constexpr auto meta_args = psy::args(
      psy::scalar(psy::GH_REAL, psy::GH_READ),
      psy::field(psy::GH_REAL, psy::GH_READWRITE, psy::ANY_SPACE(1)));
  static constexpr auto operates_on = psy::DOF;
  LFRIC_KERNEL void operator()(const Real a, Real& x) const { x = a > x ? a : x; }
};
template <class Real>
void inc_max_aX(const Scalar<Real> a, const FieldT<Real>& x) {
  psy::invoke(inc_max_aX_kernel<Real>{}, a, x);
}

template <class Real>
struct inc_X_minus_bY_kernel {  // x = x - b y
  static constexpr const char* name = "inc_X_minus_bY";
  static constexpr auto meta_args = psy::args(
      psy::field(psy::GH_REAL, psy::GH_READWRITE, psy::ANY_SPACE(1)),
      psy::scalar(psy::GH_REAL, psy::GH_READ),
      psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(1)));
  static constexpr auto operates_on = psy::DOF;
  LFRIC_KERNEL void operator()(Real& x, const Real b, const Real y) const { x = x - b * y; }
};
template <class Real>
void inc_X_minus_bY(const FieldT<Real>& x, const Scalar<Real> b, const FieldT<Real>& y) {
  psy::invoke(inc_X_minus_bY_kernel<Real>{}, x, b, y);
}

template <class Real>
struct inc_X_plus_bY_kernel {  // x = x + b y
  static constexpr const char* name = "inc_X_plus_bY";
  static constexpr auto meta_args = psy::args(
      psy::field(psy::GH_REAL, psy::GH_READWRITE, psy::ANY_SPACE(1)),
      psy::scalar(psy::GH_REAL, psy::GH_READ),
      psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(1)));
  static constexpr auto operates_on = psy::DOF;
  LFRIC_KERNEL void operator()(Real& x, const Real b, const Real y) const { x = x + b * y; }
};
template <class Real>
void inc_X_plus_bY(const FieldT<Real>& x, const Scalar<Real> b, const FieldT<Real>& y) {
  psy::invoke(inc_X_plus_bY_kernel<Real>{}, x, b, y);
}

template <class Real>
struct X_times_Y_kernel {  // z = x y
  static constexpr const char* name = "X_times_Y";
  static constexpr auto meta_args = psy::args(
      psy::field(psy::GH_REAL, psy::GH_WRITE, psy::ANY_SPACE(1)),
      psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(1)),
      psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(1)));
  static constexpr auto operates_on = psy::DOF;
  LFRIC_KERNEL void operator()(Real& z, const Real x, const Real y) const { z = x * y; }
};
template <class Real>
void X_times_Y(const FieldT<Real>& z, const FieldT<Real>& x, const FieldT<Real>& y) {
  psy::invoke(X_times_Y_kernel<Real>{}, z, x, y);
}

template <class Real>
struct inc_X_times_Y_kernel {  // x = x y
  static constexpr const char* name = "inc_X_times_Y";
  static constexpr auto meta_args = psy::args(
      psy::field(psy::GH_REAL, psy::GH_READWRITE, psy::ANY_SPACE(1)),
      psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(1)));
  static constexpr auto operates_on = psy::DOF;
  LFRIC_KERNEL void operator()(Real& x, const Real y) const { x = x * y; }
};
template <class Real>
void inc_X_times_Y(const FieldT<Real>& x, const FieldT<Real>& y) {
  psy::invoke(inc_X_times_Y_kernel<Real>{}, x, y);
}

template <class Real>
struct inc_X_powint_n_kernel {  // x = x**n
  static constexpr const char* name = "inc_X_powint_n";
  static constexpr auto meta_args = psy::args(
      psy::field(psy::GH_REAL, psy::GH_READWRITE, psy::ANY_SPACE(1)),
      psy::scalar(psy::GH_INTEGER, psy::GH_READ));
  static constexpr auto operates_on = psy::DOF;
  LFRIC_KERNEL void operator()(Real& x, const int n) const { x = fortran_powi(x, n); }
};
template <class Real>
void inc_X_powint_n(const FieldT<Real>& x, const int n) {
  psy::invoke(inc_X_powint_n_kernel<Real>{}, x, n);
}

// x = y converted between precisions (LFRic's real_to_real_X).
template <class To, class From>
struct real_to_real_X_kernel {
  static constexpr const char* name = "real_to_real_X";
  static constexpr auto meta_args = psy::args(psy::field(psy::GH_REAL, psy::GH_WRITE, psy::ANY_SPACE(1)),
                                              psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(1)));
  static constexpr auto operates_on = psy::DOF;
  LFRIC_KERNEL void operator()(To& x, const From y) const { x = static_cast<To>(y); }
};
template <class To, class From>
void real_to_real_X(const FieldT<To>& x, const FieldT<From>& y) {
  psy::invoke(real_to_real_X_kernel<To, From>{}, x, y);
}

// --- reductions over the dofs each process owns, combined across processes ------
//
//   ordered = true   sums dof by dof on one thread, like the unthreaded
//                    Fortran, so the result does not depend on thread count
//                    and matches the Fortran bit for bit.
//   ordered = false  is a parallel reduction; the last bits depend on how
//                    the range is split between threads.

template <class Real>
struct X_innerproduct_Y_kernel {  // sum = sum + x y
  static constexpr const char* name = "X_innerproduct_Y";
  static constexpr auto meta_args = psy::args(psy::scalar(psy::GH_REAL, psy::GH_SUM),
                                              psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(1)),
                                              psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(1)));
  static constexpr auto operates_on = psy::DOF;
  LFRIC_KERNEL void operator()(r_def& sum, const Real x, const Real y) const {
    const Real product = x * y;
    sum = sum + product;
  }
};

#ifdef KOKKOS_ENABLE_CUDA
// The ordered (reference-order) inner product on a CUDA build: the products x(df) * y(df), each rounded to Real exactly as
// the kernel rounds it, are formed on the device into a buffer; only the buffer then moves to the host, where the sum is
// taken dof by dof in order (the same additions in the same order as the host loop over the kernel, so the same bits).
// The fields themselves stay on the device instead of making a round trip to the host. Bit for bit the same, but measured
// no faster (glob_aqua 25.4 s without, 26.1 to 28.5 s with; the extra kernel, fence and prefetch of the buffer cost as
// much as the field round trip), so it is off unless LFRIC_DEVICE_PRODUCTS=1.
inline bool device_products_enabled() {
  static const bool on = std::getenv("LFRIC_DEVICE_PRODUCTS") != nullptr;
  return on;
}
template <class Real>
r_def ordered_innerproduct_device(const FieldT<Real>& x, const FieldT<Real>& y) {
  psy::prof::Timer timer("reduce:X_innerproduct_Y");
  const int n = x.fs().last_dof_owned();
  // Never destroyed: a static View would outlive Kokkos::finalize.
  static lfric::View<r_def*>& buf = *new lfric::View<r_def*>();
  if (static_cast<int>(buf.extent(0)) < n) buf = lfric::View<r_def*>(Kokkos::view_alloc("inner_products", Kokkos::WithoutInitializing), n);
  const auto xd = x.data();
  const auto yd = y.data();
  const auto b = buf;
  psy::prefetch_view(xd, true);
  psy::prefetch_view(yd, true);
  psy::prefetch_view(b, true);
  Kokkos::parallel_for(
      "X_innerproduct_Y_products", Kokkos::RangePolicy<Kokkos::DefaultExecutionSpace>(0, n), KOKKOS_LAMBDA(const int df) {
        const Real product = xd(df) * yd(df);
        b(df) = static_cast<r_def>(product);
      });
  Kokkos::DefaultExecutionSpace().fence();
  psy::prefetch_view(Kokkos::subview(b, std::pair<int, int>(0, n)), false);
  psy::prefetch_wait();
  r_def sum = 0.0;
  for (int df = 0; df < n; ++df) sum = sum + b(df);
  return parallel::global_sum(sum);
}
#endif

template <class Real>
r_def X_innerproduct_Y(const FieldT<Real>& x, const FieldT<Real>& y, const bool ordered = psy::options().reference_order) {
#ifdef KOKKOS_ENABLE_CUDA
  if (ordered && device_products_enabled()) return ordered_innerproduct_device(x, y);
#endif
  r_def sum = 0.0;
  psy::invoke(X_innerproduct_Y_kernel<Real>{}, psy::reduce(sum, ordered), x, y);
  return sum;
}

template <class Real>
r_def X_innerproduct_X(const FieldT<Real>& x, const bool ordered = psy::options().reference_order) {
  return X_innerproduct_Y(x, x, ordered);
}

// Minimum and maximum.
//   ordered = true   scans dof by dof with gfortran's MIN/MAX semantics
//                    ("a < b ? a : b"), so a field containing NaN gives the
//                    same order-dependent answer the Fortran does.
//   ordered = false  is a parallel reduction that ignores NaN.
// The two agree whenever the field is free of NaN.
template <class Real>
void field_min_max(const FieldT<Real>& x, Real& field_min, Real& field_max,
                   const bool ordered = psy::options().reference_order) {
  const auto xd = x.data();
  const int n = x.fs().last_dof_owned();
  Real lo = std::numeric_limits<Real>::max();
  Real hi = -std::numeric_limits<Real>::max();
  if (ordered) {
    psy::require_host("Ordered reduction");
    for (int df = 0; df < n; ++df) {
      lo = lo < xd(df) ? lo : xd(df);
      hi = hi > xd(df) ? hi : xd(df);
    }
  } else {
    Kokkos::MinMaxScalar<Real> result;
    result.min_val = lo;
    result.max_val = hi;
    Kokkos::parallel_reduce(
        "field_min_max", Kokkos::RangePolicy<>(0, n),
        KOKKOS_LAMBDA(const int df, Kokkos::MinMaxScalar<Real>& local) {
          if (xd(df) < local.min_val) local.min_val = xd(df);
          if (xd(df) > local.max_val) local.max_val = xd(df);
        },
        Kokkos::MinMax<Real>(result));
    lo = result.min_val;
    hi = result.max_val;
  }
  field_min = static_cast<Real>(parallel::global_min(lo));
  field_max = static_cast<Real>(parallel::global_max(hi));
}

}  // namespace lfric::builtins
