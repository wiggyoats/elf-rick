// Point-wise field operations: LFRic's PSyclone "built-ins", with the loop
// bounds and halo bookkeeping PSyclone generates for them.
//
// Each works on fields of one precision, taking scalars in that precision.
// The reductions return 64-bit results whatever the field's precision, with
// each product formed in the field's precision first, as the generated
// Fortran does.
#pragma once

#include <Kokkos_Core.hpp>

#include <limits>
#include <type_traits>

#include "infrastructure/constants.hpp"
#include "infrastructure/field.hpp"
#include "infrastructure/parallel.hpp"
#include "infrastructure/psy.hpp"

namespace lfric::builtins {

// A scalar argument in the field's precision. (Not used to deduce Real, so a
// 64-bit literal can be passed for a 32-bit field.)
template <class Real>
using Scalar = std::type_identity_t<Real>;

// --- operations that also write the depth-1 halo, leaving it up to date ---------

template <class Real>
void setval_c(const FieldT<Real>& x, const Scalar<Real> c) {  // x = c
  const auto xd = x.data();
  psy::for_each_dof("setval_c", x.fs().last_dof_halo(1), KOKKOS_LAMBDA(const int df) { xd(df) = c; });
  x.set_dirty();
  x.set_clean(1);
}

// --- operations on owned and annexed dofs, which leave halos stale ----------------

// A copy does not reach into the halo (the source's halo may be stale), unlike
// setval_c above.
template <class Real>
void setval_X(const FieldT<Real>& x, const FieldT<Real>& y) {  // x = y
  const auto xd = x.data();
  const auto yd = y.data();
  psy::for_each_dof("setval_X", x.fs().last_dof_annexed(), KOKKOS_LAMBDA(const int df) { xd(df) = yd(df); });
  x.set_dirty();
}

template <class Real>
void inc_X_plus_Y(const FieldT<Real>& x, const FieldT<Real>& y) {  // x = x + y
  const auto xd = x.data();
  const auto yd = y.data();
  psy::for_each_dof("inc_X_plus_Y", x.fs().last_dof_annexed(), KOKKOS_LAMBDA(const int df) { xd(df) = xd(df) + yd(df); });
  x.set_dirty();
}

template <class Real>
void inc_X_divideby_Y(const FieldT<Real>& x, const FieldT<Real>& y) {  // x = x / y
  const auto xd = x.data();
  const auto yd = y.data();
  psy::for_each_dof("inc_X_divideby_Y", x.fs().last_dof_annexed(), KOKKOS_LAMBDA(const int df) { xd(df) = xd(df) / yd(df); });
  x.set_dirty();
}

template <class Real>
void X_divideby_Y(const FieldT<Real>& z, const FieldT<Real>& x, const FieldT<Real>& y) {  // z = x / y
  const auto zd = z.data();
  const auto xd = x.data();
  const auto yd = y.data();
  psy::for_each_dof("X_divideby_Y", z.fs().last_dof_annexed(), KOKKOS_LAMBDA(const int df) { zd(df) = xd(df) / yd(df); });
  z.set_dirty();
}

template <class Real>
void inc_a_times_X(const Scalar<Real> a, const FieldT<Real>& x) {  // x = a x
  const auto xd = x.data();
  psy::for_each_dof("inc_a_times_X", x.fs().last_dof_annexed(), KOKKOS_LAMBDA(const int df) { xd(df) = a * xd(df); });
  x.set_dirty();
}

template <class Real>
void inc_aX_plus_Y(const Scalar<Real> a, const FieldT<Real>& x, const FieldT<Real>& y) {  // x = a x + y
  const auto xd = x.data();
  const auto yd = y.data();
  psy::for_each_dof("inc_aX_plus_Y", x.fs().last_dof_annexed(), KOKKOS_LAMBDA(const int df) { xd(df) = a * xd(df) + yd(df); });
  x.set_dirty();
}

template <class Real>
void X_plus_Y(const FieldT<Real>& z, const FieldT<Real>& x, const FieldT<Real>& y) {  // z = x + y
  const auto zd = z.data();
  const auto xd = x.data();
  const auto yd = y.data();
  psy::for_each_dof("X_plus_Y", z.fs().last_dof_annexed(), KOKKOS_LAMBDA(const int df) { zd(df) = xd(df) + yd(df); });
  z.set_dirty();
}

template <class Real>
void X_minus_Y(const FieldT<Real>& z, const FieldT<Real>& x, const FieldT<Real>& y) {  // z = x - y
  const auto zd = z.data();
  const auto xd = x.data();
  const auto yd = y.data();
  psy::for_each_dof("X_minus_Y", z.fs().last_dof_annexed(), KOKKOS_LAMBDA(const int df) { zd(df) = xd(df) - yd(df); });
  z.set_dirty();
}

template <class Real>
void X_minus_bY(const FieldT<Real>& z, const FieldT<Real>& x, const Scalar<Real> b,
                const FieldT<Real>& y) {  // z = x - b y
  const auto zd = z.data();
  const auto xd = x.data();
  const auto yd = y.data();
  psy::for_each_dof("X_minus_bY", z.fs().last_dof_annexed(), KOKKOS_LAMBDA(const int df) { zd(df) = xd(df) - b * yd(df); });
  z.set_dirty();
}

template <class Real>
void aX_plus_Y(const FieldT<Real>& z, const Scalar<Real> a, const FieldT<Real>& x,
               const FieldT<Real>& y) {  // z = a x + y
  const auto zd = z.data();
  const auto xd = x.data();
  const auto yd = y.data();
  psy::for_each_dof("aX_plus_Y", z.fs().last_dof_annexed(), KOKKOS_LAMBDA(const int df) { zd(df) = a * xd(df) + yd(df); });
  z.set_dirty();
}

template <class Real>
void aX_plus_bY(const FieldT<Real>& z, const Scalar<Real> a, const FieldT<Real>& x, const Scalar<Real> b,
                const FieldT<Real>& y) {  // z = a x + b y
  const auto zd = z.data();
  const auto xd = x.data();
  const auto yd = y.data();
  psy::for_each_dof(
      "aX_plus_bY", z.fs().last_dof_annexed(), KOKKOS_LAMBDA(const int df) { zd(df) = a * xd(df) + b * yd(df); });
  z.set_dirty();
}

template <class Real>
void a_times_X(const FieldT<Real>& y, const Scalar<Real> a, const FieldT<Real>& x) {  // y = a x
  const auto yd = y.data();
  const auto xd = x.data();
  psy::for_each_dof("a_times_X", y.fs().last_dof_annexed(), KOKKOS_LAMBDA(const int df) { yd(df) = a * xd(df); });
  y.set_dirty();
}

template <class Real>
void inc_X_minus_Y(const FieldT<Real>& x, const FieldT<Real>& y) {  // x = x - y
  const auto xd = x.data();
  const auto yd = y.data();
  psy::for_each_dof("inc_X_minus_Y", x.fs().last_dof_annexed(), KOKKOS_LAMBDA(const int df) { xd(df) = xd(df) - yd(df); });
  x.set_dirty();
}

template <class Real>
void inc_min_aX(const Scalar<Real> a, const FieldT<Real>& x) {  // x = min(a, x)
  const auto xd = x.data();
  psy::for_each_dof("inc_min_aX", x.fs().last_dof_annexed(), KOKKOS_LAMBDA(const int df) { xd(df) = a < xd(df) ? a : xd(df); });
  x.set_dirty();
}

template <class Real>
void inc_max_aX(const Scalar<Real> a, const FieldT<Real>& x) {  // x = max(a, x)
  const auto xd = x.data();
  psy::for_each_dof("inc_max_aX", x.fs().last_dof_annexed(), KOKKOS_LAMBDA(const int df) { xd(df) = a > xd(df) ? a : xd(df); });
  x.set_dirty();
}

template <class Real>
void inc_X_minus_bY(const FieldT<Real>& x, const Scalar<Real> b, const FieldT<Real>& y) {  // x = x - b y
  const auto xd = x.data();
  const auto yd = y.data();
  psy::for_each_dof("inc_X_minus_bY", x.fs().last_dof_annexed(), KOKKOS_LAMBDA(const int df) { xd(df) = xd(df) - b * yd(df); });
  x.set_dirty();
}

template <class Real>
void inc_X_plus_bY(const FieldT<Real>& x, const Scalar<Real> b, const FieldT<Real>& y) {  // x = x + b y
  const auto xd = x.data();
  const auto yd = y.data();
  psy::for_each_dof("inc_X_plus_bY", x.fs().last_dof_annexed(), KOKKOS_LAMBDA(const int df) { xd(df) = xd(df) + b * yd(df); });
  x.set_dirty();
}

template <class Real>
void X_times_Y(const FieldT<Real>& z, const FieldT<Real>& x, const FieldT<Real>& y) {  // z = x y
  const auto zd = z.data();
  const auto xd = x.data();
  const auto yd = y.data();
  psy::for_each_dof("X_times_Y", z.fs().last_dof_annexed(), KOKKOS_LAMBDA(const int df) { zd(df) = xd(df) * yd(df); });
  z.set_dirty();
}

template <class Real>
void inc_X_times_Y(const FieldT<Real>& x, const FieldT<Real>& y) {  // x = x y
  const auto xd = x.data();
  const auto yd = y.data();
  psy::for_each_dof("inc_X_times_Y", x.fs().last_dof_annexed(), KOKKOS_LAMBDA(const int df) { xd(df) = xd(df) * yd(df); });
  x.set_dirty();
}

// x = y converted between precisions (LFRic's real_to_real_X).
template <class To, class From>
void real_to_real_X(const FieldT<To>& x, const FieldT<From>& y) {
  const auto xd = x.data();
  const auto yd = y.data();
  psy::for_each_dof(
      "real_to_real_X", x.fs().last_dof_annexed(), KOKKOS_LAMBDA(const int df) { xd(df) = static_cast<To>(yd(df)); });
  x.set_dirty();
}

// --- reductions over the dofs each process owns, combined across processes ------
//
//   ordered = true   sums dof by dof on one thread, like the unthreaded
//                    Fortran, so the result does not depend on thread count
//                    and matches the Fortran bit for bit.
//   ordered = false  is a parallel reduction; the last bits depend on how
//                    the range is split between threads.

template <class Real>
r_def X_innerproduct_Y(const FieldT<Real>& x, const FieldT<Real>& y, const bool ordered = psy::options().reference_order) {
  const auto xd = x.data();
  const auto yd = y.data();
  const int n = x.fs().last_dof_owned();
  r_def sum = 0.0;
  if (ordered) {
    psy::require_host("Ordered reduction");
    for (int df = 0; df < n; ++df) {
      const Real product = xd(df) * yd(df);
      sum = sum + product;
    }
  } else {
    Kokkos::parallel_reduce(
        "X_innerproduct_Y", Kokkos::RangePolicy<>(0, n),
        KOKKOS_LAMBDA(const int df, r_def& local) {
          const Real product = xd(df) * yd(df);
          local += product;
        },
        sum);
  }
  return parallel::global_sum(sum);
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
