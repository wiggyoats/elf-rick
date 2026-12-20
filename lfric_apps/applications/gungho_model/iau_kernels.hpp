// Kernels of the incremental analysis update (see iau.cpp): ports of q_limit_test_kernel_mod, iau_pc2_cff_kernel_mod and
// the enforce_upper_bound kernel the IAU's PC2 assimilation uses after the lower-bound one (physics_kernels.hpp).
// Their PSy layer is generated (iau_humidity_inc_alg_mod_psy.f90, iau_pc2_assimilation_alg_mod_psy.f90): a loop over the
// owned cells (they update discontinuous Wtheta fields), the fields set dirty afterwards.
#pragma once

#include "infrastructure/constants.hpp"
#include "infrastructure/kernel.hpp"

namespace gungho_model::iau_kernels {

using lfric::r_def;
namespace psy = lfric::psy;
using psy::ANY_DISCONTINUOUS_SPACE;
using psy::CELL_COLUMN;
using psy::GH_READWRITE;
using psy::GH_REAL;
using psy::GH_READ;
using psy::Wtheta;
using psy::field;
using psy::scalar;

// Fortran's MAX / MIN of two reals as gfortran compiles them (the port's physics::fmax2 / fmin2)
KOKKOS_INLINE_FUNCTION r_def fmax2(const r_def a, const r_def b) { return (b > a || a != a) ? b : a; }
KOKKOS_INLINE_FUNCTION r_def fmin2(const r_def a, const r_def b) { return (b < a || a != a) ? b : a; }

// q_limit_test_kernel: no specific humidity below qmin, no negative cloud water or ice, and the cloud fractions
// zeroed where there is none of the condensate. (The fractions the kernel's metadata names liquid and frozen come
// in the order the code takes them: frozen, liquid.)
struct q_limit_test_kernel {
  static constexpr const char* name = "q_limit_test";
  static constexpr auto meta_args = psy::args(
      field(GH_REAL, GH_READWRITE, Wtheta), field(GH_REAL, GH_READWRITE, Wtheta), field(GH_REAL, GH_READWRITE, Wtheta),
      field(GH_REAL, GH_READWRITE, Wtheta), field(GH_REAL, GH_READWRITE, Wtheta), field(GH_REAL, GH_READWRITE, Wtheta),
      field(GH_REAL, GH_READWRITE, Wtheta));
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& q, const psy::inout<>& qcl,
                               const psy::inout<>& qcf, const psy::inout<>& area, const psy::inout<>& bulk,
                               const psy::inout<>& frozen, const psy::inout<>& liquid) const {
    constexpr r_def zero = 0.0, qmin = 1.0e-08, tol = 0.0;
    for (int k = 0; k <= col.nlayers; ++k) {
      if (q(0, k) < qmin) q(0, k) = qmin;
      if (qcl(0, k) <= zero) {
        qcl(0, k) = zero;
        liquid(0, k) = zero;
        if (qcf(0, k) <= tol) {
          area(0, k) = zero;
          bulk(0, k) = zero;
        }
      }
      if (qcf(0, k) <= zero) {
        qcf(0, k) = zero;
        frozen(0, k) = zero;
        if (qcl(0, k) <= tol) {
          area(0, k) = zero;
          bulk(0, k) = zero;
        }
      }
      if (liquid(0, k) == zero && frozen(0, k) == zero) {
        area(0, k) = zero;
        bulk(0, k) = zero;
      }
    }
  }
};

// iau_pc2_cff_kernel: the ice cloud fraction follows the increment of the ice, the bulk fraction the correction
struct iau_pc2_cff_kernel {
  static constexpr const char* name = "iau_pc2_cff";
  static constexpr auto meta_args = psy::args(
      field(GH_REAL, GH_READWRITE, Wtheta), field(GH_REAL, GH_READWRITE, Wtheta), field(GH_REAL, GH_READWRITE, Wtheta),
      field(GH_REAL, GH_READWRITE, Wtheta), field(GH_REAL, GH_READWRITE, Wtheta));
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& qcf, const psy::inout<>& del_qcf,
                               const psy::inout<>& bcf, const psy::inout<>& cfl, const psy::inout<>& cff) const {
    constexpr r_def qcf0 = 1.0e-04;
    for (int k = 0; k <= col.nlayers; ++k) {
      if (del_qcf(0, k) != 0.0) {
        r_def del_cff = del_qcf(0, k) / (qcf(0, k) + (1.0 - cff(0, k)) * qcf0);
        del_cff = fmax2(fmin2(del_cff, 1.0 - cff(0, k)), -cff(0, k));
        r_def bcf_correction;
        if (del_cff > 0.0 && cff(0, k) < 1.0) {
          bcf_correction = fmin2(del_cff, 1.0 - bcf(0, k));
        } else if (del_cff < 0.0 && cff(0, k) > 0.0) {
          bcf_correction = fmax2(del_cff, cfl(0, k) - bcf(0, k));
        } else {
          bcf_correction = 0.0;
        }
        bcf(0, k) = bcf(0, k) + bcf_correction;
        bcf(0, k) = fmax2(fmin2(bcf(0, k), 1.0), 0.0);
        cff(0, k) = cff(0, k) + del_cff;
        cff(0, k) = fmax2(fmin2(cff(0, k), 1.0), 0.0);
        cfl(0, k) = fmax2(fmin2(cfl(0, k), 1.0), 0.0);
      }
    }
  }
};

// enforce_upper_bound_kernel (sci_enforce_upper_bound_kernel_mod): where the field exceeds the bound it is set to a value
struct enforce_upper_bound_kernel {
  static constexpr const char* name = "enforce_upper_bound";
  static constexpr auto meta_args =
      psy::args(field(GH_REAL, GH_READWRITE, ANY_DISCONTINUOUS_SPACE(1)), scalar(GH_REAL, GH_READ), scalar(GH_REAL, GH_READ));
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& f, const r_def upper_bound,
                               const r_def enforce_val) const {
    for (int k = 0; k < col.nlayers; ++k)
      for (int df = 0; df < f.ndf(); ++df)
        if (f(df, k) > upper_bound) f(df, k) = enforce_val;
  }
};

}  // namespace gungho_model::iau_kernels
