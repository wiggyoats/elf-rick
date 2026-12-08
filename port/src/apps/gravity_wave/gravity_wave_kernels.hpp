// The gravity-wave application's own kernel: a port of LFRic's
// compute_q_operator_kernel_mod, a functor with the Fortran's metadata, run by
// psy::invoke from gravity_wave.cpp. Basis arrays are indexed (component, df,
// point) with point = qp_h + qp_v * nqp_h.
#pragma once

#include <Kokkos_Core.hpp>

#include "infrastructure/kernel.hpp"

namespace gravity_wave {

namespace psy = lfric::psy;
using lfric::r_def;

// Port of compute_q_operator_code: q(df2, dft) = integral of (b2_df2 . z) bt_dft,
// with z the vertical unit vector scaled by the layer depth. Each integrand
// is formed in 64 bits, converted to the operator's precision and summed there
// (the Fortran's r_double and r_single variants).
// The Fortran module keeps the layer depths in a private array its init
// routine fills from the mesh; the functor carries them as a member.
// (lfric_apps gravity_wave/source/kernel/compute_q_operator_kernel_mod.F90)
template <class Real>
struct compute_q_operator_kernel {
  static constexpr const char* name = "compute_q_operator";
  static constexpr auto meta_args =
      psy::args(psy::operator_(psy::GH_REAL, psy::GH_WRITE, psy::W2, psy::ANY_SPACE(1)));  // q
  static constexpr auto meta_funcs =
      psy::funcs(psy::func(psy::W2, psy::GH_BASIS), psy::func(psy::ANY_SPACE(1), psy::GH_BASIS));
  static constexpr auto gh_shape = psy::GH_QUADRATURE_XYoZ;
  static constexpr auto operates_on = psy::CELL_COLUMN;
  Kokkos::View<const r_def*> delta_z;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out_operator<Real>& q, const psy::Basis& basis_w2,
                               const psy::Basis& basis_wt, const psy::Quadrature& qr) const {
    const int ndf_w2 = q.ndf_to(), ndf_wt = q.ndf_from(), nqp_h = qr.nqp_h, nqp_v = qr.nqp_v;
    for (int k = 0; k < col.nlayers; ++k) {
      const r_def z_hat[3] = {0.0, 0.0, delta_z(k)};
      for (int dft = 0; dft < ndf_wt; ++dft)
        for (int df2 = 0; df2 < ndf_w2; ++df2) {
          Real sum = 0;
          for (int qp2 = 0; qp2 < nqp_v; ++qp2)
            for (int qp1 = 0; qp1 < nqp_h; ++qp1) {
              const int p = qp1 + qp2 * nqp_h;
              r_def dot = 0.0;
              for (int i = 0; i < 3; ++i) dot = dot + basis_w2(i, df2, p) * z_hat[i];
              const Real integrand = static_cast<Real>(qr.wqp_h(qp1) * qr.wqp_v(qp2) * dot * basis_wt(0, dft, p));
              sum = sum + integrand;
            }
          q(k, df2, dft) = sum;
        }
    }
  }
};

}  // namespace gravity_wave
