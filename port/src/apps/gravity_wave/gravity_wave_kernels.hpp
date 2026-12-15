// The gravity-wave application's own kernel: a port of LFRic's
// compute_q_operator_kernel_mod, a functor with the Fortran's metadata, run by
// psy::invoke from gravity_wave.cpp. Basis arrays are indexed (component, df,
// point) with point = qp_h + qp_v * nqp_h.
#pragma once

#include <Kokkos_Core.hpp>

#include "apps/gungho_model/gungho_model_kernels.hpp"
#include "infrastructure/constants.hpp"
#include "infrastructure/kernel.hpp"
#include "science/coordinates.hpp"

namespace gravity_wave {

namespace psy = lfric::psy;
using lfric::PI;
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
  lfric::View<const r_def*> delta_z;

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

// The namelist values of the gravity-wave test that analytic_buoyancy_profiles_mod reads (the physics and
// initial_temperature namelists), held by the kernel instead of as module variables.
struct GravityWaveBuoyancy {
  r_def surface_pressure, gravity, bvf_square, cp, rd, p_zero, kappa, scaling_factor;
  r_def u0, pert_centre, pert_width_scaling;
};

// Port of xyz2llr.
LFRIC_KERNEL void xyz2llr(const r_def x, const r_def y, const r_def z, r_def& longitude, r_def& latitude,
                                    r_def& radius) {
  const r_def tol = 10.0e-8;
  if (x == 0.0) {
    longitude = y >= 0.0 ? 0.5 * PI : -0.5 * PI;
  } else {
    longitude = psy::atan(y / x);
    if (x < 0.0) longitude = y >= 0.0 ? longitude + PI : longitude - PI;
  }
  radius = psy::sqrt(x * x + y * y);
  if (psy::abs(radius) < tol) {
    latitude = z > 0.0 ? 0.5 * PI : -0.5 * PI;
    longitude = 0.0;
  } else {
    latitude = psy::atan(z / radius);
  }
  radius = psy::sqrt(x * x + y * y + z * z);
}

// Port of generate_global_gw_fields: background potential temperature of the DCMIP gravity-wave test at latitude
// lat and height z (the non-rotating state: the caller refuses the rotating one).
LFRIC_KERNEL r_def background_theta(const GravityWaveBuoyancy& s, const r_def lat, const r_def z) {
  const r_def T_EQUATOR = 300.0;
  const r_def p_equator = s.surface_pressure;
  const r_def bigG = s.gravity * s.gravity / (s.bvf_square * s.cp);
  const r_def u00 = s.u0;
  const r_def exp_fac = u00 * (psy::cos(2.0 * lat) - 1.0);
  const r_def tsurf =
      bigG + (T_EQUATOR - bigG) * psy::exp(-(s.u0 * s.bvf_square / (4.0 * (s.gravity * s.gravity))) * exp_fac);
  const r_def psurf =
      p_equator * psy::exp((s.u0 / (4.0 * bigG * s.rd)) * exp_fac) * psy::pow(tsurf / T_EQUATOR, s.cp / s.rd);
  const r_def pressure =
      psurf * psy::pow((bigG / tsurf) * psy::exp(-s.bvf_square * z / s.gravity) + 1.0 - (bigG / tsurf), s.cp / s.rd);
  const r_def temperature =
      bigG * (1.0 - psy::exp(s.bvf_square * z / s.gravity)) + tsurf * psy::exp(s.bvf_square * z / s.gravity);
  const r_def exner = psy::pow(pressure / s.p_zero, s.kappa);
  return temperature / exner;
}

// Port of generate_global_gw_pert: the potential-temperature perturbation.
LFRIC_KERNEL r_def perturbation_theta(const GravityWaveBuoyancy& s, const r_def scaled_radius,
                                                const r_def lon, const r_def lat, const r_def z) {
  const r_def D = 625000.0, PHIC = 0.0, DELTA_THETA = 1.0, LZ = 10000.0;
  const r_def sin_tmp = psy::sin(lat) * psy::sin(PHIC);
  const r_def cos_tmp = psy::cos(lat) * psy::cos(PHIC);
  const r_def lambda_c = s.pert_centre / 180.0 * PI;
  const r_def r = scaled_radius * psy::acos(sin_tmp + cos_tmp * psy::cos(lon - lambda_c));
  const r_def D_scaled = s.pert_width_scaling * D / s.scaling_factor;
  const r_def shape_function = (D_scaled * D_scaled) / (D_scaled * D_scaled + r * r);
  return DELTA_THETA * shape_function * psy::sin(PI * z / LZ);
}

// Port of analytic_buoyancy on the sphere.
LFRIC_KERNEL r_def analytic_buoyancy(const GravityWaveBuoyancy& s, const r_def scaled_radius,
                                               const r_def xyz[3]) {
  r_def lon, lat, radius;
  xyz2llr(xyz[0], xyz[1], xyz[2], lon, lat, radius);
  r_def lon2, lat2, r2;  // reference_profile converts again
  xyz2llr(xyz[0], xyz[1], xyz[2], lon2, lat2, r2);
  const r_def theta_0 = background_theta(s, lat2, r2 - scaled_radius);
  const r_def theta_p = perturbation_theta(s, scaled_radius, lon, lat, radius - scaled_radius);
  return theta_p / theta_0 * s.gravity;
}

// initial_buoyancy_kernel (gravity_wave application): the analytic buoyancy sampled at the buoyancy space's nodes.
// (lfric_apps gravity_wave/source/kernel/initial_buoyancy_kernel_mod.F90)
struct initial_buoyancy_kernel {
  static constexpr const char* name = "initial_buoyancy";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args =
      psy::args(psy::field(psy::GH_REAL, psy::GH_INC, psy::ANY_SPACE(1)),                    // buoyancy
                psy::field_vector<3>(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(9)),         // chi
                psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_DISCONTINUOUS_SPACE(3)));    // panel_id
  static constexpr auto meta_funcs = psy::funcs(psy::func(psy::ANY_SPACE(9), psy::GH_BASIS));
  static constexpr auto gh_shape = psy::GH_EVALUATOR;
  static constexpr auto operates_on = psy::CELL_COLUMN;
  lfric::coords::ChiTransform transform;  // geometry, topology, coord_system, scaled_radius
  GravityWaveBuoyancy test;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& buoyancy, const psy::in_vector<3>& chi,
                               const psy::in<>& panel_id, const psy::Basis& wx_basis) const {
    const int ipanel = static_cast<int>(panel_id(0, 0));
    for (int k = 0; k < col.nlayers; ++k) {
      for (int df = 0; df < buoyancy.ndf(); ++df) {
        r_def chi_wt[3] = {0.0, 0.0, 0.0}, xyz[3];
        for (int df0 = 0; df0 < chi.ndf(); ++df0) {
          chi_wt[0] = chi_wt[0] + chi(0, df0, k) * wx_basis(0, df0, df);
          chi_wt[1] = chi_wt[1] + chi(1, df0, k) * wx_basis(0, df0, df);
          chi_wt[2] = chi_wt[2] + chi(2, df0, k) * wx_basis(0, df0, df);
        }
        gungho_model::init::chi2xyz(transform, chi_wt, ipanel, xyz);
        buoyancy(df, k) = analytic_buoyancy(test, transform.scaled_radius, xyz);
      }
    }
  }
};

}  // namespace gravity_wave
