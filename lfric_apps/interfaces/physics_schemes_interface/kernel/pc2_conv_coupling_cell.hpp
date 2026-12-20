// pc2_conv_coupling_kernel_mod's code (pc2_conv_coupling_code) for seg_len columns, callable from host and device code. The
// scratch (17 * seg_len doubles) is passed in. The options from module variables are in Pc2ConvCouplingCfg.
#pragma once

#include <Kokkos_Core.hpp>

#include <cstddef>
#include <cstdint>

#include "support/fortran.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/pc2_hom_conv_col.hpp"

namespace lfric::physics {

struct Pc2ConvCouplingCfg {
  Pc2HomConvCfg hom;
  bool l_pc2_homog_conv_pressure;
  double dbsdtbs_turb_0, kappa, p_zero;
  static Pc2ConvCouplingCfg make(const double* es_wat) {
    return {Pc2HomConvCfg::make(es_wat), cloud_inputs_mod::l_pc2_homog_conv_pressure, cloud_inputs_mod::dbsdtbs_turb_0,
            planet_constants_mod::kappa, planet_constants_mod::p_zero};
  }
};

inline std::size_t pc2_conv_coupling_scratch_doubles(const int seg_len) { return 17 * std::size_t(seg_len); }

KOKKOS_INLINE_FUNCTION void pc2_conv_coupling_cell(
    const Pc2ConvCouplingCfg& cfg, double* scratch, int32_t nlayers, int32_t seg_len, const double* theta_wth,
    const double* mv_wth, const double* ml_wth, const double* cfl_wth, const double* cff_wth, const double* bcf_wth,
    const double* exner_wth, const double* pressure_inc_env, double* dt_conv_wth, double* dmv_conv_wth,
    double* dmcl_conv_wth, double* dcfl_conv_wth, double* dcff_conv_wth, double* dbcf_conv_wth, double dt,
    int32_t ndf_wth, const int32_t* map_wth) {
  const bool l_pc2_homog_conv_pressure = cfg.l_pc2_homog_conv_pressure;
  const double dbsdtbs_turb_0 = cfg.dbsdtbs_turb_0, kappa = cfg.kappa, p_zero = cfg.p_zero;

  const int model_levels = nlayers;
  const std::size_t n = seg_len;
  // Fortran field(map_wth(1,i) + k) is field[map_wth[(i-1)*ndf] - 1 + k]
  auto m = [&](int i) { return map_wth[(i - 1) * ndf_wth] - 1; };

  double* p_work = scratch;
  double* qv_work = p_work + n;
  double* qcl_work = qv_work + n;
  double* bcf_work = qcl_work + n;
  double* cfl_work = bcf_work + n;
  double* cff_work = cfl_work + n;
  double* t_work = cff_work + n;
  double* t_forcing = t_work + n;
  double* qv_forcing = t_forcing + n;
  double* cfl_forcing = qv_forcing + n;
  double* p_forcing = cfl_forcing + n;
  double* qv_incr = p_forcing + n;
  double* qcl_incr = qv_incr + n;
  double* bcf_incr = qcl_incr + n;
  double* cfl_incr = bcf_incr + n;
  double* t_incr = cfl_incr + n;
  double* zeros = t_incr + n;

  for (int i = 1; i <= seg_len; ++i) zeros[i - 1] = 0.0;

  for (int k = 1; k <= model_levels - 1; ++k) {
    if (l_pc2_homog_conv_pressure) {
      for (int i = 1; i <= seg_len; ++i) {
        const int o = m(i) + k, x = i - 1;
        p_forcing[x] = pressure_inc_env[o];
        p_work[x] = p_zero * frpow(exner_wth[o], 1.0 / kappa) - p_forcing[x];

        t_forcing[x] = (theta_wth[o] + dt_conv_wth[o] / exner_wth[o]) * (exner_wth[o] - frpow(p_work[x] / p_zero, kappa));
        t_work[x] = theta_wth[o] * exner_wth[o] + dt_conv_wth[o] - t_forcing[x];

        qv_forcing[x] = 0.0;
        cfl_forcing[x] = 0.0;

        qv_work[x] = mv_wth[o] + dmv_conv_wth[o];

        qcl_work[x] = ml_wth[o] + dmcl_conv_wth[o];
        cfl_work[x] = cfl_wth[o] + dcfl_conv_wth[o];
        cff_work[x] = cff_wth[o] + dcff_conv_wth[o];
        bcf_work[x] = bcf_wth[o] + dbcf_conv_wth[o];

        t_incr[x] = 0.0;
        qv_incr[x] = 0.0;
        qcl_incr[x] = 0.0;
        cfl_incr[x] = 0.0;
        bcf_incr[x] = 0.0;
      }
    } else {
      for (int i = 1; i <= seg_len; ++i) {
        const int o = m(i) + k, x = i - 1;
        p_work[x] = p_zero * frpow(exner_wth[o], 1.0 / kappa);

        t_work[x] = theta_wth[o] * exner_wth[o];

        qv_work[x] = mv_wth[o];

        qcl_work[x] = ml_wth[o] + dmcl_conv_wth[o];
        cfl_work[x] = cfl_wth[o] + dcfl_conv_wth[o];
        cff_work[x] = cff_wth[o] + dcff_conv_wth[o];
        bcf_work[x] = bcf_wth[o] + dbcf_conv_wth[o];

        t_forcing[x] = dt_conv_wth[o];
        qv_forcing[x] = dmv_conv_wth[o];
        cfl_forcing[x] = dcfl_conv_wth[o];
        p_forcing[x] = 0.0;

        t_incr[x] = 0.0;
        qv_incr[x] = 0.0;
        qcl_incr[x] = 0.0;
        cfl_incr[x] = 0.0;
        bcf_incr[x] = 0.0;
      }
    }

    pc2_hom_conv_col(cfg.hom, p_work, dt, t_work, qv_work, qcl_work, bcf_work,
                 cfl_work, cff_work, t_forcing, qv_forcing, zeros,
                 p_forcing, cfl_forcing, t_incr, qv_incr, qcl_incr,
                 bcf_incr, cfl_incr, dbsdtbs_turb_0, 0.0, seg_len);

    // Recast back to LFRic space
    for (int i = 1; i <= seg_len; ++i) {
      const int o = m(i) + k, x = i - 1;
      dt_conv_wth[o] = dt_conv_wth[o] + t_incr[x];
      dmv_conv_wth[o] = dmv_conv_wth[o] + qv_incr[x];
      dmcl_conv_wth[o] = dmcl_conv_wth[o] + qcl_incr[x];
      dcfl_conv_wth[o] = dcfl_conv_wth[o] + cfl_incr[x];
      dbcf_conv_wth[o] = dbcf_conv_wth[o] + bcf_incr[x];
    }
  }

  // Set level 0 increment such that theta increment will equal level 1
  for (int i = 1; i <= seg_len; ++i) {
    const int o = m(i);
    dt_conv_wth[o + 0] = dt_conv_wth[o + 1] * exner_wth[o + 0] / exner_wth[o + 1];
    dmv_conv_wth[o + 0] = dmv_conv_wth[o + 1];
    dmcl_conv_wth[o + 0] = dmcl_conv_wth[o + 1];
    dcfl_conv_wth[o + 0] = dcfl_conv_wth[o + 1];
    dbcf_conv_wth[o + 0] = dbcf_conv_wth[o + 1];
  }
}

}  // namespace lfric::physics
