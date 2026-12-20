// pc2_checks_kernel_mod's column code (pc2_checks_code), callable from host and device code. The scratch columns
// the host code held in std::vectors are passed in: 12 * nlayers + 1 doubles (the caller need not zero them).
#pragma once

#include <Kokkos_Core.hpp>

#include <cstdint>

#include "support/fortran.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/pc2_checks_col.hpp"

namespace lfric::physics {

inline std::size_t pc2_checks_scratch_doubles(const int nlayers) { return 12 * std::size_t(nlayers) + 1; }

KOKKOS_INLINE_FUNCTION void pc2_checks_cell(
    const Pc2ChecksCfg& cfg, const double kappa, const double p_zero, double* scratch, const int32_t nlayers,
    const double* mv_wth, const double* ml_wth, const double* mi_wth, const double* ms_wth, const double* cfl_wth,
    const double* cff_wth, const double* bcf_wth, const double* theta_wth, const double* exner_wth,
    const double* exner_w3, double* dtheta_response_wth, double* dmv_response_wth, double* dmcl_response_wth,
    double* dmci_response_wth, double* dms_response_wth, double* dcfl_response_wth, double* dcff_response_wth,
    double* dbcf_response_wth, const int32_t* map_wth, const int32_t* map_w3) {
  // Fortran field(map(1) + k) is w[k] with w = field + map[0] - 1.
  const double* mv = mv_wth + map_wth[0] - 1;
  const double* ml = ml_wth + map_wth[0] - 1;
  const double* mi = mi_wth + map_wth[0] - 1;
  const double* ms = ms_wth + map_wth[0] - 1;
  const double* cfl = cfl_wth + map_wth[0] - 1;
  const double* cff = cff_wth + map_wth[0] - 1;
  const double* bcf = bcf_wth + map_wth[0] - 1;
  const double* theta = theta_wth + map_wth[0] - 1;
  const double* exner = exner_wth + map_wth[0] - 1;
  const double* exner3 = exner_w3 + map_w3[0] - 1;
  double* dtheta = dtheta_response_wth + map_wth[0] - 1;
  double* dmv = dmv_response_wth + map_wth[0] - 1;
  double* dmcl = dmcl_response_wth + map_wth[0] - 1;
  double* dmci = dmci_response_wth + map_wth[0] - 1;
  double* dms = dms_response_wth + map_wth[0] - 1;
  double* dcfl = dcfl_response_wth + map_wth[0] - 1;
  double* dcff = dcff_response_wth + map_wth[0] - 1;
  double* dbcf = dbcf_response_wth + map_wth[0] - 1;

  const int model_levels = nlayers;
  // *_work(1,1,k) is work[k-1]
  double* qv = scratch;
  double* qcl = qv + nlayers;
  double* qcf = qcl + nlayers;
  double* cfl_work = qcf + nlayers;
  double* cff_work = cfl_work + nlayers;
  double* bcf_work = cff_work + nlayers;
  double* t_work = bcf_work + nlayers;
  double* theta_work = t_work + nlayers;
  double* qcf2 = theta_work + nlayers;
  double* p_theta_levels = qcf2 + nlayers;
  double* p_rho_levels = p_theta_levels + nlayers;
  double* qc_max = p_rho_levels + nlayers;  // nlayers + 1

  for (int k = 1; k <= nlayers; ++k) {
    t_work[k - 1] = theta[k] * exner[k];
    p_theta_levels[k - 1] = p_zero * frpow(exner[k], 1.0 / kappa);
    p_rho_levels[k - 1] = p_zero * frpow(exner3[k - 1], 1.0 / kappa);
    qv[k - 1] = mv[k];
    qcl[k - 1] = ml[k];
    qcf[k - 1] = ms[k];
    qcf2[k - 1] = mi[k];
    bcf_work[k - 1] = bcf[k];
    cfl_work[k - 1] = cfl[k];
    cff_work[k - 1] = cff[k];
  }

  pc2_checks_col(cfg, p_theta_levels, p_rho_levels, t_work, bcf_work, cfl_work, cff_work, qv, qcl, qcf, model_levels,
                 qcf2, qc_max);

  for (int k = 1; k <= nlayers; ++k) {
    theta_work[k - 1] = t_work[k - 1] / exner[k];
    dtheta[k] = theta_work[k - 1] - theta[k];
    dmv[k] = qv[k - 1] - mv[k];
    dmcl[k] = qcl[k - 1] - ml[k];
    dmci[k] = qcf2[k - 1] - mi[k];
    dms[k] = qcf[k - 1] - ms[k];
    dcfl[k] = cfl_work[k - 1] - cfl[k];
    dcff[k] = cff_work[k - 1] - cff[k];
    dbcf[k] = bcf_work[k - 1] - bcf[k];
  }

  dtheta[0] = dtheta[1];
  dmv[0] = dmv[1];
  dmcl[0] = dmcl[1];
  dmci[0] = dmci[1];
  dms[0] = dms[1];
  dcfl[0] = dcfl[1];
  dcff[0] = dcff[1];
  dbcf[0] = dbcf[1];
}

}  // namespace lfric::physics
