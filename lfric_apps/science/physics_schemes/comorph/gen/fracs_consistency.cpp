// fracs_consistency (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/fracs_consistency.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/atm_fields_bounds_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"

namespace lfric::physics::cm {

// fracs_consistency (fracs_consistency.f90 lines 33-209)
void fracs_consistency(double* qcl_star_p, double* qcf_star_p, double* qcf2_star_p, double* qrain_star_p, double* qgraup_star_p, double* cf_liquid_star_p, double* cf_frozen_star_p, double* bulk_cf_star_p, double* precfrac_star_p) {
  using atm_fields_bounds_mod::tdims;
  using mphys_inputs_mod::l_mcr_qcf2;
  using mphys_inputs_mod::l_mcr_qgraup;
  using mphys_inputs_mod::l_mcr_precfrac;
  using mphys_inputs_mod::l_subgrid_graupel_frac;
  V3<double> qcl_star{qcl_star_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> qcf_star{qcf_star_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> qcf2_star{qcf2_star_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> qrain_star{qrain_star_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> qgraup_star{qgraup_star_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> cf_liquid_star{cf_liquid_star_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> cf_frozen_star{cf_frozen_star_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> bulk_cf_star{bulk_cf_star_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> precfrac_star{precfrac_star_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  const double qc_incloud_max = 5.0e-3;
  [[maybe_unused]] double qcl = uninit_value<double>();
  [[maybe_unused]] double qcf = uninit_value<double>();
  [[maybe_unused]] double qc = uninit_value<double>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  if (l_mcr_qcf2) {
    { const int _e1 = tdims.k_end;
    for (k = 1; k <= _e1; ++k) {
      { const int _e2 = tdims.j_end;
      for (j = tdims.j_start; j <= _e2; ++j) {
        { const int _e3 = tdims.i_end;
        for (i = tdims.i_start; i <= _e3; ++i) {
          qcl = fmax2(qcl_star(i, j, k), 0.0);
          qcf = (fmax2(qcf_star(i, j, k), 0.0) + fmax2(qcf2_star(i, j, k), 0.0));
          qc = (qcl + qcf);
          cf_liquid_star(i, j, k) = fmin2(fmax2(cf_liquid_star(i, j, k), (qcl / qc_incloud_max)), 1.0);
          cf_frozen_star(i, j, k) = fmin2(fmax2(cf_frozen_star(i, j, k), (qcf / qc_incloud_max)), 1.0);
          bulk_cf_star(i, j, k) = fmin2(fmax2(bulk_cf_star(i, j, k), (qc / qc_incloud_max)), 1.0);
        } }
      } }
    } }
  } else {
    { const int _e4 = tdims.k_end;
    for (k = 1; k <= _e4; ++k) {
      { const int _e5 = tdims.j_end;
      for (j = tdims.j_start; j <= _e5; ++j) {
        { const int _e6 = tdims.i_end;
        for (i = tdims.i_start; i <= _e6; ++i) {
          qcl = fmax2(qcl_star(i, j, k), 0.0);
          qcf = fmax2(qcf_star(i, j, k), 0.0);
          qc = (qcl + qcf);
          cf_liquid_star(i, j, k) = fmin2(fmax2(cf_liquid_star(i, j, k), (qcl / qc_incloud_max)), 1.0);
          cf_frozen_star(i, j, k) = fmin2(fmax2(cf_frozen_star(i, j, k), (qcf / qc_incloud_max)), 1.0);
          bulk_cf_star(i, j, k) = fmin2(fmax2(bulk_cf_star(i, j, k), (qc / qc_incloud_max)), 1.0);
        } }
      } }
    } }
  }
  { const int _e7 = tdims.k_end;
  for (k = 1; k <= _e7; ++k) {
    { const int _e8 = tdims.j_end;
    for (j = tdims.j_start; j <= _e8; ++j) {
      { const int _e9 = tdims.i_end;
      for (i = tdims.i_start; i <= _e9; ++i) {
        bulk_cf_star(i, j, k) = fmin2(fmax2(fmax2(cf_liquid_star(i, j, k), cf_frozen_star(i, j, k)), bulk_cf_star(i, j, k)), (cf_liquid_star(i, j, k) + cf_frozen_star(i, j, k)));
      } }
    } }
  } }
  if (l_mcr_precfrac) {
    if ((l_mcr_qgraup && l_subgrid_graupel_frac)) {
      { const int _e10 = tdims.k_end;
      for (k = 1; k <= _e10; ++k) {
        { const int _e11 = tdims.j_end;
        for (j = tdims.j_start; j <= _e11; ++j) {
          { const int _e12 = tdims.i_end;
          for (i = tdims.i_start; i <= _e12; ++i) {
            qc = (fmax2(qrain_star(i, j, k), 0.0) + fmax2(qgraup_star(i, j, k), 0.0));
            precfrac_star(i, j, k) = fmin2(fmax2(precfrac_star(i, j, k), (qc / qc_incloud_max)), 1.0);
          } }
        } }
      } }
    } else {
      { const int _e13 = tdims.k_end;
      for (k = 1; k <= _e13; ++k) {
        { const int _e14 = tdims.j_end;
        for (j = tdims.j_start; j <= _e14; ++j) {
          { const int _e15 = tdims.i_end;
          for (i = tdims.i_start; i <= _e15; ++i) {
            qc = fmax2(qrain_star(i, j, k), 0.0);
            precfrac_star(i, j, k) = fmin2(fmax2(precfrac_star(i, j, k), (qc / qc_incloud_max)), 1.0);
          } }
        } }
      } }
    }
  }
  return;
}

}  // namespace lfric::physics::cm
