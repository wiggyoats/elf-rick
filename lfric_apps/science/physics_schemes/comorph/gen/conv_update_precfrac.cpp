// conv_update_precfrac (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/conv_update_precfrac.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/atm_fields_bounds_mod.hpp"
#include "science/physics_schemes/comorph/modules/calc_conv_incs_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_um_namelist_mod.hpp"

namespace lfric::physics::cm {

// conv_update_precfrac (conv_update_precfrac.f90 lines 33-177)
void conv_update_precfrac(int i_call, int n_conv_levels, double* qrain_star_p, double* qgraup_star_p, double* cca_bulk_p, double* q_prec_b4_p, double* precfrac_star_p) {
  using atm_fields_bounds_mod::tdims;
  using calc_conv_incs_mod::i_call_save_before_conv;
  using calc_conv_incs_mod::i_call_diff_to_get_incs;
  using mphys_inputs_mod::l_mcr_qgraup;
  using mphys_inputs_mod::l_subgrid_graupel_frac;
  using comorph_um_namelist_mod::rain_area_min;
  V3<double> qrain_star{qrain_star_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> qgraup_star{qgraup_star_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> cca_bulk{cca_bulk_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> q_prec_b4{q_prec_b4_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> precfrac_star{precfrac_star_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  { const auto _c1 = i_call;
  if (_c1 == i_call_save_before_conv) {
    if ((l_mcr_qgraup && l_subgrid_graupel_frac)) {
      { const int _e2 = n_conv_levels;
      for (k = 1; k <= _e2; ++k) {
        { const int _e3 = tdims.j_end;
        for (j = tdims.j_start; j <= _e3; ++j) {
          { const int _e4 = tdims.i_end;
          for (i = tdims.i_start; i <= _e4; ++i) {
            q_prec_b4(i, j, k) = (qrain_star(i, j, k) + qgraup_star(i, j, k));
          } }
        } }
      } }
    } else {
      { const int _e5 = n_conv_levels;
      for (k = 1; k <= _e5; ++k) {
        { const int _e6 = tdims.j_end;
        for (j = tdims.j_start; j <= _e6; ++j) {
          { const int _e7 = tdims.i_end;
          for (i = tdims.i_start; i <= _e7; ++i) {
            q_prec_b4(i, j, k) = qrain_star(i, j, k);
          } }
        } }
      } }
    }
  }
  else if (_c1 == i_call_diff_to_get_incs) {
    if ((l_mcr_qgraup && l_subgrid_graupel_frac)) {
      { const int _e8 = n_conv_levels;
      for (k = 1; k <= _e8; ++k) {
        { const int _e9 = tdims.j_end;
        for (j = tdims.j_start; j <= _e9; ++j) {
          { const int _e10 = tdims.i_end;
          for (i = tdims.i_start; i <= _e10; ++i) {
            if (((qrain_star(i, j, k) + qgraup_star(i, j, k)) > q_prec_b4(i, j, k))) {
              precfrac_star(i, j, k) = ((((q_prec_b4(i, j, k) * precfrac_star(i, j, k)) + ((((qrain_star(i, j, k) + qgraup_star(i, j, k)) - q_prec_b4(i, j, k))) * cca_bulk(i, j, k)))) / ((qrain_star(i, j, k) + qgraup_star(i, j, k))));
            }
            if (((qrain_star(i, j, k) + qgraup_star(i, j, k)) > 0.0)) {
              precfrac_star(i, j, k) = fmax2(precfrac_star(i, j, k), rain_area_min);
            }
          } }
        } }
      } }
    } else {
      { const int _e11 = n_conv_levels;
      for (k = 1; k <= _e11; ++k) {
        { const int _e12 = tdims.j_end;
        for (j = tdims.j_start; j <= _e12; ++j) {
          { const int _e13 = tdims.i_end;
          for (i = tdims.i_start; i <= _e13; ++i) {
            if ((qrain_star(i, j, k) > q_prec_b4(i, j, k))) {
              precfrac_star(i, j, k) = ((((q_prec_b4(i, j, k) * precfrac_star(i, j, k)) + (((qrain_star(i, j, k) - q_prec_b4(i, j, k))) * cca_bulk(i, j, k)))) / qrain_star(i, j, k));
            }
            if ((qrain_star(i, j, k) > 0.0)) {
              precfrac_star(i, j, k) = fmax2(precfrac_star(i, j, k), rain_area_min);
            }
          } }
        } }
      } }
    }
  }
  }
  return;
}

}  // namespace lfric::physics::cm
