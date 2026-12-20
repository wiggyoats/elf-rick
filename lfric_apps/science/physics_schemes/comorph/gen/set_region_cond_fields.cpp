// set_region_cond_fields (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/set_region_cond_fields.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/fields_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/subregion_mod.hpp"

namespace lfric::physics::cm {

// set_region_cond_fields (set_region_cond_fields.f90 lines 31-187)
void set_region_cond_fields(int n_points, int nc, int* index_ic_p, int n_points_fields, int i_region, float* q_cond_loc_p, float* cf_ice_p, float* frac_r_p, float* fields_reg_p) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::one;
  using comorph_constants_mod::n_cond_species;
  using comorph_constants_mod::cond_params;
  using comorph_constants_mod::i_sg_homog;
  using comorph_constants_mod::i_sg_frac_liq;
  using comorph_constants_mod::i_sg_frac_prec;
  using comorph_constants_mod::l_cv_cloudfrac;
  using comorph_constants_mod::sqrt_min_float;
  using fields_type_mod::n_fields;
  using fields_type_mod::i_qc_first;
  using fields_type_mod::i_cf_liq;
  using fields_type_mod::i_cf_ice;
  using fields_type_mod::i_cf_bulk;
  using subregion_mod::n_regions;
  using subregion_mod::i_dry;
  using subregion_mod::i_liq;
  using subregion_mod::i_mph;
  using subregion_mod::i_icr;
  V1<int> index_ic{index_ic_p, 1};
  V2<float> q_cond_loc{q_cond_loc_p, 1, (n_points), 1, (n_cond_species)};
  V1<float> cf_ice{cf_ice_p, 1};
  V2<float> frac_r{frac_r_p, 1, (n_points), 1, (n_regions)};
  V2<float> fields_reg{fields_reg_p, 1, (n_points_fields), 1, (n_fields)};
  [[maybe_unused]] float frac = uninit_value<float>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  [[maybe_unused]] int i_cond = uninit_value<int>();
  { const auto _c1 = i_region;
  if (_c1 == i_dry) {
    { const int _e2 = n_cond_species;
    for (i_cond = 1; i_cond <= _e2; ++i_cond) {
      if ((cond_params(i_cond).pt->i_sg == i_sg_homog)) {
        throw std::runtime_error("set_region_cond_fields: lines 94-96 not ported (not run in the BOMEX reference)");
      } else {
        { const int _e3 = nc;
        for (ic2 = 1; ic2 <= _e3; ++ic2) {
          fields_reg(ic2, ((i_qc_first - 1) + i_cond)) = zero;
        } }
      }
    } }
    if (l_cv_cloudfrac) {
      { const int _e4 = nc;
      for (ic2 = 1; ic2 <= _e4; ++ic2) {
        fields_reg(ic2, i_cf_liq) = zero;
        fields_reg(ic2, i_cf_ice) = zero;
        fields_reg(ic2, i_cf_bulk) = zero;
      } }
    }
  }
  else if (_c1 == i_liq) {
    { const int _e5 = n_cond_species;
    for (i_cond = 1; i_cond <= _e5; ++i_cond) {
      if (((cond_params(i_cond).pt->i_sg == i_sg_frac_liq) || (cond_params(i_cond).pt->i_sg == i_sg_frac_prec))) {
        { const int _e6 = nc;
        for (ic2 = 1; ic2 <= _e6; ++ic2) {
          fields_reg(ic2, ((i_qc_first - 1) + i_cond)) = q_cond_loc(index_ic(ic2), i_cond);
        } }
      } else {
        { const int _e7 = nc;
        for (ic2 = 1; ic2 <= _e7; ++ic2) {
          fields_reg(ic2, ((i_qc_first - 1) + i_cond)) = zero;
        } }
      }
    } }
    if (l_cv_cloudfrac) {
      { const int _e8 = nc;
      for (ic2 = 1; ic2 <= _e8; ++ic2) {
        fields_reg(ic2, i_cf_liq) = one;
        fields_reg(ic2, i_cf_ice) = zero;
        fields_reg(ic2, i_cf_bulk) = one;
      } }
    }
  }
  else if (_c1 == i_mph) {
    { const int _e9 = n_cond_species;
    for (i_cond = 1; i_cond <= _e9; ++i_cond) {
      { const int _e10 = nc;
      for (ic2 = 1; ic2 <= _e10; ++ic2) {
        fields_reg(ic2, ((i_qc_first - 1) + i_cond)) = q_cond_loc(index_ic(ic2), i_cond);
      } }
    } }
    if (l_cv_cloudfrac) {
      { const int _e11 = nc;
      for (ic2 = 1; ic2 <= _e11; ++ic2) {
        fields_reg(ic2, i_cf_liq) = one;
        fields_reg(ic2, i_cf_ice) = one;
        fields_reg(ic2, i_cf_bulk) = one;
      } }
    }
  }
  else if (_c1 == i_icr) {
    { const int _e12 = n_cond_species;
    for (i_cond = 1; i_cond <= _e12; ++i_cond) {
      if ((cond_params(i_cond).pt->i_sg == i_sg_frac_liq)) {
        { const int _e13 = nc;
        for (ic2 = 1; ic2 <= _e13; ++ic2) {
          fields_reg(ic2, ((i_qc_first - 1) + i_cond)) = zero;
        } }
      } else {
        { const int _e14 = nc;
        for (ic2 = 1; ic2 <= _e14; ++ic2) {
          fields_reg(ic2, ((i_qc_first - 1) + i_cond)) = q_cond_loc(index_ic(ic2), i_cond);
        } }
      }
    } }
    if (l_cv_cloudfrac) {
      { const int _e15 = nc;
      for (ic2 = 1; ic2 <= _e15; ++ic2) {
        ic = index_ic(ic2);
        frac = (((cf_ice(ic) - frac_r(ic, i_mph))) / fmax2(frac_r(ic, i_icr), sqrt_min_float));
        fields_reg(ic2, i_cf_liq) = zero;
        fields_reg(ic2, i_cf_ice) = frac;
        fields_reg(ic2, i_cf_bulk) = frac;
      } }
    }
  }
  }
  return;
}

}  // namespace lfric::physics::cm
