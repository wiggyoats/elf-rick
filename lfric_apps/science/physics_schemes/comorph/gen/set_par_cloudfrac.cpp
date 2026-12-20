// set_par_cloudfrac (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/set_par_cloudfrac.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/cloudfracs_type_mod.hpp"

namespace lfric::physics::cm {

// set_par_cloudfrac (set_par_cloudfrac.f90 lines 31-148)
void set_par_cloudfrac(int n_points, int n_points_cond, int n_points_cf, float* q_cond_super_p, float* cloudfracs_p) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::one;
  using comorph_constants_mod::n_cond_species;
  using comorph_constants_mod::cond_params;
  using comorph_constants_mod::i_sg_frac_liq;
  using comorph_constants_mod::i_sg_frac_ice;
  using comorph_constants_mod::i_par_cloudfrac;
  using comorph_constants_mod::i_par_cloudfrac_hom;
  using comorph_constants_mod::i_par_cloudfrac_mph;
  using comorph_constants_mod::overlap_power;
  using cloudfracs_type_mod::i_frac_liq;
  using cloudfracs_type_mod::i_frac_ice;
  using cloudfracs_type_mod::i_frac_bulk;
  V2<float> q_cond_super{q_cond_super_p, 1, (n_points_cond), 1, (n_cond_species)};
  V2<float> cloudfracs{cloudfracs_p, 1, (n_points_cf), i_frac_liq, (i_frac_bulk) - (i_frac_liq) + 1};
  [[maybe_unused]] float qc = uninit_value<float>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int i_cond = uninit_value<int>();
  { const int _e1 = n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    cloudfracs(ic, i_frac_liq) = zero;
    cloudfracs(ic, i_frac_ice) = zero;
    cloudfracs(ic, i_frac_bulk) = zero;
  } }
  { const auto _c2 = i_par_cloudfrac;
  if (_c2 == i_par_cloudfrac_hom) {
    { const int _e3 = n_cond_species;
    for (i_cond = 1; i_cond <= _e3; ++i_cond) {
      if ((cond_params(i_cond).pt->i_sg == i_sg_frac_liq)) {
        { const int _e4 = n_points;
        for (ic = 1; ic <= _e4; ++ic) {
          if ((q_cond_super(ic, i_cond) > zero)) {
            cloudfracs(ic, i_frac_liq) = one;
            cloudfracs(ic, i_frac_bulk) = one;
          }
        } }
      }
      if ((cond_params(i_cond).pt->i_sg == i_sg_frac_ice)) {
        { const int _e5 = n_points;
        for (ic = 1; ic <= _e5; ++ic) {
          if ((q_cond_super(ic, i_cond) > zero)) {
            cloudfracs(ic, i_frac_ice) = one;
            cloudfracs(ic, i_frac_bulk) = one;
          }
        } }
      }
    } }
  }
  else if (_c2 == i_par_cloudfrac_mph) {
    { const int _e6 = n_cond_species;
    for (i_cond = 1; i_cond <= _e6; ++i_cond) {
      if ((cond_params(i_cond).pt->i_sg == i_sg_frac_liq)) {
        { const int _e7 = n_points;
        for (ic = 1; ic <= _e7; ++ic) {
          cloudfracs(ic, i_frac_liq) = (cloudfracs(ic, i_frac_liq) + q_cond_super(ic, i_cond));
        } }
      }
      if ((cond_params(i_cond).pt->i_sg == i_sg_frac_ice)) {
        { const int _e8 = n_points;
        for (ic = 1; ic <= _e8; ++ic) {
          cloudfracs(ic, i_frac_ice) = (cloudfracs(ic, i_frac_ice) + q_cond_super(ic, i_cond));
        } }
      }
    } }
    { const int _e9 = n_points;
    for (ic = 1; ic <= _e9; ++ic) {
      qc = (cloudfracs(ic, i_frac_liq) + cloudfracs(ic, i_frac_ice));
      if ((qc > zero)) {
        cloudfracs(ic, i_frac_bulk) = one;
        cloudfracs(ic, i_frac_liq) = (cloudfracs(ic, i_frac_liq) / qc);
        cloudfracs(ic, i_frac_ice) = (cloudfracs(ic, i_frac_ice) / qc);
        cloudfracs(ic, i_frac_liq) = frpow(cloudfracs(ic, i_frac_liq), overlap_power);
        cloudfracs(ic, i_frac_ice) = frpow(cloudfracs(ic, i_frac_ice), overlap_power);
      }
    } }
  }
  }
  return;
}

}  // namespace lfric::physics::cm
