// mass_rearrange_calc (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/mass_rearrange_calc.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"

namespace lfric::physics::cm {

// mass_rearrange_calc (mass_rearrange_calc.f90 lines 30-131)
void mass_rearrange_calc(cmpr_type& cmpr_add, int& n_points_incr_k2, int* index_ic_incr_k2_p, int ij_first, int ij_last, int* ij_p, float* layer_mass_k2_p, float* layer_mass_k2_added_p, float* layer_mass_k_p, float* frac_k2_from_k_p) {
  using comorph_constants_mod::zero;
  V1<int> index_ic_incr_k2{index_ic_incr_k2_p, 1};
  V1<int> ij{ij_p, 1};
  V1<float> layer_mass_k2{layer_mass_k2_p, 1};
  V1<float> layer_mass_k2_added{layer_mass_k2_added_p, ij_first};
  V1<float> layer_mass_k{layer_mass_k_p, 1};
  V1<float> frac_k2_from_k{frac_k2_from_k_p, 1};
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic_incr = uninit_value<int>();
  { const int _e1 = cmpr_add.n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    frac_k2_from_k(ic) = layer_mass_k(ic);
  } }
  { const int _e2 = cmpr_add.n_points;
  for (ic = 1; ic <= _e2; ++ic) {
    layer_mass_k2_added(ij(ic)) = (layer_mass_k2_added(ij(ic)) + layer_mass_k(ic));
  } }
  { const int _e3 = cmpr_add.n_points;
  for (ic = 1; ic <= _e3; ++ic) {
    layer_mass_k(ic) = (layer_mass_k2_added(ij(ic)) - layer_mass_k2(ic));
  } }
  n_points_incr_k2 = 0;
  { const int _e4 = cmpr_add.n_points;
  for (ic = 1; ic <= _e4; ++ic) {
    if ((layer_mass_k(ic) >= zero)) {
      n_points_incr_k2 = (n_points_incr_k2 + 1);
      index_ic_incr_k2(n_points_incr_k2) = ic;
    }
  } }
  { const int _e5 = n_points_incr_k2;
  for (ic_incr = 1; ic_incr <= _e5; ++ic_incr) {
    ic = index_ic_incr_k2(ic_incr);
    frac_k2_from_k(ic) = (frac_k2_from_k(ic) - layer_mass_k(ic));
  } }
  { const int _e6 = cmpr_add.n_points;
  for (ic = 1; ic <= _e6; ++ic) {
    frac_k2_from_k(ic) = (frac_k2_from_k(ic) / layer_mass_k2(ic));
  } }
  return;
}

}  // namespace lfric::physics::cm
