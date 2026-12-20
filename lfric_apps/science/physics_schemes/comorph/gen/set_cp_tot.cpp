// set_cp_tot (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/set_cp_tot.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"

namespace lfric::physics::cm {

// set_cp_tot (set_cp_tot.f90 lines 35-91)
void set_cp_tot(int n_points, int n_points_super, float* q_vap_p, float* q_cond_super_p, float* cp_tot_p) {
  using comorph_constants_mod::n_cond_species;
  using comorph_constants_mod::cp_dry;
  using comorph_constants_mod::cp_vap;
  using comorph_constants_mod::cond_params;
  using comorph_constants_mod::zero;
  V1<float> q_vap{q_vap_p, 1};
  V2<float> q_cond_super{q_cond_super_p, 1, (n_points_super), 1, (n_cond_species)};
  V1<float> cp_tot{cp_tot_p, 1};
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int i_cond = uninit_value<int>();
  { const int _e1 = n_points;
  for (i = 1; i <= _e1; ++i) {
    cp_tot(i) = zero;
  } }
  { const int _e2 = n_cond_species;
  for (i_cond = 1; i_cond <= _e2; ++i_cond) {
    { const int _e3 = n_points;
    for (i = 1; i <= _e3; ++i) {
      cp_tot(i) = (cp_tot(i) + (q_cond_super(i, i_cond) * cond_params(i_cond).pt->cp));
    } }
  } }
  { const int _e4 = n_points;
  for (i = 1; i <= _e4; ++i) {
    cp_tot(i) = ((cp_tot(i) + cp_dry) + (q_vap(i) * cp_vap));
  } }
  return;
}

}  // namespace lfric::physics::cm
