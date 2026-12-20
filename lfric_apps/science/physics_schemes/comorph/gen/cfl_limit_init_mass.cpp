// cfl_limit_init_mass (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/cfl_limit_init_mass.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"

namespace lfric::physics::cm {

// cfl_limit_init_mass (cfl_limit_init_mass.f90 lines 29-104)
void cfl_limit_init_mass(int n_points, int nc, int* index_ic_p, int n_conv_types, float max_ent_frac, lg* l_within_bl_p, float* layer_mass_k_p, float* frac_r_k_p, float* init_mass_t_p) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::one;
  using comorph_constants_mod::comorph_timestep;
  using comorph_constants_mod::i_cfl_local;
  using comorph_constants_mod::i_cfl_local_nobl;
  V1<int> index_ic{index_ic_p, 1};
  V1<lg> l_within_bl{l_within_bl_p, 1};
  V1<float> layer_mass_k{layer_mass_k_p, 1};
  V1<float> frac_r_k{frac_r_k_p, 1};
  V2<float> init_mass_t{init_mass_t_p, 1, (n_points), 1, (n_conv_types)};
  [[maybe_unused]] A1<float> factor(1, nc);
  [[maybe_unused]] float init_mass_sum = uninit_value<float>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  [[maybe_unused]] int i_type = uninit_value<int>();
  { const int _e1 = nc;
  for (ic2 = 1; ic2 <= _e1; ++ic2) {
    ic = index_ic(ic2);
    init_mass_sum = zero;
    { const int _e2 = n_conv_types;
    for (i_type = 1; i_type <= _e2; ++i_type) {
      init_mass_sum = (init_mass_sum + init_mass_t(ic2, i_type));
    } }
    factor(ic2) = fmin2((((max_ent_frac * layer_mass_k(ic)) * frac_r_k(ic)) / ((comorph_timestep * init_mass_sum))), one);
  } }
  if ((i_cfl_local == i_cfl_local_nobl)) {
    { const int _e3 = nc;
    for (ic2 = 1; ic2 <= _e3; ++ic2) {
      ic = index_ic(ic2);
      if (l_within_bl(ic)) factor(ic2) = one;
    } }
  }
  { const int _e4 = n_conv_types;
  for (i_type = 1; i_type <= _e4; ++i_type) {
    { const int _e5 = nc;
    for (ic2 = 1; ic2 <= _e5; ++ic2) {
      init_mass_t(ic2, i_type) = (init_mass_t(ic2, i_type) * factor(ic2));
    } }
  } }
  return;
}

}  // namespace lfric::physics::cm
