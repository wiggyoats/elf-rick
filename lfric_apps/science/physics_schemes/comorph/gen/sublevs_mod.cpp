// sublevs_mod (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/sublevs_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/sublevs_mod.hpp"

namespace lfric::physics::cm {

// sublevs_set_addresses (sublevs_mod.f90 lines 92-132)
void sublevs_set_addresses() {
  using comorph_constants_mod::l_par_core;
  using sublevs_mod::l_init_sublevs_mod;
  using sublevs_mod::n_sublev_vars;
  using sublevs_mod::j_height;
  using sublevs_mod::j_massflux_d;
  using sublevs_mod::j_env_tv;
  using sublevs_mod::j_delta_tv;
  using sublevs_mod::j_env_w;
  using sublevs_mod::j_mean_buoy;
  using sublevs_mod::j_core_buoy;
  using sublevs_mod::j_mean_wex;
  using sublevs_mod::j_core_wex;
  using sublevs_mod::max_sublevs;
  l_init_sublevs_mod = true;
  j_height = 1;
  j_massflux_d = 2;
  j_env_tv = 3;
  j_delta_tv = 4;
  j_env_w = 5;
  n_sublev_vars = 5;
  j_mean_buoy = (n_sublev_vars + 1);
  j_mean_wex = (n_sublev_vars + 2);
  n_sublev_vars = (n_sublev_vars + 2);
  if (l_par_core) {
    j_core_buoy = (n_sublev_vars + 1);
    j_core_wex = (n_sublev_vars + 2);
    n_sublev_vars = (n_sublev_vars + 2);
  }
  if (l_par_core) {
    max_sublevs = 4;
  } else {
    max_sublevs = 3;
  }
  return;
}

}  // namespace lfric::physics::cm
