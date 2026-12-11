// ukca_config_constants_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_config_constants_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_config_constants_mod.hpp"

namespace lfric::physics::uk {

// init_config_constants (ukca_config_constants_mod.f90 lines 112-149)
void init_config_constants() {
  using ukca_config_constants_mod::rmol;
  using ukca_config_constants_mod::planet_radius;
  using ukca_config_constants_mod::g;
  using ukca_config_constants_mod::r;
  using ukca_config_constants_mod::cp;
  using ukca_config_constants_mod::pref;
  using ukca_config_constants_mod::vkman;
  using ukca_config_constants_mod::repsilon;
  using ukca_config_constants_mod::rv;
  using ukca_config_constants_mod::kappa;
  using ukca_config_constants_mod::c_virtual;
  using ukca_config_constants_mod::tfs;
  using ukca_config_constants_mod::rho_water;
  using ukca_config_constants_mod::rhosea;
  using ukca_config_constants_mod::lc;
  using ukca_config_constants_mod::avogadro;
  using ukca_config_constants_mod::boltzmann;
  using ukca_config_constants_mod::rho_so4;
  using ukca_config_constants_mod::rad_ait;
  using ukca_config_constants_mod::rad_acc;
  using ukca_config_constants_mod::chi;
  using ukca_config_constants_mod::sigma;
  planet_radius = 6371229.0;
  g = 9.80665;
  r = 287.05;
  cp = 1005.0;
  pref = 100000.0;
  vkman = 0.4;
  repsilon = 0.62198;
  rv = (r / repsilon);
  kappa = (r / cp);
  c_virtual = ((1.0 / repsilon) - 1.0);
  rmol = 8.314;
  tfs = 271.35;
  rho_water = 1000.0;
  rhosea = 1026.0;
  lc = 2.501e6;
  avogadro = 6.022e23;
  boltzmann = 1.3804e-23;
  rho_so4 = 1769.0;
  rad_ait = 6.5e-9;
  rad_acc = 95.0e-9;
  chi = (32.0 / 132.0);
  sigma = 1.4;
}

}  // namespace lfric::physics::uk
