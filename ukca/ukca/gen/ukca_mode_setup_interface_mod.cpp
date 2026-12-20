// ukca_mode_setup_interface_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_mode_setup_interface_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/gen/common_mode_setup_interface_mod.hpp"

namespace lfric::physics::uk {

// ukca_mode_setup_interface (ukca_mode_setup_interface_mod.f90 lines 41-91)
void ukca_mode_setup_interface(int i_mode_setup_in, lg l_radaer_in, int i_tune_bc_in, lg l_fix_nacl_density_in, lg l_fix_ukca_hygroscopicities_in, lg l_dust_mp_ageing) {
  using ukca_config_specification_mod::glomap_variables;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_MODE_SETUP_INTERFACE";
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  common_mode_setup_interface(glomap_variables, i_mode_setup_in, l_radaer_in, i_tune_bc_in, l_fix_nacl_density_in, l_fix_ukca_hygroscopicities_in, l_dust_mp_ageing);
}

}  // namespace lfric::physics::uk
