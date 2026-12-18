// ukca_constants_setup_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_constants_setup_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_config_constants_mod.hpp"
#include "physics/ukca/gen/ukca_config_constants_mod.hpp"

namespace lfric::physics::uk {

// ukca_constants_setup (ukca_constants_setup_mod.f90 lines 49-171)
void ukca_constants_setup(int& error_code, double* const_rmol_p, double* const_tfs_p, double* const_rho_water_p, double* const_rhosea_p, double* const_lc_p, double* const_avogadro_p, double* const_boltzmann_p, double* const_rho_so4_p, std::string* error_message_p, std::string* error_routine_p) {
  using ukca_config_constants_mod::rmol;
  using ukca_config_constants_mod::tfs;
  using ukca_config_constants_mod::rho_water;
  using ukca_config_constants_mod::rhosea;
  using ukca_config_constants_mod::lc;
  using ukca_config_constants_mod::avogadro;
  using ukca_config_constants_mod::boltzmann;
  using ukca_config_constants_mod::rho_so4;
  using ukca_config_constants_mod::l_ukca_constants_available;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_CONSTANTS_SETUP";
  [[maybe_unused]] int* error_code_ptr = nullptr;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  error_code_ptr = &error_code;
  (*error_code_ptr) = 0;
  if ((error_message_p != nullptr)) (*error_message_p) = "";
  if ((error_routine_p != nullptr)) (*error_routine_p) = "";
  if (l_ukca_constants_available) {
    throw std::runtime_error("ukca_constants_setup: lines 136-141 not ported (not run in the BOMEX reference)");
  }
  init_config_constants();
  if ((const_rmol_p != nullptr)) rmol = (*const_rmol_p);
  if ((const_tfs_p != nullptr)) tfs = (*const_tfs_p);
  if ((const_rho_water_p != nullptr)) rho_water = (*const_rho_water_p);
  if ((const_rhosea_p != nullptr)) rhosea = (*const_rhosea_p);
  if ((const_lc_p != nullptr)) lc = (*const_lc_p);
  if ((const_avogadro_p != nullptr)) avogadro = (*const_avogadro_p);
  if ((const_boltzmann_p != nullptr)) boltzmann = (*const_boltzmann_p);
  if ((const_rho_so4_p != nullptr)) rho_so4 = (*const_rho_so4_p);
  l_ukca_constants_available = true;
  return;
}

}  // namespace lfric::physics::uk
