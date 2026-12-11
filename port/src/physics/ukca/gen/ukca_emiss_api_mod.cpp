// ukca_emiss_api_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_emiss_api_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_config_defs_mod.hpp"
#include "physics/ukca/modules/ukca_emiss_mode_mod.hpp"
#include "physics/ukca/modules/ukca_mode_setup.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/ukca_emiss_api_mod.hpp"

namespace lfric::physics::uk {

// ukca_get_emission_varlist (ukca_emiss_api_mod.f90 lines 99-194)
void ukca_get_emission_varlist(V1<std::string>& emiss_species, V1<int>& num_per_species, int& error_code, std::string* error_message_p, std::string* error_routine_p) {
  using ukca_config_defs_mod::em_chem_spec;
  using ukca_emiss_mode_mod::aero_ems_species;
  using ukca_mode_setup::nmodes;
  using ukca_config_specification_mod::ukca_config;
  using ukca_config_specification_mod::l_ukca_config_available;
  const std::string routinename = "UKCA_GET_EMISSION_VARLIST";
  [[maybe_unused]] static A1<std::string> em_spec;
  [[maybe_unused]] static A1<int> n_per_species;
  [[maybe_unused]] int n = uninit_value<int>();
  [[maybe_unused]] int n_species = uninit_value<int>();
  [[maybe_unused]] int icp = uninit_value<int>();
  [[maybe_unused]] A1<lg> lmode_emiss(1, nmodes);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  emiss_species = std::remove_reference_t<decltype(emiss_species)>{};
  num_per_species = std::remove_reference_t<decltype(num_per_species)>{};
  error_code = 0;
  if ((error_message_p != nullptr)) (*error_message_p) = "";
  if ((error_routine_p != nullptr)) (*error_routine_p) = "";
  if ((!l_ukca_config_available)) {
    throw std::runtime_error("ukca_get_emission_varlist: lines 146-152 not ported (not run in the BOMEX reference)");
  }
  if ((ukca_config.l_ukca_emissions_off || ((!ukca_config.l_ukca_chem)))) {
    n_species = 0;
  } else {
    n_species = em_chem_spec.size();
  }
  em_spec = A1<std::string>(1, n_species);
  n_per_species = A1<int>(1, n_species);
  if ((n_species > 0)) {
    for (int _i1 = em_spec.lb(1); _i1 <= em_spec.ub(1); ++_i1)
      em_spec(_i1) = "";
    for (int _i2 = n_per_species.lb(1); _i2 <= n_per_species.ub(1); ++_i2)
      n_per_species(_i2) = 0;
  }
  { const int _e3 = n_species;
  for (n = 1; n <= _e3; ++n) {
    em_spec(n) = em_chem_spec(n);
    if ((ukca_config.l_ukca_mode && [&]() { for (int _i4 = 1; _i4 <= 11; ++_i4) if ((fstreq(std::string(aero_ems_species(_i4)), std::string(em_spec(n))))) return true; return false; }())) {
      throw std::runtime_error("ukca_get_emission_varlist: lines 181-183 not ported (not run in the BOMEX reference)");
    } else {
      n_per_species(n) = 1;
    }
  } }
  emiss_species = em_spec.view();
  num_per_species = n_per_species.view();
  return;
}

// get_registered_ems_info (ukca_emiss_api_mod.f90 lines 392-436)
void get_registered_ems_info(int& n_2d_ems, int& n_3d_ems, lg& l_ndim_order) {
  using ukca_emiss_api_mod::n_ems_registered;
  using ukca_emiss_api_mod::emiss_map;
  const std::string routinename = "GET_REGISTERED_EMS_INFO";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int ecount = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  n_2d_ems = 0;
  n_3d_ems = 0;
  l_ndim_order = true;
  { const int _e1 = n_ems_registered;
  for (i = 1; i <= _e1; ++i) {
    ecount = emiss_map(i);
    if ((ecount > 0)) {
      throw std::runtime_error("get_registered_ems_info: lines 424-429 not ported (not run in the BOMEX reference)");
    }
  } }
  return;
}

}  // namespace lfric::physics::uk
