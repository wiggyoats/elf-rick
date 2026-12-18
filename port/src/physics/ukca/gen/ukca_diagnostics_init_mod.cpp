// ukca_diagnostics_init_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_diagnostics_init_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_diagnostics_master_mod.hpp"
#include "physics/ukca/modules/ukca_diagnostics_type_mod.hpp"
#include "physics/ukca/modules/ukca_missing_data_mod.hpp"
#include "physics/ukca/modules/ukca_diagnostics_init_mod.hpp"
#include "physics/ukca/gen/ukca_diagnostics_master_mod.hpp"
#include "physics/ukca/gen/asad_flux_dat.hpp"

namespace lfric::physics::uk {

// init_diagnostics (ukca_diagnostics_init_mod.f90 lines 86-207)
void init_diagnostics(int* error_code_ptr, ukca_config_spec_type& ukca_config, V1<std::string> advt_v, std::string* error_message_p, std::string* error_routine_p) {
  using ukca_diagnostics_master_mod::master_diag_list;
  using ukca_diagnostics_master_mod::bound_info;
  using ukca_diagnostics_type_mod::dgroup_flat_real;
  using ukca_diagnostics_type_mod::dgroup_fullht_real;
  using ukca_missing_data_mod::imdi;
  using ukca_diagnostics_init_mod::available_diag_varnames;
  using ukca_diagnostics_init_mod::available_diag_groups;
  using ukca_diagnostics_init_mod::l_available_diag_chem_timestep;
  using ukca_diagnostics_init_mod::available_diag_asad_ids;
  V1<std::string> advt = rebase(advt_v, 1);
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "INIT_DIAGNOSTICS";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int n = uninit_value<int>();
  [[maybe_unused]] int n_available = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  (*error_code_ptr) = 0;
  if ((error_message_p != nullptr)) (*error_message_p) = "";
  if ((error_routine_p != nullptr)) (*error_routine_p) = "";
  bound_info(dgroup_flat_real).dim1_lower = 1;
  bound_info(dgroup_flat_real).dim1_upper = ukca_config.row_length;
  bound_info(dgroup_flat_real).dim2_lower = 1;
  bound_info(dgroup_flat_real).dim2_upper = ukca_config.rows;
  bound_info(dgroup_flat_real).dim3_lower = imdi;
  bound_info(dgroup_flat_real).dim3_upper = imdi;
  bound_info(dgroup_fullht_real).dim1_lower = 1;
  bound_info(dgroup_fullht_real).dim1_upper = ukca_config.row_length;
  bound_info(dgroup_fullht_real).dim2_lower = 1;
  bound_info(dgroup_fullht_real).dim2_upper = ukca_config.rows;
  bound_info(dgroup_fullht_real).dim3_lower = 1;
  bound_info(dgroup_fullht_real).dim3_upper = ukca_config.model_levels;
  create_master_diagnostics_list(error_code_ptr, &(*error_message_p), &(*error_routine_p));
  if (((*error_code_ptr) <= 0)) {
    ukca_config.l_asad_chem_diags_support = (ukca_config.l_use_gridbox_volume && ((((ukca_config.l_ukca_strattrop || ukca_config.l_ukca_cristrat) || ukca_config.l_ukca_offline) || ukca_config.l_ukca_offline_be)));
    if (ukca_config.l_asad_chem_diags_support) asad_load_default_fluxes();
    set_diagnostic_availabilities(error_code_ptr, ukca_config, advt.view(), n_available, &(*error_message_p), &(*error_routine_p));
  }
  if (((*error_code_ptr) <= 0)) {
    available_diag_varnames = A1<std::string>(1, n_available);
    available_diag_groups = A1<int>(1, n_available);
    l_available_diag_chem_timestep = A1<lg>(1, n_available);
    available_diag_asad_ids = A1<int>(1, n_available);
    j = 0;
    { const int _e1 = master_diag_list.size();
    for (i = 1; i <= _e1; ++i) {
      if (master_diag_list(i).l_available) {
        j = (j + 1);
        available_diag_varnames(j) = master_diag_list(i).varname;
        available_diag_groups(j) = master_diag_list(i).group;
        l_available_diag_chem_timestep(j) = master_diag_list(i).l_chem_timestep;
        available_diag_asad_ids(j) = master_diag_list(i).asad_id;
      }
    } }
  }
  return;
}

}  // namespace lfric::physics::uk
