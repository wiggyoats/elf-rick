// ukca_diagnostics_master_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_diagnostics_master_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_diagnostics_type_mod.hpp"
#include "physics/ukca/modules/ukca_fieldname_mod.hpp"
#include "physics/ukca/modules/ukca_diagnostics_master_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/ukca_chem_defs_mod.hpp"
#include "physics/ukca/modules/asad_flux_dat.hpp"
#include "physics/ukca/modules/ukca_missing_data_mod.hpp"

namespace lfric::physics::uk {

// create_master_diagnostics_list (ukca_diagnostics_master_mod.f90 lines 89-162)
void create_master_diagnostics_list(int* error_code_ptr, std::string* error_message_p, std::string* error_routine_p) {
  using ukca_diagnostics_type_mod::dgroup_flat_real;
  using ukca_diagnostics_type_mod::dgroup_fullht_real;
  using ukca_fieldname_mod::diagname_jrate_no2;
  using ukca_fieldname_mod::diagname_jrate_o3a;
  using ukca_fieldname_mod::diagname_jrate_o3b;
  using ukca_fieldname_mod::diagname_jrate_o2b;
  using ukca_fieldname_mod::diagname_rxnflux_oh_ch4_trop;
  using ukca_fieldname_mod::diagname_p_tropopause;
  using ukca_fieldname_mod::diagname_o3_column_du;
  using ukca_fieldname_mod::diagname_plumeria_height;
  using ukca_diagnostics_master_mod::n_diag_tot;
  using ukca_diagnostics_master_mod::master_diag_list;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "CREATE_MASTER_DIAGNOSTICS_LIST";
  [[maybe_unused]] int n = uninit_value<int>();
  std::string message_txt;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  (*error_code_ptr) = 0;
  if ((error_message_p != nullptr)) (*error_message_p) = "";
  if ((error_routine_p != nullptr)) (*error_routine_p) = "";
  n = 0;
  master_diag_list = A1<diag_entry_type>(1, n_diag_tot);
  create_diagnostic(std::string(diagname_jrate_no2), dgroup_fullht_real, true, n);
  create_diagnostic(std::string(diagname_jrate_o3a), dgroup_fullht_real, true, n);
  create_diagnostic(std::string(diagname_jrate_o3b), dgroup_fullht_real, true, n);
  create_diagnostic(std::string(diagname_jrate_o2b), dgroup_fullht_real, true, n);
  create_diagnostic(std::string(diagname_rxnflux_oh_ch4_trop), dgroup_fullht_real, true, n);
  create_diagnostic(std::string(diagname_p_tropopause), dgroup_flat_real, false, n);
  create_diagnostic(std::string(diagname_o3_column_du), dgroup_fullht_real, false, n);
  create_diagnostic(std::string(diagname_plumeria_height), dgroup_flat_real, false, n);
  if ((n != n_diag_tot)) {
    throw std::runtime_error("create_master_diagnostics_list: lines 149-156 not ported (not run in the BOMEX reference)");
  }
  return;
}

// set_diagnostic_availabilities (ukca_diagnostics_master_mod.f90 lines 213-341)
void set_diagnostic_availabilities(int* error_code_ptr, ukca_config_spec_type& ukca_config, V1<std::string> advt_v, int& n, std::string* error_message_p, std::string* error_routine_p) {
  using ukca_config_specification_mod::calc_ozonecol;
  using ukca_config_specification_mod::ukca_config;
  using ukca_chem_defs_mod::ratj_defs;
  using asad_flux_dat::asad_chemical_fluxes;
  using asad_flux_dat::stashcode_ukca_chem_diag;
  using ukca_fieldname_mod::diagname_jrate_no2;
  using ukca_fieldname_mod::diagname_jrate_o3a;
  using ukca_fieldname_mod::diagname_jrate_o3b;
  using ukca_fieldname_mod::diagname_jrate_o2b;
  using ukca_fieldname_mod::diagname_p_tropopause;
  using ukca_fieldname_mod::diagname_o3_column_du;
  using ukca_fieldname_mod::diagname_plumeria_height;
  using ukca_missing_data_mod::imdi;
  using ukca_diagnostics_master_mod::master_diag_list;
  V1<std::string> advt = rebase(advt_v, 1);
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "SET_DIAGNOSTIC_AVAILABILITIES";
  [[maybe_unused]] int item = uninit_value<int>();
  [[maybe_unused]] int stash_value = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  (*error_code_ptr) = 0;
  if ((error_message_p != nullptr)) (*error_message_p) = "";
  if ((error_routine_p != nullptr)) (*error_routine_p) = "";
  n = 0;
  { const int _e1 = master_diag_list.size();
  for (i = 1; i <= _e1; ++i) {
    { const auto _c2 = master_diag_list(i).varname;
    if (fstreq(std::string(_c2), std::string(diagname_jrate_no2))) {
      master_diag_list(i).l_available = (ukca_config.l_use_photolysis && [&]() { for (int _i3 = ratj_defs.lb(1); _i3 <= ratj_defs.ub(1); ++_i3) if ((fstreq(std::string(ratj_defs(_i3).fname), std::string("jno2")))) return true; return false; }());
    }
    else if (fstreq(std::string(_c2), std::string(diagname_jrate_o3a))) {
      master_diag_list(i).l_available = (ukca_config.l_use_photolysis && [&]() { for (int _i4 = ratj_defs.lb(1); _i4 <= ratj_defs.ub(1); ++_i4) if ((fstreq(std::string(ratj_defs(_i4).fname), std::string("jo3a")))) return true; return false; }());
    }
    else if (fstreq(std::string(_c2), std::string(diagname_jrate_o3b))) {
      master_diag_list(i).l_available = (ukca_config.l_use_photolysis && [&]() { for (int _i5 = ratj_defs.lb(1); _i5 <= ratj_defs.ub(1); ++_i5) if ((fstreq(std::string(ratj_defs(_i5).fname), std::string("jo3b")))) return true; return false; }());
    }
    else if (fstreq(std::string(_c2), std::string(diagname_jrate_o2b))) {
      master_diag_list(i).l_available = (ukca_config.l_use_photolysis && [&]() { for (int _i6 = ratj_defs.lb(1); _i6 <= ratj_defs.ub(1); ++_i6) if ((fstreq(std::string(ratj_defs(_i6).fname), std::string("jo2b")))) return true; return false; }());
    }
    else if (fstreq(std::string(_c2), std::string(diagname_p_tropopause))) {
      master_diag_list(i).l_available = ((ukca_config.model_levels > 1));
    }
    else if (fstreq(std::string(_c2), std::string(diagname_o3_column_du))) {
      master_diag_list(i).l_available = ((calc_ozonecol != nullptr) && ([&]() { for (int _i7 = advt.lb(1); _i7 <= advt.ub(1); ++_i7) if ((fstreq(std::string(advt(_i7)), std::string("O3        ")))) return true; return false; }()));
    }
    else if (fstreq(std::string(_c2), std::string(diagname_plumeria_height))) {
      master_diag_list(i).l_available = ukca_config.l_ukca_so2ems_plumeria;
    }
    else {
      master_diag_list(i).l_available = false;
      if (ukca_config.l_asad_chem_diags_support) {
        item = stash_item_code(std::string(master_diag_list(i).varname));
        if ((item != imdi)) {
          stash_value = ((stashcode_ukca_chem_diag * 1000) + item);
          if ([&]() { for (int _i8 = asad_chemical_fluxes.lb(1); _i8 <= asad_chemical_fluxes.ub(1); ++_i8) if ((asad_chemical_fluxes(_i8).stash_number == stash_value)) return true; return false; }()) master_diag_list(i).l_available = true;
          master_diag_list(i).asad_id = stash_value;
        } else {
          throw std::runtime_error("set_diagnostic_availabilities: lines 319-327 not ported (not run in the BOMEX reference)");
        }
      }
    }
    }
    if (master_diag_list(i).l_available) n = (n + 1);
  } }
  return;
}

// create_diagnostic (ukca_diagnostics_master_mod.f90 lines 165-210)
void create_diagnostic(std::string varname, int group, lg l_chem_timestep, int& n_diag) {
  using ukca_diagnostics_type_mod::dgroup_flat_real;
  using ukca_diagnostics_type_mod::dgroup_fullht_real;
  using ukca_missing_data_mod::imdi;
  using ukca_diagnostics_master_mod::n_diag_tot;
  using ukca_diagnostics_master_mod::bound_info;
  using ukca_diagnostics_master_mod::master_diag_list;
  const int asad_id = imdi;
  const lg l_available = false;
  [[maybe_unused]] int group_alt = uninit_value<int>();
  if ((group == dgroup_fullht_real)) {
    group_alt = dgroup_flat_real;
  } else {
    group_alt = 0;
  }
  n_diag = (n_diag + 1);
  if ((n_diag <= n_diag_tot)) master_diag_list(n_diag) = diag_entry_type{std::string(varname), group, group_alt, bound_info(group), l_available, l_chem_timestep, asad_id};
  return;
}

// stash_item_code (ukca_diagnostics_master_mod.f90 lines 344-369)
int stash_item_code(std::string diagname) {
  using ukca_fieldname_mod::diagname_rxnflux_oh_ch4_trop;
  using ukca_missing_data_mod::imdi;
  const std::string routinename = "STASH_ITEM_CODE";
  int stash_item_code = uninit_value<int>();
  { const auto _c1 = diagname;
  if (fstreq(std::string(_c1), std::string(diagname_rxnflux_oh_ch4_trop))) {
    stash_item_code = 41;
  }
  else {
    stash_item_code = imdi;
  }
  }
  return stash_item_code;
  return stash_item_code;
}

}  // namespace lfric::physics::uk
