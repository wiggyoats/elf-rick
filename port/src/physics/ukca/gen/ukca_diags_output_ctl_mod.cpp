// ukca_diags_output_ctl_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_diags_output_ctl_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_diagnostics_type_mod.hpp"
#include "physics/ukca/modules/ukca_diagnostics_init_mod.hpp"
#include "physics/ukca/modules/ukca_fieldname_mod.hpp"
#include "physics/ukca/modules/ukca_missing_data_mod.hpp"
#include "physics/ukca/gen/ukca_diagnostics_output_mod.hpp"

namespace lfric::physics::uk {

// ukca_diags_output_ctl (ukca_diags_output_ctl_mod.f90 lines 50-266)
void ukca_diags_output_ctl(int* error_code_ptr, int row_length, int rows, int model_levels, int n_use_tracers, double z_top_of_model, lg do_chemistry, double* p_tropopause_p, double* p_layer_boundaries_p, double* p_theta_levels_p, double* plumeria_height_p, double* all_tracers_p, A4<double>& photol_rates, diagnostics_type& diagnostics, std::string* error_message_p, std::string* error_routine_p) {
  using ukca_diagnostics_type_mod::n_diag_group;
  using ukca_diagnostics_type_mod::dgroup_flat_real;
  using ukca_diagnostics_type_mod::dgroup_fullht_real;
  using ukca_diagnostics_init_mod::available_diag_varnames;
  using ukca_diagnostics_init_mod::l_available_diag_chem_timestep;
  using ukca_diagnostics_init_mod::available_diag_asad_ids;
  using ukca_fieldname_mod::diagname_jrate_no2;
  using ukca_fieldname_mod::diagname_jrate_o3a;
  using ukca_fieldname_mod::diagname_jrate_o3b;
  using ukca_fieldname_mod::diagname_jrate_o2b;
  using ukca_fieldname_mod::diagname_p_tropopause;
  using ukca_fieldname_mod::diagname_o3_column_du;
  using ukca_fieldname_mod::diagname_plumeria_height;
  using ukca_missing_data_mod::imdi;
  V2<double> p_tropopause{p_tropopause_p, 1, (row_length), 1, (rows)};
  V3<double> p_layer_boundaries{p_layer_boundaries_p, 1, (row_length), 1, (rows), 0, (model_levels) - (0) + 1};
  V3<double> p_theta_levels{p_theta_levels_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V2<double> plumeria_height{plumeria_height_p, 1, (row_length), 1, (rows)};
  V4<double> all_tracers{all_tracers_p, 1, (row_length), 1, (rows), 1, (model_levels), 1, (n_use_tracers)};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_DIAGS_OUTPUT_CTL";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] lg l_process_here = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_active_requests = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  std::string diagname;
  [[maybe_unused]] A1<int> i_diag_req(1, n_diag_group);
  [[maybe_unused]] A1<lg> l_check_group(1, n_diag_group);
  [[maybe_unused]] A3<double> o3col_du(1, row_length, 1, rows, 1, model_levels);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  (*error_code_ptr) = 0;
  if ((error_message_p != nullptr)) (*error_message_p) = "";
  if ((error_routine_p != nullptr)) (*error_routine_p) = "";
  { const int _e1 = available_diag_varnames.size();
  for (i = 1; i <= _e1; ++i) {
    if (l_available_diag_chem_timestep(i)) {
      l_process_here = ((do_chemistry && (available_diag_asad_ids(i) == imdi)));
    } else {
      l_process_here = true;
    }
    if (l_process_here) {
      for (int _i2 = 1; _i2 <= n_diag_group; ++_i2)
        l_check_group(_i2) = false;
      diagname = available_diag_varnames(i);
      { const auto _c3 = diagname;
      if (fstreq(std::string(_c3), std::string(diagname_jrate_no2)) || fstreq(std::string(_c3), std::string(diagname_jrate_o3a)) || fstreq(std::string(_c3), std::string(diagname_jrate_o3b)) || fstreq(std::string(_c3), std::string(diagname_jrate_o2b))) {
        l_check_group(dgroup_flat_real) = true;
        l_check_group(dgroup_fullht_real) = true;
        seek_active_requests(std::string(diagname), diagnostics, ptr(l_check_group), ptr(i_diag_req), l_active_requests);
        if (l_active_requests) {
          throw std::runtime_error("ukca_diags_output_ctl: lines 198-201 not ported (not run in the BOMEX reference)");
        }
      }
      else if (fstreq(std::string(_c3), std::string(diagname_p_tropopause))) {
        update_diagnostics_2d_real(error_code_ptr, std::string(diagname), p_tropopause.view(), diagnostics, nullptr, &(*error_message_p), &(*error_routine_p));
      }
      else if (fstreq(std::string(_c3), std::string(diagname_o3_column_du))) {
        l_check_group(dgroup_flat_real) = true;
        l_check_group(dgroup_fullht_real) = true;
        seek_active_requests(std::string(diagname), diagnostics, ptr(l_check_group), ptr(i_diag_req), l_active_requests);
        if (l_active_requests) {
          throw std::runtime_error("ukca_diags_output_ctl: lines 231-246 not ported (not run in the BOMEX reference)");
        }
      }
      else if (fstreq(std::string(_c3), std::string(diagname_plumeria_height))) {
        update_diagnostics_2d_real(error_code_ptr, std::string(diagname), plumeria_height.view(), diagnostics, nullptr, &(*error_message_p), &(*error_routine_p));
      }
      }
    }
  } }
  return;
}

}  // namespace lfric::physics::uk
