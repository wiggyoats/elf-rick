// ukca_tracers_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_tracers_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/ukca/modules/ukca_mode_setup.hpp"
#include "physics/ukca/modules/ukca_fieldname_mod.hpp"
#include "physics/ukca/modules/ukca_tracers_mod.hpp"

namespace lfric::physics::uk {

// init_tracer_req (ukca_tracers_mod.f90 lines 152-362)
void init_tracer_req(ukca_config_spec_type& config, std::string* advt_p, int& error_code, std::string* error_message_p, std::string* error_routine_p) {
  using ukca_config_specification_mod::glomap_variables;
  using asad_mod::jpctr;
  using ukca_mode_setup::nmodes;
  using ukca_mode_setup::mode_nuc_sol;
  using ukca_mode_setup::mode_ait_sol;
  using ukca_mode_setup::mode_acc_sol;
  using ukca_mode_setup::mode_cor_sol;
  using ukca_mode_setup::mode_ait_insol;
  using ukca_mode_setup::mode_acc_insol;
  using ukca_mode_setup::mode_cor_insol;
  using ukca_mode_setup::mode_sup_insol;
  using ukca_mode_setup::cp_su;
  using ukca_mode_setup::cp_bc;
  using ukca_mode_setup::cp_oc;
  using ukca_mode_setup::cp_cl;
  using ukca_mode_setup::cp_du;
  using ukca_mode_setup::cp_so;
  using ukca_mode_setup::cp_no3;
  using ukca_mode_setup::cp_nh4;
  using ukca_mode_setup::cp_nn;
  using ukca_mode_setup::cp_mp;
  using ukca_fieldname_mod::fldname_nuc_sol_n;
  using ukca_fieldname_mod::fldname_nuc_sol_su;
  using ukca_fieldname_mod::fldname_ait_sol_n;
  using ukca_fieldname_mod::fldname_ait_sol_su;
  using ukca_fieldname_mod::fldname_ait_sol_bc;
  using ukca_fieldname_mod::fldname_ait_sol_om;
  using ukca_fieldname_mod::fldname_acc_sol_n;
  using ukca_fieldname_mod::fldname_acc_sol_su;
  using ukca_fieldname_mod::fldname_acc_sol_bc;
  using ukca_fieldname_mod::fldname_acc_sol_om;
  using ukca_fieldname_mod::fldname_acc_sol_ss;
  using ukca_fieldname_mod::fldname_acc_sol_du;
  using ukca_fieldname_mod::fldname_cor_sol_n;
  using ukca_fieldname_mod::fldname_cor_sol_su;
  using ukca_fieldname_mod::fldname_cor_sol_bc;
  using ukca_fieldname_mod::fldname_cor_sol_om;
  using ukca_fieldname_mod::fldname_cor_sol_ss;
  using ukca_fieldname_mod::fldname_cor_sol_du;
  using ukca_fieldname_mod::fldname_ait_ins_n;
  using ukca_fieldname_mod::fldname_ait_ins_bc;
  using ukca_fieldname_mod::fldname_ait_ins_om;
  using ukca_fieldname_mod::fldname_acc_ins_n;
  using ukca_fieldname_mod::fldname_acc_ins_du;
  using ukca_fieldname_mod::fldname_cor_ins_n;
  using ukca_fieldname_mod::fldname_cor_ins_du;
  using ukca_fieldname_mod::fldname_sup_ins_n;
  using ukca_fieldname_mod::fldname_sup_ins_du;
  using ukca_fieldname_mod::fldname_nuc_sol_om;
  using ukca_fieldname_mod::fldname_ait_sol_ss;
  using ukca_fieldname_mod::fldname_nuc_sol_so;
  using ukca_fieldname_mod::fldname_ait_sol_so;
  using ukca_fieldname_mod::fldname_acc_sol_so;
  using ukca_fieldname_mod::fldname_cor_sol_so;
  using ukca_fieldname_mod::fldname_nuc_sol_nh;
  using ukca_fieldname_mod::fldname_ait_sol_nh;
  using ukca_fieldname_mod::fldname_acc_sol_nh;
  using ukca_fieldname_mod::fldname_cor_sol_nh;
  using ukca_fieldname_mod::fldname_nuc_sol_nt;
  using ukca_fieldname_mod::fldname_ait_sol_nt;
  using ukca_fieldname_mod::fldname_acc_sol_nt;
  using ukca_fieldname_mod::fldname_cor_sol_nt;
  using ukca_fieldname_mod::fldname_acc_sol_nn;
  using ukca_fieldname_mod::fldname_cor_sol_nn;
  using ukca_fieldname_mod::fldname_ait_sol_mp;
  using ukca_fieldname_mod::fldname_acc_sol_mp;
  using ukca_fieldname_mod::fldname_cor_sol_mp;
  using ukca_fieldname_mod::fldname_ait_ins_mp;
  using ukca_fieldname_mod::fldname_acc_ins_mp;
  using ukca_fieldname_mod::fldname_cor_ins_mp;
  using ukca_fieldname_mod::fldname_sup_ins_mp;
  using ukca_fieldname_mod::fldname_passive_o3;
  using ukca_tracers_mod::all_tracers_names;
  using ukca_tracers_mod::n_tracers;
  using ukca_tracers_mod::l_tracer_req_available;
  V1<std::string> advt{advt_p, 1};
  const int n_mode_tracers = 50;
  const std::string routinename = "INIT_TRACER_REQ";
  [[maybe_unused]] int n_max = uninit_value<int>();
  [[maybe_unused]] int n = uninit_value<int>();
  [[maybe_unused]] A1<std::string> fld_names;
  [[maybe_unused]] A1<mode_tr_entry> mode_info(1, n_mode_tracers);
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int imode = uninit_value<int>();
  [[maybe_unused]] int icp = uninit_value<int>();
  [[maybe_unused]] lg l_required = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  error_code = 0;
  if ((error_message_p != nullptr)) (*error_message_p) = "";
  if ((error_routine_p != nullptr)) (*error_routine_p) = "";
  mode_info((1 + 0)) = mode_tr_entry{std::string(fldname_nuc_sol_n), mode_nuc_sol, 0};
  mode_info((1 + 1)) = mode_tr_entry{std::string(fldname_nuc_sol_su), mode_nuc_sol, cp_su};
  mode_info((1 + 2)) = mode_tr_entry{std::string(fldname_ait_sol_n), mode_ait_sol, 0};
  mode_info((1 + 3)) = mode_tr_entry{std::string(fldname_ait_sol_su), mode_ait_sol, cp_su};
  mode_info((1 + 4)) = mode_tr_entry{std::string(fldname_ait_sol_bc), mode_ait_sol, cp_bc};
  mode_info((1 + 5)) = mode_tr_entry{std::string(fldname_ait_sol_om), mode_ait_sol, cp_oc};
  mode_info((1 + 6)) = mode_tr_entry{std::string(fldname_acc_sol_n), mode_acc_sol, 0};
  mode_info((1 + 7)) = mode_tr_entry{std::string(fldname_acc_sol_su), mode_acc_sol, cp_su};
  mode_info((1 + 8)) = mode_tr_entry{std::string(fldname_acc_sol_bc), mode_acc_sol, cp_bc};
  mode_info((1 + 9)) = mode_tr_entry{std::string(fldname_acc_sol_om), mode_acc_sol, cp_oc};
  mode_info((1 + 10)) = mode_tr_entry{std::string(fldname_acc_sol_ss), mode_acc_sol, cp_cl};
  mode_info((1 + 11)) = mode_tr_entry{std::string(fldname_acc_sol_du), mode_acc_sol, cp_du};
  mode_info((1 + 12)) = mode_tr_entry{std::string(fldname_cor_sol_n), mode_cor_sol, 0};
  mode_info((1 + 13)) = mode_tr_entry{std::string(fldname_cor_sol_su), mode_cor_sol, cp_su};
  mode_info((1 + 14)) = mode_tr_entry{std::string(fldname_cor_sol_bc), mode_cor_sol, cp_bc};
  mode_info((1 + 15)) = mode_tr_entry{std::string(fldname_cor_sol_om), mode_cor_sol, cp_oc};
  mode_info((1 + 16)) = mode_tr_entry{std::string(fldname_cor_sol_ss), mode_cor_sol, cp_cl};
  mode_info((1 + 17)) = mode_tr_entry{std::string(fldname_cor_sol_du), mode_cor_sol, cp_du};
  mode_info((1 + 18)) = mode_tr_entry{std::string(fldname_ait_ins_n), mode_ait_insol, 0};
  mode_info((1 + 19)) = mode_tr_entry{std::string(fldname_ait_ins_bc), mode_ait_insol, cp_bc};
  mode_info((1 + 20)) = mode_tr_entry{std::string(fldname_ait_ins_om), mode_ait_insol, cp_oc};
  mode_info((1 + 21)) = mode_tr_entry{std::string(fldname_acc_ins_n), mode_acc_insol, 0};
  mode_info((1 + 22)) = mode_tr_entry{std::string(fldname_acc_ins_du), mode_acc_insol, cp_du};
  mode_info((1 + 23)) = mode_tr_entry{std::string(fldname_cor_ins_n), mode_cor_insol, 0};
  mode_info((1 + 24)) = mode_tr_entry{std::string(fldname_cor_ins_du), mode_cor_insol, cp_du};
  mode_info((1 + 25)) = mode_tr_entry{std::string(fldname_nuc_sol_om), mode_nuc_sol, cp_oc};
  mode_info((1 + 26)) = mode_tr_entry{std::string(fldname_ait_sol_ss), mode_ait_sol, cp_cl};
  mode_info((1 + 27)) = mode_tr_entry{std::string(fldname_nuc_sol_so), mode_nuc_sol, cp_so};
  mode_info((1 + 28)) = mode_tr_entry{std::string(fldname_ait_sol_so), mode_ait_sol, cp_so};
  mode_info((1 + 29)) = mode_tr_entry{std::string(fldname_acc_sol_so), mode_acc_sol, cp_so};
  mode_info((1 + 30)) = mode_tr_entry{std::string(fldname_cor_sol_so), mode_cor_sol, cp_so};
  mode_info((1 + 31)) = mode_tr_entry{std::string(fldname_nuc_sol_nh), mode_nuc_sol, cp_nh4};
  mode_info((1 + 32)) = mode_tr_entry{std::string(fldname_ait_sol_nh), mode_ait_sol, cp_nh4};
  mode_info((1 + 33)) = mode_tr_entry{std::string(fldname_acc_sol_nh), mode_acc_sol, cp_nh4};
  mode_info((1 + 34)) = mode_tr_entry{std::string(fldname_cor_sol_nh), mode_cor_sol, cp_nh4};
  mode_info((1 + 35)) = mode_tr_entry{std::string(fldname_nuc_sol_nt), mode_nuc_sol, cp_no3};
  mode_info((1 + 36)) = mode_tr_entry{std::string(fldname_ait_sol_nt), mode_ait_sol, cp_no3};
  mode_info((1 + 37)) = mode_tr_entry{std::string(fldname_acc_sol_nt), mode_acc_sol, cp_no3};
  mode_info((1 + 38)) = mode_tr_entry{std::string(fldname_cor_sol_nt), mode_cor_sol, cp_no3};
  mode_info((1 + 39)) = mode_tr_entry{std::string(fldname_acc_sol_nn), mode_acc_sol, cp_nn};
  mode_info((1 + 40)) = mode_tr_entry{std::string(fldname_cor_sol_nn), mode_cor_sol, cp_nn};
  mode_info((1 + 41)) = mode_tr_entry{std::string(fldname_sup_ins_n), mode_sup_insol, 0};
  mode_info((1 + 42)) = mode_tr_entry{std::string(fldname_sup_ins_du), mode_sup_insol, cp_du};
  mode_info((1 + 43)) = mode_tr_entry{std::string(fldname_ait_sol_mp), mode_ait_sol, cp_mp};
  mode_info((1 + 44)) = mode_tr_entry{std::string(fldname_acc_sol_mp), mode_acc_sol, cp_mp};
  mode_info((1 + 45)) = mode_tr_entry{std::string(fldname_cor_sol_mp), mode_cor_sol, cp_mp};
  mode_info((1 + 46)) = mode_tr_entry{std::string(fldname_ait_ins_mp), mode_ait_insol, cp_mp};
  mode_info((1 + 47)) = mode_tr_entry{std::string(fldname_acc_ins_mp), mode_acc_insol, cp_mp};
  mode_info((1 + 48)) = mode_tr_entry{std::string(fldname_cor_ins_mp), mode_cor_insol, cp_mp};
  mode_info((1 + 49)) = mode_tr_entry{std::string(fldname_sup_ins_mp), mode_sup_insol, cp_mp};
  if (l_tracer_req_available) clear_tracer_req();
  n_max = ((jpctr + n_mode_tracers) + 2);
  fld_names = A1<std::string>(1, n_max);
  n = jpctr;
  if ((jpctr > 0)) {
    for (int _i2 = 1; _i2 <= n; ++_i2)
      fld_names(_i2) = advt(_i2);
  }
  { const int _e3 = n_mode_tracers;
  for (i = 1; i <= _e3; ++i) {
    l_required = false;
    imode = mode_info(i).imode;
    icp = mode_info(i).icp;
    if ((imode <= nmodes)) {
      if (glomap_variables.mode(imode)) {
        if ((icp == 0)) {
          l_required = true;
        } else {
          if ((icp <= glomap_variables.ncp)) {
            if (glomap_variables.component(imode, icp)) l_required = true;
          }
        }
      }
    }
    if (l_required) {
      n = (n + 1);
      if ((n <= n_max)) fld_names(n) = mode_info(i).fieldname;
    }
  } }
  if ((config.l_ukca_strattrop || config.l_ukca_strat)) {
    n = (n + 1);
    if ((n <= n_max)) fld_names(n) = fldname_passive_o3;
  }
  if (config.l_ukca_ageair) {
    throw std::runtime_error("init_tracer_req: lines 337-338 not ported (not run in the BOMEX reference)");
  }
  if ((n > n_max)) {
    throw std::runtime_error("init_tracer_req: lines 343-349 not ported (not run in the BOMEX reference)");
  }
  all_tracers_names = A1<std::string>(1, n);
  for (int _i4 = all_tracers_names.lb(1); _i4 <= all_tracers_names.ub(1); ++_i4)
    all_tracers_names(_i4) = fld_names((_i4 - (all_tracers_names.lb(1)) + (1)));
  n_tracers = n;
  l_tracer_req_available = true;
  return;
}

// ukca_get_tracer_varlist (ukca_tracers_mod.f90 lines 366-409)
void ukca_get_tracer_varlist(V1<std::string>& varnames_ptr, int& error_code, std::string* error_message_p, std::string* error_routine_p) {
  using ukca_tracers_mod::all_tracers_names;
  using ukca_tracers_mod::l_tracer_req_available;
  const std::string routinename = "UKCA_GET_TRACER_VARLIST";
  error_code = 0;
  if ((error_message_p != nullptr)) (*error_message_p) = "";
  if ((error_routine_p != nullptr)) (*error_routine_p) = "";
  if ((!l_tracer_req_available)) {
    throw std::runtime_error("ukca_get_tracer_varlist: lines 397-402 not ported (not run in the BOMEX reference)");
  }
  varnames_ptr = all_tracers_names.view();
  return;
}

// clear_tracer_req (ukca_tracers_mod.f90 lines 702-726)
void clear_tracer_req() {
  throw std::runtime_error("clear_tracer_req: lines 719-724 not ported (not run in the BOMEX reference)");
}

// tracer_copy_in_3d (ukca_tracers_mod.f90 lines 509-611)
void tracer_copy_in_3d(int* error_code_ptr, A4<double>& tracer_data, int row_length, int rows, int model_levels, std::string* error_message_p, std::string* error_routine_p) {
  using ukca_tracers_mod::all_tracers;
  using ukca_tracers_mod::n_tracers;
  using ukca_tracers_mod::l_tracer_req_available;
  const std::string routinename = "TRACER_COPY_IN_3D";
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  (*error_code_ptr) = 0;
  if ((error_message_p != nullptr)) (*error_message_p) = "";
  if ((error_routine_p != nullptr)) (*error_routine_p) = "";
  if ((!l_tracer_req_available)) {
    throw std::runtime_error("tracer_copy_in_3d: lines 561-566 not ported (not run in the BOMEX reference)");
  }
  if ((tracer_data.size(4) != n_tracers)) {
    throw std::runtime_error("tracer_copy_in_3d: lines 571-577 not ported (not run in the BOMEX reference)");
  }
  if ((n_tracers > 0)) {
    if (((((((tracer_data.lb(1) > 1) || (tracer_data.ub(1) < row_length)) || (tracer_data.lb(2) > 1)) || (tracer_data.ub(2) < rows)) || (tracer_data.lb(3) > 1)) || (tracer_data.ub(3) < model_levels))) {
      throw std::runtime_error("tracer_copy_in_3d: lines 593-599 not ported (not run in the BOMEX reference)");
    }
    all_tracers = A4<double>(1, row_length, 1, rows, 1, model_levels, 1, n_tracers);
    for (int _i4 = all_tracers.lb(4); _i4 <= all_tracers.ub(4); ++_i4)
      for (int _i3 = all_tracers.lb(3); _i3 <= all_tracers.ub(3); ++_i3)
        for (int _i2 = all_tracers.lb(2); _i2 <= all_tracers.ub(2); ++_i2)
          for (int _i1 = all_tracers.lb(1); _i1 <= all_tracers.ub(1); ++_i1)
            all_tracers(_i1, _i2, _i3, _i4) = tracer_data((_i1 - (all_tracers.lb(1)) + (1)), (_i2 - (all_tracers.lb(2)) + (1)), (_i3 - (all_tracers.lb(3)) + (1)), (_i4 - (all_tracers.lb(4)) + (tracer_data.lb(4))));
  }
}

// tracer_copy_out_3d (ukca_tracers_mod.f90 lines 649-682)
void tracer_copy_out_3d(int row_length, int rows, int model_levels, A4<double>& tracer_data) {
  using ukca_tracers_mod::all_tracers;
  const std::string routinename = "TRACER_COPY_OUT_3D";
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  for (int _i4 = tracer_data.lb(4); _i4 <= tracer_data.ub(4); ++_i4)
    for (int _i3 = 1; _i3 <= model_levels; ++_i3)
      for (int _i2 = 1; _i2 <= rows; ++_i2)
        for (int _i1 = 1; _i1 <= row_length; ++_i1)
          tracer_data(_i1, _i2, _i3, _i4) = all_tracers((_i1 - (1) + (all_tracers.lb(1))), (_i2 - (1) + (all_tracers.lb(2))), (_i3 - (1) + (all_tracers.lb(3))), (_i4 - (tracer_data.lb(4)) + (all_tracers.lb(4))));
}

// tracer_dealloc (ukca_tracers_mod.f90 lines 686-698)
void tracer_dealloc() {
  using ukca_tracers_mod::all_tracers;
  if (all_tracers.allocated()) all_tracers = decltype(all_tracers)();
}

}  // namespace lfric::physics::uk
