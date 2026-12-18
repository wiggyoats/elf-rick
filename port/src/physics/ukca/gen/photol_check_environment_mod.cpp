// photol_check_environment_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/photol_check_environment_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/photol_environment_mod.hpp"

namespace lfric::physics::uk {

// check_envgroup_scalar_real (photol_check_environment_mod.f90 lines 150-203)
void check_envgroup_scalar_real(V1<double> flds_in_v, std::string group_name, int* error_code_ptr, lg& l_fields_this_group, std::string* error_message_p, std::string* error_routine_p) {
  using photol_environment_mod::environ_fldnames_scalar_real;
  V1<double> flds_in = rebase(flds_in_v, 1);
  const std::string routinename = "CHK_ENVGROUP_SCALAR_REAL";
  std::string err_msg;
  [[maybe_unused]] int n_flds_in = uninit_value<int>();
  [[maybe_unused]] int n_flds_req = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  (*error_code_ptr) = 0;
  if ((error_message_p != nullptr)) (*error_message_p) = "";
  if ((error_routine_p != nullptr)) (*error_routine_p) = "";
  if (((!environ_fldnames_scalar_real.allocated()) || (environ_fldnames_scalar_real.size() == 0))) {
    throw std::runtime_error("check_envgroup_scalar_real: lines 180-183 not ported (not run in the BOMEX reference)");
  }
  n_flds_in = flds_in.size();
  n_flds_req = environ_fldnames_scalar_real.size();
  if ((n_flds_in != n_flds_req)) {
    throw std::runtime_error("check_envgroup_scalar_real: lines 190-194 not ported (not run in the BOMEX reference)");
  } else {
    l_fields_this_group = true;
  }
  return;
}

// check_envgroup_flat_integer (photol_check_environment_mod.f90 lines 207-274)
void check_envgroup_flat_integer(V3<int> flds_in_v, std::string group_name, int dim_x, int dim_y, int* error_code_ptr, lg& l_fields_this_group, std::string* error_message_p, std::string* error_routine_p) {
  using photol_environment_mod::environ_fldnames_flat_integer;
  V3<int> flds_in = rebase(flds_in_v, 1, 1, 1);
  const std::string routinename = "CHK_ENVGROUP_FLAT_INTEGER";
  std::string err_msg;
  [[maybe_unused]] int n_flds_in = uninit_value<int>();
  [[maybe_unused]] int n_flds_req = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  (*error_code_ptr) = 0;
  err_msg = "";
  if ((error_message_p != nullptr)) (*error_message_p) = "";
  if ((error_routine_p != nullptr)) (*error_routine_p) = "";
  if (((!environ_fldnames_flat_integer.allocated()) || (environ_fldnames_flat_integer.size() == 0))) {
    throw std::runtime_error("check_envgroup_flat_integer: lines 240-243 not ported (not run in the BOMEX reference)");
  }
  n_flds_in = flds_in.size(3);
  n_flds_req = environ_fldnames_flat_integer.size();
  if ((n_flds_in != n_flds_req)) {
    throw std::runtime_error("check_envgroup_flat_integer: lines 250-257 not ported (not run in the BOMEX reference)");
  } else {
    l_fields_this_group = true;
  }
  if (((flds_in.size(1) != dim_x) || (flds_in.size(2) != dim_y))) {
    throw std::runtime_error("check_envgroup_flat_integer: lines 264-269 not ported (not run in the BOMEX reference)");
  }
  return;
}

// check_envgroup_flat_real (photol_check_environment_mod.f90 lines 278-345)
void check_envgroup_flat_real(V3<double> flds_in_v, std::string group_name, int dim_x, int dim_y, int* error_code_ptr, lg& l_fields_this_group, std::string* error_message_p, std::string* error_routine_p) {
  using photol_environment_mod::environ_fldnames_flat_real;
  V3<double> flds_in = rebase(flds_in_v, 1, 1, 1);
  const std::string routinename = "CHK_ENVGROUP_FLAT_REAL";
  std::string err_msg;
  [[maybe_unused]] int n_flds_in = uninit_value<int>();
  [[maybe_unused]] int n_flds_req = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  (*error_code_ptr) = 0;
  err_msg = "";
  if ((error_message_p != nullptr)) (*error_message_p) = "";
  if ((error_routine_p != nullptr)) (*error_routine_p) = "";
  if (((!environ_fldnames_flat_real.allocated()) || (environ_fldnames_flat_real.size() == 0))) {
    throw std::runtime_error("check_envgroup_flat_real: lines 310-313 not ported (not run in the BOMEX reference)");
  }
  n_flds_in = flds_in.size(3);
  n_flds_req = environ_fldnames_flat_real.size();
  if ((n_flds_in != n_flds_req)) {
    throw std::runtime_error("check_envgroup_flat_real: lines 320-327 not ported (not run in the BOMEX reference)");
  } else {
    l_fields_this_group = true;
  }
  if (((flds_in.size(1) != dim_x) || (flds_in.size(2) != dim_y))) {
    throw std::runtime_error("check_envgroup_flat_real: lines 334-339 not ported (not run in the BOMEX reference)");
  }
  return;
}

// check_envgroup_fullht_real (photol_check_environment_mod.f90 lines 349-440)
void check_envgroup_fullht_real(V4<double> flds_in_v, std::string group_name, int dim_x, int dim_y, int dim_z, int* error_code_ptr, lg& l_fields_this_group, std::string* error_message_p, std::string* error_routine_p) {
  using photol_environment_mod::environ_fldnames_fullht_real;
  using photol_environment_mod::environ_fldnames_fullht0_real;
  V4<double> flds_in = rebase(flds_in_v, 1, 1, 1, 1);
  const std::string routinename = "CHK_ENVGROUP_FULLHT_REAL";
  std::string err_msg;
  [[maybe_unused]] int n_flds_in = uninit_value<int>();
  [[maybe_unused]] int n_flds_req = uninit_value<int>();
  [[maybe_unused]] int zdim = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  (*error_code_ptr) = 0;
  err_msg = "";
  if ((error_message_p != nullptr)) (*error_message_p) = "";
  if ((error_routine_p != nullptr)) (*error_routine_p) = "";
  if (((((fstreq(std::string(group_name), std::string("fullht_real"))) && (((!environ_fldnames_fullht_real.allocated()) || (environ_fldnames_fullht_real.size() == 0))))) || (((fstreq(std::string(group_name), std::string("fullht0_real"))) && (((!environ_fldnames_fullht0_real.allocated()) || (environ_fldnames_fullht0_real.size() == 0))))))) {
    throw std::runtime_error("check_envgroup_fullht_real: lines 387-390 not ported (not run in the BOMEX reference)");
  }
  n_flds_in = flds_in.size(4);
  if ((fstreq(std::string(group_name), std::string("fullht_real")))) {
    n_flds_req = environ_fldnames_fullht_real.size();
    zdim = dim_z;
  } else if ((fstreq(std::string(group_name), std::string("fullht0_real")))) {
    n_flds_req = environ_fldnames_fullht0_real.size();
    zdim = (dim_z + 1);
  } else {
    throw std::runtime_error("check_envgroup_fullht_real: lines 405-412 not ported (not run in the BOMEX reference)");
  }
  if ((n_flds_in != n_flds_req)) {
    throw std::runtime_error("check_envgroup_fullht_real: lines 415-422 not ported (not run in the BOMEX reference)");
  } else {
    l_fields_this_group = true;
  }
  if ((((flds_in.size(1) != dim_x) || (flds_in.size(2) != dim_y)) || (flds_in.size(3) != zdim))) {
    throw std::runtime_error("check_envgroup_fullht_real: lines 430-435 not ported (not run in the BOMEX reference)");
  }
  return;
}

// check_envgroup_fullhtphot_real (photol_check_environment_mod.f90 lines 444-516)
void check_envgroup_fullhtphot_real(V5<double> flds_in_v, std::string group_name, int dim_x, int dim_y, int dim_z, int jppj, int* error_code_ptr, lg& l_fields_this_group, std::string* error_message_p, std::string* error_routine_p) {
  V5<double> flds_in = rebase(flds_in_v, 1, 1, 1, 1, 1);
  const std::string routinename = "CHK_ENVGROUP_FULLHTPHOT_REAL";
  std::string err_msg;
  [[maybe_unused]] int n_flds_in = uninit_value<int>();
  [[maybe_unused]] int n_flds_req = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  throw std::runtime_error("check_envgroup_fullhtphot_real: lines 468-515 not ported (not run in the BOMEX reference)");
}

// check_env_fields_list (photol_check_environment_mod.f90 lines 96-146)
void check_env_fields_list(V1<std::string> envfield_names_in_v, int* error_code_ptr, std::string* error_message_p, std::string* error_routine_p) {
  using photol_environment_mod::n_fields;
  using photol_environment_mod::photol_env_fields;
  V1<std::string> envfield_names_in = rebase(envfield_names_in_v, 1);
  const std::string routinename = "CHK_ENV_FIELDS_LIST";
  std::string err_msg;
  [[maybe_unused]] int n = uninit_value<int>();
  [[maybe_unused]] int n_missing = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  (*error_code_ptr) = 0;
  err_msg = "";
  if ((error_message_p != nullptr)) (*error_message_p) = "";
  if ((error_routine_p != nullptr)) (*error_routine_p) = "";
  n_missing = 0;
  { const int _e1 = n_fields;
  for (n = 1; n <= _e1; ++n) {
    if ([&]() { for (int _i2 = envfield_names_in.lb(1); _i2 <= envfield_names_in.ub(1); ++_i2) if ((fstreq(std::string(envfield_names_in(_i2)), std::string(photol_env_fields(n).env_fieldname)))) return true; return false; }()) {
    } else {
      throw std::runtime_error("check_env_fields_list: lines 129-132 not ported (not run in the BOMEX reference)");
    }
  } }
  if ((((*error_code_ptr) != 0) || (n_missing > 0))) {
    throw std::runtime_error("check_env_fields_list: lines 137-140 not ported (not run in the BOMEX reference)");
  }
  return;
}

}  // namespace lfric::physics::uk
