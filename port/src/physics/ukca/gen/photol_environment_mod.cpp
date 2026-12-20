// photol_environment_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/photol_environment_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/photol_environment_mod.hpp"
#include "physics/ukca/modules/photol_config_specification_mod.hpp"
#include "physics/ukca/modules/photol_fieldname_mod.hpp"
#include "physics/um/modules/umprintmgr.hpp"
#include "physics/ukca/gen/umprintmgr.hpp"

namespace lfric::physics::uk {

// photol_get_environ_varlist (photol_environment_mod.f90 lines 440-548)
void photol_get_environ_varlist(int& errcode, V1<std::string>* varnames_scalar_real_ptr_p, V1<std::string>* varnames_flat_integer_ptr_p, V1<std::string>* varnames_flat_real_ptr_p, V1<std::string>* varnames_fullht_real_ptr_p, V1<std::string>* varnames_fullht0_real_ptr_p, V1<std::string>* varnames_fullhtphot_real_ptr_p, std::string* error_message_p, std::string* error_routine_p) {
  using photol_environment_mod::l_photol_environ_req_available;
  using photol_environment_mod::group_scalar_real;
  using photol_environment_mod::group_flat_integer;
  using photol_environment_mod::group_flat_real;
  using photol_environment_mod::group_fullht_real;
  using photol_environment_mod::group_fullht0_real;
  using photol_environment_mod::group_fullhtphot_real;
  using photol_environment_mod::environ_fldnames_scalar_real;
  using photol_environment_mod::environ_fldnames_flat_integer;
  using photol_environment_mod::environ_fldnames_flat_real;
  using photol_environment_mod::environ_fldnames_fullht_real;
  using photol_environment_mod::environ_fldnames_fullht0_real;
  using photol_environment_mod::environ_fldnames_fullhtphot_real;
  V1<std::string>& varnames_scalar_real_ptr = cm_opt(varnames_scalar_real_ptr_p);
  V1<std::string>& varnames_flat_integer_ptr = cm_opt(varnames_flat_integer_ptr_p);
  V1<std::string>& varnames_flat_real_ptr = cm_opt(varnames_flat_real_ptr_p);
  V1<std::string>& varnames_fullht_real_ptr = cm_opt(varnames_fullht_real_ptr_p);
  V1<std::string>& varnames_fullht0_real_ptr = cm_opt(varnames_fullht0_real_ptr_p);
  V1<std::string>& varnames_fullhtphot_real_ptr = cm_opt(varnames_fullhtphot_real_ptr_p);
  const std::string routinename = "PHOTOL_GET_ENVIRON_VARLIST";
  [[maybe_unused]] int* error_code_ptr = nullptr;
  std::string err_msg;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  error_code_ptr = &errcode;
  (*error_code_ptr) = 0;
  err_msg = "";
  if ((error_message_p != nullptr)) (*error_message_p) = "";
  if ((error_routine_p != nullptr)) (*error_routine_p) = "";
  if ((!l_photol_environ_req_available)) {
    throw std::runtime_error("photol_get_environ_varlist: lines 491-498 not ported (not run in the BOMEX reference)");
  }
  if ((varnames_scalar_real_ptr_p != nullptr)) {
    if ((!environ_fldnames_scalar_real.allocated())) {
      set_fldgroup_varlist(group_scalar_real, environ_fldnames_scalar_real);
    }
    varnames_scalar_real_ptr = environ_fldnames_scalar_real.view();
  }
  if ((varnames_flat_integer_ptr_p != nullptr)) {
    if ((!environ_fldnames_flat_integer.allocated())) {
      set_fldgroup_varlist(group_flat_integer, environ_fldnames_flat_integer);
    }
    varnames_flat_integer_ptr = environ_fldnames_flat_integer.view();
  }
  if ((varnames_flat_real_ptr_p != nullptr)) {
    if ((!environ_fldnames_flat_real.allocated())) {
      set_fldgroup_varlist(group_flat_real, environ_fldnames_flat_real);
    }
    varnames_flat_real_ptr = environ_fldnames_flat_real.view();
  }
  if ((varnames_fullht_real_ptr_p != nullptr)) {
    if ((!environ_fldnames_fullht_real.allocated())) {
      set_fldgroup_varlist(group_fullht_real, environ_fldnames_fullht_real);
    }
    varnames_fullht_real_ptr = environ_fldnames_fullht_real.view();
  }
  if ((varnames_fullht0_real_ptr_p != nullptr)) {
    if ((!environ_fldnames_fullht0_real.allocated())) {
      set_fldgroup_varlist(group_fullht0_real, environ_fldnames_fullht0_real);
    }
    varnames_fullht0_real_ptr = environ_fldnames_fullht0_real.view();
  }
  if ((varnames_fullhtphot_real_ptr_p != nullptr)) {
    if ((!environ_fldnames_fullhtphot_real.allocated())) {
      set_fldgroup_varlist(group_fullhtphot_real, environ_fldnames_fullhtphot_real);
    }
    varnames_fullhtphot_real_ptr = environ_fldnames_fullhtphot_real.view();
  }
  return;
}

// photol_init_environ_req (photol_environment_mod.f90 lines 182-434)
void photol_init_environ_req(int* error_code_ptr, std::string* error_message_p, std::string* error_routine_p) {
  using photol_config_specification_mod::photol_config;
  using photol_config_specification_mod::i_scheme_nophot;
  using photol_config_specification_mod::i_scheme_phot2d;
  using photol_config_specification_mod::i_scheme_fastjx;
  using photol_fieldname_mod::fldname_aod_sulph_aitk;
  using photol_fieldname_mod::fldname_aod_sulph_accum;
  using photol_fieldname_mod::fldname_area_cloud_fraction;
  using photol_fieldname_mod::fldname_conv_cloud_base;
  using photol_fieldname_mod::fldname_conv_cloud_top;
  using photol_fieldname_mod::fldname_conv_cloud_amount;  // hand
  using photol_fieldname_mod::fldname_conv_cloud_lwp;  // hand
  using photol_fieldname_mod::fldname_cos_latitude;
  using photol_fieldname_mod::fldname_equation_of_time;
  using photol_fieldname_mod::fldname_land_fraction;
  using photol_fieldname_mod::fldname_longitude;
  using photol_fieldname_mod::fldname_ozone_mmr;
  using photol_fieldname_mod::fldname_p_layer_boundaries;
  using photol_fieldname_mod::fldname_p_theta_levels;
  using photol_fieldname_mod::fldname_qcf;
  using photol_fieldname_mod::fldname_qcl;
  using photol_fieldname_mod::fldname_r_rho_levels;
  using photol_fieldname_mod::fldname_r_theta_levels;
  using photol_fieldname_mod::fldname_sec_since_midnight;
  using photol_fieldname_mod::fldname_sin_declination;
  using photol_fieldname_mod::fldname_sin_latitude;
  using photol_fieldname_mod::fldname_so4_aitken;
  using photol_fieldname_mod::fldname_so4_accum;
  using photol_fieldname_mod::fldname_surf_albedo;
  using photol_fieldname_mod::fldname_t_theta_levels;
  using photol_fieldname_mod::fldname_tan_latitude;
  using photol_environment_mod::l_photol_environ_req_available;
  using photol_environment_mod::n_max_fields;
  using photol_environment_mod::n_fields;
  using photol_environment_mod::group_undefined;
  using photol_environment_mod::group_scalar_real;
  using photol_environment_mod::group_flat_integer;
  using photol_environment_mod::group_flat_real;
  using photol_environment_mod::group_fullht_real;
  using photol_environment_mod::group_fullht0_real;
  using photol_environment_mod::photol_env_fields;
  const std::string routinename = "PHOTOL_INIT_ENVIRON_REQ";
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  (*error_code_ptr) = 0;
  if ((error_message_p != nullptr)) (*error_message_p) = "";
  if ((error_routine_p != nullptr)) (*error_routine_p) = "";
  if (l_photol_environ_req_available) photol_clear_environ_req();
  n_fields = 0;
  for (int _i1 = 1; _i1 <= (30); ++_i1)
    photol_env_fields(_i1).env_fieldname = "empty";
  for (int _i2 = 1; _i2 <= (30); ++_i2)
    photol_env_fields(_i2).fld_group_type = group_undefined;
  if ((photol_config.i_photol_scheme == i_scheme_nophot)) {
    throw std::runtime_error("photol_init_environ_req: lines 221-225 not ported (not run in the BOMEX reference)");
  }
  if ((n_fields <= n_max_fields)) {
    register_env_field(n_fields, std::string(fldname_sin_declination), group_scalar_real);
  }
  if ((n_fields <= n_max_fields)) {
    register_env_field(n_fields, std::string(fldname_sin_latitude), group_flat_real);
  }
  if ((n_fields <= n_max_fields)) {
    register_env_field(n_fields, std::string(fldname_tan_latitude), group_flat_real);
  }
  if (((n_fields <= n_max_fields) && photol_config.l_environ_jo2)) {
    throw std::runtime_error("photol_init_environ_req: lines 250-251 not ported (not run in the BOMEX reference)");
  }
  if (((n_fields <= n_max_fields) && photol_config.l_environ_jo2b)) {
    throw std::runtime_error("photol_init_environ_req: lines 255-256 not ported (not run in the BOMEX reference)");
  }
  if ((photol_config.i_photol_scheme == i_scheme_phot2d)) {
    throw std::runtime_error("photol_init_environ_req: lines 262-265 not ported (not run in the BOMEX reference)");
  }
  if (photol_config.l_strat_chem) {
    if ((n_fields <= n_max_fields)) {
      register_env_field(n_fields, std::string(fldname_equation_of_time), group_scalar_real);
    }
    if ((n_fields <= n_max_fields)) {
      register_env_field(n_fields, std::string(fldname_sec_since_midnight), group_scalar_real);
    }
    if ((n_fields <= n_max_fields)) {
      register_env_field(n_fields, std::string(fldname_cos_latitude), group_flat_real);
    }
  }
  if ((photol_config.i_photol_scheme == i_scheme_fastjx)) {
    if ((n_fields <= n_max_fields)) {
      register_env_field(n_fields, std::string(fldname_conv_cloud_base), group_flat_integer);
    }
    if ((n_fields <= n_max_fields)) {
      register_env_field(n_fields, std::string(fldname_conv_cloud_top), group_flat_integer);
    }
    if ((n_fields <= n_max_fields)) {
      register_env_field(n_fields, std::string(fldname_land_fraction), group_flat_real);
    }
    if ((n_fields <= n_max_fields)) {
      register_env_field(n_fields, std::string(fldname_surf_albedo), group_flat_real);
    }
    if ((n_fields <= n_max_fields)) {
      register_env_field(n_fields, std::string(fldname_aod_sulph_accum), group_fullht_real);
    }
    if ((n_fields <= n_max_fields)) {
      register_env_field(n_fields, std::string(fldname_aod_sulph_aitk), group_fullht_real);
    }
    if ((n_fields <= n_max_fields)) {
      register_env_field(n_fields, std::string(fldname_area_cloud_fraction), group_fullht_real);
    }
    if ((n_fields <= n_max_fields)) {
      register_env_field(n_fields, std::string(fldname_qcf), group_fullht_real);
    }
    if ((n_fields <= n_max_fields)) {
      register_env_field(n_fields, std::string(fldname_qcl), group_fullht_real);
    }
    if ((n_fields <= n_max_fields)) {
      register_env_field(n_fields, std::string(fldname_r_rho_levels), group_fullht_real);
    }
    if ((n_fields <= n_max_fields)) {
      register_env_field(n_fields, std::string(fldname_so4_accum), group_fullht_real);
    }
    if ((n_fields <= n_max_fields)) {
      register_env_field(n_fields, std::string(fldname_so4_aitken), group_fullht_real);
    }
    if ((!photol_config.l_cloud_pc2)) {  // hand: lines 351-359 (the convective cloud fields, when PC2 is not the cloud scheme)
      if ((n_fields <= n_max_fields)) {
        register_env_field(n_fields, std::string(fldname_conv_cloud_amount), group_fullht_real);
      }
      if ((n_fields <= n_max_fields)) {
        register_env_field(n_fields, std::string(fldname_conv_cloud_lwp), group_flat_real);
      }
    }
  }
  if (((photol_config.i_photol_scheme == i_scheme_fastjx) || photol_config.l_strat_chem)) {
    if (((n_fields <= n_max_fields) && photol_config.l_environ_ztop)) {
      throw std::runtime_error("photol_init_environ_req: lines 369-369 not ported (not run in the BOMEX reference)");
    }
    if ((n_fields <= n_max_fields)) {
      register_env_field(n_fields, std::string(fldname_longitude), group_flat_real);
    }
    if ((n_fields <= n_max_fields)) {
      register_env_field(n_fields, std::string(fldname_ozone_mmr), group_fullht_real);
    }
    if ((n_fields <= n_max_fields)) {
      register_env_field(n_fields, std::string(fldname_t_theta_levels), group_fullht_real);
    }
    if ((n_fields <= n_max_fields)) {
      register_env_field(n_fields, std::string(fldname_p_layer_boundaries), group_fullht0_real);
    }
  }
  if (((photol_config.i_photol_scheme == i_scheme_fastjx) || ((photol_config.l_strat_chem && (!photol_config.l_environ_ztop))))) {
    if ((n_fields <= n_max_fields)) {
      register_env_field(n_fields, std::string(fldname_r_theta_levels), group_fullht0_real);
    }
  }
  if ((((photol_config.i_photol_scheme == i_scheme_fastjx) || (photol_config.i_photol_scheme == i_scheme_phot2d)) || photol_config.l_strat_chem)) {
    if ((n_fields <= n_max_fields)) {
      register_env_field(n_fields, std::string(fldname_p_theta_levels), group_fullht_real);
    }
  }
  if ((n_fields > n_max_fields)) {
    throw std::runtime_error("photol_init_environ_req: lines 414-421 not ported (not run in the BOMEX reference)");
  }
  l_photol_environ_req_available = true;
  photol_print_environ_list();
  return;
}

// set_fldgroup_varlist (photol_environment_mod.f90 lines 642-667)
void set_fldgroup_varlist(int fld_group, A1<std::string>& fldnames) {
  using photol_environment_mod::n_fields;
  using photol_environment_mod::photol_env_fields;
  [[maybe_unused]] int n = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] A1<lg> mask;
  n = 0;
  mask = A1<lg>(1, n_fields);
  for (int _i1 = mask.lb(1); _i1 <= mask.ub(1); ++_i1)
    mask(_i1) = ((photol_env_fields((_i1 - (mask.lb(1)) + (1))).fld_group_type == fld_group));
  n = [&]() { int _sum3 = 0; for (int _i2 = mask.lb(1); _i2 <= mask.ub(1); ++_i2)  if (mask(_i2)) ++_sum3; return _sum3; }();
  fldnames = A1<std::string>(1, n);
  mask = decltype(mask)();
  i = 0;
  { const int _e4 = n_fields;
  for (n = 1; n <= _e4; ++n) {
    if ((photol_env_fields(n).fld_group_type == fld_group)) {
      i = (i + 1);
      fldnames(i) = photol_env_fields(n).env_fieldname;
    }
  } }
  return;
}

// photol_clear_environ_req (photol_environment_mod.f90 lines 591-617)
void photol_clear_environ_req() {
  throw std::runtime_error("photol_clear_environ_req: lines 595-616 not ported (not run in the BOMEX reference)");
}

// register_env_field (photol_environment_mod.f90 lines 622-637)
void register_env_field(int& n, std::string fieldname, int field_group) {
  using photol_environment_mod::n_max_fields;
  using photol_environment_mod::photol_env_fields;
  n = (n + 1);
  if ((n <= n_max_fields)) {
    photol_env_fields(n).env_fieldname = fieldname;
    photol_env_fields(n).fld_group_type = field_group;
  }
  return;
}

// photol_print_environ_list (photol_environment_mod.f90 lines 554-586)
void photol_print_environ_list() {
  using umprintmgr::ummessage;
  using photol_environment_mod::l_photol_environ_req_available;
  using photol_environment_mod::n_fields;
  A1<std::string> cgroup_type = mk1<std::string>(1, {std::string("scalar_real    "), std::string("flat_integer   "), std::string("flat_real      "), std::string("fullht_real    "), std::string("fullht0_real   "), std::string("fullhtphot_real")});
  const std::string routinename = "PHOTOL_PRINT_ENVIRON_LIST";
  [[maybe_unused]] int i = uninit_value<int>();
  if ((!l_photol_environ_req_available)) return;
  umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string(routinename)), nullptr, nullptr, nullptr, nullptr);
  umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string(routinename)), nullptr, nullptr, nullptr, nullptr);
  { const int _e1 = n_fields;
  for (i = 1; i <= _e1; ++i) {
    umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string(routinename)), nullptr, nullptr, nullptr, nullptr);
  } }
  umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string(routinename)), nullptr, nullptr, nullptr, nullptr);
  return;
}

}  // namespace lfric::physics::uk
