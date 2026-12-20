// turb_type_mod (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/turb_type_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/turb_type_mod.hpp"

namespace lfric::physics::cm {

// turb_nullify (turb_type_mod.f90 lines 110-125)
void turb_nullify(turb_type& turb) {
  turb.w_var = decltype(turb.w_var){};
  turb.f_templ = decltype(turb.f_templ){};
  turb.f_q_tot = decltype(turb.f_q_tot){};
  turb.f_wind_u = decltype(turb.f_wind_u){};
  turb.f_wind_v = decltype(turb.f_wind_v){};
  turb.lengthscale = decltype(turb.lengthscale){};
  turb.par_radius_amp = decltype(turb.par_radius_amp){};
  turb.z_bl_top = decltype(turb.z_bl_top){};
  return;
}

// turb_list_make (turb_type_mod.f90 lines 135-253)
void turb_list_make(turb_type& turb) {
  using comorph_constants_mod::nx_full;
  using comorph_constants_mod::ny_full;
  using comorph_constants_mod::k_bot_conv;
  using comorph_constants_mod::k_top_init;
  using turb_type_mod::n_turb;
  using turb_type_mod::i_w_var;
  using turb_type_mod::i_f_templ;
  using turb_type_mod::i_f_q_tot;
  using turb_type_mod::i_f_wind_u;
  using turb_type_mod::i_f_wind_v;
  const std::string routinename = "TURB_LIST_MAKE";
  [[maybe_unused]] A1<int> lb(1, 3);
  [[maybe_unused]] A1<int> ub(1, 3);
  [[maybe_unused]] int i_turb = uninit_value<int>();
  turb.list = A1<fields_list_type>(1, n_turb);
  turb.list(i_w_var).pt = turb.w_var.view();
  turb.list(i_f_templ).pt = turb.f_templ.view();
  turb.list(i_f_q_tot).pt = turb.f_q_tot.view();
  turb.list(i_f_wind_u).pt = turb.f_wind_u.view();
  turb.list(i_f_wind_v).pt = turb.f_wind_v.view();
  { const int _e1 = n_turb;
  for (i_turb = 1; i_turb <= _e1; ++i_turb) {
    if ((!(turb.list(i_turb).pt.p != nullptr))) {
      throw std::runtime_error("turb_list_make: lines 171-175 not ported (not run in the BOMEX reference)");
    } else {
      for (int _i2 = 1; _i2 <= 3; ++_i2)
        lb(_i2) = turb.list(i_turb).pt.lb(_i2 - (1) + 1);
      for (int _i3 = 1; _i3 <= 3; ++_i3)
        ub(_i3) = turb.list(i_turb).pt.ub(_i3 - (1) + 1);
      if ((!(((((((lb(1) <= 1) && (ub(1) >= nx_full)) && (lb(2) <= 1)) && (ub(2) >= ny_full)) && (lb(3) <= k_bot_conv)) && (ub(3) >= (k_top_init + 1)))))) {
        throw std::runtime_error("turb_list_make: lines 185-188 not ported (not run in the BOMEX reference)");
      }
    }
  } }
  if ((!(turb.lengthscale.p != nullptr))) {
    throw std::runtime_error("turb_list_make: lines 195-199 not ported (not run in the BOMEX reference)");
  } else {
    for (int _i4 = 1; _i4 <= 3; ++_i4)
      lb(_i4) = turb.lengthscale.lb(_i4 - (1) + 1);
    for (int _i5 = 1; _i5 <= 3; ++_i5)
      ub(_i5) = turb.lengthscale.ub(_i5 - (1) + 1);
    if ((!(((((((lb(1) <= 1) && (ub(1) >= nx_full)) && (lb(2) <= 1)) && (ub(2) >= ny_full)) && (lb(3) <= k_bot_conv)) && (ub(3) >= k_top_init))))) {
      throw std::runtime_error("turb_list_make: lines 206-209 not ported (not run in the BOMEX reference)");
    }
  }
  if ((!(turb.par_radius_amp.p != nullptr))) {
    throw std::runtime_error("turb_list_make: lines 215-219 not ported (not run in the BOMEX reference)");
  } else {
    for (int _i6 = 1; _i6 <= 2; ++_i6)
      lb(_i6) = turb.par_radius_amp.lb(_i6 - (1) + 1);
    for (int _i7 = 1; _i7 <= 2; ++_i7)
      ub(_i7) = turb.par_radius_amp.ub(_i7 - (1) + 1);
    if ((!(((((lb(1) <= 1) && (ub(1) >= nx_full)) && (lb(2) <= 1)) && (ub(2) >= ny_full))))) {
      throw std::runtime_error("turb_list_make: lines 225-228 not ported (not run in the BOMEX reference)");
    }
  }
  if ((!(turb.z_bl_top.p != nullptr))) {
    throw std::runtime_error("turb_list_make: lines 234-238 not ported (not run in the BOMEX reference)");
  } else {
    for (int _i8 = 1; _i8 <= 2; ++_i8)
      lb(_i8) = turb.z_bl_top.lb(_i8 - (1) + 1);
    for (int _i9 = 1; _i9 <= 2; ++_i9)
      ub(_i9) = turb.z_bl_top.ub(_i9 - (1) + 1);
    if ((!(((((lb(1) <= 1) && (ub(1) >= nx_full)) && (lb(2) <= 1)) && (ub(2) >= ny_full))))) {
      throw std::runtime_error("turb_list_make: lines 244-247 not ported (not run in the BOMEX reference)");
    }
  }
  return;
}

// turb_check_bad_values (turb_type_mod.f90 lines 282-324)
void turb_check_bad_values(turb_type& turb, std::string where_string) {
  std::string field_name;
  [[maybe_unused]] A1<int> lb(1, 3);
  [[maybe_unused]] A1<int> ub(1, 3);
  [[maybe_unused]] int i_turb = uninit_value<int>();
  throw std::runtime_error("turb_check_bad_values: lines 305-323 not ported (not run in the BOMEX reference)");
}

// turb_check_consistent (turb_type_mod.f90 lines 330-458)
void turb_check_consistent(turb_type& turb) {
  const int str_len = 500;
  const std::string routinename = "TURB_CHECK_CONSISTENT";
  [[maybe_unused]] double w_pert = uninit_value<double>();
  std::string bad_values;
  std::string current_bad;
  std::string i_str;
  std::string j_str;
  std::string k_str;
  std::string val_str;
  [[maybe_unused]] int n = uninit_value<int>();
  [[maybe_unused]] int dn = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  throw std::runtime_error("turb_check_consistent: lines 373-457 not ported (not run in the BOMEX reference)");
}

// turb_list_clear (turb_type_mod.f90 lines 259-276)
void turb_list_clear(turb_type& turb) {
  using turb_type_mod::n_turb;
  [[maybe_unused]] int i_turb = uninit_value<int>();
  { const int _e1 = n_turb;
  for (i_turb = 1; i_turb <= _e1; ++i_turb) {
    turb.list(i_turb).pt = decltype(turb.list(i_turb).pt){};
  } }
  turb.list = decltype(turb.list)();
  return;
}

}  // namespace lfric::physics::cm
