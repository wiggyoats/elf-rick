// photol_step_control (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/photol_step_control.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/photol_fieldname_mod.hpp"
#include "physics/ukca/modules/photol_environment_mod.hpp"
#include "physics/ukca/modules/ukca_error_mod.hpp"
#include "physics/ukca/modules/photol_step_control_mod.hpp"
#include "physics/ukca/gen/photol_check_environment_mod.hpp"
#include "physics/ukca/gen/photol_ctl_mod.hpp"

namespace lfric::physics::uk {

// photol_step_control (photol_step_control.f90 lines 156-611)
void photol_step_control(int* current_time_p, int x_dim, int y_dim, int z_dim, int jppj, V2<std::string>& ratj_data, V1<std::string>& ratj_varnames, int& error_code, A4<double>& photol_rates, V1<std::string>* envfield_names_in_p, V1<double>* envgroup_scalar_real_p, V3<int>* envgroup_flat_integer_p, V3<double>* envgroup_flat_real_p, V4<double>* envgroup_fullht_real_p, V4<double>* envgroup_fullht0_real_p, V5<double>* envgroup_fullhtphot_real_p, std::string* error_message_p, std::string* error_routine_p) {
  using photol_fieldname_mod::fldname_aod_sulph_aitk;
  using photol_fieldname_mod::fldname_aod_sulph_accum;
  using photol_fieldname_mod::fldname_area_cloud_fraction;
  using photol_fieldname_mod::fldname_conv_cloud_amount;
  using photol_fieldname_mod::fldname_conv_cloud_base;
  using photol_fieldname_mod::fldname_conv_cloud_lwp;
  using photol_fieldname_mod::fldname_conv_cloud_top;
  using photol_fieldname_mod::fldname_cos_latitude;
  using photol_fieldname_mod::fldname_equation_of_time;
  using photol_fieldname_mod::fldname_land_fraction;
  using photol_fieldname_mod::fldname_longitude;
  using photol_fieldname_mod::fldname_ozone_mmr;
  using photol_fieldname_mod::fldname_p_layer_boundaries;
  using photol_fieldname_mod::fldname_p_theta_levels;
  using photol_fieldname_mod::fldname_qcf;
  using photol_fieldname_mod::fldname_qcl;
  using photol_fieldname_mod::fldname_rad_ctl_jo2;
  using photol_fieldname_mod::fldname_rad_ctl_jo2b;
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
  using photol_fieldname_mod::fldname_z_top_of_model;
  using photol_environment_mod::l_photol_environ_req_available;
  using photol_environment_mod::environ_fldnames_scalar_real;
  using photol_environment_mod::environ_fldnames_flat_integer;
  using photol_environment_mod::environ_fldnames_flat_real;
  using photol_environment_mod::environ_fldnames_fullht_real;
  using photol_environment_mod::environ_fldnames_fullht0_real;
  using ukca_error_mod::errcode_env_field_mismatch;
  using photol_step_control_mod::seconds_since_midnight;
  using photol_step_control_mod::sin_declination;
  using photol_step_control_mod::equation_of_time;
  using photol_step_control_mod::z_top_of_model;
  using photol_step_control_mod::conv_cloud_base;
  using photol_step_control_mod::conv_cloud_top;
  using photol_step_control_mod::conv_cloud_lwp;
  using photol_step_control_mod::surf_albedo;
  using photol_step_control_mod::land_fraction;
  using photol_step_control_mod::longitude;
  using photol_step_control_mod::sin_latitude;
  using photol_step_control_mod::cos_latitude;
  using photol_step_control_mod::tan_latitude;
  using photol_step_control_mod::p_theta_levels;
  using photol_step_control_mod::r_rho_levels;
  using photol_step_control_mod::qcl;
  using photol_step_control_mod::qcf;
  using photol_step_control_mod::area_cloud_fraction;
  using photol_step_control_mod::conv_cloud_amount;
  using photol_step_control_mod::ozone_mmr;
  using photol_step_control_mod::so4_aitken;
  using photol_step_control_mod::so4_accum;
  using photol_step_control_mod::aod_sulph_aitk;
  using photol_step_control_mod::aod_sulph_accum;
  using photol_step_control_mod::rad_ctl_jo2;
  using photol_step_control_mod::rad_ctl_jo2b;
  using photol_step_control_mod::t_theta_levels;
  using photol_step_control_mod::p_layer_boundaries;
  using photol_step_control_mod::r_theta_levels;
  using photol_step_control_mod::photol_rates_2d;
  V1<int> current_time{current_time_p, 1};
  V1<std::string> envfield_names_in = envfield_names_in_p ? rebase(*envfield_names_in_p, 1) : V1<std::string>{};
  V1<double> envgroup_scalar_real = envgroup_scalar_real_p ? rebase(*envgroup_scalar_real_p, 1) : V1<double>{};
  V3<int> envgroup_flat_integer = envgroup_flat_integer_p ? rebase(*envgroup_flat_integer_p, 1, 1, 1) : V3<int>{};
  V3<double> envgroup_flat_real = envgroup_flat_real_p ? rebase(*envgroup_flat_real_p, 1, 1, 1) : V3<double>{};
  V4<double> envgroup_fullht_real = envgroup_fullht_real_p ? rebase(*envgroup_fullht_real_p, 1, 1, 1, 1) : V4<double>{};
  V4<double> envgroup_fullht0_real = envgroup_fullht0_real_p ? rebase(*envgroup_fullht0_real_p, 1, 1, 1, 1) : V4<double>{};
  V5<double> envgroup_fullhtphot_real = envgroup_fullhtphot_real_p ? rebase(*envgroup_fullhtphot_real_p, 1, 1, 1, 1, 1) : V5<double>{};
  const std::string routinename = "PHOTOL_STEP_CONTROL";
  [[maybe_unused]] int n = uninit_value<int>();
  [[maybe_unused]] lg l_fields_this_group = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] int* error_code_ptr = nullptr;
  std::string err_msg;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  error_code_ptr = &error_code;
  (*error_code_ptr) = 0;
  err_msg = "";
  if ((error_message_p != nullptr)) (*error_message_p) = "";
  if ((error_routine_p != nullptr)) (*error_routine_p) = "";
  if ((!l_photol_environ_req_available)) {
    throw std::runtime_error("photol_step_control: lines 255-261 not ported (not run in the BOMEX reference)");
  }
  if ((!photol_rates.allocated())) photol_rates = A4<double>(1, x_dim, 1, y_dim, 1, z_dim, 1, jppj);
  for (int _i4 = photol_rates.lb(4); _i4 <= photol_rates.ub(4); ++_i4)
    for (int _i3 = photol_rates.lb(3); _i3 <= photol_rates.ub(3); ++_i3)
      for (int _i2 = photol_rates.lb(2); _i2 <= photol_rates.ub(2); ++_i2)
        for (int _i1 = photol_rates.lb(1); _i1 <= photol_rates.ub(1); ++_i1)
          photol_rates(_i1, _i2, _i3, _i4) = 0.0;
  if ((envfield_names_in_p != nullptr)) {
    check_env_fields_list(envfield_names_in.view(), error_code_ptr, &(*error_message_p), &(*error_routine_p));
    if (((*error_code_ptr) > 0)) {
      throw std::runtime_error("photol_step_control: lines 274-278 not ported (not run in the BOMEX reference)");
    }
  }
  if ((envgroup_scalar_real_p != nullptr)) {
    check_envgroup_scalar_real(envgroup_scalar_real.view(), "scalar_real", error_code_ptr, l_fields_this_group, &(*error_message_p), &(*error_routine_p));  // hand: 288
    if ((l_fields_this_group && (error_code <= 0))) {
      { const int _e5 = environ_fldnames_scalar_real.size();
      for (n = 1; n <= _e5; ++n) {
        { const auto _c6 = environ_fldnames_scalar_real(n);
        if (fstreq(std::string(_c6), std::string(fldname_equation_of_time))) {
          equation_of_time = envgroup_scalar_real(n);
        }
        else if (fstreq(std::string(_c6), std::string(fldname_sec_since_midnight))) {
          seconds_since_midnight = envgroup_scalar_real(n);
        }
        else if (fstreq(std::string(_c6), std::string(fldname_sin_declination))) {
          sin_declination = envgroup_scalar_real(n);
        }
        else if (fstreq(std::string(_c6), std::string(fldname_z_top_of_model))) {
          z_top_of_model = envgroup_scalar_real(n);
        }
        else {
          (*error_code_ptr) = errcode_env_field_mismatch;
        }
        }
      } }
    }
  }
  if ((((*error_code_ptr) <= 0) && (envgroup_flat_integer_p != nullptr))) {
    check_envgroup_flat_integer(envgroup_flat_integer.view(), "flat_integer", x_dim, y_dim, error_code_ptr, l_fields_this_group, &(*error_message_p), &(*error_routine_p));  // hand: 313
    if ((l_fields_this_group && ((*error_code_ptr) <= 0))) {
      { const int _e7 = environ_fldnames_flat_integer.size();
      for (n = 1; n <= _e7; ++n) {
        { const auto _c8 = environ_fldnames_flat_integer(n);
        if (fstreq(std::string(_c8), std::string(fldname_conv_cloud_base))) {
          conv_cloud_base = A2<int>(1, x_dim, 1, y_dim);
          for (int _i10 = conv_cloud_base.lb(2); _i10 <= conv_cloud_base.ub(2); ++_i10)
            for (int _i9 = conv_cloud_base.lb(1); _i9 <= conv_cloud_base.ub(1); ++_i9)
              conv_cloud_base(_i9, _i10) = envgroup_flat_integer((_i9 - (conv_cloud_base.lb(1)) + (envgroup_flat_integer.lb(1))), (_i10 - (conv_cloud_base.lb(2)) + (envgroup_flat_integer.lb(2))), n);
        }
        else if (fstreq(std::string(_c8), std::string(fldname_conv_cloud_top))) {
          conv_cloud_top = A2<int>(1, x_dim, 1, y_dim);
          for (int _i12 = conv_cloud_top.lb(2); _i12 <= conv_cloud_top.ub(2); ++_i12)
            for (int _i11 = conv_cloud_top.lb(1); _i11 <= conv_cloud_top.ub(1); ++_i11)
              conv_cloud_top(_i11, _i12) = envgroup_flat_integer((_i11 - (conv_cloud_top.lb(1)) + (envgroup_flat_integer.lb(1))), (_i12 - (conv_cloud_top.lb(2)) + (envgroup_flat_integer.lb(2))), n);
        }
        else {
          (*error_code_ptr) = errcode_env_field_mismatch;
        }
        }
      } }
    }
  }
  if ((((*error_code_ptr) <= 0) && (envgroup_flat_real_p != nullptr))) {
    check_envgroup_flat_real(envgroup_flat_real.view(), "flat_real", x_dim, y_dim, error_code_ptr, l_fields_this_group, &(*error_message_p), &(*error_routine_p));  // hand: 336
    if ((l_fields_this_group && ((*error_code_ptr) <= 0))) {
      { const int _e13 = environ_fldnames_flat_real.size();
      for (n = 1; n <= _e13; ++n) {
        { const auto _c14 = environ_fldnames_flat_real(n);
        if (fstreq(std::string(_c14), std::string(fldname_conv_cloud_lwp))) {
          conv_cloud_lwp = A2<double>(1, x_dim, 1, y_dim);  // hand: lines 343-344
          for (int _jh = conv_cloud_lwp.lb(2); _jh <= conv_cloud_lwp.ub(2); ++_jh)
            for (int _ih = conv_cloud_lwp.lb(1); _ih <= conv_cloud_lwp.ub(1); ++_ih)
              conv_cloud_lwp(_ih, _jh) = envgroup_flat_real((_ih - (conv_cloud_lwp.lb(1)) + (envgroup_flat_real.lb(1))), (_jh - (conv_cloud_lwp.lb(2)) + (envgroup_flat_real.lb(2))), n);
        }
        else if (fstreq(std::string(_c14), std::string(fldname_cos_latitude))) {
          cos_latitude = A2<double>(1, x_dim, 1, y_dim);
          for (int _i16 = cos_latitude.lb(2); _i16 <= cos_latitude.ub(2); ++_i16)
            for (int _i15 = cos_latitude.lb(1); _i15 <= cos_latitude.ub(1); ++_i15)
              cos_latitude(_i15, _i16) = envgroup_flat_real((_i15 - (cos_latitude.lb(1)) + (envgroup_flat_real.lb(1))), (_i16 - (cos_latitude.lb(2)) + (envgroup_flat_real.lb(2))), n);
        }
        else if (fstreq(std::string(_c14), std::string(fldname_land_fraction))) {
          land_fraction = A2<double>(1, x_dim, 1, y_dim);
          for (int _i18 = land_fraction.lb(2); _i18 <= land_fraction.ub(2); ++_i18)
            for (int _i17 = land_fraction.lb(1); _i17 <= land_fraction.ub(1); ++_i17)
              land_fraction(_i17, _i18) = envgroup_flat_real((_i17 - (land_fraction.lb(1)) + (envgroup_flat_real.lb(1))), (_i18 - (land_fraction.lb(2)) + (envgroup_flat_real.lb(2))), n);
        }
        else if (fstreq(std::string(_c14), std::string(fldname_longitude))) {
          longitude = A2<double>(1, x_dim, 1, y_dim);
          for (int _i20 = longitude.lb(2); _i20 <= longitude.ub(2); ++_i20)
            for (int _i19 = longitude.lb(1); _i19 <= longitude.ub(1); ++_i19)
              longitude(_i19, _i20) = envgroup_flat_real((_i19 - (longitude.lb(1)) + (envgroup_flat_real.lb(1))), (_i20 - (longitude.lb(2)) + (envgroup_flat_real.lb(2))), n);
        }
        else if (fstreq(std::string(_c14), std::string(fldname_sin_latitude))) {
          sin_latitude = A2<double>(1, x_dim, 1, y_dim);
          for (int _i22 = sin_latitude.lb(2); _i22 <= sin_latitude.ub(2); ++_i22)
            for (int _i21 = sin_latitude.lb(1); _i21 <= sin_latitude.ub(1); ++_i21)
              sin_latitude(_i21, _i22) = envgroup_flat_real((_i21 - (sin_latitude.lb(1)) + (envgroup_flat_real.lb(1))), (_i22 - (sin_latitude.lb(2)) + (envgroup_flat_real.lb(2))), n);
        }
        else if (fstreq(std::string(_c14), std::string(fldname_surf_albedo))) {
          surf_albedo = A2<double>(1, x_dim, 1, y_dim);
          for (int _i24 = surf_albedo.lb(2); _i24 <= surf_albedo.ub(2); ++_i24)
            for (int _i23 = surf_albedo.lb(1); _i23 <= surf_albedo.ub(1); ++_i23)
              surf_albedo(_i23, _i24) = envgroup_flat_real((_i23 - (surf_albedo.lb(1)) + (envgroup_flat_real.lb(1))), (_i24 - (surf_albedo.lb(2)) + (envgroup_flat_real.lb(2))), n);
        }
        else if (fstreq(std::string(_c14), std::string(fldname_tan_latitude))) {
          tan_latitude = A2<double>(1, x_dim, 1, y_dim);
          for (int _i26 = tan_latitude.lb(2); _i26 <= tan_latitude.ub(2); ++_i26)
            for (int _i25 = tan_latitude.lb(1); _i25 <= tan_latitude.ub(1); ++_i25)
              tan_latitude(_i25, _i26) = envgroup_flat_real((_i25 - (tan_latitude.lb(1)) + (envgroup_flat_real.lb(1))), (_i26 - (tan_latitude.lb(2)) + (envgroup_flat_real.lb(2))), n);
        }
        else {
          (*error_code_ptr) = errcode_env_field_mismatch;
        }
        }
      } }
    }
  }
  if ((((*error_code_ptr) <= 0) && (envgroup_fullht_real_p != nullptr))) {
    check_envgroup_fullht_real(envgroup_fullht_real.view(), "fullht_real", x_dim, y_dim, z_dim, error_code_ptr, l_fields_this_group, &(*error_message_p), &(*error_routine_p));  // hand: 374
    if ((l_fields_this_group && ((*error_code_ptr) <= 0))) {
      { const int _e27 = environ_fldnames_fullht_real.size();
      for (n = 1; n <= _e27; ++n) {
        { const auto _c28 = environ_fldnames_fullht_real(n);
        if (fstreq(std::string(_c28), std::string(fldname_aod_sulph_aitk))) {
          aod_sulph_aitk = A3<double>(1, x_dim, 1, y_dim, 1, z_dim);
          for (int _i31 = aod_sulph_aitk.lb(3); _i31 <= aod_sulph_aitk.ub(3); ++_i31)
            for (int _i30 = aod_sulph_aitk.lb(2); _i30 <= aod_sulph_aitk.ub(2); ++_i30)
              for (int _i29 = aod_sulph_aitk.lb(1); _i29 <= aod_sulph_aitk.ub(1); ++_i29)
                aod_sulph_aitk(_i29, _i30, _i31) = envgroup_fullht_real((_i29 - (aod_sulph_aitk.lb(1)) + (envgroup_fullht_real.lb(1))), (_i30 - (aod_sulph_aitk.lb(2)) + (envgroup_fullht_real.lb(2))), (_i31 - (aod_sulph_aitk.lb(3)) + (envgroup_fullht_real.lb(3))), n);
        }
        else if (fstreq(std::string(_c28), std::string(fldname_aod_sulph_accum))) {
          aod_sulph_accum = A3<double>(1, x_dim, 1, y_dim, 1, z_dim);
          for (int _i34 = aod_sulph_accum.lb(3); _i34 <= aod_sulph_accum.ub(3); ++_i34)
            for (int _i33 = aod_sulph_accum.lb(2); _i33 <= aod_sulph_accum.ub(2); ++_i33)
              for (int _i32 = aod_sulph_accum.lb(1); _i32 <= aod_sulph_accum.ub(1); ++_i32)
                aod_sulph_accum(_i32, _i33, _i34) = envgroup_fullht_real((_i32 - (aod_sulph_accum.lb(1)) + (envgroup_fullht_real.lb(1))), (_i33 - (aod_sulph_accum.lb(2)) + (envgroup_fullht_real.lb(2))), (_i34 - (aod_sulph_accum.lb(3)) + (envgroup_fullht_real.lb(3))), n);
        }
        else if (fstreq(std::string(_c28), std::string(fldname_area_cloud_fraction))) {
          area_cloud_fraction = A3<double>(1, x_dim, 1, y_dim, 1, z_dim);
          for (int _i37 = area_cloud_fraction.lb(3); _i37 <= area_cloud_fraction.ub(3); ++_i37)
            for (int _i36 = area_cloud_fraction.lb(2); _i36 <= area_cloud_fraction.ub(2); ++_i36)
              for (int _i35 = area_cloud_fraction.lb(1); _i35 <= area_cloud_fraction.ub(1); ++_i35)
                area_cloud_fraction(_i35, _i36, _i37) = envgroup_fullht_real((_i35 - (area_cloud_fraction.lb(1)) + (envgroup_fullht_real.lb(1))), (_i36 - (area_cloud_fraction.lb(2)) + (envgroup_fullht_real.lb(2))), (_i37 - (area_cloud_fraction.lb(3)) + (envgroup_fullht_real.lb(3))), n);
        }
        else if (fstreq(std::string(_c28), std::string(fldname_conv_cloud_amount))) {
          conv_cloud_amount = A3<double>(1, x_dim, 1, y_dim, 1, z_dim);  // hand: lines 390-391
          for (int _kh = conv_cloud_amount.lb(3); _kh <= conv_cloud_amount.ub(3); ++_kh)
            for (int _jh = conv_cloud_amount.lb(2); _jh <= conv_cloud_amount.ub(2); ++_jh)
              for (int _ih = conv_cloud_amount.lb(1); _ih <= conv_cloud_amount.ub(1); ++_ih)
                conv_cloud_amount(_ih, _jh, _kh) = envgroup_fullht_real((_ih - (conv_cloud_amount.lb(1)) + (envgroup_fullht_real.lb(1))), (_jh - (conv_cloud_amount.lb(2)) + (envgroup_fullht_real.lb(2))), (_kh - (conv_cloud_amount.lb(3)) + (envgroup_fullht_real.lb(3))), n);
        }
        else if (fstreq(std::string(_c28), std::string(fldname_ozone_mmr))) {
          ozone_mmr = A3<double>(1, x_dim, 1, y_dim, 1, z_dim);
          for (int _i40 = ozone_mmr.lb(3); _i40 <= ozone_mmr.ub(3); ++_i40)
            for (int _i39 = ozone_mmr.lb(2); _i39 <= ozone_mmr.ub(2); ++_i39)
              for (int _i38 = ozone_mmr.lb(1); _i38 <= ozone_mmr.ub(1); ++_i38)
                ozone_mmr(_i38, _i39, _i40) = envgroup_fullht_real((_i38 - (ozone_mmr.lb(1)) + (envgroup_fullht_real.lb(1))), (_i39 - (ozone_mmr.lb(2)) + (envgroup_fullht_real.lb(2))), (_i40 - (ozone_mmr.lb(3)) + (envgroup_fullht_real.lb(3))), n);
        }
        else if (fstreq(std::string(_c28), std::string(fldname_p_theta_levels))) {
          p_theta_levels = A3<double>(1, x_dim, 1, y_dim, 1, z_dim);
          for (int _i43 = p_theta_levels.lb(3); _i43 <= p_theta_levels.ub(3); ++_i43)
            for (int _i42 = p_theta_levels.lb(2); _i42 <= p_theta_levels.ub(2); ++_i42)
              for (int _i41 = p_theta_levels.lb(1); _i41 <= p_theta_levels.ub(1); ++_i41)
                p_theta_levels(_i41, _i42, _i43) = envgroup_fullht_real((_i41 - (p_theta_levels.lb(1)) + (envgroup_fullht_real.lb(1))), (_i42 - (p_theta_levels.lb(2)) + (envgroup_fullht_real.lb(2))), (_i43 - (p_theta_levels.lb(3)) + (envgroup_fullht_real.lb(3))), n);
        }
        else if (fstreq(std::string(_c28), std::string(fldname_qcf))) {
          qcf = A3<double>(1, x_dim, 1, y_dim, 1, z_dim);
          for (int _i46 = qcf.lb(3); _i46 <= qcf.ub(3); ++_i46)
            for (int _i45 = qcf.lb(2); _i45 <= qcf.ub(2); ++_i45)
              for (int _i44 = qcf.lb(1); _i44 <= qcf.ub(1); ++_i44)
                qcf(_i44, _i45, _i46) = envgroup_fullht_real((_i44 - (qcf.lb(1)) + (envgroup_fullht_real.lb(1))), (_i45 - (qcf.lb(2)) + (envgroup_fullht_real.lb(2))), (_i46 - (qcf.lb(3)) + (envgroup_fullht_real.lb(3))), n);
        }
        else if (fstreq(std::string(_c28), std::string(fldname_qcl))) {
          qcl = A3<double>(1, x_dim, 1, y_dim, 1, z_dim);
          for (int _i49 = qcl.lb(3); _i49 <= qcl.ub(3); ++_i49)
            for (int _i48 = qcl.lb(2); _i48 <= qcl.ub(2); ++_i48)
              for (int _i47 = qcl.lb(1); _i47 <= qcl.ub(1); ++_i47)
                qcl(_i47, _i48, _i49) = envgroup_fullht_real((_i47 - (qcl.lb(1)) + (envgroup_fullht_real.lb(1))), (_i48 - (qcl.lb(2)) + (envgroup_fullht_real.lb(2))), (_i49 - (qcl.lb(3)) + (envgroup_fullht_real.lb(3))), n);
        }
        else if (fstreq(std::string(_c28), std::string(fldname_rad_ctl_jo2))) {
          throw std::runtime_error("photol_step_control: lines 405-406 not ported (not run in the BOMEX reference)");
        }
        else if (fstreq(std::string(_c28), std::string(fldname_rad_ctl_jo2b))) {
          throw std::runtime_error("photol_step_control: lines 408-409 not ported (not run in the BOMEX reference)");
        }
        else if (fstreq(std::string(_c28), std::string(fldname_r_rho_levels))) {
          r_rho_levels = A3<double>(1, x_dim, 1, y_dim, 1, z_dim);
          for (int _i52 = r_rho_levels.lb(3); _i52 <= r_rho_levels.ub(3); ++_i52)
            for (int _i51 = r_rho_levels.lb(2); _i51 <= r_rho_levels.ub(2); ++_i51)
              for (int _i50 = r_rho_levels.lb(1); _i50 <= r_rho_levels.ub(1); ++_i50)
                r_rho_levels(_i50, _i51, _i52) = envgroup_fullht_real((_i50 - (r_rho_levels.lb(1)) + (envgroup_fullht_real.lb(1))), (_i51 - (r_rho_levels.lb(2)) + (envgroup_fullht_real.lb(2))), (_i52 - (r_rho_levels.lb(3)) + (envgroup_fullht_real.lb(3))), n);
        }
        else if (fstreq(std::string(_c28), std::string(fldname_so4_aitken))) {
          so4_aitken = A3<double>(1, x_dim, 1, y_dim, 1, z_dim);
          for (int _i55 = so4_aitken.lb(3); _i55 <= so4_aitken.ub(3); ++_i55)
            for (int _i54 = so4_aitken.lb(2); _i54 <= so4_aitken.ub(2); ++_i54)
              for (int _i53 = so4_aitken.lb(1); _i53 <= so4_aitken.ub(1); ++_i53)
                so4_aitken(_i53, _i54, _i55) = envgroup_fullht_real((_i53 - (so4_aitken.lb(1)) + (envgroup_fullht_real.lb(1))), (_i54 - (so4_aitken.lb(2)) + (envgroup_fullht_real.lb(2))), (_i55 - (so4_aitken.lb(3)) + (envgroup_fullht_real.lb(3))), n);
        }
        else if (fstreq(std::string(_c28), std::string(fldname_so4_accum))) {
          so4_accum = A3<double>(1, x_dim, 1, y_dim, 1, z_dim);
          for (int _i58 = so4_accum.lb(3); _i58 <= so4_accum.ub(3); ++_i58)
            for (int _i57 = so4_accum.lb(2); _i57 <= so4_accum.ub(2); ++_i57)
              for (int _i56 = so4_accum.lb(1); _i56 <= so4_accum.ub(1); ++_i56)
                so4_accum(_i56, _i57, _i58) = envgroup_fullht_real((_i56 - (so4_accum.lb(1)) + (envgroup_fullht_real.lb(1))), (_i57 - (so4_accum.lb(2)) + (envgroup_fullht_real.lb(2))), (_i58 - (so4_accum.lb(3)) + (envgroup_fullht_real.lb(3))), n);
        }
        else if (fstreq(std::string(_c28), std::string(fldname_t_theta_levels))) {
          t_theta_levels = A3<double>(1, x_dim, 1, y_dim, 1, z_dim);
          for (int _i61 = t_theta_levels.lb(3); _i61 <= t_theta_levels.ub(3); ++_i61)
            for (int _i60 = t_theta_levels.lb(2); _i60 <= t_theta_levels.ub(2); ++_i60)
              for (int _i59 = t_theta_levels.lb(1); _i59 <= t_theta_levels.ub(1); ++_i59)
                t_theta_levels(_i59, _i60, _i61) = envgroup_fullht_real((_i59 - (t_theta_levels.lb(1)) + (envgroup_fullht_real.lb(1))), (_i60 - (t_theta_levels.lb(2)) + (envgroup_fullht_real.lb(2))), (_i61 - (t_theta_levels.lb(3)) + (envgroup_fullht_real.lb(3))), n);
        }
        else {
          (*error_code_ptr) = errcode_env_field_mismatch;
        }
        }
      } }
    }
  }
  if ((((*error_code_ptr) <= 0) && (envgroup_fullht0_real_p != nullptr))) {
    check_envgroup_fullht_real(envgroup_fullht0_real.view(), "fullht0_real", x_dim, y_dim, z_dim, error_code_ptr, l_fields_this_group, &(*error_message_p), &(*error_routine_p));  // hand: 433
    if ((l_fields_this_group && ((*error_code_ptr) <= 0))) {
      { const int _e62 = environ_fldnames_fullht0_real.size();
      for (n = 1; n <= _e62; ++n) {
        { const auto _c63 = environ_fldnames_fullht0_real(n);
        if (fstreq(std::string(_c63), std::string(fldname_p_layer_boundaries))) {
          p_layer_boundaries = A3<double>(1, x_dim, 1, y_dim, 1, (z_dim + 1));
          for (int _i66 = p_layer_boundaries.lb(3); _i66 <= p_layer_boundaries.ub(3); ++_i66)
            for (int _i65 = p_layer_boundaries.lb(2); _i65 <= p_layer_boundaries.ub(2); ++_i65)
              for (int _i64 = p_layer_boundaries.lb(1); _i64 <= p_layer_boundaries.ub(1); ++_i64)
                p_layer_boundaries(_i64, _i65, _i66) = envgroup_fullht0_real((_i64 - (p_layer_boundaries.lb(1)) + (envgroup_fullht0_real.lb(1))), (_i65 - (p_layer_boundaries.lb(2)) + (envgroup_fullht0_real.lb(2))), (_i66 - (p_layer_boundaries.lb(3)) + (envgroup_fullht0_real.lb(3))), n);
        }
        else if (fstreq(std::string(_c63), std::string(fldname_r_theta_levels))) {
          r_theta_levels = A3<double>(1, x_dim, 1, y_dim, 1, (z_dim + 1));
          for (int _i69 = r_theta_levels.lb(3); _i69 <= r_theta_levels.ub(3); ++_i69)
            for (int _i68 = r_theta_levels.lb(2); _i68 <= r_theta_levels.ub(2); ++_i68)
              for (int _i67 = r_theta_levels.lb(1); _i67 <= r_theta_levels.ub(1); ++_i67)
                r_theta_levels(_i67, _i68, _i69) = envgroup_fullht0_real((_i67 - (r_theta_levels.lb(1)) + (envgroup_fullht0_real.lb(1))), (_i68 - (r_theta_levels.lb(2)) + (envgroup_fullht0_real.lb(2))), (_i69 - (r_theta_levels.lb(3)) + (envgroup_fullht0_real.lb(3))), n);
        }
        else {
          (*error_code_ptr) = errcode_env_field_mismatch;
        }
        }
      } }
    }
  }
  if ((((*error_code_ptr) <= 0) && (envgroup_fullhtphot_real_p != nullptr))) {
    throw std::runtime_error("photol_step_control: lines 456-471 not ported (not run in the BOMEX reference)");
  }
  if ((((*error_code_ptr) > 0) && (!fstreq(std::string(err_msg), std::string(""))))) {
    throw std::runtime_error("photol_step_control: lines 476-481 not ported (not run in the BOMEX reference)");
  }
  if (((*error_code_ptr) <= 0)) {
    if ((!conv_cloud_base.allocated())) {
      throw std::runtime_error("photol_step_control: lines 489-490 not ported (not run in the BOMEX reference)");
    }
    if ((!conv_cloud_top.allocated())) {
      throw std::runtime_error("photol_step_control: lines 493-494 not ported (not run in the BOMEX reference)");
    }
    if ((!cos_latitude.allocated())) {
      throw std::runtime_error("photol_step_control: lines 497-498 not ported (not run in the BOMEX reference)");
    }
    if ((!land_fraction.allocated())) {
      throw std::runtime_error("photol_step_control: lines 501-502 not ported (not run in the BOMEX reference)");
    }
    if ((!longitude.allocated())) {
      throw std::runtime_error("photol_step_control: lines 505-506 not ported (not run in the BOMEX reference)");
    }
    if ((!sin_latitude.allocated())) {
      throw std::runtime_error("photol_step_control: lines 509-510 not ported (not run in the BOMEX reference)");
    }
    if ((!surf_albedo.allocated())) {
      throw std::runtime_error("photol_step_control: lines 513-514 not ported (not run in the BOMEX reference)");
    }
    if ((!tan_latitude.allocated())) {
      throw std::runtime_error("photol_step_control: lines 517-518 not ported (not run in the BOMEX reference)");
    }
    if ((!aod_sulph_aitk.allocated())) {
      throw std::runtime_error("photol_step_control: lines 521-522 not ported (not run in the BOMEX reference)");
    }
    if ((!aod_sulph_accum.allocated())) {
      throw std::runtime_error("photol_step_control: lines 525-526 not ported (not run in the BOMEX reference)");
    }
    if ((!area_cloud_fraction.allocated())) {
      throw std::runtime_error("photol_step_control: lines 529-530 not ported (not run in the BOMEX reference)");
    }
    if ((!conv_cloud_amount.allocated())) {
      conv_cloud_amount = A3<double>(1, 1, 1, 1, 1, 1);
      for (int _i72 = conv_cloud_amount.lb(3); _i72 <= conv_cloud_amount.ub(3); ++_i72)
        for (int _i71 = conv_cloud_amount.lb(2); _i71 <= conv_cloud_amount.ub(2); ++_i71)
          for (int _i70 = conv_cloud_amount.lb(1); _i70 <= conv_cloud_amount.ub(1); ++_i70)
            conv_cloud_amount(_i70, _i71, _i72) = 0.0;
    }
    if ((!conv_cloud_lwp.allocated())) {
      conv_cloud_lwp = A2<double>(1, 1, 1, 1);
      for (int _i74 = conv_cloud_lwp.lb(2); _i74 <= conv_cloud_lwp.ub(2); ++_i74)
        for (int _i73 = conv_cloud_lwp.lb(1); _i73 <= conv_cloud_lwp.ub(1); ++_i73)
          conv_cloud_lwp(_i73, _i74) = 0.0;
    }
    if ((!ozone_mmr.allocated())) {
      throw std::runtime_error("photol_step_control: lines 541-542 not ported (not run in the BOMEX reference)");
    }
    if ((!p_theta_levels.allocated())) {
      throw std::runtime_error("photol_step_control: lines 545-546 not ported (not run in the BOMEX reference)");
    }
    if ((!qcf.allocated())) {
      throw std::runtime_error("photol_step_control: lines 549-550 not ported (not run in the BOMEX reference)");
    }
    if ((!qcl.allocated())) {
      throw std::runtime_error("photol_step_control: lines 553-554 not ported (not run in the BOMEX reference)");
    }
    if ((!rad_ctl_jo2.allocated())) {
      rad_ctl_jo2 = A3<double>(1, 1, 1, 1, 1, 1);
      for (int _i77 = rad_ctl_jo2.lb(3); _i77 <= rad_ctl_jo2.ub(3); ++_i77)
        for (int _i76 = rad_ctl_jo2.lb(2); _i76 <= rad_ctl_jo2.ub(2); ++_i76)
          for (int _i75 = rad_ctl_jo2.lb(1); _i75 <= rad_ctl_jo2.ub(1); ++_i75)
            rad_ctl_jo2(_i75, _i76, _i77) = 0.0;
    }
    if ((!rad_ctl_jo2b.allocated())) {
      rad_ctl_jo2b = A3<double>(1, 1, 1, 1, 1, 1);
      for (int _i80 = rad_ctl_jo2b.lb(3); _i80 <= rad_ctl_jo2b.ub(3); ++_i80)
        for (int _i79 = rad_ctl_jo2b.lb(2); _i79 <= rad_ctl_jo2b.ub(2); ++_i79)
          for (int _i78 = rad_ctl_jo2b.lb(1); _i78 <= rad_ctl_jo2b.ub(1); ++_i78)
            rad_ctl_jo2b(_i78, _i79, _i80) = 0.0;
    }
    if ((!r_rho_levels.allocated())) {
      throw std::runtime_error("photol_step_control: lines 565-566 not ported (not run in the BOMEX reference)");
    }
    if ((!so4_aitken.allocated())) {
      throw std::runtime_error("photol_step_control: lines 569-570 not ported (not run in the BOMEX reference)");
    }
    if ((!so4_accum.allocated())) {
      throw std::runtime_error("photol_step_control: lines 573-574 not ported (not run in the BOMEX reference)");
    }
    if ((!t_theta_levels.allocated())) {
      throw std::runtime_error("photol_step_control: lines 577-578 not ported (not run in the BOMEX reference)");
    }
    if ((!p_layer_boundaries.allocated())) {
      throw std::runtime_error("photol_step_control: lines 581-582 not ported (not run in the BOMEX reference)");
    }
    if ((!r_theta_levels.allocated())) {
      throw std::runtime_error("photol_step_control: lines 585-586 not ported (not run in the BOMEX reference)");
    }
    if ((!photol_rates_2d.allocated())) {
      photol_rates_2d = A4<double>(1, 1, 1, 1, 1, 1, 1, 1);
      for (int _i84 = photol_rates_2d.lb(4); _i84 <= photol_rates_2d.ub(4); ++_i84)
        for (int _i83 = photol_rates_2d.lb(3); _i83 <= photol_rates_2d.ub(3); ++_i83)
          for (int _i82 = photol_rates_2d.lb(2); _i82 <= photol_rates_2d.ub(2); ++_i82)
            for (int _i81 = photol_rates_2d.lb(1); _i81 <= photol_rates_2d.ub(1); ++_i81)
              photol_rates_2d(_i81, _i82, _i83, _i84) = 0.0;
    }
    photol_ctl(error_code_ptr, x_dim, y_dim, z_dim, jppj, z_top_of_model, seconds_since_midnight, sin_declination, equation_of_time, ptr(current_time), ratj_data, ratj_varnames, ptr(conv_cloud_base), ptr(conv_cloud_top), ptr(land_fraction), ptr(surf_albedo), ptr(longitude), ptr(sin_latitude), ptr(cos_latitude), ptr(tan_latitude), ptr(p_theta_levels), ptr(p_layer_boundaries), ptr(r_theta_levels), ptr(r_rho_levels), ptr(qcl), ptr(qcf), ptr(area_cloud_fraction), ptr(conv_cloud_amount), ptr(conv_cloud_lwp), ptr(ozone_mmr), ptr(so4_aitken), ptr(so4_accum), ptr(aod_sulph_aitk), ptr(aod_sulph_accum), ptr(rad_ctl_jo2), ptr(rad_ctl_jo2b), ptr(t_theta_levels), ptr(photol_rates_2d), ptr(photol_rates), &(*error_message_p), &(*error_routine_p));
  }
  deallocate_drv_fields();
  return;
}

// deallocate_drv_fields (photol_step_control.f90 lines 618-653)
void deallocate_drv_fields() {
  using photol_step_control_mod::conv_cloud_base;
  using photol_step_control_mod::conv_cloud_top;
  using photol_step_control_mod::conv_cloud_lwp;
  using photol_step_control_mod::surf_albedo;
  using photol_step_control_mod::land_fraction;
  using photol_step_control_mod::longitude;
  using photol_step_control_mod::sin_latitude;
  using photol_step_control_mod::cos_latitude;
  using photol_step_control_mod::tan_latitude;
  using photol_step_control_mod::p_theta_levels;
  using photol_step_control_mod::r_rho_levels;
  using photol_step_control_mod::qcl;
  using photol_step_control_mod::qcf;
  using photol_step_control_mod::area_cloud_fraction;
  using photol_step_control_mod::conv_cloud_amount;
  using photol_step_control_mod::ozone_mmr;
  using photol_step_control_mod::so4_aitken;
  using photol_step_control_mod::so4_accum;
  using photol_step_control_mod::aod_sulph_aitk;
  using photol_step_control_mod::aod_sulph_accum;
  using photol_step_control_mod::rad_ctl_jo2;
  using photol_step_control_mod::rad_ctl_jo2b;
  using photol_step_control_mod::t_theta_levels;
  using photol_step_control_mod::p_layer_boundaries;
  using photol_step_control_mod::r_theta_levels;
  using photol_step_control_mod::photol_rates_2d;
  if (photol_rates_2d.allocated()) photol_rates_2d = decltype(photol_rates_2d)();
  if (r_theta_levels.allocated()) r_theta_levels = decltype(r_theta_levels)();
  if (p_layer_boundaries.allocated()) p_layer_boundaries = decltype(p_layer_boundaries)();
  if (t_theta_levels.allocated()) t_theta_levels = decltype(t_theta_levels)();
  if (so4_accum.allocated()) so4_accum = decltype(so4_accum)();
  if (so4_aitken.allocated()) so4_aitken = decltype(so4_aitken)();
  if (r_rho_levels.allocated()) r_rho_levels = decltype(r_rho_levels)();
  if (rad_ctl_jo2b.allocated()) rad_ctl_jo2b = decltype(rad_ctl_jo2b)();
  if (rad_ctl_jo2.allocated()) rad_ctl_jo2 = decltype(rad_ctl_jo2)();
  if (qcl.allocated()) qcl = decltype(qcl)();
  if (qcf.allocated()) qcf = decltype(qcf)();
  if (p_theta_levels.allocated()) p_theta_levels = decltype(p_theta_levels)();
  if (ozone_mmr.allocated()) ozone_mmr = decltype(ozone_mmr)();
  if (conv_cloud_amount.allocated()) conv_cloud_amount = decltype(conv_cloud_amount)();
  if (area_cloud_fraction.allocated()) area_cloud_fraction = decltype(area_cloud_fraction)();
  if (aod_sulph_accum.allocated()) aod_sulph_accum = decltype(aod_sulph_accum)();
  if (aod_sulph_aitk.allocated()) aod_sulph_aitk = decltype(aod_sulph_aitk)();
  if (tan_latitude.allocated()) tan_latitude = decltype(tan_latitude)();
  if (surf_albedo.allocated()) surf_albedo = decltype(surf_albedo)();
  if (sin_latitude.allocated()) sin_latitude = decltype(sin_latitude)();
  if (longitude.allocated()) longitude = decltype(longitude)();
  if (land_fraction.allocated()) land_fraction = decltype(land_fraction)();
  if (cos_latitude.allocated()) cos_latitude = decltype(cos_latitude)();
  if (conv_cloud_lwp.allocated()) conv_cloud_lwp = decltype(conv_cloud_lwp)();
  if (conv_cloud_top.allocated()) conv_cloud_top = decltype(conv_cloud_top)();
  if (conv_cloud_base.allocated()) conv_cloud_base = decltype(conv_cloud_base)();
  return;
}

}  // namespace lfric::physics::uk
