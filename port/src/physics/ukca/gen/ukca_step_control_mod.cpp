// ukca_step_control_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_step_control_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/gen/ukca_environment_req_mod.hpp"
#include "physics/ukca/gen/ukca_environment_mod.hpp"
#include "physics/ukca/gen/ukca_emiss_api_mod.hpp"
#include "physics/ukca/gen/ukca_step_mod.hpp"

namespace lfric::physics::uk {

// ukca_step_control_3d_domain (ukca_step_control_mod.f90 lines 879-1752)
void ukca_step_control_3d_domain(int timestep_number, int* current_time_p, A4<double>& tracer_data, A4<double>& ntp_data, V3<double> r_theta_levels_v, V3<double> r_rho_levels_v, int& error_code, int* previous_time_p, A1<double>* envgroup_scalar_real_p, A2<double>* envgroup_land_real_p, A3<int>* envgroup_flat_integer_p, A3<double>* envgroup_landtile_real_p, A3<double>* envgroup_landpft_real_p, A3<double>* envgroup_flat_real_p, A3<double>* emissions_flat_p, A3<lg>* envgroup_landtile_logical_p, A3<lg>* envgroup_flat_logical_p, A4<double>* envgroup_flatpft_real_p, A4<double>* envgroup_fullht_real_p, A4<double>* envgroup_fullht0_real_p, A4<double>* envgroup_fullhtp1_real_p, A4<double>* envgroup_bllev_real_p, A4<double>* envgroup_entlev_real_p, A4<double>* emissions_fullht_p, A5<double>* envgroup_fullhtphot_real_p, V1<int>* diag_status_flat_real_p, V1<int>* diag_status_fullht_real_p, V3<double>* diag_data_flat_real_p, V4<double>* diag_data_fullht_real_p, std::string* error_message_p, std::string* error_routine_p) {
  V1<int> current_time{current_time_p, 1};
  V3<double> r_theta_levels = rebase(r_theta_levels_v, 1, 1, 0);
  V3<double> r_rho_levels = rebase(r_rho_levels_v, 1, 1, 1);
  V1<int> previous_time{previous_time_p, 1};
  A1<double>& envgroup_scalar_real = cm_opt(envgroup_scalar_real_p);
  A2<double>& envgroup_land_real = cm_opt(envgroup_land_real_p);
  A3<int>& envgroup_flat_integer = cm_opt(envgroup_flat_integer_p);
  A3<double>& envgroup_landtile_real = cm_opt(envgroup_landtile_real_p);
  A3<double>& envgroup_landpft_real = cm_opt(envgroup_landpft_real_p);
  A3<double>& envgroup_flat_real = cm_opt(envgroup_flat_real_p);
  A3<double>& emissions_flat = cm_opt(emissions_flat_p);
  A3<lg>& envgroup_landtile_logical = cm_opt(envgroup_landtile_logical_p);
  A3<lg>& envgroup_flat_logical = cm_opt(envgroup_flat_logical_p);
  A4<double>& envgroup_flatpft_real = cm_opt(envgroup_flatpft_real_p);
  A4<double>& envgroup_fullht_real = cm_opt(envgroup_fullht_real_p);
  A4<double>& envgroup_fullht0_real = cm_opt(envgroup_fullht0_real_p);
  A4<double>& envgroup_fullhtp1_real = cm_opt(envgroup_fullhtp1_real_p);
  A4<double>& envgroup_bllev_real = cm_opt(envgroup_bllev_real_p);
  A4<double>& envgroup_entlev_real = cm_opt(envgroup_entlev_real_p);
  A4<double>& emissions_fullht = cm_opt(emissions_fullht_p);
  A5<double>& envgroup_fullhtphot_real = cm_opt(envgroup_fullhtphot_real_p);
  V1<int> diag_status_flat_real = diag_status_flat_real_p ? rebase(*diag_status_flat_real_p, 1) : V1<int>{};
  V1<int> diag_status_fullht_real = diag_status_fullht_real_p ? rebase(*diag_status_fullht_real_p, 1) : V1<int>{};
  V3<double> diag_data_flat_real = diag_data_flat_real_p ? rebase(*diag_data_flat_real_p, 1, 1, 1) : V3<double>{};
  V4<double> diag_data_fullht_real = diag_data_fullht_real_p ? rebase(*diag_data_fullht_real_p, 1, 1, 1, 1) : V4<double>{};
  const std::string routinename = "UKCA_STEP_CONTROL_3D_DOMAIN";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int n = uninit_value<int>();
  [[maybe_unused]] int n_flat_ems = uninit_value<int>();
  [[maybe_unused]] int n_fullht_ems = uninit_value<int>();
  [[maybe_unused]] int emiss_id = uninit_value<int>();
  [[maybe_unused]] A2<int> tmp_2d_integer;
  [[maybe_unused]] A1<double> tmp_1d_real;
  [[maybe_unused]] A2<double> tmp_2d_real;
  [[maybe_unused]] A3<double> tmp_3d_real;
  [[maybe_unused]] A4<double> tmp_4d_real;
  [[maybe_unused]] lg l_ndim_order = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] A2<lg> tmp_2d_logical;
  [[maybe_unused]] V1<std::string> varnames;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  error_code = 0;
  if ((error_message_p != nullptr)) (*error_message_p) = "";
  if ((error_routine_p != nullptr)) (*error_routine_p) = "";
  if ((envgroup_flat_logical_p != nullptr)) {
    ukca_get_envgroup_varlists(error_code, nullptr, nullptr, nullptr, &varnames, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &(*error_message_p), &(*error_routine_p));
    if ((error_code <= 0)) {
      n = envgroup_flat_logical.size(3);
      if ((n != varnames.size())) {
        throw std::runtime_error("ukca_step_control_3d_domain: lines 1064-1069 not ported (not run in the BOMEX reference)");
      } else {
        tmp_2d_logical = A2<lg>(envgroup_flat_logical.lb(1), envgroup_flat_logical.ub(1), envgroup_flat_logical.lb(2), envgroup_flat_logical.ub(2));
        { const int _e1 = n;
        for (i = 1; i <= _e1; ++i) {
          for (int _i3 = tmp_2d_logical.lb(2); _i3 <= tmp_2d_logical.ub(2); ++_i3)
            for (int _i2 = tmp_2d_logical.lb(1); _i2 <= tmp_2d_logical.ub(1); ++_i2)
              tmp_2d_logical(_i2, _i3) = envgroup_flat_logical((_i2 - (tmp_2d_logical.lb(1)) + (envgroup_flat_logical.lb(1))), (_i3 - (tmp_2d_logical.lb(2)) + (envgroup_flat_logical.lb(2))), i);
          ukca_set_environment_2d_logical(std::string(varnames(i)), tmp_2d_logical, error_code, &(*error_message_p), &(*error_routine_p), nullptr);
        } }
        tmp_2d_logical = decltype(tmp_2d_logical)();
      }
    }
  }
  if (((error_code <= 0) && (envgroup_scalar_real_p != nullptr))) {
    ukca_get_envgroup_varlists(error_code, &varnames, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &(*error_message_p), &(*error_routine_p));
    if ((error_code <= 0)) {
      n = envgroup_scalar_real.size();
      if ((n != varnames.size())) {
        throw std::runtime_error("ukca_step_control_3d_domain: lines 1104-1109 not ported (not run in the BOMEX reference)");
      } else {
        { const int _e4 = n;
        for (i = 1; i <= _e4; ++i) {
          ukca_set_environment_0d_real(std::string(varnames(i)), envgroup_scalar_real(i), error_code, &(*error_message_p), &(*error_routine_p), nullptr);
        } }
      }
    }
  }
  if (((error_code <= 0) && (envgroup_flat_integer_p != nullptr))) {
    ukca_get_envgroup_varlists(error_code, nullptr, &varnames, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &(*error_message_p), &(*error_routine_p));
    if ((error_code <= 0)) {
      n = envgroup_flat_integer.size(3);
      if ((n != varnames.size())) {
        throw std::runtime_error("ukca_step_control_3d_domain: lines 1132-1137 not ported (not run in the BOMEX reference)");
      } else {
        tmp_2d_integer = A2<int>(envgroup_flat_integer.lb(1), envgroup_flat_integer.ub(1), envgroup_flat_integer.lb(2), envgroup_flat_integer.ub(2));
        { const int _e5 = n;
        for (i = 1; i <= _e5; ++i) {
          for (int _i7 = tmp_2d_integer.lb(2); _i7 <= tmp_2d_integer.ub(2); ++_i7)
            for (int _i6 = tmp_2d_integer.lb(1); _i6 <= tmp_2d_integer.ub(1); ++_i6)
              tmp_2d_integer(_i6, _i7) = envgroup_flat_integer((_i6 - (tmp_2d_integer.lb(1)) + (envgroup_flat_integer.lb(1))), (_i7 - (tmp_2d_integer.lb(2)) + (envgroup_flat_integer.lb(2))), i);
          ukca_set_environment_2d_integer(std::string(varnames(i)), tmp_2d_integer, error_code, &(*error_message_p), &(*error_routine_p), nullptr);
        } }
        tmp_2d_integer = decltype(tmp_2d_integer)();
      }
    }
  }
  if (((error_code <= 0) && (envgroup_flat_real_p != nullptr))) {
    ukca_get_envgroup_varlists(error_code, nullptr, nullptr, &varnames, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &(*error_message_p), &(*error_routine_p));
    if ((error_code <= 0)) {
      n = envgroup_flat_real.size(3);
      if ((n != varnames.size())) {
        throw std::runtime_error("ukca_step_control_3d_domain: lines 1168-1173 not ported (not run in the BOMEX reference)");
      } else {
        tmp_2d_real = A2<double>(envgroup_flat_real.lb(1), envgroup_flat_real.ub(1), envgroup_flat_real.lb(2), envgroup_flat_real.ub(2));
        { const int _e8 = n;
        for (i = 1; i <= _e8; ++i) {
          for (int _i10 = tmp_2d_real.lb(2); _i10 <= tmp_2d_real.ub(2); ++_i10)
            for (int _i9 = tmp_2d_real.lb(1); _i9 <= tmp_2d_real.ub(1); ++_i9)
              tmp_2d_real(_i9, _i10) = envgroup_flat_real((_i9 - (tmp_2d_real.lb(1)) + (envgroup_flat_real.lb(1))), (_i10 - (tmp_2d_real.lb(2)) + (envgroup_flat_real.lb(2))), i);
          ukca_set_environment_2d_real(std::string(varnames(i)), tmp_2d_real, error_code, &(*error_message_p), &(*error_routine_p), nullptr);
        } }
        tmp_2d_real = decltype(tmp_2d_real)();
      }
    }
  }
  if (((error_code <= 0) && (envgroup_flatpft_real_p != nullptr))) {
    ukca_get_envgroup_varlists(error_code, nullptr, nullptr, nullptr, nullptr, &varnames, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &(*error_message_p), &(*error_routine_p));
    if ((error_code <= 0)) {
      n = envgroup_flatpft_real.size(4);
      if ((n != varnames.size())) {
        throw std::runtime_error("ukca_step_control_3d_domain: lines 1204-1209 not ported (not run in the BOMEX reference)");
      } else if ((n > 0)) {
        tmp_3d_real = A3<double>(envgroup_flatpft_real.lb(1), envgroup_flatpft_real.ub(1), envgroup_flatpft_real.lb(2), envgroup_flatpft_real.ub(2), envgroup_flatpft_real.lb(3), envgroup_flatpft_real.ub(3));
        { const int _e11 = n;
        for (i = 1; i <= _e11; ++i) {
          for (int _i14 = tmp_3d_real.lb(3); _i14 <= tmp_3d_real.ub(3); ++_i14)
            for (int _i13 = tmp_3d_real.lb(2); _i13 <= tmp_3d_real.ub(2); ++_i13)
              for (int _i12 = tmp_3d_real.lb(1); _i12 <= tmp_3d_real.ub(1); ++_i12)
                tmp_3d_real(_i12, _i13, _i14) = envgroup_flatpft_real((_i12 - (tmp_3d_real.lb(1)) + (envgroup_flatpft_real.lb(1))), (_i13 - (tmp_3d_real.lb(2)) + (envgroup_flatpft_real.lb(2))), (_i14 - (tmp_3d_real.lb(3)) + (envgroup_flatpft_real.lb(3))), i);
          ukca_set_environment_3d_real(std::string(varnames(i)), tmp_3d_real, error_code, &(*error_message_p), &(*error_routine_p), nullptr);
        } }
        tmp_3d_real = decltype(tmp_3d_real)();
      }
    }
  }
  if (((error_code <= 0) && (envgroup_fullht_real_p != nullptr))) {
    ukca_get_envgroup_varlists(error_code, nullptr, nullptr, nullptr, nullptr, nullptr, &varnames, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &(*error_message_p), &(*error_routine_p));
    if ((error_code <= 0)) {
      n = envgroup_fullht_real.size(4);
      if ((n != varnames.size())) {
        throw std::runtime_error("ukca_step_control_3d_domain: lines 1248-1253 not ported (not run in the BOMEX reference)");
      } else if ((n > 0)) {
        tmp_3d_real = A3<double>(envgroup_fullht_real.lb(1), envgroup_fullht_real.ub(1), envgroup_fullht_real.lb(2), envgroup_fullht_real.ub(2), envgroup_fullht_real.lb(3), envgroup_fullht_real.ub(3));
        { const int _e15 = n;
        for (i = 1; i <= _e15; ++i) {
          for (int _i18 = tmp_3d_real.lb(3); _i18 <= tmp_3d_real.ub(3); ++_i18)
            for (int _i17 = tmp_3d_real.lb(2); _i17 <= tmp_3d_real.ub(2); ++_i17)
              for (int _i16 = tmp_3d_real.lb(1); _i16 <= tmp_3d_real.ub(1); ++_i16)
                tmp_3d_real(_i16, _i17, _i18) = envgroup_fullht_real((_i16 - (tmp_3d_real.lb(1)) + (envgroup_fullht_real.lb(1))), (_i17 - (tmp_3d_real.lb(2)) + (envgroup_fullht_real.lb(2))), (_i18 - (tmp_3d_real.lb(3)) + (envgroup_fullht_real.lb(3))), i);
          ukca_set_environment_3d_real(std::string(varnames(i)), tmp_3d_real, error_code, &(*error_message_p), &(*error_routine_p), nullptr);
        } }
        tmp_3d_real = decltype(tmp_3d_real)();
      }
    }
  }
  if (((error_code <= 0) && (envgroup_fullht0_real_p != nullptr))) {
    ukca_get_envgroup_varlists(error_code, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &varnames, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &(*error_message_p), &(*error_routine_p));
    if ((error_code <= 0)) {
      n = envgroup_fullht0_real.size(4);
      if ((n != varnames.size())) {
        throw std::runtime_error("ukca_step_control_3d_domain: lines 1291-1297 not ported (not run in the BOMEX reference)");
      } else if ((n > 0)) {
        tmp_3d_real = A3<double>(envgroup_fullht0_real.lb(1), envgroup_fullht0_real.ub(1), envgroup_fullht0_real.lb(2), envgroup_fullht0_real.ub(2), envgroup_fullht0_real.lb(3), envgroup_fullht0_real.ub(3));
        { const int _e19 = n;
        for (i = 1; i <= _e19; ++i) {
          for (int _i22 = tmp_3d_real.lb(3); _i22 <= tmp_3d_real.ub(3); ++_i22)
            for (int _i21 = tmp_3d_real.lb(2); _i21 <= tmp_3d_real.ub(2); ++_i21)
              for (int _i20 = tmp_3d_real.lb(1); _i20 <= tmp_3d_real.ub(1); ++_i20)
                tmp_3d_real(_i20, _i21, _i22) = envgroup_fullht0_real((_i20 - (tmp_3d_real.lb(1)) + (envgroup_fullht0_real.lb(1))), (_i21 - (tmp_3d_real.lb(2)) + (envgroup_fullht0_real.lb(2))), (_i22 - (tmp_3d_real.lb(3)) + (envgroup_fullht0_real.lb(3))), i);
          ukca_set_environment_3d_real(std::string(varnames(i)), tmp_3d_real, error_code, &(*error_message_p), &(*error_routine_p), nullptr);
        } }
        tmp_3d_real = decltype(tmp_3d_real)();
      }
    }
  }
  if (((error_code <= 0) && (envgroup_fullhtp1_real_p != nullptr))) {
    ukca_get_envgroup_varlists(error_code, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &varnames, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &(*error_message_p), &(*error_routine_p));
    if ((error_code <= 0)) {
      n = envgroup_fullhtp1_real.size(4);
      if ((n != varnames.size())) {
        throw std::runtime_error("ukca_step_control_3d_domain: lines 1335-1341 not ported (not run in the BOMEX reference)");
      } else if ((n > 0)) {
        tmp_3d_real = A3<double>(envgroup_fullhtp1_real.lb(1), envgroup_fullhtp1_real.ub(1), envgroup_fullhtp1_real.lb(2), envgroup_fullhtp1_real.ub(2), envgroup_fullhtp1_real.lb(3), envgroup_fullhtp1_real.ub(3));
        { const int _e23 = n;
        for (i = 1; i <= _e23; ++i) {
          for (int _i26 = tmp_3d_real.lb(3); _i26 <= tmp_3d_real.ub(3); ++_i26)
            for (int _i25 = tmp_3d_real.lb(2); _i25 <= tmp_3d_real.ub(2); ++_i25)
              for (int _i24 = tmp_3d_real.lb(1); _i24 <= tmp_3d_real.ub(1); ++_i24)
                tmp_3d_real(_i24, _i25, _i26) = envgroup_fullhtp1_real((_i24 - (tmp_3d_real.lb(1)) + (envgroup_fullhtp1_real.lb(1))), (_i25 - (tmp_3d_real.lb(2)) + (envgroup_fullhtp1_real.lb(2))), (_i26 - (tmp_3d_real.lb(3)) + (envgroup_fullhtp1_real.lb(3))), i);
          ukca_set_environment_3d_real(std::string(varnames(i)), tmp_3d_real, error_code, &(*error_message_p), &(*error_routine_p), nullptr);
        } }
        tmp_3d_real = decltype(tmp_3d_real)();
      }
    }
  }
  if (((error_code <= 0) && (envgroup_bllev_real_p != nullptr))) {
    ukca_get_envgroup_varlists(error_code, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &varnames, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &(*error_message_p), &(*error_routine_p));
    if ((error_code <= 0)) {
      n = envgroup_bllev_real.size(4);
      if ((n != varnames.size())) {
        throw std::runtime_error("ukca_step_control_3d_domain: lines 1377-1383 not ported (not run in the BOMEX reference)");
      } else if ((n > 0)) {
        tmp_3d_real = A3<double>(envgroup_bllev_real.lb(1), envgroup_bllev_real.ub(1), envgroup_bllev_real.lb(2), envgroup_bllev_real.ub(2), envgroup_bllev_real.lb(3), envgroup_bllev_real.ub(3));
        { const int _e27 = n;
        for (i = 1; i <= _e27; ++i) {
          for (int _i30 = tmp_3d_real.lb(3); _i30 <= tmp_3d_real.ub(3); ++_i30)
            for (int _i29 = tmp_3d_real.lb(2); _i29 <= tmp_3d_real.ub(2); ++_i29)
              for (int _i28 = tmp_3d_real.lb(1); _i28 <= tmp_3d_real.ub(1); ++_i28)
                tmp_3d_real(_i28, _i29, _i30) = envgroup_bllev_real((_i28 - (tmp_3d_real.lb(1)) + (envgroup_bllev_real.lb(1))), (_i29 - (tmp_3d_real.lb(2)) + (envgroup_bllev_real.lb(2))), (_i30 - (tmp_3d_real.lb(3)) + (envgroup_bllev_real.lb(3))), i);
          ukca_set_environment_3d_real(std::string(varnames(i)), tmp_3d_real, error_code, &(*error_message_p), &(*error_routine_p), nullptr);
        } }
        tmp_3d_real = decltype(tmp_3d_real)();
      }
    }
  }
  if (((error_code <= 0) && (envgroup_entlev_real_p != nullptr))) {
    ukca_get_envgroup_varlists(error_code, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &varnames, nullptr, nullptr, nullptr, nullptr, nullptr, &(*error_message_p), &(*error_routine_p));
    if ((error_code <= 0)) {
      n = envgroup_entlev_real.size(4);
      if ((n != varnames.size())) {
        throw std::runtime_error("ukca_step_control_3d_domain: lines 1418-1423 not ported (not run in the BOMEX reference)");
      } else if ((n > 0)) {
        tmp_3d_real = A3<double>(envgroup_entlev_real.lb(1), envgroup_entlev_real.ub(1), envgroup_entlev_real.lb(2), envgroup_entlev_real.ub(2), envgroup_entlev_real.lb(3), envgroup_entlev_real.ub(3));
        { const int _e31 = n;
        for (i = 1; i <= _e31; ++i) {
          for (int _i34 = tmp_3d_real.lb(3); _i34 <= tmp_3d_real.ub(3); ++_i34)
            for (int _i33 = tmp_3d_real.lb(2); _i33 <= tmp_3d_real.ub(2); ++_i33)
              for (int _i32 = tmp_3d_real.lb(1); _i32 <= tmp_3d_real.ub(1); ++_i32)
                tmp_3d_real(_i32, _i33, _i34) = envgroup_entlev_real((_i32 - (tmp_3d_real.lb(1)) + (envgroup_entlev_real.lb(1))), (_i33 - (tmp_3d_real.lb(2)) + (envgroup_entlev_real.lb(2))), (_i34 - (tmp_3d_real.lb(3)) + (envgroup_entlev_real.lb(3))), i);
          ukca_set_environment_3d_real(std::string(varnames(i)), tmp_3d_real, error_code, &(*error_message_p), &(*error_routine_p), nullptr);
        } }
        tmp_3d_real = decltype(tmp_3d_real)();
      }
    }
  }
  if (((error_code <= 0) && (envgroup_land_real_p != nullptr))) {
    ukca_get_envgroup_varlists(error_code, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &varnames, nullptr, nullptr, nullptr, nullptr, &(*error_message_p), &(*error_routine_p));
    if ((error_code <= 0)) {
      n = envgroup_land_real.size(2);
      if ((n != varnames.size())) {
        throw std::runtime_error("ukca_step_control_3d_domain: lines 1458-1463 not ported (not run in the BOMEX reference)");
      } else if ((n > 0)) {
        tmp_1d_real = A1<double>(envgroup_land_real.lb(1), envgroup_land_real.ub(1));
        { const int _e35 = n;
        for (i = 1; i <= _e35; ++i) {
          for (int _i36 = tmp_1d_real.lb(1); _i36 <= tmp_1d_real.ub(1); ++_i36)
            tmp_1d_real(_i36) = envgroup_land_real((_i36 - (tmp_1d_real.lb(1)) + (envgroup_land_real.lb(1))), i);
          ukca_set_environment_1d_real(std::string(varnames(i)), tmp_1d_real, error_code, &(*error_message_p), &(*error_routine_p), nullptr);
        } }
        tmp_1d_real = decltype(tmp_1d_real)();
      }
    }
  }
  if (((error_code <= 0) && (envgroup_landtile_real_p != nullptr))) {
    ukca_get_envgroup_varlists(error_code, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &varnames, nullptr, nullptr, nullptr, &(*error_message_p), &(*error_routine_p));
    if ((error_code <= 0)) {
      n = envgroup_landtile_real.size(3);
      if ((n != varnames.size())) {
        throw std::runtime_error("ukca_step_control_3d_domain: lines 1496-1501 not ported (not run in the BOMEX reference)");
      } else if ((n > 0)) {
        tmp_2d_real = A2<double>(envgroup_landtile_real.lb(1), envgroup_landtile_real.ub(1), envgroup_landtile_real.lb(2), envgroup_landtile_real.ub(2));
        { const int _e37 = n;
        for (i = 1; i <= _e37; ++i) {
          for (int _i39 = tmp_2d_real.lb(2); _i39 <= tmp_2d_real.ub(2); ++_i39)
            for (int _i38 = tmp_2d_real.lb(1); _i38 <= tmp_2d_real.ub(1); ++_i38)
              tmp_2d_real(_i38, _i39) = envgroup_landtile_real((_i38 - (tmp_2d_real.lb(1)) + (envgroup_landtile_real.lb(1))), (_i39 - (tmp_2d_real.lb(2)) + (envgroup_landtile_real.lb(2))), i);
          ukca_set_environment_2d_real(std::string(varnames(i)), tmp_2d_real, error_code, &(*error_message_p), &(*error_routine_p), nullptr);
        } }
        tmp_2d_real = decltype(tmp_2d_real)();
      }
    }
  }
  if (((error_code <= 0) && (envgroup_landtile_logical_p != nullptr))) {
    ukca_get_envgroup_varlists(error_code, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &varnames, nullptr, nullptr, &(*error_message_p), &(*error_routine_p));
    if ((error_code <= 0)) {
      n = envgroup_landtile_logical.size(3);
      if ((n != varnames.size())) {
        throw std::runtime_error("ukca_step_control_3d_domain: lines 1534-1539 not ported (not run in the BOMEX reference)");
      } else if ((n > 0)) {
        tmp_2d_logical = A2<lg>(envgroup_landtile_logical.lb(1), envgroup_landtile_logical.ub(1), envgroup_landtile_logical.lb(2), envgroup_landtile_logical.ub(2));
        { const int _e40 = n;
        for (i = 1; i <= _e40; ++i) {
          for (int _i42 = tmp_2d_logical.lb(2); _i42 <= tmp_2d_logical.ub(2); ++_i42)
            for (int _i41 = tmp_2d_logical.lb(1); _i41 <= tmp_2d_logical.ub(1); ++_i41)
              tmp_2d_logical(_i41, _i42) = envgroup_landtile_logical((_i41 - (tmp_2d_logical.lb(1)) + (envgroup_landtile_logical.lb(1))), (_i42 - (tmp_2d_logical.lb(2)) + (envgroup_landtile_logical.lb(2))), i);
          ukca_set_environment_2d_logical(std::string(varnames(i)), tmp_2d_logical, error_code, &(*error_message_p), &(*error_routine_p), nullptr);
        } }
        tmp_2d_logical = decltype(tmp_2d_logical)();
      }
    }
  }
  if (((error_code <= 0) && (envgroup_landpft_real_p != nullptr))) {
    ukca_get_envgroup_varlists(error_code, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &varnames, nullptr, &(*error_message_p), &(*error_routine_p));
    if ((error_code <= 0)) {
      n = envgroup_landpft_real.size(3);
      if ((n != varnames.size())) {
        throw std::runtime_error("ukca_step_control_3d_domain: lines 1574-1579 not ported (not run in the BOMEX reference)");
      } else if ((n > 0)) {
        tmp_2d_real = A2<double>(envgroup_landpft_real.lb(1), envgroup_landpft_real.ub(1), envgroup_landpft_real.lb(2), envgroup_landpft_real.ub(2));
        { const int _e43 = n;
        for (i = 1; i <= _e43; ++i) {
          for (int _i45 = tmp_2d_real.lb(2); _i45 <= tmp_2d_real.ub(2); ++_i45)
            for (int _i44 = tmp_2d_real.lb(1); _i44 <= tmp_2d_real.ub(1); ++_i44)
              tmp_2d_real(_i44, _i45) = envgroup_landpft_real((_i44 - (tmp_2d_real.lb(1)) + (envgroup_landpft_real.lb(1))), (_i45 - (tmp_2d_real.lb(2)) + (envgroup_landpft_real.lb(2))), i);
          ukca_set_environment_2d_real(std::string(varnames(i)), tmp_2d_real, error_code, &(*error_message_p), &(*error_routine_p), nullptr);
        } }
        tmp_2d_real = decltype(tmp_2d_real)();
      }
    }
  }
  if (((error_code <= 0) && (envgroup_fullhtphot_real_p != nullptr))) {
    ukca_get_envgroup_varlists(error_code, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &varnames, &(*error_message_p), &(*error_routine_p));
    if ((error_code <= 0)) {
      n = envgroup_fullhtphot_real.size(5);
      if ((n != varnames.size())) {
        throw std::runtime_error("ukca_step_control_3d_domain: lines 1616-1621 not ported (not run in the BOMEX reference)");
      } else if ((n > 0)) {
        tmp_4d_real = A4<double>(envgroup_fullhtphot_real.lb(1), envgroup_fullhtphot_real.ub(1), envgroup_fullhtphot_real.lb(2), envgroup_fullhtphot_real.ub(2), envgroup_fullhtphot_real.lb(3), envgroup_fullhtphot_real.ub(3), envgroup_fullhtphot_real.lb(4), envgroup_fullhtphot_real.ub(4));
        { const int _e46 = n;
        for (i = 1; i <= _e46; ++i) {
          for (int _i50 = tmp_4d_real.lb(4); _i50 <= tmp_4d_real.ub(4); ++_i50)
            for (int _i49 = tmp_4d_real.lb(3); _i49 <= tmp_4d_real.ub(3); ++_i49)
              for (int _i48 = tmp_4d_real.lb(2); _i48 <= tmp_4d_real.ub(2); ++_i48)
                for (int _i47 = tmp_4d_real.lb(1); _i47 <= tmp_4d_real.ub(1); ++_i47)
                  tmp_4d_real(_i47, _i48, _i49, _i50) = envgroup_fullhtphot_real((_i47 - (tmp_4d_real.lb(1)) + (envgroup_fullhtphot_real.lb(1))), (_i48 - (tmp_4d_real.lb(2)) + (envgroup_fullhtphot_real.lb(2))), (_i49 - (tmp_4d_real.lb(3)) + (envgroup_fullhtphot_real.lb(3))), (_i50 - (tmp_4d_real.lb(4)) + (envgroup_fullhtphot_real.lb(4))), i);
          ukca_set_environment_4d_real(std::string(varnames(i)), tmp_4d_real, error_code, &(*error_message_p), &(*error_routine_p), nullptr);
        } }
        tmp_4d_real = decltype(tmp_4d_real)();
      }
    }
  }
  if ((error_code <= 0)) {
    get_registered_ems_info(n_flat_ems, n_fullht_ems, l_ndim_order);
    if ((!l_ndim_order)) {
      throw std::runtime_error("ukca_step_control_3d_domain: lines 1657-1661 not ported (not run in the BOMEX reference)");
    }
    emiss_id = 0;
  }
  if (((error_code <= 0) && (n_flat_ems > 0))) {
    if ((emissions_flat_p != nullptr)) {
      n = emissions_flat.size(3);
    } else {
      n = 0;
    }
    if ((n != n_flat_ems)) {
      throw std::runtime_error("ukca_step_control_3d_domain: lines 1680-1685 not ported (not run in the BOMEX reference)");
    } else {
      tmp_3d_real = A3<double>(1, emissions_flat.size(1), 1, 1, 1, 1);
      { const int _e51 = n;
      for (i = 1; i <= _e51; ++i) {
        emiss_id = (emiss_id + 1);
        for (int _i52 = tmp_3d_real.lb(1); _i52 <= tmp_3d_real.ub(1); ++_i52)
          tmp_3d_real(_i52, 1, 1) = emissions_flat((_i52 - (tmp_3d_real.lb(1)) + (emissions_flat.lb(1))), 1, i);
        ukca_set_emission(emiss_id, tmp_3d_real.view(), nullptr);
      } }
      tmp_3d_real = decltype(tmp_3d_real)();
    }
  }
  if (((error_code <= 0) && (n_fullht_ems > 0))) {
    if ((emissions_fullht_p != nullptr)) {
      n = emissions_fullht.size(4);
    } else {
      n = 0;
    }
    if ((n != n_fullht_ems)) {
      throw std::runtime_error("ukca_step_control_3d_domain: lines 1715-1720 not ported (not run in the BOMEX reference)");
    } else {
      { const int _e53 = n;
      for (i = 1; i <= _e53; ++i) {
        emiss_id = (emiss_id + 1);
        ukca_set_emission(emiss_id, V3<double>{&emissions_fullht(emissions_fullht.lb(1), emissions_fullht.lb(2), emissions_fullht.lb(3), i), 1, (emissions_fullht.ub(1)) - (emissions_fullht.lb(1)) + 1, 1, (emissions_fullht.ub(2)) - (emissions_fullht.lb(2)) + 1, 1, (emissions_fullht.ub(3)) - (emissions_fullht.lb(3)) + 1}, nullptr);
      } }
    }
  }
  if ((error_code <= 0)) {
    ukca_step_3d_domain(timestep_number, ptr(current_time), tracer_data, ntp_data, r_theta_levels.view(), r_rho_levels.view(), error_code, previous_time_p, nullptr, diag_status_flat_real_p, diag_status_fullht_real_p, diag_data_flat_real_p, diag_data_fullht_real_p, &(*error_message_p), &(*error_routine_p));
  }
  return;
}

}  // namespace lfric::physics::uk
