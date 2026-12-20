// photol_kernel_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "interfaces/physics_schemes_interface/ukca/gen/photol_kernel_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "interfaces/physics_schemes_interface/ukca/modules/constants_mod.hpp"
#include "interfaces/jules_interface/modules/jules_control_init_mod.hpp"
#include "interfaces/physics_schemes_interface/ukca/modules/um_ukca_init_mod.hpp"
#include "interfaces/physics_schemes_interface/ukca/modules/chemistry_config_mod.hpp"
#include "ukca/modules/photol_fieldname_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "ukca/gen/photol_step_control.hpp"

namespace lfric::physics::uk {

// photol_code (photol_kernel_mod.f90 lines 154-849)
void photol_code(int nlayers, int seg_len, double* photol_rates_p, int current_time_year, int current_time_month, int current_time_day, int current_time_hour, int current_time_minute, int current_time_second, int current_time_daynum, int previous_time_hour, int previous_time_minute, int previous_time_second, double* o3_p, double* theta_wth_p, double* exner_in_wth_p, double* height_wth_p, double* m_cl_n_p, double* m_cf_n_p, double* rel_humid_frac_p, double* conv_cloud_amount_p, double* area_cloud_frac_p, double* sulp_accum_p, double* sulp_aitken_p, double* aod_sulp_accum_p, double* aod_sulp_aitken_p, double* photol_rad_jo2_p, double* photol_rad_jo2b_p, double* height_w3_p, double* exner_in_w3_p, double* tile_fraction_p, double* latitude_p, double* longitude_p, double* sin_stellar_declination_rts_p, double* stellar_eqn_of_time_rts_p, double* conv_cloud_lwp_p, double* surf_albedo_p, double* conv_cloud_base_p, double* conv_cloud_top_p, int ndf_nphot, int undf_nphot, int* map_nphot_p, int ndf_wth, int undf_wth, int* map_wth_p, int ndf_w3, int undf_w3, int* map_w3_p, int ndf_tile, int undf_tile, int* map_tile_p, int ndf_2d, int undf_2d, int* map_2d_p) {
  using constants_mod::radians_to_degrees;
  using jules_control_init_mod::n_land_tile;
  using um_ukca_init_mod::n_phot_spc;
  using um_ukca_init_mod::n_phot_flds_req;
  using um_ukca_init_mod::ratj_data;
  using um_ukca_init_mod::ratj_varnames;
  using um_ukca_init_mod::photol_fldnames_scalar_real;
  using um_ukca_init_mod::photol_fldnames_flat_integer;
  using um_ukca_init_mod::photol_fldnames_flat_real;
  using um_ukca_init_mod::photol_fldnames_fullht_real;
  using um_ukca_init_mod::photol_fldnames_fullht0_real;
  using chemistry_config_mod::photol_scheme;
  using chemistry_config_mod::photol_scheme_fastjx;
  const auto& photol_fldname_aod_sulph_aitk = photol_fieldname_mod::fldname_aod_sulph_aitk;
  const auto& photol_fldname_aod_sulph_accum = photol_fieldname_mod::fldname_aod_sulph_accum;
  const auto& photol_fldname_area_cloud_fraction = photol_fieldname_mod::fldname_area_cloud_fraction;
  const auto& photol_fldname_conv_cloud_amount = photol_fieldname_mod::fldname_conv_cloud_amount;
  const auto& photol_fldname_conv_cloud_base = photol_fieldname_mod::fldname_conv_cloud_base;
  const auto& photol_fldname_conv_cloud_lwp = photol_fieldname_mod::fldname_conv_cloud_lwp;
  const auto& photol_fldname_conv_cloud_top = photol_fieldname_mod::fldname_conv_cloud_top;
  const auto& photol_fldname_cos_latitude = photol_fieldname_mod::fldname_cos_latitude;
  const auto& photol_fldname_equation_of_time = photol_fieldname_mod::fldname_equation_of_time;
  const auto& photol_fldname_land_fraction = photol_fieldname_mod::fldname_land_fraction;
  const auto& photol_fldname_longitude = photol_fieldname_mod::fldname_longitude;
  const auto& photol_fldname_ozone_mmr = photol_fieldname_mod::fldname_ozone_mmr;
  const auto& photol_fldname_p_layer_boundaries = photol_fieldname_mod::fldname_p_layer_boundaries;
  const auto& photol_fldname_p_theta_levels = photol_fieldname_mod::fldname_p_theta_levels;
  const auto& photol_fldname_qcf = photol_fieldname_mod::fldname_qcf;
  const auto& photol_fldname_qcl = photol_fieldname_mod::fldname_qcl;
  const auto& photol_fldname_rad_ctl_jo2 = photol_fieldname_mod::fldname_rad_ctl_jo2;
  const auto& photol_fldname_rad_ctl_jo2b = photol_fieldname_mod::fldname_rad_ctl_jo2b;
  const auto& photol_fldname_r_rho_levels = photol_fieldname_mod::fldname_r_rho_levels;
  const auto& photol_fldname_r_theta_levels = photol_fieldname_mod::fldname_r_theta_levels;
  const auto& photol_fldname_sec_since_midnight = photol_fieldname_mod::fldname_sec_since_midnight;
  const auto& photol_fldname_sin_declination = photol_fieldname_mod::fldname_sin_declination;
  const auto& photol_fldname_sin_latitude = photol_fieldname_mod::fldname_sin_latitude;
  const auto& photol_fldname_so4_aitken = photol_fieldname_mod::fldname_so4_aitken;
  const auto& photol_fldname_so4_accum = photol_fieldname_mod::fldname_so4_accum;
  const auto& photol_fldname_surf_albedo = photol_fieldname_mod::fldname_surf_albedo;
  const auto& photol_fldname_t_theta_levels = photol_fieldname_mod::fldname_t_theta_levels;
  const auto& photol_fldname_tan_latitude = photol_fieldname_mod::fldname_tan_latitude;
  const auto& photol_fldname_z_top_of_model = photol_fieldname_mod::fldname_z_top_of_model;
  using planet_constants_mod::p_zero;
  using planet_constants_mod::kappa;
  using planet_constants_mod::planet_radius;
  V1<double> photol_rates{photol_rates_p, 1};
  V1<double> o3{o3_p, 1};
  V1<double> theta_wth{theta_wth_p, 1};
  V1<double> exner_in_wth{exner_in_wth_p, 1};
  V1<double> height_wth{height_wth_p, 1};
  V1<double> m_cl_n{m_cl_n_p, 1};
  V1<double> m_cf_n{m_cf_n_p, 1};
  V1<double> rel_humid_frac{rel_humid_frac_p, 1};
  V1<double> conv_cloud_amount{conv_cloud_amount_p, 1};
  V1<double> area_cloud_frac{area_cloud_frac_p, 1};
  V1<double> sulp_accum{sulp_accum_p, 1};
  V1<double> sulp_aitken{sulp_aitken_p, 1};
  V1<double> aod_sulp_accum{aod_sulp_accum_p, 1};
  V1<double> aod_sulp_aitken{aod_sulp_aitken_p, 1};
  V1<double> photol_rad_jo2{photol_rad_jo2_p, 1};
  V1<double> photol_rad_jo2b{photol_rad_jo2b_p, 1};
  V1<double> height_w3{height_w3_p, 1};
  V1<double> exner_in_w3{exner_in_w3_p, 1};
  V1<double> tile_fraction{tile_fraction_p, 1};
  V1<double> latitude{latitude_p, 1};
  V1<double> longitude{longitude_p, 1};
  V1<double> sin_stellar_declination_rts{sin_stellar_declination_rts_p, 1};
  V1<double> stellar_eqn_of_time_rts{stellar_eqn_of_time_rts_p, 1};
  V1<double> conv_cloud_lwp{conv_cloud_lwp_p, 1};
  V1<double> surf_albedo{surf_albedo_p, 1};
  V1<double> conv_cloud_base{conv_cloud_base_p, 1};
  V1<double> conv_cloud_top{conv_cloud_top_p, 1};
  V2<int> map_nphot{map_nphot_p, 1, (ndf_nphot), 1, (seg_len)};
  V2<int> map_wth{map_wth_p, 1, (ndf_wth), 1, (seg_len)};
  V2<int> map_w3{map_w3_p, 1, (ndf_w3), 1, (seg_len)};
  V2<int> map_tile{map_tile_p, 1, (ndf_tile), 1, (seg_len)};
  V2<int> map_2d{map_2d_p, 1, (ndf_2d), 1, (seg_len)};
  [[maybe_unused]] A1<int> current_time(1, 7);
  [[maybe_unused]] double sec_since_midnight = uninit_value<double>();
  [[maybe_unused]] A1<double> fldgroup_scalar_real;
  [[maybe_unused]] A3<int> fldgroup_flat_integer;
  [[maybe_unused]] A3<double> fldgroup_flat_real;
  [[maybe_unused]] A4<double> fldgroup_fullht_real;
  [[maybe_unused]] A4<double> fldgroup_fullht0_real;
  [[maybe_unused]] A5<double> fldgroup_fullhtphot_real;
  [[maybe_unused]] A3<double> r_theta_levels(1, seg_len, 1, 1, 0, nlayers);
  [[maybe_unused]] A3<double> r_rho_levels(1, seg_len, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> t_theta_levels(1, seg_len, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> p_theta_levels(1, seg_len, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> p_layer_boundaries(1, seg_len, 1, 1, 0, nlayers);
  [[maybe_unused]] A2<double> frac_land(1, seg_len, 1, 1);
  [[maybe_unused]] A4<double> photol_rates_loc;
  [[maybe_unused]] double z_top_of_model = uninit_value<double>();
  [[maybe_unused]] int m_fields = uninit_value<int>();
  [[maybe_unused]] int n_land_pts = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int m = uninit_value<int>();
  [[maybe_unused]] int n = uninit_value<int>();
  [[maybe_unused]] int jp1 = uninit_value<int>();
  [[maybe_unused]] int error_code = uninit_value<int>();
  [[maybe_unused]] A1<std::string> env_fldnames_avail;
  std::string photol_errmsg;
  std::string photol_errproc;
  if ((!env_fldnames_avail.allocated())) {
    env_fldnames_avail = A1<std::string>(1, n_phot_flds_req);
    for (int _i1 = env_fldnames_avail.lb(1); _i1 <= env_fldnames_avail.ub(1); ++_i1)
      env_fldnames_avail(_i1) = "";
  }
  current_time(1) = static_cast<int>(current_time_year);
  current_time(2) = static_cast<int>(current_time_month);
  current_time(3) = static_cast<int>(current_time_day);
  current_time(4) = static_cast<int>(current_time_hour);
  current_time(5) = static_cast<int>(current_time_minute);
  current_time(6) = static_cast<int>(current_time_second);
  current_time(7) = static_cast<int>(current_time_daynum);
  sec_since_midnight = static_cast<double>(((((previous_time_hour * 3600) + (previous_time_minute * 60)) + previous_time_second)));
  { const int _e2 = seg_len;
  for (i = 1; i <= _e2; ++i) {
    { const int _e3 = nlayers;
    for (k = 1; k <= _e3; ++k) {
      t_theta_levels(i, 1, k) = (static_cast<double>(exner_in_wth((map_wth(1, i) + k))) * static_cast<double>(theta_wth((map_wth(1, i) + k))));
    } }
  } }
  { const int _e4 = seg_len;
  for (i = 1; i <= _e4; ++i) {
    { const int _e5 = nlayers;
    for (k = 1; k <= _e5; ++k) {
      p_theta_levels(i, 1, k) = (p_zero * frpow(static_cast<double>(exner_in_wth((map_wth(1, i) + k))), ((1.0 / kappa))));
    } }
  } }
  { const int _e6 = seg_len;
  for (i = 1; i <= _e6; ++i) {
    p_layer_boundaries(i, 1, 0) = (p_zero * frpow(static_cast<double>(exner_in_wth((map_wth(1, i) + 0))), ((1.0 / kappa))));
    { const int _e7 = (nlayers - 1);
    for (k = 1; k <= _e7; ++k) {
      p_layer_boundaries(i, 1, k) = (p_zero * frpow(static_cast<double>(exner_in_w3(((map_w3(1, i) + k) - 1))), ((1.0 / kappa))));
    } }
    p_layer_boundaries(i, 1, nlayers) = p_theta_levels(i, 1, nlayers);
  } }
  z_top_of_model = static_cast<double>(height_wth((map_wth(1, 1) + nlayers)));
  if ((photol_scheme == photol_scheme_fastjx)) {
    { const int _e8 = seg_len;
    for (i = 1; i <= _e8; ++i) {
      { const int _e9 = nlayers;
      for (k = 0; k <= _e9; ++k) {
        r_theta_levels(i, 1, k) = (static_cast<double>(height_wth((map_wth(1, i) + k))) + planet_radius);
      } }
    } }
    { const int _e10 = seg_len;
    for (i = 1; i <= _e10; ++i) {
      { const int _e11 = nlayers;
      for (k = 1; k <= _e11; ++k) {
        r_rho_levels(i, 1, k) = (static_cast<double>(height_w3(((map_w3(1, i) + k) - 1))) + planet_radius);
      } }
    } }
    for (int _i13 = 1; _i13 <= 1; ++_i13)
      for (int _i12 = 1; _i12 <= seg_len; ++_i12)
        frac_land(_i12, _i13) = 0.0;
    { const int _e14 = seg_len;
    for (i = 1; i <= _e14; ++i) {
      { const int _e15 = n_land_tile;
      for (m = 1; m <= _e15; ++m) {
        frac_land(i, 1) = (frac_land(i, 1) + static_cast<double>(tile_fraction(((map_tile(1, i) + m) - 1))));
      } }
    } }
  } else {
    for (int _i18 = 0; _i18 <= nlayers; ++_i18)
      for (int _i17 = 1; _i17 <= 1; ++_i17)
        for (int _i16 = 1; _i16 <= seg_len; ++_i16)
          r_theta_levels(_i16, _i17, _i18) = 0.0;
    for (int _i21 = 1; _i21 <= nlayers; ++_i21)
      for (int _i20 = 1; _i20 <= 1; ++_i20)
        for (int _i19 = 1; _i19 <= seg_len; ++_i19)
          r_rho_levels(_i19, _i20, _i21) = 0.0;
    for (int _i23 = 1; _i23 <= 1; ++_i23)
      for (int _i22 = 1; _i22 <= seg_len; ++_i22)
        frac_land(_i22, _i23) = 0.0;
  }
  n = 0;
  m_fields = photol_fldnames_scalar_real.size();
  if ((m_fields > 0)) {
    fldgroup_scalar_real = A1<double>(1, m_fields);
    for (int _i24 = fldgroup_scalar_real.lb(1); _i24 <= fldgroup_scalar_real.ub(1); ++_i24)
      fldgroup_scalar_real(_i24) = 0.0;
    { const int _e25 = m_fields;
    for (m = 1; m <= _e25; ++m) {
      { const auto _c26 = photol_fldnames_scalar_real(m);
      if (fstreq(std::string(_c26), std::string(photol_fldname_equation_of_time))) {
        fldgroup_scalar_real(m) = static_cast<double>(stellar_eqn_of_time_rts(map_2d(1, 1)));
        append_fieldname(n, std::string(photol_fldname_equation_of_time), env_fldnames_avail.view());
      }
      else if (fstreq(std::string(_c26), std::string(photol_fldname_sec_since_midnight))) {
        fldgroup_scalar_real(m) = sec_since_midnight;
        append_fieldname(n, std::string(photol_fldname_sec_since_midnight), env_fldnames_avail.view());
      }
      else if (fstreq(std::string(_c26), std::string(photol_fldname_sin_declination))) {
        fldgroup_scalar_real(m) = static_cast<double>(sin_stellar_declination_rts(map_2d(1, 1)));
        append_fieldname(n, std::string(photol_fldname_sin_declination), env_fldnames_avail.view());
      }
      else if (fstreq(std::string(_c26), std::string(photol_fldname_z_top_of_model))) {
        throw std::runtime_error("photol_code: lines 492-494 not ported (not run in the BOMEX reference)");
      }
      else {
      }
      }
    } }
  } else {
    throw std::runtime_error("photol_code: lines 505-505 not ported (not run in the BOMEX reference)");
  }
  m_fields = photol_fldnames_flat_integer.size();
  if ((m_fields > 0)) {
    fldgroup_flat_integer = A3<int>(1, seg_len, 1, 1, 1, m_fields);
    for (int _i29 = fldgroup_flat_integer.lb(3); _i29 <= fldgroup_flat_integer.ub(3); ++_i29)
      for (int _i28 = fldgroup_flat_integer.lb(2); _i28 <= fldgroup_flat_integer.ub(2); ++_i28)
        for (int _i27 = fldgroup_flat_integer.lb(1); _i27 <= fldgroup_flat_integer.ub(1); ++_i27)
          fldgroup_flat_integer(_i27, _i28, _i29) = 0;
    { const int _e30 = m_fields;
    for (m = 1; m <= _e30; ++m) {
      { const auto _c31 = photol_fldnames_flat_integer(m);
      if (fstreq(std::string(_c31), std::string(photol_fldname_conv_cloud_base))) {
        { const int _e32 = seg_len;
        for (i = 1; i <= _e32; ++i) {
          fldgroup_flat_integer(i, 1, m) = static_cast<int>(conv_cloud_base(map_2d(1, i)));
        } }
        append_fieldname(n, std::string(photol_fldname_conv_cloud_base), env_fldnames_avail.view());
      }
      else if (fstreq(std::string(_c31), std::string(photol_fldname_conv_cloud_top))) {
        { const int _e33 = seg_len;
        for (i = 1; i <= _e33; ++i) {
          fldgroup_flat_integer(i, 1, m) = static_cast<int>(conv_cloud_top(map_2d(1, i)));
        } }
        append_fieldname(n, std::string(photol_fldname_conv_cloud_top), env_fldnames_avail.view());
      }
      else {
      }
      }
    } }
  } else {
    throw std::runtime_error("photol_code: lines 538-538 not ported (not run in the BOMEX reference)");
  }
  m_fields = photol_fldnames_flat_real.size();
  if ((m_fields > 0)) {
    fldgroup_flat_real = A3<double>(1, seg_len, 1, 1, 1, m_fields);
    for (int _i36 = fldgroup_flat_real.lb(3); _i36 <= fldgroup_flat_real.ub(3); ++_i36)
      for (int _i35 = fldgroup_flat_real.lb(2); _i35 <= fldgroup_flat_real.ub(2); ++_i35)
        for (int _i34 = fldgroup_flat_real.lb(1); _i34 <= fldgroup_flat_real.ub(1); ++_i34)
          fldgroup_flat_real(_i34, _i35, _i36) = 0.0;
    { const int _e37 = m_fields;
    for (m = 1; m <= _e37; ++m) {
      { const auto _c38 = photol_fldnames_flat_real(m);
      if (fstreq(std::string(_c38), std::string(photol_fldname_conv_cloud_lwp))) {
        { const int _e_h = seg_len;  // hand: lines 550-554
        for (i = 1; i <= _e_h; ++i) {
          fldgroup_flat_real(i, 1, m) = static_cast<double>(conv_cloud_lwp(map_2d(1, i)));
        } }
        append_fieldname(n, std::string(photol_fldname_conv_cloud_lwp), env_fldnames_avail.view());
      }
      else if (fstreq(std::string(_c38), std::string(photol_fldname_cos_latitude))) {
        { const int _e39 = seg_len;
        for (i = 1; i <= _e39; ++i) {
          fldgroup_flat_real(i, 1, m) = static_cast<double>(std::cos(latitude(map_2d(1, i))));
        } }
        append_fieldname(n, std::string(photol_fldname_cos_latitude), env_fldnames_avail.view());
      }
      else if (fstreq(std::string(_c38), std::string(photol_fldname_land_fraction))) {
        { const int _e40 = seg_len;
        for (i = 1; i <= _e40; ++i) {
          fldgroup_flat_real(i, 1, m) = frac_land(i, 1);
        } }
        append_fieldname(n, std::string(photol_fldname_land_fraction), env_fldnames_avail.view());
      }
      else if (fstreq(std::string(_c38), std::string(photol_fldname_longitude))) {
        { const int _e41 = seg_len;
        for (i = 1; i <= _e41; ++i) {
          fldgroup_flat_real(i, 1, m) = static_cast<double>((radians_to_degrees * longitude(map_2d(1, i))));
          if ((fldgroup_flat_real(i, 1, m) < 0.0)) {
            fldgroup_flat_real(i, 1, m) = (fldgroup_flat_real(i, 1, m) + 360.0);
          }
        } }
        append_fieldname(n, std::string(photol_fldname_longitude), env_fldnames_avail.view());
      }
      else if (fstreq(std::string(_c38), std::string(photol_fldname_sin_latitude))) {
        { const int _e42 = seg_len;
        for (i = 1; i <= _e42; ++i) {
          fldgroup_flat_real(i, 1, m) = static_cast<double>(std::sin(latitude(map_2d(1, i))));
        } }
        append_fieldname(n, std::string(photol_fldname_sin_latitude), env_fldnames_avail.view());
      }
      else if (fstreq(std::string(_c38), std::string(photol_fldname_surf_albedo))) {
        { const int _e43 = seg_len;
        for (i = 1; i <= _e43; ++i) {
          fldgroup_flat_real(i, 1, m) = static_cast<double>(surf_albedo(map_2d(1, i)));
        } }
        append_fieldname(n, std::string(photol_fldname_surf_albedo), env_fldnames_avail.view());
      }
      else if (fstreq(std::string(_c38), std::string(photol_fldname_tan_latitude))) {
        { const int _e44 = seg_len;
        for (i = 1; i <= _e44; ++i) {
          fldgroup_flat_real(i, 1, m) = static_cast<double>(std::tan(latitude(map_2d(1, i))));
        } }
        append_fieldname(n, std::string(photol_fldname_tan_latitude), env_fldnames_avail.view());
      }
      else {
      }
      }
    } }
  } else {
    throw std::runtime_error("photol_code: lines 610-610 not ported (not run in the BOMEX reference)");
  }
  m_fields = photol_fldnames_fullht_real.size();
  if ((m_fields > 0)) {
    fldgroup_fullht_real = A4<double>(1, seg_len, 1, 1, 1, nlayers, 1, m_fields);
    for (int _i48 = fldgroup_fullht_real.lb(4); _i48 <= fldgroup_fullht_real.ub(4); ++_i48)
      for (int _i47 = fldgroup_fullht_real.lb(3); _i47 <= fldgroup_fullht_real.ub(3); ++_i47)
        for (int _i46 = fldgroup_fullht_real.lb(2); _i46 <= fldgroup_fullht_real.ub(2); ++_i46)
          for (int _i45 = fldgroup_fullht_real.lb(1); _i45 <= fldgroup_fullht_real.ub(1); ++_i45)
            fldgroup_fullht_real(_i45, _i46, _i47, _i48) = 0.0;
    { const int _e49 = m_fields;
    for (m = 1; m <= _e49; ++m) {
      { const auto _c50 = photol_fldnames_fullht_real(m);
      if (fstreq(std::string(_c50), std::string(photol_fldname_aod_sulph_aitk))) {
        { const int _e51 = seg_len;
        for (i = 1; i <= _e51; ++i) {
          { const int _e52 = nlayers;
          for (k = 1; k <= _e52; ++k) {
            fldgroup_fullht_real(i, 1, k, m) = static_cast<double>(aod_sulp_aitken((map_wth(1, i) + k)));
          } }
        } }
        append_fieldname(n, std::string(photol_fldname_aod_sulph_aitk), env_fldnames_avail.view());
      }
      else if (fstreq(std::string(_c50), std::string(photol_fldname_aod_sulph_accum))) {
        { const int _e53 = seg_len;
        for (i = 1; i <= _e53; ++i) {
          { const int _e54 = nlayers;
          for (k = 1; k <= _e54; ++k) {
            fldgroup_fullht_real(i, 1, k, m) = static_cast<double>(aod_sulp_accum((map_wth(1, i) + k)));
          } }
        } }
        append_fieldname(n, std::string(photol_fldname_aod_sulph_accum), env_fldnames_avail.view());
      }
      else if (fstreq(std::string(_c50), std::string(photol_fldname_area_cloud_fraction))) {
        { const int _e55 = seg_len;
        for (i = 1; i <= _e55; ++i) {
          { const int _e56 = nlayers;
          for (k = 1; k <= _e56; ++k) {
            fldgroup_fullht_real(i, 1, k, m) = static_cast<double>(area_cloud_frac((map_wth(1, i) + k)));
          } }
        } }
        append_fieldname(n, std::string(photol_fldname_area_cloud_fraction), env_fldnames_avail.view());
      }
      else if (fstreq(std::string(_c50), std::string(photol_fldname_conv_cloud_amount))) {
        { const int _e_h = seg_len;  // hand: lines 652-659
        for (i = 1; i <= _e_h; ++i) {
          { const int _e_k = nlayers;
          for (k = 1; k <= _e_k; ++k) {
            fldgroup_fullht_real(i, 1, k, m) = static_cast<double>(conv_cloud_amount((map_wth(1, i) + k)));
          } }
        } }
        append_fieldname(n, std::string(photol_fldname_conv_cloud_amount), env_fldnames_avail.view());
      }
      else if (fstreq(std::string(_c50), std::string(photol_fldname_ozone_mmr))) {
        { const int _e57 = seg_len;
        for (i = 1; i <= _e57; ++i) {
          { const int _e58 = nlayers;
          for (k = 1; k <= _e58; ++k) {
            fldgroup_fullht_real(i, 1, k, m) = static_cast<double>(o3((map_wth(1, i) + k)));
          } }
        } }
        append_fieldname(n, std::string(photol_fldname_ozone_mmr), env_fldnames_avail.view());
      }
      else if (fstreq(std::string(_c50), std::string(photol_fldname_p_theta_levels))) {
        { const int _e59 = seg_len;
        for (i = 1; i <= _e59; ++i) {
          { const int _e60 = nlayers;
          for (k = 1; k <= _e60; ++k) {
            fldgroup_fullht_real(i, 1, k, m) = p_theta_levels(i, 1, k);
          } }
        } }
        append_fieldname(n, std::string(photol_fldname_p_theta_levels), env_fldnames_avail.view());
      }
      else if (fstreq(std::string(_c50), std::string(photol_fldname_qcf))) {
        { const int _e61 = seg_len;
        for (i = 1; i <= _e61; ++i) {
          { const int _e62 = nlayers;
          for (k = 1; k <= _e62; ++k) {
            fldgroup_fullht_real(i, 1, k, m) = static_cast<double>(m_cf_n((map_wth(1, i) + k)));
          } }
        } }
        append_fieldname(n, std::string(photol_fldname_qcf), env_fldnames_avail.view());
      }
      else if (fstreq(std::string(_c50), std::string(photol_fldname_qcl))) {
        { const int _e63 = seg_len;
        for (i = 1; i <= _e63; ++i) {
          { const int _e64 = nlayers;
          for (k = 1; k <= _e64; ++k) {
            fldgroup_fullht_real(i, 1, k, m) = static_cast<double>(m_cl_n((map_wth(1, i) + k)));
          } }
        } }
        append_fieldname(n, std::string(photol_fldname_qcl), env_fldnames_avail.view());
      }
      else if (fstreq(std::string(_c50), std::string(photol_fldname_rad_ctl_jo2))) {
        throw std::runtime_error("photol_code: lines 697-704 not ported (not run in the BOMEX reference)");
      }
      else if (fstreq(std::string(_c50), std::string(photol_fldname_rad_ctl_jo2b))) {
        throw std::runtime_error("photol_code: lines 707-714 not ported (not run in the BOMEX reference)");
      }
      else if (fstreq(std::string(_c50), std::string(photol_fldname_r_rho_levels))) {
        { const int _e65 = seg_len;
        for (i = 1; i <= _e65; ++i) {
          { const int _e66 = nlayers;
          for (k = 1; k <= _e66; ++k) {
            fldgroup_fullht_real(i, 1, k, m) = r_rho_levels(i, 1, k);
          } }
        } }
        append_fieldname(n, std::string(photol_fldname_r_rho_levels), env_fldnames_avail.view());
      }
      else if (fstreq(std::string(_c50), std::string(photol_fldname_so4_accum))) {
        { const int _e67 = seg_len;
        for (i = 1; i <= _e67; ++i) {
          { const int _e68 = nlayers;
          for (k = 1; k <= _e68; ++k) {
            fldgroup_fullht_real(i, 1, k, m) = static_cast<double>(sulp_accum((map_wth(1, i) + k)));
          } }
        } }
        append_fieldname(n, std::string(photol_fldname_so4_accum), env_fldnames_avail.view());
      }
      else if (fstreq(std::string(_c50), std::string(photol_fldname_so4_aitken))) {
        { const int _e69 = seg_len;
        for (i = 1; i <= _e69; ++i) {
          { const int _e70 = nlayers;
          for (k = 1; k <= _e70; ++k) {
            fldgroup_fullht_real(i, 1, k, m) = static_cast<double>(sulp_aitken((map_wth(1, i) + k)));
          } }
        } }
        append_fieldname(n, std::string(photol_fldname_so4_aitken), env_fldnames_avail.view());
      }
      else if (fstreq(std::string(_c50), std::string(photol_fldname_t_theta_levels))) {
        { const int _e71 = seg_len;
        for (i = 1; i <= _e71; ++i) {
          { const int _e72 = nlayers;
          for (k = 1; k <= _e72; ++k) {
            fldgroup_fullht_real(i, 1, k, m) = t_theta_levels(i, 1, k);
          } }
        } }
        append_fieldname(n, std::string(photol_fldname_t_theta_levels), env_fldnames_avail.view());
      }
      else {
      }
      }
    } }
  } else {
    throw std::runtime_error("photol_code: lines 762-762 not ported (not run in the BOMEX reference)");
  }
  m_fields = photol_fldnames_fullht0_real.size();
  if ((m_fields > 0)) {
    fldgroup_fullht0_real = A4<double>(1, seg_len, 1, 1, 0, nlayers, 1, m_fields);
    for (int _i76 = fldgroup_fullht0_real.lb(4); _i76 <= fldgroup_fullht0_real.ub(4); ++_i76)
      for (int _i75 = fldgroup_fullht0_real.lb(3); _i75 <= fldgroup_fullht0_real.ub(3); ++_i75)
        for (int _i74 = fldgroup_fullht0_real.lb(2); _i74 <= fldgroup_fullht0_real.ub(2); ++_i74)
          for (int _i73 = fldgroup_fullht0_real.lb(1); _i73 <= fldgroup_fullht0_real.ub(1); ++_i73)
            fldgroup_fullht0_real(_i73, _i74, _i75, _i76) = 0.0;
    { const int _e77 = m_fields;
    for (m = 1; m <= _e77; ++m) {
      { const auto _c78 = photol_fldnames_fullht0_real(m);
      if (fstreq(std::string(_c78), std::string(photol_fldname_p_layer_boundaries))) {
        { const int _e79 = seg_len;
        for (i = 1; i <= _e79; ++i) {
          { const int _e80 = nlayers;
          for (k = 0; k <= _e80; ++k) {
            fldgroup_fullht0_real(i, 1, k, m) = p_layer_boundaries(i, 1, k);
          } }
        } }
        append_fieldname(n, std::string(photol_fldname_p_layer_boundaries), env_fldnames_avail.view());
      }
      else if (fstreq(std::string(_c78), std::string(photol_fldname_r_theta_levels))) {
        { const int _e81 = seg_len;
        for (i = 1; i <= _e81; ++i) {
          { const int _e82 = nlayers;
          for (k = 0; k <= _e82; ++k) {
            fldgroup_fullht0_real(i, 1, k, m) = r_theta_levels(i, 1, k);
          } }
        } }
        append_fieldname(n, std::string(photol_fldname_r_theta_levels), env_fldnames_avail.view());
      }
      else {
      }
      }
    } }
  } else {
    throw std::runtime_error("photol_code: lines 799-799 not ported (not run in the BOMEX reference)");
  }
  if ((!photol_rates_loc.allocated())) {
    photol_rates_loc = A4<double>(1, seg_len, 1, 1, 1, nlayers, 1, n_phot_spc);
  }
  for (int _i86 = photol_rates_loc.lb(4); _i86 <= photol_rates_loc.ub(4); ++_i86)
    for (int _i85 = photol_rates_loc.lb(3); _i85 <= photol_rates_loc.ub(3); ++_i85)
      for (int _i84 = photol_rates_loc.lb(2); _i84 <= photol_rates_loc.ub(2); ++_i84)
        for (int _i83 = photol_rates_loc.lb(1); _i83 <= photol_rates_loc.ub(1); ++_i83)
          photol_rates_loc(_i83, _i84, _i85, _i86) = 0.0;
  photol_step_control(ptr(current_time), seg_len, 1, nlayers, n_phot_spc, ratj_data, ratj_varnames, error_code, photol_rates_loc, cm_tmp(env_fldnames_avail.view()), cm_tmp(fldgroup_scalar_real.view()), cm_tmp(fldgroup_flat_integer.view()), cm_tmp(fldgroup_flat_real.view()), cm_tmp(fldgroup_fullht_real.view()), cm_tmp(fldgroup_fullht0_real.view()), nullptr, &photol_errmsg, &photol_errproc);
  if ((error_code > 0)) {
    throw std::runtime_error("photol_code: lines 823-825 not ported (not run in the BOMEX reference)");
  }
  { const int _e87 = seg_len;
  for (i = 1; i <= _e87; ++i) {
    { const int _e88 = nlayers;
    for (k = 1; k <= _e88; ++k) {
      { const int _e89 = n_phot_spc;
      for (jp1 = 1; jp1 <= _e89; ++jp1) {
        photol_rates(((map_nphot(1, i) + ((((jp1 - 1)) * ((nlayers + 1))))) + k)) = photol_rates_loc(i, 1, k, jp1);
      } }
    } }
  } }
  if (photol_rates_loc.allocated()) photol_rates_loc = decltype(photol_rates_loc)();
  if (fldgroup_fullht0_real.allocated()) fldgroup_fullht0_real = decltype(fldgroup_fullht0_real)();
  if (fldgroup_fullht_real.allocated()) fldgroup_fullht_real = decltype(fldgroup_fullht_real)();
  if (fldgroup_flat_real.allocated()) fldgroup_flat_real = decltype(fldgroup_flat_real)();
  if (fldgroup_flat_integer.allocated()) fldgroup_flat_integer = decltype(fldgroup_flat_integer)();
  if (fldgroup_scalar_real.allocated()) fldgroup_scalar_real = decltype(fldgroup_scalar_real)();
  if (env_fldnames_avail.allocated()) env_fldnames_avail = decltype(env_fldnames_avail)();
  return;
}

// append_fieldname (photol_kernel_mod.f90 lines 854-874)
void append_fieldname(int& x, std::string fldname_in, V1<std::string> fldnames_avail_v) {
  V1<std::string> fldnames_avail = rebase(fldnames_avail_v, 1);
  x = (x + 1);
  if ((x > fldnames_avail.size())) {
    throw std::runtime_error("append_fieldname: lines 864-867 not ported (not run in the BOMEX reference)");
  } else {
    fldnames_avail(x) = fldname_in;
  }
  return;
}

}  // namespace lfric::physics::uk
