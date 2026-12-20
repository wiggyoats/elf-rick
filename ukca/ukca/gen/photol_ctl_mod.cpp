// photol_ctl_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/photol_ctl_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/photol_config_specification_mod.hpp"
#include "physics/ukca/modules/photol_constants_mod.hpp"
#include "physics/ukca/gen/ukca_um_dissoc_mod.hpp"
#include "physics/ukca/gen/ukca_fastjx.hpp"
#include "physics/ukca/gen/ukca_solang.hpp"
#include "physics/ukca/gen/photol_calc_ozonecol_mod.hpp"
#include "physics/ukca/gen/ukca_um_strat_photol_mod.hpp"

namespace lfric::physics::uk {

// photol_ctl (photol_ctl_mod.f90 lines 46-406)
void photol_ctl(int* error_code_ptr, int row_length, int rows, int model_levels, int jppj, double z_top_of_model, double seconds_since_midnight, double sin_declination, double equation_of_time, int* current_time_p, V2<std::string>& ratj_data, V1<std::string>& ratj_varnames, int* conv_cloud_base_p, int* conv_cloud_top_p, double* land_fraction_p, double* surf_albedo_p, double* longitude_p, double* sin_latitude_p, double* cos_latitude_p, double* tan_latitude_p, double* p_theta_levels_p, double* p_layer_boundaries_p, double* r_theta_levels_p, double* r_rho_levels_p, double* qcl_p, double* qcf_p, double* area_cloud_fraction_p, double* conv_cloud_amount_p, double* conv_cloud_lwp_p, double* ozone_mmr_p, double* so4_aitken_p, double* so4_accum_p, double* aod_sulph_aitk_p, double* aod_sulph_accum_p, double* rad_ctl_jo2_p, double* rad_ctl_jo2b_p, double* t_theta_levels_p, double* photol_rates_2d_p, double* photol_rates_p, std::string* error_message_p, std::string* error_routine_p) {
  using photol_config_specification_mod::photol_config;
  using photol_config_specification_mod::fjx_mode_fastjx;
  using photol_config_specification_mod::fjx_mode_merged;
  using photol_config_specification_mod::fjx_mode_2donly;
  const auto& photolysis_off = photol_config_specification_mod::i_scheme_nophot;
  const auto& photolysis_2d = photol_config_specification_mod::i_scheme_phot2d;
  const auto& photolysis_fastjx = photol_config_specification_mod::i_scheme_fastjx;
  const auto& c_o3 = photol_constants_mod::const_o3_mmr_vmr;
  const auto& planet_radius = photol_constants_mod::const_planet_radius;
  V1<int> current_time{current_time_p, 1};
  V2<int> conv_cloud_base{conv_cloud_base_p, 1, (row_length), 1, (rows)};
  V2<int> conv_cloud_top{conv_cloud_top_p, 1, (row_length), 1, (rows)};
  V2<double> land_fraction{land_fraction_p, 1, (row_length), 1, (rows)};
  V2<double> surf_albedo{surf_albedo_p, 1, (row_length), 1, (rows)};
  V2<double> longitude{longitude_p, 1, (row_length), 1, (rows)};
  V2<double> sin_latitude{sin_latitude_p, 1, (row_length), 1, (rows)};
  V2<double> cos_latitude{cos_latitude_p, 1, (row_length), 1, (rows)};
  V2<double> tan_latitude{tan_latitude_p, 1, (row_length), 1, (rows)};
  V3<double> p_theta_levels{p_theta_levels_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> p_layer_boundaries{p_layer_boundaries_p, 1, (row_length), 1, (rows), 0, (model_levels) - (0) + 1};
  V3<double> r_theta_levels{r_theta_levels_p, 1, (row_length), 1, (rows), 0, (model_levels) - (0) + 1};
  V3<double> r_rho_levels{r_rho_levels_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> qcl{qcl_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> qcf{qcf_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> area_cloud_fraction{area_cloud_fraction_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> conv_cloud_amount{conv_cloud_amount_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V2<double> conv_cloud_lwp{conv_cloud_lwp_p, 1, (row_length), 1, (rows)};
  V3<double> ozone_mmr{ozone_mmr_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> so4_aitken{so4_aitken_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> so4_accum{so4_accum_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> aod_sulph_aitk{aod_sulph_aitk_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> aod_sulph_accum{aod_sulph_accum_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> rad_ctl_jo2{rad_ctl_jo2_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> rad_ctl_jo2b{rad_ctl_jo2b_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> t_theta_levels{t_theta_levels_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V4<double> photol_rates_2d{photol_rates_2d_p, 1, (row_length), 1, (rows), 1, (model_levels), 1, (jppj)};
  V4<double> photol_rates{photol_rates_p, 1, (row_length), 1, (rows), 1, (model_levels), 1, (jppj)};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "PHOTOL_CTL";
  [[maybe_unused]] static A4<double> photol_rates_fastjx;
  [[maybe_unused]] A3<double> photol2d(1, row_length, 1, rows, 1, jppj);
  [[maybe_unused]] A3<double> photol_strat(1, row_length, 1, rows, 1, jppj);
  [[maybe_unused]] A3<double> photol_so4_aitken(1, row_length, 1, rows, 1, model_levels);
  [[maybe_unused]] A3<double> photol_so4_accum(1, row_length, 1, rows, 1, model_levels);
  [[maybe_unused]] A2<double> cos_zenith_angle(1, row_length, 1, rows);
  [[maybe_unused]] A3<double> ozonecol(1, row_length, 1, rows, 1, model_levels);
  [[maybe_unused]] double loc_z_top_model = uninit_value<double>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int theta_field_size = uninit_value<int>();
  [[maybe_unused]] double r_secs_per_step = uninit_value<double>();
  static lg l_ukca_photin_called = false;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  std::string err_message;
  (*error_code_ptr) = 0;
  err_message = "";
  if ((error_message_p != nullptr)) (*error_message_p) = "";
  if ((error_routine_p != nullptr)) (*error_routine_p) = "";
  for (int _i4 = 1; _i4 <= jppj; ++_i4)
    for (int _i3 = 1; _i3 <= model_levels; ++_i3)
      for (int _i2 = 1; _i2 <= rows; ++_i2)
        for (int _i1 = 1; _i1 <= row_length; ++_i1)
          photol_rates(_i1, _i2, _i3, _i4) = 0.0;
  if ((photol_config.i_photol_scheme == photolysis_off)) {
    return;
  }
  r_secs_per_step = static_cast<double>(photol_config.chem_timestep);
  theta_field_size = (row_length * rows);
  if ((!photol_config.l_environ_ztop)) {
    if (((planet_radius <= 0.0) || ([&]() { double _sum8 = -std::numeric_limits<double>::infinity(); for (int _i5 = 1; _i5 <= row_length; ++_i5) for (int _i6 = 1; _i6 <= rows; ++_i6) for (int _i7 = 0; _i7 <= model_levels; ++_i7)  _sum8 = fmax2(_sum8, (r_theta_levels(_i5, _i6, _i7))); return _sum8; }() <= planet_radius))) {
      throw std::runtime_error("photol_ctl: lines 213-222 not ported (not run in the BOMEX reference)");
    }
    loc_z_top_model = (r_theta_levels(1, 1, model_levels) - planet_radius);
  } else {
    loc_z_top_model = z_top_of_model;
  }
  if (photol_config.l_strat_chem) {
    strat_photol_init(theta_field_size);
  }
  if ((photol_config.i_photol_scheme == photolysis_fastjx)) {
    if ((!photol_rates_fastjx.allocated())) {
      photol_rates_fastjx = A4<double>(1, row_length, 1, rows, 1, model_levels, 1, jppj);
    }
    for (int _i12 = photol_rates_fastjx.lb(4); _i12 <= photol_rates_fastjx.ub(4); ++_i12)
      for (int _i11 = photol_rates_fastjx.lb(3); _i11 <= photol_rates_fastjx.ub(3); ++_i11)
        for (int _i10 = photol_rates_fastjx.lb(2); _i10 <= photol_rates_fastjx.ub(2); ++_i10)
          for (int _i9 = photol_rates_fastjx.lb(1); _i9 <= photol_rates_fastjx.ub(1); ++_i9)
            photol_rates_fastjx(_i9, _i10, _i11, _i12) = 0.0;
    ukca_fastjx(error_code_ptr, row_length, rows, model_levels, jppj, ptr(p_layer_boundaries), ptr(t_theta_levels), ptr(r_theta_levels), ptr(r_rho_levels), ptr(longitude), ptr(sin_latitude), loc_z_top_model, ptr(so4_aitken), ptr(so4_accum), ptr(qcl), ptr(qcf), ptr(area_cloud_fraction), ptr(conv_cloud_lwp), ptr(conv_cloud_top), ptr(conv_cloud_base), ptr(conv_cloud_amount), ptr(aod_sulph_aitk), ptr(aod_sulph_accum), ptr(surf_albedo), ptr(ozone_mmr), ptr(land_fraction), ptr(current_time), ptr(photol_rates_fastjx), &(*error_message_p), &(*error_routine_p));
    if (((*error_code_ptr) > 0)) {
      throw std::runtime_error("photol_ctl: lines 261-265 not ported (not run in the BOMEX reference)");
    }
  }
  if (photol_config.l_strat_chem) {
    ukca_solang(sin_declination, seconds_since_midnight, r_secs_per_step, equation_of_time, ptr(sin_latitude), ptr(cos_latitude), ptr(longitude), theta_field_size, ptr(cos_zenith_angle));  // hand: 273
    photol_calc_ozonecol(error_code_ptr, row_length, rows, model_levels, loc_z_top_model, ptr(p_layer_boundaries), ptr(p_theta_levels), ([&]() { std::vector<double> _v; for (int _i15 = 1; _i15 <= model_levels; ++_i15) for (int _i14 = 1; _i14 <= rows; ++_i14) for (int _i13 = 1; _i13 <= row_length; ++_i13) _v.push_back((ozone_mmr(_i13, _i14, _i15) / c_o3)); return _v; }()).data(), ptr(ozonecol), &(*error_message_p), &(*error_routine_p));
    if (((*error_code_ptr) > 0)) {
      throw std::runtime_error("photol_ctl: lines 284-289 not ported (not run in the BOMEX reference)");
    }
  }
  { const int _e16 = model_levels;
  for (k = 1; k <= _e16; ++k) {
    for (int _i19 = 1; _i19 <= jppj; ++_i19)
      for (int _i18 = 1; _i18 <= rows; ++_i18)
        for (int _i17 = 1; _i17 <= row_length; ++_i17)
          photol2d(_i17, _i18, _i19) = 0.0;
    if ((photol_config.i_photol_scheme == photolysis_2d)) {
      for (int _i22 = 1; _i22 <= jppj; ++_i22)
        for (int _i21 = 1; _i21 <= rows; ++_i21)
          for (int _i20 = 1; _i20 <= row_length; ++_i20)
            photol2d(_i20, _i21, _i22) = photol_rates_2d(_i20, _i21, k, _i22);
    }
    if (photol_config.l_strat_chem) {
      if ((photol_config.i_photol_scheme == photolysis_fastjx)) {
        for (int _i25 = 1; _i25 <= jppj; ++_i25)
          for (int _i24 = 1; _i24 <= rows; ++_i24)
            for (int _i23 = 1; _i23 <= row_length; ++_i23)
              photol_strat(_i23, _i24, _i25) = 0.0;
        if ((([&]() { double _sum28 = std::numeric_limits<double>::infinity(); for (int _i26 = 1; _i26 <= row_length; ++_i26) for (int _i27 = 1; _i27 <= rows; ++_i27)  _sum28 = fmin2(_sum28, (p_theta_levels(_i26, _i27, k))); return _sum28; }() < photol_config.fastjx_prescutoff) && (photol_config.fastjx_mode != fjx_mode_fastjx))) {
          strat_photol(row_length, rows, ratj_data, &p_theta_levels(1, 1, k), &t_theta_levels(1, 1, k), &ozonecol(1, 1, k), ptr(cos_zenith_angle), ptr(current_time), photol_strat.view());
        }
        { const int _e29 = rows;
        for (i = 1; i <= _e29; ++i) {
          { const int _e30 = row_length;
          for (j = 1; j <= _e30; ++j) {
            if ((p_theta_levels(j, i, k) < photol_config.fastjx_prescutoff)) {
              if ((photol_config.fastjx_mode == fjx_mode_2donly)) {
                for (int _i31 = 1; _i31 <= jppj; ++_i31)
                  photol2d(j, i, _i31) = photol_strat(j, i, _i31);
              } else if ((photol_config.fastjx_mode == fjx_mode_merged)) {
                for (int _i32 = 1; _i32 <= jppj; ++_i32)
                  photol2d(j, i, _i32) = (photol_strat(j, i, _i32) + photol_rates_fastjx(j, i, k, (_i32 - (1) + (photol_rates_fastjx.lb(4)))));
              } else if ((photol_config.fastjx_mode == fjx_mode_fastjx)) {
                for (int _i33 = 1; _i33 <= jppj; ++_i33)
                  photol2d(j, i, _i33) = photol_rates_fastjx(j, i, k, (_i33 - (1) + (photol_rates_fastjx.lb(4))));
              } else {
                throw std::runtime_error("photol_ctl: lines 336-349 not ported (not run in the BOMEX reference)");
              }
            } else {
              for (int _i34 = 1; _i34 <= jppj; ++_i34)
                photol2d(j, i, _i34) = photol_rates_fastjx(j, i, k, (_i34 - (1) + (photol_rates_fastjx.lb(4))));
            }
          } }
        } }
      } else {
        throw std::runtime_error("photol_ctl: lines 361-363 not ported (not run in the BOMEX reference)");
      }
    } else {
      throw std::runtime_error("photol_ctl: lines 368-370 not ported (not run in the BOMEX reference)");
    }
    for (int _i37 = 1; _i37 <= jppj; ++_i37)
      for (int _i36 = 1; _i36 <= rows; ++_i36)
        for (int _i35 = 1; _i35 <= row_length; ++_i35)
          photol_rates(_i35, _i36, k, _i37) = photol2d(_i35, _i36, _i37);
  } }
  if (photol_rates_fastjx.allocated()) photol_rates_fastjx = decltype(photol_rates_fastjx)();
  if (photol_config.l_strat_chem) {
    strat_photol_dealloc();
  }
  if (photol_config.l_environ_jo2) {
    throw std::runtime_error("photol_ctl: lines 388-393 not ported (not run in the BOMEX reference)");
  }
  if (photol_config.l_environ_jo2b) {
    throw std::runtime_error("photol_ctl: lines 396-401 not ported (not run in the BOMEX reference)");
  }
  return;
}

}  // namespace lfric::physics::uk
