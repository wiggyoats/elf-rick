// ukca_fastjx (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_fastjx.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/fastjx_data.hpp"
#include "physics/ukca/modules/photol_config_specification_mod.hpp"
#include "physics/ukca/modules/photol_constants_mod.hpp"
#include "physics/ukca/modules/ukca_error_mod.hpp"
#include "physics/ukca/modules/ukca_missing_data_mod.hpp"
#include "physics/um/modules/umprintmgr.hpp"
#include "physics/ukca/gen/fastjx_data.hpp"
#include "physics/ukca/gen/fastjx_set_aer.hpp"
#include "physics/ukca/gen/fastjx_solar2.hpp"
#include "physics/ukca/gen/fastjx_photoj.hpp"
#include "physics/ukca/gen/ukca_error_mod.hpp"
#include "physics/ukca/hand/fastjx_set_arrays.hpp"

namespace lfric::physics::uk {

// ukca_fastjx (ukca_fastjx.f90 lines 54-703)
void ukca_fastjx(int* error_code_ptr, int row_length, int rows, int model_levels, int jppj, double* p_layer_boundaries_p, double* t_theta_levels_p, double* r_theta_levels_p, double* r_rho_levels_p, double* longitude_p, double* sin_latitude_p, double z_top_of_model, double* sulph_aitk_p, double* sulph_accu_p, double* qcl_p, double* qcf_p, double* area_cloud_fraction_p, double* conv_cloud_lwp_p, int* conv_cloud_top_p, int* conv_cloud_base_p, double* conv_cloud_amount_p, double* aod_sulph_aitk_p, double* aod_sulph_accum_p, double* surf_albedo_p, double* ozone_p, double* land_fraction_p, int* current_time_p, double* photol_rates_fastjx_p, std::string* error_message_p, std::string* error_routine_p) {
  using fastjx_data::nsl;
  using fastjx_data::blocking_mode;
  using fastjx_data::kpcx;
  using fastjx_data::tau;
  using fastjx_data::daynumber;
  using fastjx_data::sza;
  using fastjx_data::szafac;
  using fastjx_data::sza_2d;
  using fastjx_data::szafac_2d;
  using fastjx_data::u0;
  using fastjx_data::sa_block;
  using fastjx_data::fl_cyc;
  using fastjx_data::sa_2d;
  using photol_config_specification_mod::photol_config;
  const auto& pi_over_180 = photol_constants_mod::const_pi_over_180;
  using ukca_error_mod::errcode_value_unknown;
  using ukca_missing_data_mod::imdi;
  using umprintmgr::printstatus;
  using umprintmgr::prstatus_diag;
  V3<double> p_layer_boundaries{p_layer_boundaries_p, 1, (row_length), 1, (rows), 1, ((model_levels + 1))};
  V3<double> t_theta_levels{t_theta_levels_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> r_theta_levels{r_theta_levels_p, 1, (row_length), 1, (rows), 0, (model_levels) - (0) + 1};
  V3<double> r_rho_levels{r_rho_levels_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V2<double> longitude{longitude_p, 1, (row_length), 1, (rows)};
  V2<double> sin_latitude{sin_latitude_p, 1, (row_length), 1, (rows)};
  V3<double> sulph_aitk{sulph_aitk_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> sulph_accu{sulph_accu_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> qcl{qcl_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> qcf{qcf_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> area_cloud_fraction{area_cloud_fraction_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V2<double> conv_cloud_lwp{conv_cloud_lwp_p, 1, (row_length), 1, (rows)};
  V2<int> conv_cloud_top{conv_cloud_top_p, 1, (row_length), 1, (rows)};
  V2<int> conv_cloud_base{conv_cloud_base_p, 1, (row_length), 1, (rows)};
  V3<double> conv_cloud_amount{conv_cloud_amount_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> aod_sulph_aitk{aod_sulph_aitk_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> aod_sulph_accum{aod_sulph_accum_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V2<double> surf_albedo{surf_albedo_p, 1, (row_length), 1, (rows)};
  V3<double> ozone{ozone_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V2<double> land_fraction{land_fraction_p, 1, (row_length), 1, (rows)};
  V1<int> current_time{current_time_p, 1};
  V4<double> photol_rates_fastjx{photol_rates_fastjx_p, 1, (row_length), 1, (rows), 1, (model_levels), 1, (jppj)};
  const lg l_lookup = false;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_FASTJX";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int ix = uninit_value<int>();
  [[maybe_unused]] double d_eff = uninit_value<double>();
  [[maybe_unused]] double timej = uninit_value<double>();
  [[maybe_unused]] int nslat = uninit_value<int>();
  [[maybe_unused]] int nslon = uninit_value<int>();
  [[maybe_unused]] int i_day_number = uninit_value<int>();
  [[maybe_unused]] int i_hour = uninit_value<int>();
  [[maybe_unused]] int i_minute = uninit_value<int>();
  [[maybe_unused]] int i_second = uninit_value<int>();
  std::string err_message;
  static lg first = true;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  (*error_code_ptr) = 0;
  err_message = "";
  if ((error_message_p != nullptr)) (*error_message_p) = "";
  if ((error_routine_p != nullptr)) (*error_routine_p) = "";
  if ((printstatus >= prstatus_diag)) {
    throw std::runtime_error("ukca_fastjx: lines 208-267 not ported (not run in the BOMEX reference)");
  }
  for (int _i4 = 1; _i4 <= jppj; ++_i4)
    for (int _i3 = 1; _i3 <= model_levels; ++_i3)
      for (int _i2 = 1; _i2 <= rows; ++_i2)
        for (int _i1 = 1; _i1 <= row_length; ++_i1)
          photol_rates_fastjx(_i1, _i2, _i3, _i4) = 0.0;
  i_day_number = current_time(7);
  i_hour = current_time(4);
  i_minute = current_time(5);
  i_second = current_time(6);
  blocking_mode = 2;
  fastjx_set_limits(error_code_ptr, row_length, rows, model_levels, jppj, nullptr, &(*error_message_p), &(*error_routine_p));
  if (((*error_code_ptr) > 0)) {
    return;
  }
  fastjx_allocate_memory(row_length, rows);
  fastjx_set_arrays(row_length, rows, model_levels, p_layer_boundaries, t_theta_levels, r_theta_levels, r_rho_levels, sulph_aitk,
                    sulph_accu, qcl, qcf, area_cloud_fraction, aod_sulph_accum, aod_sulph_aitk, ozone, surf_albedo,
                    land_fraction, conv_cloud_top, conv_cloud_base, conv_cloud_lwp, conv_cloud_amount);  // hand
  fastjx_set_aer(error_code_ptr, &(*error_message_p), &(*error_routine_p));
  if (((*error_code_ptr) > 0)) {
    throw std::runtime_error("ukca_fastjx: lines 305-307 not ported (not run in the BOMEX reference)");
  }
  timej = (photol_config.timestep / 3600.0);
  daynumber = i_day_number;
  tau = ((((i_hour * 1.0) + (i_minute / 60.0)) + (i_second / 3600.0)) - (timej * 0.5));
  {  // hand: 323, the array expression pi_over_180*longitude is a temporary
    A2<double> lon_(1, row_length, 1, rows);
    for (int j_ = 1; j_ <= rows; ++j_)
      for (int i_ = 1; i_ <= row_length; ++i_) lon_(i_, j_) = pi_over_180 * longitude(i_, j_);
    fastjx_solar2(timej, sin_latitude.view(), lon_.view(), photol_config.l_cal360);
  }
  if ((photol_config.i_solcylc_type > 0)) {
    throw std::runtime_error("ukca_fastjx: lines 328-328 not ported (not run in the BOMEX reference)");
  } else {
    for (int _i5 = 1; _i5 <= (18); ++_i5)
      fl_cyc(_i5) = 0.0;
  }
  nslon = 1;
  { const auto _c6 = blocking_mode;
  if (_c6 == 0) {
    throw std::runtime_error("ukca_fastjx: lines 346-371 not ported (not run in the BOMEX reference)");
  }
  else if (_c6 == 1) {
    throw std::runtime_error("ukca_fastjx: lines 378-405 not ported (not run in the BOMEX reference)");
  }
  else if (_c6 == 2) {
    nslat = 1;
    { const int _e7 = rows;
    for (j = 1; j <= _e7; ++j) {
      { const int _e8 = row_length;
      for (i = 1; i <= _e8; ++i) {
        l = (i + (((j - 1)) * row_length));
        nsl(1, l) = (nslon + ((i - 1)));
        nsl(2, l) = (nslat + ((j - 1)));
      } }
    } }
    { const int _e9 = kpcx;
    for (ix = 1; ix <= _e9; ++ix) {
      sza(ix) = sza_2d(nsl(1, ix), nsl(2, ix));
      szafac(ix) = szafac_2d(nsl(1, ix), nsl(2, ix));
      u0(ix) = (sza(ix) * pi_over_180);
      u0(ix) = std::cos(u0(ix));
      sa_block(ix) = sa_2d(nsl(1, ix), nsl(2, ix));
      sa_block(ix) = fmin2(1.0, sa_block(ix));
      sa_block(ix) = fmax2(0.0, sa_block(ix));
    } }
    fastjx_photoj(photol_rates_fastjx.view());
  }
  else if (_c6 == 3) {
    throw std::runtime_error("ukca_fastjx: lines 448-451 not ported (not run in the BOMEX reference)");
  }
  else if (_c6 == 4) {
    throw std::runtime_error("ukca_fastjx: lines 457-460 not ported (not run in the BOMEX reference)");
  }
  else if (_c6 == imdi) {
    throw std::runtime_error("ukca_fastjx: lines 464-467 not ported (not run in the BOMEX reference)");
  }
  else {
    (*error_code_ptr) = errcode_value_unknown;
    error_report(photol_config.i_error_method, error_code_ptr, std::string(err_message), std::string(routinename), &(*error_message_p), &(*error_routine_p));
  }
  }
  fastjx_deallocate_memory();
  return;
}

}  // namespace lfric::physics::uk
