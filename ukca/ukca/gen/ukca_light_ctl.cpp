// ukca_light_ctl (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_light_ctl.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"
#include "physics/ukca/modules/ukca_constants.hpp"
#include "physics/ukca/modules/asad_chem_flux_diags.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/gen/ukca_light.hpp"
#include "physics/ukca/gen/asad_chem_flux_diags.hpp"

namespace lfric::physics::uk {

// ukca_light_ctl (ukca_light_ctl.f90 lines 51-316)
void ukca_light_ctl(int rows, int row_length, double delta_lambda, double delta_phi, int p_levels, int* conv_base_lev_p, int* conv_top_lev_p, int* mask_p, double* lat_p, double* area_p, double* r_theta_levels_p, double* r_rho_levels_p, double* p_centres_p, double* p_boundaries_p, double* ext_cg_flash_p, double* ext_ic_flash_p, double* n_gridbox_p, double* no2_to_air_p) {
  const auto& gg = planet_constants_mod::g;
  using ukca_constants::c_no2;
  using ukca_constants::c_n;
  using asad_chem_flux_diags::l_asad_use_chem_diags;
  using asad_chem_flux_diags::l_asad_use_light_diags_tot;
  using asad_chem_flux_diags::l_asad_use_light_diags_c2c;
  using asad_chem_flux_diags::l_asad_use_light_diags_c2g;
  using asad_chem_flux_diags::l_asad_use_light_diags_n;
  using asad_chem_flux_diags::lightning_flashes_cloud2cloud;
  using asad_chem_flux_diags::lightning_flashes_cloud2ground;
  using asad_chem_flux_diags::total_lightning_flashes;
  using asad_chem_flux_diags::total_n_2d;
  using ukca_config_specification_mod::ukca_config;
  using ukca_config_specification_mod::i_light_param_pr;
  using ukca_config_specification_mod::i_light_param_luhar;
  using ukca_config_specification_mod::i_light_param_ext;
  V2<int> conv_base_lev{conv_base_lev_p, 1, (row_length), 1, (rows)};
  V2<int> conv_top_lev{conv_top_lev_p, 1, (row_length), 1, (rows)};
  V2<int> mask{mask_p, 1, (row_length), 1, (rows)};
  V2<double> lat{lat_p, 1, (row_length), 1, (rows)};
  V2<double> area{area_p, 1, (row_length), 1, (rows)};
  V3<double> r_theta_levels{r_theta_levels_p, 1, (row_length), 1, (rows), 0, (p_levels) - (0) + 1};
  V3<double> r_rho_levels{r_rho_levels_p, 1, (row_length), 1, (rows), 1, (p_levels)};
  V3<double> p_centres{p_centres_p, 1, (row_length), 1, (rows), 1, (p_levels)};
  V3<double> p_boundaries{p_boundaries_p, 1, (row_length), 1, (rows), 0, (p_levels) - (0) + 1};
  V2<double> ext_cg_flash{ext_cg_flash_p, 1, (row_length), 1, (rows)};
  V2<double> ext_ic_flash{ext_ic_flash_p, 1, (row_length), 1, (rows)};
  V3<double> n_gridbox{n_gridbox_p, 1, (row_length), 1, (rows), 1, (p_levels)};
  V3<double> no2_to_air{no2_to_air_p, 1, (row_length), 1, (rows), 1, (p_levels)};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_LIGHT_CTL";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int klc = uninit_value<int>();
  [[maybe_unused]] int klt = uninit_value<int>();
  [[maybe_unused]] int asurf = uninit_value<int>();
  [[maybe_unused]] A3<double> height(1, row_length, 1, rows, 1, p_levels);
  [[maybe_unused]] A2<double> cloud_base(1, row_length, 1, rows);
  [[maybe_unused]] A2<double> cloud_top(1, row_length, 1, rows);
  [[maybe_unused]] A2<double> delp_p(1, row_length, 1, rows);
  [[maybe_unused]] A2<double> mass(1, row_length, 1, rows);
  [[maybe_unused]] A1<double> anox(1, p_levels);
  [[maybe_unused]] A1<double> press(1, p_levels);
  [[maybe_unused]] double hkmb = uninit_value<double>();
  [[maybe_unused]] double hkmt = uninit_value<double>();
  [[maybe_unused]] double asfaera = uninit_value<double>();
  [[maybe_unused]] double adlat = uninit_value<double>();
  [[maybe_unused]] double ext_cg = uninit_value<double>();
  [[maybe_unused]] double ext_ic = uninit_value<double>();
  [[maybe_unused]] int ierr = uninit_value<int>();
  [[maybe_unused]] double total_flash_rate_cell = uninit_value<double>();
  [[maybe_unused]] double cloud2ground_flash_rate_cell = uninit_value<double>();
  [[maybe_unused]] double cloud2cloud_flash_rate_cell = uninit_value<double>();
  [[maybe_unused]] double total_n_cell = uninit_value<double>();
  [[maybe_unused]] A2<double> total_flash_rate(1, row_length, 1, rows);
  [[maybe_unused]] A2<double> cloud2ground_flash_rate(1, row_length, 1, rows);
  [[maybe_unused]] A2<double> cloud2cloud_flash_rate(1, row_length, 1, rows);
  [[maybe_unused]] A2<double> total_n(1, row_length, 1, rows);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  for (int _i2 = 1; _i2 <= rows; ++_i2)
    for (int _i1 = 1; _i1 <= row_length; ++_i1)
      total_flash_rate(_i1, _i2) = 0.0;
  for (int _i4 = 1; _i4 <= rows; ++_i4)
    for (int _i3 = 1; _i3 <= row_length; ++_i3)
      cloud2ground_flash_rate(_i3, _i4) = 0.0;
  for (int _i6 = 1; _i6 <= rows; ++_i6)
    for (int _i5 = 1; _i5 <= row_length; ++_i5)
      cloud2cloud_flash_rate(_i5, _i6) = 0.0;
  total_n_cell = 0.0;
  for (int _i9 = 1; _i9 <= p_levels; ++_i9)
    for (int _i8 = 1; _i8 <= rows; ++_i8)
      for (int _i7 = 1; _i7 <= row_length; ++_i7)
        n_gridbox(_i7, _i8, _i9) = 0.0;
  for (int _i12 = 1; _i12 <= p_levels; ++_i12)
    for (int _i11 = 1; _i11 <= rows; ++_i11)
      for (int _i10 = 1; _i10 <= row_length; ++_i10)
        no2_to_air(_i10, _i11, _i12) = 0.0;
  for (int _i14 = 1; _i14 <= rows; ++_i14)
    for (int _i13 = 1; _i13 <= row_length; ++_i13)
      total_flash_rate(_i13, _i14) = 0.0;
  for (int _i16 = 1; _i16 <= rows; ++_i16)
    for (int _i15 = 1; _i15 <= row_length; ++_i15)
      cloud2ground_flash_rate(_i15, _i16) = 0.0;
  for (int _i18 = 1; _i18 <= rows; ++_i18)
    for (int _i17 = 1; _i17 <= row_length; ++_i17)
      cloud2cloud_flash_rate(_i17, _i18) = 0.0;
  for (int _i20 = 1; _i20 <= rows; ++_i20)
    for (int _i19 = 1; _i19 <= row_length; ++_i19)
      total_n(_i19, _i20) = 0.0;
  ext_cg = 0.0;
  ext_ic = 0.0;
  { const int _e21 = p_levels;
  for (k = 1; k <= _e21; ++k) {
    for (int _i23 = 1; _i23 <= rows; ++_i23)
      for (int _i22 = 1; _i22 <= row_length; ++_i22)
        height(_i22, _i23, k) = (r_rho_levels(_i22, _i23, k) - r_theta_levels(_i22, _i23, 0));
  } }
  for (int _i25 = 1; _i25 <= rows; ++_i25)
    for (int _i24 = 1; _i24 <= row_length; ++_i24)
      cloud_base(_i24, _i25) = 0.0;
  for (int _i27 = 1; _i27 <= rows; ++_i27)
    for (int _i26 = 1; _i26 <= row_length; ++_i26)
      cloud_top(_i26, _i27) = 0.0;
  if (((ukca_config.i_ukca_light_param == i_light_param_pr) || (ukca_config.i_ukca_light_param == i_light_param_luhar))) {
    { const int _e28 = rows;
    for (i = 1; i <= _e28; ++i) {
      { const int _e29 = row_length;
      for (j = 1; j <= _e29; ++j) {
        if ((conv_base_lev(j, i) > 0)) {
          cloud_base(j, i) = (height(j, i, conv_base_lev(j, i)) / 1000.0);
        }
        if ((conv_top_lev(j, i) > 0)) {
          cloud_top(j, i) = (height(j, i, conv_top_lev(j, i)) / 1000.0);
        }
      } }
    } }
  }
  { const int _e30 = rows;
  for (i = 1; i <= _e30; ++i) {
    { const int _e31 = row_length;
    for (j = 1; j <= _e31; ++j) {
      hkmb = cloud_base(j, i);
      hkmt = cloud_top(j, i);
      adlat = lat(j, i);
      asurf = mask(j, i);
      klc = conv_base_lev(j, i);
      klt = conv_top_lev(j, i);
      asfaera = area(j, i);
      for (int _i32 = 1; _i32 <= p_levels; ++_i32)
        anox(_i32) = 0.0;
      for (int _i33 = 1; _i33 <= p_levels; ++_i33)
        press(_i33) = p_centres(j, i, _i33);
      if ((ukca_config.i_ukca_light_param == i_light_param_ext)) {
        ext_cg = ext_cg_flash(j, i);
        ext_ic = ext_ic_flash(j, i);
      }
      if (((ukca_config.i_ukca_light_param == i_light_param_ext) || (((klc > 1) && (klt < p_levels))))) {
        ukca_light(delta_lambda, delta_phi, ptr(press), p_levels, hkmb, hkmt, klt, adlat, asfaera, asurf, ext_cg, ext_ic, ptr(anox), total_flash_rate_cell, cloud2ground_flash_rate_cell, cloud2cloud_flash_rate_cell, total_n_cell);
        for (int _i34 = 1; _i34 <= p_levels; ++_i34)
          anox(_i34) = (anox(_i34) * ukca_config.lightnox_scale_fac);
        total_n_cell = (total_n_cell * ukca_config.lightnox_scale_fac);
        for (int _i35 = 1; _i35 <= p_levels; ++_i35)
          n_gridbox(j, i, _i35) = anox(_i35);
        total_flash_rate(j, i) = total_flash_rate_cell;
        cloud2ground_flash_rate(j, i) = cloud2ground_flash_rate_cell;
        cloud2cloud_flash_rate(j, i) = cloud2cloud_flash_rate_cell;
        total_n(j, i) = total_n_cell;
      }
    } }
  } }
  if ((l_asad_use_chem_diags && l_asad_use_light_diags_tot)) asad_lightning_diagnostics(row_length, rows, std::string(total_lightning_flashes), ptr(total_flash_rate), ierr);
  if ((l_asad_use_chem_diags && l_asad_use_light_diags_c2g)) asad_lightning_diagnostics(row_length, rows, std::string(lightning_flashes_cloud2ground), ptr(cloud2ground_flash_rate), ierr);
  if ((l_asad_use_chem_diags && l_asad_use_light_diags_c2c)) asad_lightning_diagnostics(row_length, rows, std::string(lightning_flashes_cloud2cloud), ptr(cloud2cloud_flash_rate), ierr);
  if ((l_asad_use_chem_diags && l_asad_use_light_diags_n)) asad_lightning_diagnostics(row_length, rows, std::string(total_n_2d), ptr(total_n), ierr);
  { const int _e36 = p_levels;
  for (k = 1; k <= _e36; ++k) {
    for (int _i38 = 1; _i38 <= rows; ++_i38)
      for (int _i37 = 1; _i37 <= row_length; ++_i37)
        delp_p(_i37, _i38) = (p_boundaries(_i37, _i38, (k - 1)) - p_boundaries(_i37, _i38, k));
    for (int _i40 = 1; _i40 <= rows; ++_i40)
      for (int _i39 = 1; _i39 <= row_length; ++_i39)
        mass(_i39, _i40) = ((area(_i39, _i40) * delp_p(_i39, _i40)) / gg);
    for (int _i42 = 1; _i42 <= rows; ++_i42)
      for (int _i41 = 1; _i41 <= row_length; ++_i41)
        no2_to_air(_i41, _i42, k) = (((n_gridbox(_i41, _i42, k) * c_no2) / c_n) / mass(_i41, _i42));
  } }
  return;
}

}  // namespace lfric::physics::uk
