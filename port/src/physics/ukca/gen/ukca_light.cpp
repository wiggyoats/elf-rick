// ukca_light (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_light.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_config_constants_mod.hpp"
#include "physics/ukca/modules/ukca_constants.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"

namespace lfric::physics::uk {

// ukca_light (ukca_light.f90 lines 67-387)
void ukca_light(double delta_lambda, double delta_phi, double* ppress_p, int niv, double hkmb, double hkmt, int klt, double adlat, double asfaera, int asurf, double ext_cg_flash, double ext_ic_flash, double* anox_p, double& total_flash_rate, double& cloud2ground_flash_rate, double& cloud2cloud_flash_rate, double& total_n) {
  using ukca_config_constants_mod::avogadro;
  using ukca_constants::recip_pi_over_180;
  using ukca_constants::m_n;
  using ukca_config_specification_mod::ukca_config;
  using ukca_config_specification_mod::i_light_param_ext;
  using ukca_config_specification_mod::i_light_param_pr;
  using ukca_config_specification_mod::i_light_param_luhar;
  V1<double> ppress{ppress_p, 1};
  V1<double> anox{anox_p, 1};
  const double min_clouddepth = 5.0;
  const double km_per_deg_eq = 111.11;
  const double sec2min = 60.0;
  const double e_cg = 3.0e+09;
  const double e_cc = 0.9e+09;
  const double p_no = 25.0e+16;
  const double n_nitrogen = 1.0e+26;
  const double mw_n = (m_n * 1.0e-03);
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_LIGHT";
  [[maybe_unused]] int jniv = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] double aflash = uninit_value<double>();
  [[maybe_unused]] double adh = uninit_value<double>();
  [[maybe_unused]] double az = uninit_value<double>();
  [[maybe_unused]] double ap = uninit_value<double>();
  [[maybe_unused]] double acgfrac = uninit_value<double>();
  [[maybe_unused]] double accfrac = uninit_value<double>();
  [[maybe_unused]] double acgnox = uninit_value<double>();
  [[maybe_unused]] double accnox = uninit_value<double>();
  [[maybe_unused]] double dpcg = uninit_value<double>();
  [[maybe_unused]] double dpcc = uninit_value<double>();
  [[maybe_unused]] double gb_area_30n = uninit_value<double>();
  [[maybe_unused]] double ew_res_deg = uninit_value<double>();
  [[maybe_unused]] double ns_res_deg = uninit_value<double>();
  [[maybe_unused]] double fr_calib_fac = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  gb_area_30n = 0.0;
  ew_res_deg = 0.0;
  ns_res_deg = 0.0;
  fr_calib_fac = 0.0;
  aflash = 0.0;
  adh = 0.0;
  az = 0.0;
  ap = 0.0;
  acgfrac = 0.0;
  accfrac = 0.0;
  acgnox = 0.0;
  accnox = 0.0;
  for (int _i1 = 1; _i1 <= niv; ++_i1)
    anox(_i1) = 0.0;
  total_flash_rate = 0.0;
  cloud2ground_flash_rate = 0.0;
  cloud2cloud_flash_rate = 0.0;
  total_n = 0.0;
  if ((ukca_config.i_ukca_light_param == i_light_param_ext)) {
    accfrac = ext_ic_flash;
    acgfrac = ext_cg_flash;
    cloud2ground_flash_rate = (ext_cg_flash * sec2min);
    cloud2cloud_flash_rate = (ext_ic_flash * sec2min);
    total_flash_rate = (((ext_cg_flash + ext_ic_flash)) * sec2min);
  } else {
    ew_res_deg = (delta_lambda * recip_pi_over_180);
    ns_res_deg = (delta_phi * recip_pi_over_180);
    fr_calib_fac = (0.97241 * std::exp(((0.048203 * ew_res_deg) * ns_res_deg)));
    gb_area_30n = (((((ew_res_deg * km_per_deg_eq) * 0.87)) * ((ns_res_deg * km_per_deg_eq))) * 1.0e+06);
    if ((((hkmt - hkmb)) > min_clouddepth)) {
      { const auto _c2 = ukca_config.i_ukca_light_param;
      if (_c2 == i_light_param_pr) {
        if ((asurf == 0)) {
          aflash = (6.40e-04 * (frpow(hkmt, 1.73)));
        } else {
          aflash = (3.44e-05 * (frpow(hkmt, 4.9)));
        }
      }
      else if (_c2 == i_light_param_luhar) {
        if ((asurf == 0)) {
          aflash = (2.00e-05 * (frpow(hkmt, 4.38)));
        } else {
          aflash = (2.40e-05 * (frpow(hkmt, 5.09)));
        }
      }
      }
      aflash = ((aflash * fr_calib_fac) * ((asfaera / gb_area_30n)));
      aflash = (aflash / sec2min);
      adh = (((-(6.64e-05 * (fipow(std::abs(adlat), 2)))) - (4.73e-03 * std::abs(adlat))) + 7.34);
      az = (((((0.021 * (fipow(adh, 4))) - (0.648 * (fipow(adh, 3)))) + (7.493 * (fipow(adh, 2)))) - (36.54 * adh)) + 63.09);
      ap = (1.0 / ((1.0 + az)));
      acgfrac = (aflash * ap);
      accfrac = (aflash - acgfrac);
      total_flash_rate = (aflash * sec2min);
      cloud2ground_flash_rate = (acgfrac * sec2min);
      cloud2cloud_flash_rate = (accfrac * sec2min);
    }
  }
  if ((total_flash_rate > 0.0)) {
    if (ukca_config.l_ukca_linox_scaling) {
      acgnox = ((((acgfrac * n_nitrogen) * mw_n)) / avogadro);
      accnox = ((((accfrac * n_nitrogen) * mw_n)) / avogadro);
    } else {
      acgnox = (((((acgfrac * e_cg) * p_no) * mw_n)) / avogadro);
      accnox = (((((accfrac * e_cc) * p_no) * mw_n)) / avogadro);
    }
    total_n = (((acgnox + accnox)) / asfaera);
    { const int _e3 = 1; const int _s4 = (-1);
    for (jniv = niv; _s4 > 0 ? jniv <= _e3 : jniv >= _e3; jniv += _s4) {
      if ((ppress(jniv) >= 50000.0)) goto check_pressure_exit;
    } }
    check_pressure_exit:;
    if ((jniv <= 1)) jniv = 2;
    if (ukca_config.l_ukca_linox_scaling) {
      throw std::runtime_error("ukca_light: lines 333-358 not ported (not run in the BOMEX reference)");
    } else {
      dpcg = (ppress(1) - ppress(jniv));
      dpcc = (ppress(jniv) - ppress(klt));
      if ((((jniv - 1)) == 1)) {
        anox(1) = acgnox;
      } else {
        { const int _e5 = (jniv - 1);
        for (k = 1; k <= _e5; ++k) {
          anox(k) = (acgnox * ((((ppress(k) - ppress((k + 1)))) / dpcg)));
        } }
      }
      if ((ppress(jniv) <= ppress(klt))) {
        anox((klt - 1)) = (anox((klt - 1)) + accnox);
      } else {
        { const int _e6 = (klt - 1);
        for (k = jniv; k <= _e6; ++k) {
          anox(k) = (accnox * ((((ppress(k) - ppress((k + 1)))) / dpcc)));
        } }
      }
    }
  }
  return;
}

}  // namespace lfric::physics::uk
