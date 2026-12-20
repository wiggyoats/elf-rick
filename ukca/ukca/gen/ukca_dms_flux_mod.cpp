// ukca_dms_flux_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_dms_flux_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/ukca_config_constants_mod.hpp"
#include "physics/ukca/modules/ukca_constants.hpp"

namespace lfric::physics::uk {

// ukca_dms_flux (ukca_dms_flux_mod.f90 lines 64-217)
void ukca_dms_flux(int row_length, int rows, double* wind_10m_p, double* tstar_p, double* land_fract_p, double* dms_conc_p, int i_dms_flux, double* f_dms_p) {
  using ukca_config_specification_mod::i_liss_merlivat;
  using ukca_config_specification_mod::i_wanninkhof;
  using ukca_config_specification_mod::i_nightingale;
  using ukca_config_specification_mod::i_blomquist;
  using ukca_config_constants_mod::tfs;
  using ukca_constants::zerodegc;
  V2<double> wind_10m{wind_10m_p, 1, (row_length), 1, (rows)};
  V2<double> tstar{tstar_p, 1, (row_length), 1, (rows)};
  V2<double> land_fract{land_fract_p, 1, (row_length), 1, (rows)};
  V2<double> dms_conc{dms_conc_p, 1, (row_length), 1, (rows)};
  V2<double> f_dms{f_dms_p, 1, (row_length), 1, (rows)};
  const double t_max = 47.0;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_DMS_FLUX";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] A2<double> sc(1, row_length, 1, rows);
  [[maybe_unused]] A2<double> k_dms(1, row_length, 1, rows);
  [[maybe_unused]] double t_c = uninit_value<double>();
  [[maybe_unused]] double k_600 = uninit_value<double>();
  [[maybe_unused]] double k_660 = uninit_value<double>();
  [[maybe_unused]] double n = uninit_value<double>();
  [[maybe_unused]] int errcode = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = rows;
  for (j = 1; j <= _e1; ++j) {
    { const int _e2 = row_length;
    for (i = 1; i <= _e2; ++i) {
      t_c = fmin2(((fmax2(tstar(i, j), tfs) - zerodegc)), t_max);
      sc(i, j) = (((2674.0 - ((147.12 * t_c))) + ((3.726 * fipow(t_c, 2)))) - ((0.038 * fipow(t_c, 3))));
    } }
  } }
  { const auto _c3 = i_dms_flux;
  if (_c3 == i_liss_merlivat) {
    { const int _e4 = rows;
    for (j = 1; j <= _e4; ++j) {
      { const int _e5 = row_length;
      for (i = 1; i <= _e5; ++i) {
        if ((wind_10m(i, j) <= 3.6)) {
          k_600 = (0.17 * wind_10m(i, j));
          n = (-(2.0 / 3.0));
        }
        if (((wind_10m(i, j) > 3.6) && (wind_10m(i, j) <= 13.0))) {
          k_600 = (((2.85 * wind_10m(i, j))) - 9.65);
          n = (-0.5);
        }
        if ((wind_10m(i, j) > 13.0)) {
          k_600 = (((5.9 * wind_10m(i, j))) - 49.3);
          n = (-0.5);
        }
        if ((land_fract(i, j) < 1.0)) {
          k_dms(i, j) = (k_600 * frpow(((sc(i, j) / 600.0)), n));
        } else {
          k_dms(i, j) = 0.0;
        }
      } }
    } }
  }
  else if (_c3 == i_wanninkhof) {
    throw std::runtime_error("ukca_dms_flux: lines 157-167 not ported (not run in the BOMEX reference)");
  }
  else if (_c3 == i_nightingale) {
    throw std::runtime_error("ukca_dms_flux: lines 170-180 not ported (not run in the BOMEX reference)");
  }
  else if (_c3 == i_blomquist) {
    throw std::runtime_error("ukca_dms_flux: lines 183-193 not ported (not run in the BOMEX reference)");
  }
  else {
    errcode = 1;
    throw std::runtime_error("ukca_dms_flux: error exit (ereport)");
  }
  }
  { const int _e6 = rows;
  for (j = 1; j <= _e6; ++j) {
    { const int _e7 = row_length;
    for (i = 1; i <= _e7; ++i) {
      f_dms(i, j) = (((k_dms(i, j) / 3.6e5)) * ((dms_conc(i, j) * 32.0e-9)));
    } }
  } }
  return;
}

}  // namespace lfric::physics::uk
