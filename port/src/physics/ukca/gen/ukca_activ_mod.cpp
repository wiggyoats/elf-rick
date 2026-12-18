// ukca_activ_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_activ_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_constants.hpp"
#include "physics/ukca/gen/vectlib_mod.hpp"
#include "physics/ukca/gen/umerf_mod.hpp"

namespace lfric::physics::uk {

// activmklin (ukca_activ_mod.f90 lines 50-83)
void activmklin(int kbdim, int model_levels, int nbins, double* arrmin_p, double* arrmax_p, double* binwidth_p, double* linarr_p) {
  V2<double> arrmin{arrmin_p, 1, (kbdim), 1, (model_levels)};
  V2<double> arrmax{arrmax_p, 1, (kbdim), 1, (model_levels)};
  V3<double> binwidth{binwidth_p, 1, (kbdim), 1, (model_levels), 1, (nbins)};
  V3<double> linarr{linarr_p, 1, (kbdim), 1, (model_levels), 1, (nbins)};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ACTIVMKLIN";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = nbins;
  for (k = 1; k <= _e1; ++k) {
    { const int _e2 = model_levels;
    for (i = 1; i <= _e2; ++i) {
      { const int _e3 = kbdim;
      for (j = 1; j <= _e3; ++j) {
        binwidth(j, i, k) = (((arrmax(j, i) - arrmin(j, i))) / static_cast<double>(nbins));
        linarr(j, i, k) = (arrmin(j, i) + (((static_cast<double>(k) - 0.5)) * binwidth(j, i, k)));
      } }
    } }
  } }
  return;
}

// activmkskew (ukca_activ_mod.f90 lines 86-140)
void activmkskew(int kbdim, int model_levels, int nbins, double* array_p, double* sigma_p, double* mean_p, double* alpha_p, double* pdfarr_p) {
  using ukca_constants::pi;
  V3<double> array{array_p, 1, (kbdim), 1, (model_levels), 1, (nbins)};
  V2<double> sigma{sigma_p, 1, (kbdim), 1, (model_levels)};
  V2<double> mean{mean_p, 1, (kbdim), 1, (model_levels)};
  V2<double> alpha{alpha_p, 1, (kbdim), 1, (model_levels)};
  V3<double> pdfarr{pdfarr_p, 1, (kbdim), 1, (model_levels), 1, (nbins)};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ACTIVMKSKEW";
  [[maybe_unused]] A3<double> tmp1(1, kbdim, 1, model_levels, 1, nbins);
  [[maybe_unused]] A3<double> tmp1_out(1, kbdim, 1, model_levels, 1, nbins);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  { const int _e1 = nbins;
  for (k = 1; k <= _e1; ++k) {
    { const int _e2 = model_levels;
    for (i = 1; i <= _e2; ++i) {
      { const int _e3 = kbdim;
      for (j = 1; j <= _e3; ++j) {
        tmp1(j, i, k) = (-((fipow(((array(j, i, k) - mean(j, i))), 2) / ((2 * fipow(sigma(j, i), 2))))));
      } }
    } }
  } }
  exp_v((*cm_tmp(((model_levels * kbdim) * nbins))), ptr(tmp1), ptr(tmp1_out));
  { const int _e4 = nbins;
  for (k = 1; k <= _e4; ++k) {
    { const int _e5 = model_levels;
    for (i = 1; i <= _e5; ++i) {
      { const int _e6 = kbdim;
      for (j = 1; j <= _e6; ++j) {
        pdfarr(j, i, k) = (((((1.0 / (frpow(((2.0 * pi)), 0.5)))) * ((1.0 / sigma(j, i)))) * tmp1_out(j, i, k)) * ((1 + umerf((((alpha(j, i) * ((array(j, i, k) - mean(j, i)))) * ((1.0 / (frpow((2.0), 0.5))))) * ((1.0 / sigma(j, i))))))));
      } }
    } }
  } }
  return;
}

// activclosest (ukca_activ_mod.f90 lines 143-181)
void activclosest(double* arrayin_p, int nbins, double the_value, double& closeval, int& closeind) {
  V1<double> arrayin{arrayin_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ACTIVCLOSEST";
  [[maybe_unused]] A1<double> subarr(1, nbins);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  for (int _i1 = 1; _i1 <= nbins; ++_i1)
    subarr(_i1) = (arrayin(_i1) - the_value);
  closeind = ([&]() { int _b = 0; double _bv{}; for (int _i2 = 1; _i2 <= nbins; ++_i2) { const double _x = std::abs(subarr(_i2)); if (_b == 0 || _x < _bv) { _b = _i2 - (1) + 1; _bv = _x; } } return _b; }());
  closeval = arrayin(closeind);
  return;
}

}  // namespace lfric::physics::uk
