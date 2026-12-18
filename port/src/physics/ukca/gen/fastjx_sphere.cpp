// fastjx_sphere (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/fastjx_sphere.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics::uk {

// fastjx_sphere (fastjx_sphere.f90 lines 89-190)
void fastjx_sphere(double gmu, double* rz_p, double* amf2_p, int l1_) {
  V1<double> rz{rz_p, 1};
  V2<double> amf2{amf2_p, 1, (((2 * l1_) + 1)), 1, (((2 * l1_) + 1))};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "FASTJX_SPHERE";
  [[maybe_unused]] double xmu1 = uninit_value<double>();
  [[maybe_unused]] double xmu2 = uninit_value<double>();
  [[maybe_unused]] double xl = uninit_value<double>();
  [[maybe_unused]] double diff = uninit_value<double>();
  [[maybe_unused]] double shadht = uninit_value<double>();
  [[maybe_unused]] A1<double> rz2(1, ((2 * l1_) + 1));
  [[maybe_unused]] A1<double> rq2(1, ((2 * l1_) + 1));
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int ii = uninit_value<int>();
  [[maybe_unused]] int l2 = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  l2 = (2 * l1_);
  { const int _e1 = l2; const int _s2 = 2;
  for (ii = 2; _s2 > 0 ? ii <= _e1 : ii >= _e1; ii += _s2) {
    i = (ii / 2);
    rz2((ii - 1)) = rz(i);
    rz2(ii) = (0.5e0 * ((rz(i) + rz((i + 1)))));
  } }
  rz2((l2 + 1)) = rz((l1_ + 1));
  { const int _e3 = l2;
  for (ii = 1; ii <= _e3; ++ii) {
    rq2(ii) = fipow(((rz2(ii) / rz2((ii + 1)))), 2);
  } }
  if ((gmu < 0.0e0)) {
    shadht = (rz2(1) / std::sqrt((1.0e0 - fipow(gmu, 2))));
  } else {
    shadht = 0.0e0;
  }
  for (int _i5 = 1; _i5 <= ((2 * l1_) + 1); ++_i5)
    for (int _i4 = 1; _i4 <= ((2 * l1_) + 1); ++_i4)
      amf2(_i4, _i5) = 0.0e0;
  { const int _e6 = ((2 * l1_) + 1);
  for (j = 1; j <= _e6; ++j) {
    if ((rz2(j) < shadht)) continue;
    xmu1 = std::abs(gmu);
    { const int _e7 = (2 * l1_);
    for (i = j; i <= _e7; ++i) {
      xmu2 = std::sqrt((1.0e0 - (rq2(i) * ((1.0e0 - fipow(xmu1, 2))))));
      xl = ((rz2((i + 1)) * xmu2) - (rz2(i) * xmu1));
      amf2(i, j) = (xl / ((rz2((i + 1)) - rz2(i))));
      xmu1 = xmu2;
    } }
    amf2(((2 * l1_) + 1), j) = 1.0e0;
    if ((gmu >= 0.0e0)) continue;
    xmu1 = std::abs(gmu);
    { const int _e8 = 1; const int _s9 = (-1);
    for (ii = (j - 1); _s9 > 0 ? ii <= _e8 : ii >= _e8; ii += _s9) {
      diff = ((rz2((ii + 1)) * std::sqrt((1.0e0 - fipow(xmu1, 2)))) - rz2(ii));
      if ((ii == 1)) diff = fmax2(diff, 0.0e0);
      if ((diff < 0.0e0)) {
        xmu2 = std::sqrt((1.0e0 - (((1.0e0 - fipow(xmu1, 2))) / rq2(ii))));
        xl = std::abs(((rz2((ii + 1)) * xmu1) - (rz2(ii) * xmu2)));
        amf2(ii, j) = ((2.0e0 * xl) / ((rz2((ii + 1)) - rz2(ii))));
        xmu1 = xmu2;
      } else {
        xl = ((rz2((ii + 1)) * xmu1) * 2.0e0);
        amf2(ii, j) = (xl / ((rz2((ii + 1)) - rz2(ii))));
        break;
      }
    } }
  } }
  return;
}

}  // namespace lfric::physics::uk
