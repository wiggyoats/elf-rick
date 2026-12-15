// fastjx_solar2 (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/fastjx_solar2.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/fastjx_data.hpp"
#include "physics/ukca/modules/photol_constants_mod.hpp"

namespace lfric::physics::uk {

// fastjx_solar2 (fastjx_solar2.f90 lines 79-141)
void fastjx_solar2(double timej, V2<double> sinlat_v, V2<double> longitude_v, lg lcal360) {
  using fastjx_data::daynumber;
  using fastjx_data::tau;
  using fastjx_data::szamax;
  using fastjx_data::sza_2d;
  using fastjx_data::szafac_2d;
  const auto& pi = photol_constants_mod::const_pi;
  const auto& pi_over_180 = photol_constants_mod::const_pi_over_180;
  V2<double> sinlat = rebase(sinlat_v, 1, 1);
  V2<double> longitude = rebase(longitude_v, 1, 1);
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "FASTJX_SOLAR2";
  [[maybe_unused]] double sindec = uninit_value<double>();
  [[maybe_unused]] double soldek = uninit_value<double>();
  [[maybe_unused]] double cosdec = uninit_value<double>();
  [[maybe_unused]] A2<double> sollat(1, sinlat.size(1), 1, sinlat.size(2));
  [[maybe_unused]] A2<double> coslat(1, sinlat.size(1), 1, sinlat.size(2));
  [[maybe_unused]] A2<double> cosz(1, sinlat.size(1), 1, sinlat.size(2));
  [[maybe_unused]] A2<double> loct(1, sinlat.size(1), 1, sinlat.size(2));
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if (lcal360) {
    sindec = (0.3978 * std::sin((((2 * pi) * ((static_cast<double>(daynumber) - 80.0))) / 360.0)));
  } else {
    sindec = (0.3978 * std::sin((((2 * pi) * ((static_cast<double>(daynumber) - 80.0))) / 365.0)));
  }
  soldek = std::asin(sindec);
  cosdec = std::cos(soldek);
  for (int _i2 = 1; _i2 <= sinlat.size(2); ++_i2)
    for (int _i1 = 1; _i1 <= sinlat.size(1); ++_i1)
      sollat(_i1, _i2) = std::asin(sinlat((_i1 - (1) + (sinlat.lb(1))), (_i2 - (1) + (sinlat.lb(2)))));
  for (int _i4 = 1; _i4 <= sinlat.size(2); ++_i4)
    for (int _i3 = 1; _i3 <= sinlat.size(1); ++_i3)
      coslat(_i3, _i4) = std::cos(sollat(_i3, _i4));
  for (int _i6 = 1; _i6 <= sinlat.size(2); ++_i6)
    for (int _i5 = 1; _i5 <= sinlat.size(1); ++_i5)
      loct(_i5, _i6) = (((((2 * pi) * ((tau + timej))) / 24.0) - pi) + longitude((_i5 - (1) + (longitude.lb(1))), (_i6 - (1) + (longitude.lb(2)))));
  for (int _i8 = 1; _i8 <= sinlat.size(2); ++_i8)
    for (int _i7 = 1; _i7 <= sinlat.size(1); ++_i7)
      cosz(_i7, _i8) = (((cosdec * coslat(_i7, _i8)) * std::cos(loct(_i7, _i8))) + (sindec * sinlat((_i7 - (1) + (sinlat.lb(1))), (_i8 - (1) + (sinlat.lb(2))))));
  for (int _i10 = sza_2d.lb(2); _i10 <= sza_2d.ub(2); ++_i10)
    for (int _i9 = sza_2d.lb(1); _i9 <= sza_2d.ub(1); ++_i9)
      sza_2d(_i9, _i10) = (std::acos(cosz((_i9 - (sza_2d.lb(1)) + (1)), (_i10 - (sza_2d.lb(2)) + (1)))) / pi_over_180);
  for (int _i12 = szafac_2d.lb(2); _i12 <= szafac_2d.ub(2); ++_i12)
    for (int _i11 = szafac_2d.lb(1); _i11 <= szafac_2d.ub(1); ++_i11)
      if (((sza_2d((_i11 - (szafac_2d.lb(1)) + (sza_2d.lb(1))), (_i12 - (szafac_2d.lb(2)) + (sza_2d.lb(2)))) <= szamax))) szafac_2d(_i11, _i12) = 1.0e0;
  for (int _i14 = szafac_2d.lb(2); _i14 <= szafac_2d.ub(2); ++_i14)
    for (int _i13 = szafac_2d.lb(1); _i13 <= szafac_2d.ub(1); ++_i13)
      if (!((sza_2d((_i13 - (szafac_2d.lb(1)) + (sza_2d.lb(1))), (_i14 - (szafac_2d.lb(2)) + (sza_2d.lb(2)))) <= szamax))) szafac_2d(_i13, _i14) = 0.0e0;
  for (int _i16 = sza_2d.lb(2); _i16 <= sza_2d.ub(2); ++_i16)
    for (int _i15 = sza_2d.lb(1); _i15 <= sza_2d.ub(1); ++_i15)
      if (!((sza_2d(_i15, _i16) <= szamax))) sza_2d(_i15, _i16) = szamax;
  return;
}

}  // namespace lfric::physics::uk
