// ukca_diurnal_oxidant (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_diurnal_oxidant.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_constants.hpp"
#include "physics/ukca/modules/ukca_diurnal_oxidant.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/ukca_chem_offline.hpp"

namespace lfric::physics::uk {

// ukca_int_cosz (ukca_diurnal_oxidant.f90 lines 266-346)
void ukca_int_cosz(int row_length, int rows, double* sin_latitude_p, double* cos_latitude_p, double* tan_latitude_p, double sindec, double* cos_zenith_angle_p, double* int_zenith_angle_p) {
  using ukca_constants::rsec_per_day;
  using ukca_constants::pi;
  using ukca_diurnal_oxidant::cosza;
  using ukca_diurnal_oxidant::intcosza;
  using ukca_diurnal_oxidant::daylength1d;
  V2<double> sin_latitude{sin_latitude_p, 1, (row_length), 1, (rows)};
  V2<double> cos_latitude{cos_latitude_p, 1, (row_length), 1, (rows)};
  V2<double> tan_latitude{tan_latitude_p, 1, (row_length), 1, (rows)};
  V2<double> cos_zenith_angle{cos_zenith_angle_p, 1, (row_length), 1, (rows)};
  V2<double> int_zenith_angle{int_zenith_angle_p, 1, (row_length), 1, (rows)};
  const std::string routinename = "UKCA_INT_COSZ";
  [[maybe_unused]] A2<double> daylength(1, row_length, 1, rows);
  [[maybe_unused]] double decls = uninit_value<double>();
  [[maybe_unused]] double tan_decls = uninit_value<double>();
  [[maybe_unused]] A2<double> hs(1, row_length, 1, rows);
  [[maybe_unused]] A2<double> cos_hs(1, row_length, 1, rows);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  decls = std::asin(sindec);
  tan_decls = std::tan(decls);
  if ((std::abs(tan_decls) < std::numeric_limits<double>::epsilon())) {
    for (int _i2 = 1; _i2 <= rows; ++_i2)
      for (int _i1 = 1; _i1 <= row_length; ++_i1)
        cos_hs(_i1, _i2) = 0.0;
  } else {
    for (int _i4 = 1; _i4 <= rows; ++_i4)
      for (int _i3 = 1; _i3 <= row_length; ++_i3)
        cos_hs(_i3, _i4) = (-(tan_latitude(_i3, _i4) * tan_decls));
  }
  std::vector<char> _mask5(std::size_t(((row_length) - (1) + 1) * ((rows) - (1) + 1)));
  for (int _i7 = 1; _i7 <= rows; ++_i7)
    for (int _i6 = 1; _i6 <= row_length; ++_i6)
      _mask5[std::size_t((_i6 - (1)) + (_i7 - (1)) * ((row_length) - (1) + 1))] = (((std::abs(cos_hs(_i6, _i7)) > 1.0) && ((sin_latitude(_i6, _i7) * decls) > 0.0)));
  for (int _i9 = 1; _i9 <= rows; ++_i9)
    for (int _i8 = 1; _i8 <= row_length; ++_i8)
      if (_mask5[std::size_t((_i8 - (1)) + (_i9 - (1)) * ((row_length) - (1) + 1))]) cos_hs(_i8, _i9) = (-0.99999999);
  for (int _i11 = 1; _i11 <= rows; ++_i11)
    for (int _i10 = 1; _i10 <= row_length; ++_i10)
      if (((std::abs(cos_hs(_i10, _i11)) < 1.0))) hs(_i10, _i11) = std::acos(cos_hs(_i10, _i11));
  for (int _i13 = 1; _i13 <= rows; ++_i13)
    for (int _i12 = 1; _i12 <= row_length; ++_i12)
      if (((std::abs(cos_hs(_i12, _i13)) < 1.0))) int_zenith_angle(_i12, _i13) = (((rsec_per_day / pi)) * ((((hs(_i12, _i13) * sin_latitude(_i12, _i13)) * sindec) + ((cos_latitude(_i12, _i13) * std::cos(decls)) * std::sin(hs(_i12, _i13))))));
  for (int _i15 = 1; _i15 <= rows; ++_i15)
    for (int _i14 = 1; _i14 <= row_length; ++_i14)
      if (((std::abs(cos_hs(_i14, _i15)) < 1.0))) daylength(_i14, _i15) = (2.0 * hs(_i14, _i15));
  for (int _i17 = 1; _i17 <= rows; ++_i17)
    for (int _i16 = 1; _i16 <= row_length; ++_i16)
      if (!((std::abs(cos_hs(_i16, _i17)) < 1.0))) int_zenith_angle(_i16, _i17) = 0.0;
  for (int _i19 = 1; _i19 <= rows; ++_i19)
    for (int _i18 = 1; _i18 <= row_length; ++_i18)
      if (!((std::abs(cos_hs(_i18, _i19)) < 1.0))) daylength(_i18, _i19) = 0.0;
  if ((!intcosza.allocated())) intcosza = A1<double>(1, (row_length * rows));
  if ((!cosza.allocated())) cosza = A1<double>(1, (row_length * rows));
  if ((!daylength1d.allocated())) daylength1d = A1<double>(1, (row_length * rows));
  { std::vector<double> _rs23; int _n24 = 0;
    for (int _i22 = 1; _i22 <= rows; ++_i22)
      for (int _i21 = 1; _i21 <= row_length; ++_i21)
        _rs23.push_back(int_zenith_angle(_i21, _i22));
    for (int _i20 = intcosza.lb(1); _i20 <= intcosza.ub(1); ++_i20)
      intcosza(_i20) = _rs23[std::size_t(_n24++)];
  }
  { std::vector<double> _rs28; int _n29 = 0;
    for (int _i27 = 1; _i27 <= rows; ++_i27)
      for (int _i26 = 1; _i26 <= row_length; ++_i26)
        _rs28.push_back(cos_zenith_angle(_i26, _i27));
    for (int _i25 = cosza.lb(1); _i25 <= cosza.ub(1); ++_i25)
      cosza(_i25) = _rs28[std::size_t(_n29++)];
  }
  { std::vector<double> _rs33; int _n34 = 0;
    for (int _i32 = 1; _i32 <= rows; ++_i32)
      for (int _i31 = 1; _i31 <= row_length; ++_i31)
        _rs33.push_back(daylength(_i31, _i32));
    for (int _i30 = daylength1d.lb(1); _i30 <= daylength1d.ub(1); ++_i30)
      daylength1d(_i30) = _rs33[std::size_t(_n34++)];
  }
  return;
}

// dealloc_diurnal_oxidant (ukca_diurnal_oxidant.f90 lines 350-369)
void dealloc_diurnal_oxidant() {
  using ukca_diurnal_oxidant::cosza;
  using ukca_diurnal_oxidant::intcosza;
  using ukca_diurnal_oxidant::daylength1d;
  const std::string routinename = "DEALLOC_DIURNAL_OXIDANT";
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if (daylength1d.allocated()) daylength1d = decltype(daylength1d)();
  if (cosza.allocated()) cosza = decltype(cosza)();
  if (intcosza.allocated()) intcosza = decltype(intcosza)();
}

// ukca_set_diurnal_ox_col (ukca_diurnal_oxidant.f90 lines 165-262)
void ukca_set_diurnal_ox_col(std::string species, double* field_p, int n_points, int ix, int jy) {
  using ukca_config_specification_mod::ukca_config;
  using ukca_chem_offline::o3_offline_diag;
  using ukca_chem_offline::oh_offline_diag;
  using ukca_chem_offline::no3_offline_diag;
  using ukca_chem_offline::ho2_offline_diag;
  using ukca_constants::rsec_per_day;
  using ukca_constants::pi;
  using ukca_diurnal_oxidant::cosza;
  using ukca_diurnal_oxidant::intcosza;
  using ukca_diurnal_oxidant::daylength1d;
  V1<double> field{field_p, 1};
  const double daylen_cutoff = 3600.0;
  const std::string routinename = "UKCA_SET_DIURNAL_OX_COL";
  [[maybe_unused]] double daylen_secs = uninit_value<double>();
  std::string cmessage;
  [[maybe_unused]] int errcode = uninit_value<int>();
  [[maybe_unused]] int location = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  location = (ix + ((((jy - 1)) * ukca_config.row_length)));
  { const auto _c1 = fsubstr(species, 1, 4);
  if (fstreq(std::string(_c1), std::string("OH  ")) || fstreq(std::string(_c1), std::string("HO2 "))) {
    if ((((cosza(location) > 0.0)) && ((intcosza(location) > 1.0e-1)))) {
      for (int _i2 = 1; _i2 <= n_points; ++_i2)
        field(_i2) = ((field(_i2) * rsec_per_day) * ((cosza(location) / intcosza(location))));
    } else {
      for (int _i3 = 1; _i3 <= n_points; ++_i3)
        field(_i3) = 0.0;
    }
  }
  else if (fstreq(std::string(_c1), std::string("NO3 "))) {
    daylen_secs = ((daylength1d(location) * rsec_per_day) / ((2.0 * pi)));
    if ((daylen_secs < daylen_cutoff)) daylen_secs = rsec_per_day;
    if ((((((cosza(location) > 0.0)) && ((intcosza(location) > 1.0e-1)))) && ((daylen_secs < rsec_per_day)))) {
      for (int _i4 = 1; _i4 <= n_points; ++_i4)
        field(_i4) = 0.0;
    }
  }
  else if (fstreq(std::string(_c1), std::string("O3  "))) {
  }
  else {
    cmessage = (std::string((std::string("ukca_set_diurnal_ox: Species: ") + std::string(species))) + std::string(" not found"));
    errcode = 1;
    throw std::runtime_error("ukca_set_diurnal_ox_col: error exit (ereport)");
  }
  }
  for (int _i5 = 1; _i5 <= n_points; ++_i5) {
    const bool _m6 = (field(_i5) < 0.0);
    if (_m6) field(_i5) = 0.0;
  }
  { const auto _c7 = fsubstr(species, 1, 4);
  if (fstreq(std::string(_c7), std::string("O3  "))) {
    for (int _i8 = o3_offline_diag.lb(2); _i8 <= o3_offline_diag.ub(2); ++_i8)
      o3_offline_diag(location, _i8) = field((_i8 - (o3_offline_diag.lb(2)) + (1)));
  }
  else if (fstreq(std::string(_c7), std::string("OH  "))) {
    for (int _i9 = oh_offline_diag.lb(2); _i9 <= oh_offline_diag.ub(2); ++_i9)
      oh_offline_diag(location, _i9) = field((_i9 - (oh_offline_diag.lb(2)) + (1)));
  }
  else if (fstreq(std::string(_c7), std::string("NO3 "))) {
    for (int _i10 = no3_offline_diag.lb(2); _i10 <= no3_offline_diag.ub(2); ++_i10)
      no3_offline_diag(location, _i10) = field((_i10 - (no3_offline_diag.lb(2)) + (1)));
  }
  else if (fstreq(std::string(_c7), std::string("HO2 "))) {
    for (int _i11 = ho2_offline_diag.lb(2); _i11 <= ho2_offline_diag.ub(2); ++_i11)
      ho2_offline_diag(location, _i11) = field((_i11 - (ho2_offline_diag.lb(2)) + (1)));
  }
  }
  return;
}

}  // namespace lfric::physics::uk
