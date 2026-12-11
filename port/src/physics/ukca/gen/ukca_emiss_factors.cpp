// ukca_emiss_factors (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_emiss_factors.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics::uk {

// vertical_emiss_factors (ukca_emiss_factors.f90 lines 73-374)
void vertical_emiss_factors(int row_length, int rows, int model_levels, int lowest_lev, int highest_lev, std::string vert_fact, std::string field_name, double* vert_scaling_3d_p) {
  V3<double> vert_scaling_3d{vert_scaling_3d_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (model_levels) - (1) + 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "VERTICAL_EMISS_FACTORS";
  [[maybe_unused]] int nlevs = uninit_value<int>();
  [[maybe_unused]] int nlayers_ref = uninit_value<int>();
  [[maybe_unused]] int ierror = uninit_value<int>();
  [[maybe_unused]] A1<double> interf_ref;
  [[maybe_unused]] A1<double> vert_scaling_ref;
  [[maybe_unused]] A3<double> zthick(1, row_length, 1, rows, 1, model_levels);
  [[maybe_unused]] A2<double> total_depth(1, row_length, 1, rows);
  std::string cmessage;
  [[maybe_unused]] lg l_ref_snap_prof = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  ierror = 0;
  l_ref_snap_prof = (((findex(std::string(vert_fact), std::string("EMEP_modified")) > 0) || (findex(std::string(vert_fact), std::string("Bieser_modified")) > 0)));
  if (l_ref_snap_prof) {
    throw std::runtime_error("vertical_emiss_factors: lines 148-155 not ported (not run in the BOMEX reference)");
  }
  if (((l_ref_snap_prof || (fstreq(std::string(vert_fact), std::string("high_level")))) || (fstreq(std::string(vert_fact), std::string("single_level"))))) {
    throw std::runtime_error("vertical_emiss_factors: lines 161-172 not ported (not run in the BOMEX reference)");
  }
  { const auto _c1 = ftrim(std::string(vert_fact));
  if (_c1 == "surface" || _c1 == "") {
    for (int _i3 = 1; _i3 <= rows; ++_i3)
      for (int _i2 = 1; _i2 <= row_length; ++_i2)
        vert_scaling_3d(_i2, _i3, 1) = 1.0;
    for (int _i6 = 2; _i6 <= model_levels; ++_i6)
      for (int _i5 = 1; _i5 <= rows; ++_i5)
        for (int _i4 = 1; _i4 <= row_length; ++_i4)
          vert_scaling_3d(_i4, _i5, _i6) = 0.0;
  }
  else if (_c1 == "all_levels" || _c1 == "3D") {
    for (int _i9 = 1; _i9 <= model_levels; ++_i9)
      for (int _i8 = 1; _i8 <= rows; ++_i8)
        for (int _i7 = 1; _i7 <= row_length; ++_i7)
          vert_scaling_3d(_i7, _i8, _i9) = 1.0;
  }
  else if (_c1 == "step1") {
    throw std::runtime_error("vertical_emiss_factors: lines 193-200 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == "high_level" || _c1 == "single_level") {
    throw std::runtime_error("vertical_emiss_factors: lines 214-234 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == "EMEP_modified_SNAP01") {
    vert_scaling_ref((vert_scaling_ref.lb(1) + 0)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 1)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 2)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 3)) = 8.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 4)) = 46.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 5)) = 29.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 6)) = 17.0;
  }
  else if (_c1 == "EMEP_modified_SNAP02") {
    vert_scaling_ref((vert_scaling_ref.lb(1) + 0)) = 11.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 1)) = 39.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 2)) = 50.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 3)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 4)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 5)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 6)) = 0.0;
  }
  else if (_c1 == "EMEP_modified_SNAP03") {
    vert_scaling_ref((vert_scaling_ref.lb(1) + 0)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 1)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 2)) = 4.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 3)) = 19.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 4)) = 41.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 5)) = 30.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 6)) = 6.0;
  }
  else if (_c1 == "EMEP_modified_SNAP04") {
    vert_scaling_ref((vert_scaling_ref.lb(1) + 0)) = 20.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 1)) = 70.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 2)) = 10.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 3)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 4)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 5)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 6)) = 0.0;
  }
  else if (_c1 == "EMEP_modified_SNAP05") {
    vert_scaling_ref((vert_scaling_ref.lb(1) + 0)) = 20.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 1)) = 70.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 2)) = 10.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 3)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 4)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 5)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 6)) = 0.0;
  }
  else if (_c1 == "EMEP_modified_SNAP06") {
    vert_scaling_ref((vert_scaling_ref.lb(1) + 0)) = 100.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 1)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 2)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 3)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 4)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 5)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 6)) = 0.0;
  }
  else if (_c1 == "EMEP_modified_SNAP07") {
    vert_scaling_ref((vert_scaling_ref.lb(1) + 0)) = 100.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 1)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 2)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 3)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 4)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 5)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 6)) = 0.0;
  }
  else if (_c1 == "EMEP_modified_SNAP08") {
    vert_scaling_ref((vert_scaling_ref.lb(1) + 0)) = 100.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 1)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 2)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 3)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 4)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 5)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 6)) = 0.0;
  }
  else if (_c1 == "EMEP_modified_SNAP09") {
    vert_scaling_ref((vert_scaling_ref.lb(1) + 0)) = 2.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 1)) = 8.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 2)) = 15.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 3)) = 40.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 4)) = 35.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 5)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 6)) = 0.0;
  }
  else if (_c1 == "EMEP_modified_SNAP10") {
    vert_scaling_ref((vert_scaling_ref.lb(1) + 0)) = 100.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 1)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 2)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 3)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 4)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 5)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 6)) = 0.0;
  }
  else if (_c1 == "Bieser_modified_SNAP01") {
    vert_scaling_ref((vert_scaling_ref.lb(1) + 0)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 1)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 2)) = 0.25;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 3)) = 51.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 4)) = 45.3;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 5)) = 3.25;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 6)) = 0.2;
  }
  else if (_c1 == "Bieser_modified_SNAP02") {
    vert_scaling_ref((vert_scaling_ref.lb(1) + 0)) = 11.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 1)) = 89.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 2)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 3)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 4)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 5)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 6)) = 0.0;
  }
  else if (_c1 == "Bieser_modified_SNAP03") {
    vert_scaling_ref((vert_scaling_ref.lb(1) + 0)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 1)) = 21.3;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 2)) = 75.4;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 3)) = 3.3;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 4)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 5)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 6)) = 0.0;
  }
  else if (_c1 == "Bieser_modified_SNAP04") {
    vert_scaling_ref((vert_scaling_ref.lb(1) + 0)) = 20.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 1)) = 70.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 2)) = 7.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 3)) = 3.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 4)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 5)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 6)) = 0.0;
  }
  else if (_c1 == "Bieser_modified_SNAP05") {
    vert_scaling_ref((vert_scaling_ref.lb(1) + 0)) = 20.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 1)) = 70.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 2)) = 7.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 3)) = 3.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 4)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 5)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 6)) = 0.0;
  }
  else if (_c1 == "Bieser_modified_SNAP06") {
    vert_scaling_ref((vert_scaling_ref.lb(1) + 0)) = 100.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 1)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 2)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 3)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 4)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 5)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 6)) = 0.0;
  }
  else if (_c1 == "Bieser_modified_SNAP07") {
    vert_scaling_ref((vert_scaling_ref.lb(1) + 0)) = 100.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 1)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 2)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 3)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 4)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 5)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 6)) = 0.0;
  }
  else if (_c1 == "Bieser_modified_SNAP08") {
    vert_scaling_ref((vert_scaling_ref.lb(1) + 0)) = 100.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 1)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 2)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 3)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 4)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 5)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 6)) = 0.0;
  }
  else if (_c1 == "Bieser_modified_SNAP09") {
    vert_scaling_ref((vert_scaling_ref.lb(1) + 0)) = 2.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 1)) = 8.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 2)) = 37.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 3)) = 51.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 4)) = 2.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 5)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 6)) = 0.0;
  }
  else if (_c1 == "Bieser_modified_SNAP10") {
    vert_scaling_ref((vert_scaling_ref.lb(1) + 0)) = 100.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 1)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 2)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 3)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 4)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 5)) = 0.0;
    vert_scaling_ref((vert_scaling_ref.lb(1) + 6)) = 0.0;
  }
  else {
    ierror = 1;
  }
  }
  if ((ierror > 0)) {
    throw std::runtime_error("vertical_emiss_factors: lines 331-352 not ported (not run in the BOMEX reference)");
  }
  if (l_ref_snap_prof) {
    throw std::runtime_error("vertical_emiss_factors: lines 359-368 not ported (not run in the BOMEX reference)");
  }
  return;
}

// hourly_emiss_factors (ukca_emiss_factors.f90 lines 385-544)
void hourly_emiss_factors(std::string hourly_fact, std::string field_name, double* hourly_scaling_p) {
  V1<double> hourly_scaling{hourly_scaling_p, 0};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "HOURLY_EMISS_FACTORS";
  [[maybe_unused]] int ierror = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  ierror = 0;
  { const auto _c1 = ftrim(std::string(hourly_fact));
  if (_c1 == "none" || _c1 == "") {
    hourly_scaling((0 + 0)) = 1.00;
    hourly_scaling((0 + 1)) = 1.00;
    hourly_scaling((0 + 2)) = 1.00;
    hourly_scaling((0 + 3)) = 1.00;
    hourly_scaling((0 + 4)) = 1.00;
    hourly_scaling((0 + 5)) = 1.00;
    hourly_scaling((0 + 6)) = 1.00;
    hourly_scaling((0 + 7)) = 1.00;
    hourly_scaling((0 + 8)) = 1.00;
    hourly_scaling((0 + 9)) = 1.00;
    hourly_scaling((0 + 10)) = 1.00;
    hourly_scaling((0 + 11)) = 1.00;
    hourly_scaling((0 + 12)) = 1.00;
    hourly_scaling((0 + 13)) = 1.00;
    hourly_scaling((0 + 14)) = 1.00;
    hourly_scaling((0 + 15)) = 1.00;
    hourly_scaling((0 + 16)) = 1.00;
    hourly_scaling((0 + 17)) = 1.00;
    hourly_scaling((0 + 18)) = 1.00;
    hourly_scaling((0 + 19)) = 1.00;
    hourly_scaling((0 + 20)) = 1.00;
    hourly_scaling((0 + 21)) = 1.00;
    hourly_scaling((0 + 22)) = 1.00;
    hourly_scaling((0 + 23)) = 1.00;
  }
  else if (_c1 == "traffic_uk") {
    hourly_scaling((0 + 0)) = 0.19;
    hourly_scaling((0 + 1)) = 0.09;
    hourly_scaling((0 + 2)) = 0.06;
    hourly_scaling((0 + 3)) = 0.05;
    hourly_scaling((0 + 4)) = 0.09;
    hourly_scaling((0 + 5)) = 0.22;
    hourly_scaling((0 + 6)) = 0.86;
    hourly_scaling((0 + 7)) = 1.84;
    hourly_scaling((0 + 8)) = 1.86;
    hourly_scaling((0 + 9)) = 1.41;
    hourly_scaling((0 + 10)) = 1.24;
    hourly_scaling((0 + 11)) = 1.20;
    hourly_scaling((0 + 12)) = 1.32;
    hourly_scaling((0 + 13)) = 1.44;
    hourly_scaling((0 + 14)) = 1.45;
    hourly_scaling((0 + 15)) = 1.59;
    hourly_scaling((0 + 16)) = 2.03;
    hourly_scaling((0 + 17)) = 2.08;
    hourly_scaling((0 + 18)) = 1.51;
    hourly_scaling((0 + 19)) = 1.06;
    hourly_scaling((0 + 20)) = 0.74;
    hourly_scaling((0 + 21)) = 0.62;
    hourly_scaling((0 + 22)) = 0.61;
    hourly_scaling((0 + 23)) = 0.44;
  }
  else if (_c1 == "TNO_MACC_EU_SNAP01") {
    hourly_scaling((0 + 0)) = 0.79;
    hourly_scaling((0 + 1)) = 0.72;
    hourly_scaling((0 + 2)) = 0.72;
    hourly_scaling((0 + 3)) = 0.71;
    hourly_scaling((0 + 4)) = 0.74;
    hourly_scaling((0 + 5)) = 0.80;
    hourly_scaling((0 + 6)) = 0.92;
    hourly_scaling((0 + 7)) = 1.08;
    hourly_scaling((0 + 8)) = 1.19;
    hourly_scaling((0 + 9)) = 1.22;
    hourly_scaling((0 + 10)) = 1.21;
    hourly_scaling((0 + 11)) = 1.21;
    hourly_scaling((0 + 12)) = 1.17;
    hourly_scaling((0 + 13)) = 1.15;
    hourly_scaling((0 + 14)) = 1.14;
    hourly_scaling((0 + 15)) = 1.13;
    hourly_scaling((0 + 16)) = 1.10;
    hourly_scaling((0 + 17)) = 1.07;
    hourly_scaling((0 + 18)) = 1.04;
    hourly_scaling((0 + 19)) = 1.02;
    hourly_scaling((0 + 20)) = 1.02;
    hourly_scaling((0 + 21)) = 1.01;
    hourly_scaling((0 + 22)) = 0.96;
    hourly_scaling((0 + 23)) = 0.88;
  }
  else if (_c1 == "TNO_MACC_EU_SNAP02") {
    hourly_scaling((0 + 0)) = 0.38;
    hourly_scaling((0 + 1)) = 0.36;
    hourly_scaling((0 + 2)) = 0.36;
    hourly_scaling((0 + 3)) = 0.36;
    hourly_scaling((0 + 4)) = 0.37;
    hourly_scaling((0 + 5)) = 0.50;
    hourly_scaling((0 + 6)) = 1.19;
    hourly_scaling((0 + 7)) = 1.53;
    hourly_scaling((0 + 8)) = 1.57;
    hourly_scaling((0 + 9)) = 1.56;
    hourly_scaling((0 + 10)) = 1.35;
    hourly_scaling((0 + 11)) = 1.16;
    hourly_scaling((0 + 12)) = 1.07;
    hourly_scaling((0 + 13)) = 1.06;
    hourly_scaling((0 + 14)) = 1.00;
    hourly_scaling((0 + 15)) = 0.98;
    hourly_scaling((0 + 16)) = 0.99;
    hourly_scaling((0 + 17)) = 1.12;
    hourly_scaling((0 + 18)) = 1.41;
    hourly_scaling((0 + 19)) = 1.52;
    hourly_scaling((0 + 20)) = 1.39;
    hourly_scaling((0 + 21)) = 1.35;
    hourly_scaling((0 + 22)) = 1.00;
    hourly_scaling((0 + 23)) = 0.42;
  }
  else if (_c1 == "TNO_MACC_EU_SNAP03") {
    hourly_scaling((0 + 0)) = 0.75;
    hourly_scaling((0 + 1)) = 0.75;
    hourly_scaling((0 + 2)) = 0.78;
    hourly_scaling((0 + 3)) = 0.82;
    hourly_scaling((0 + 4)) = 0.88;
    hourly_scaling((0 + 5)) = 0.95;
    hourly_scaling((0 + 6)) = 1.02;
    hourly_scaling((0 + 7)) = 1.09;
    hourly_scaling((0 + 8)) = 1.16;
    hourly_scaling((0 + 9)) = 1.22;
    hourly_scaling((0 + 10)) = 1.28;
    hourly_scaling((0 + 11)) = 1.30;
    hourly_scaling((0 + 12)) = 1.22;
    hourly_scaling((0 + 13)) = 1.24;
    hourly_scaling((0 + 14)) = 1.25;
    hourly_scaling((0 + 15)) = 1.16;
    hourly_scaling((0 + 16)) = 1.08;
    hourly_scaling((0 + 17)) = 1.01;
    hourly_scaling((0 + 18)) = 0.95;
    hourly_scaling((0 + 19)) = 0.90;
    hourly_scaling((0 + 20)) = 0.85;
    hourly_scaling((0 + 21)) = 0.81;
    hourly_scaling((0 + 22)) = 0.78;
    hourly_scaling((0 + 23)) = 0.75;
  }
  else if (_c1 == "TNO_MACC_EU_SNAP04") {
    hourly_scaling((0 + 0)) = 1.00;
    hourly_scaling((0 + 1)) = 1.00;
    hourly_scaling((0 + 2)) = 1.00;
    hourly_scaling((0 + 3)) = 1.00;
    hourly_scaling((0 + 4)) = 1.00;
    hourly_scaling((0 + 5)) = 1.00;
    hourly_scaling((0 + 6)) = 1.00;
    hourly_scaling((0 + 7)) = 1.00;
    hourly_scaling((0 + 8)) = 1.00;
    hourly_scaling((0 + 9)) = 1.00;
    hourly_scaling((0 + 10)) = 1.00;
    hourly_scaling((0 + 11)) = 1.00;
    hourly_scaling((0 + 12)) = 1.00;
    hourly_scaling((0 + 13)) = 1.00;
    hourly_scaling((0 + 14)) = 1.00;
    hourly_scaling((0 + 15)) = 1.00;
    hourly_scaling((0 + 16)) = 1.00;
    hourly_scaling((0 + 17)) = 1.00;
    hourly_scaling((0 + 18)) = 1.00;
    hourly_scaling((0 + 19)) = 1.00;
    hourly_scaling((0 + 20)) = 1.00;
    hourly_scaling((0 + 21)) = 1.00;
    hourly_scaling((0 + 22)) = 1.00;
    hourly_scaling((0 + 23)) = 1.00;
  }
  else if (_c1 == "TNO_MACC_EU_SNAP05") {
    hourly_scaling((0 + 0)) = 1.00;
    hourly_scaling((0 + 1)) = 1.00;
    hourly_scaling((0 + 2)) = 1.00;
    hourly_scaling((0 + 3)) = 1.00;
    hourly_scaling((0 + 4)) = 1.00;
    hourly_scaling((0 + 5)) = 1.00;
    hourly_scaling((0 + 6)) = 1.00;
    hourly_scaling((0 + 7)) = 1.00;
    hourly_scaling((0 + 8)) = 1.00;
    hourly_scaling((0 + 9)) = 1.00;
    hourly_scaling((0 + 10)) = 1.00;
    hourly_scaling((0 + 11)) = 1.00;
    hourly_scaling((0 + 12)) = 1.00;
    hourly_scaling((0 + 13)) = 1.00;
    hourly_scaling((0 + 14)) = 1.00;
    hourly_scaling((0 + 15)) = 1.00;
    hourly_scaling((0 + 16)) = 1.00;
    hourly_scaling((0 + 17)) = 1.00;
    hourly_scaling((0 + 18)) = 1.00;
    hourly_scaling((0 + 19)) = 1.00;
    hourly_scaling((0 + 20)) = 1.00;
    hourly_scaling((0 + 21)) = 1.00;
    hourly_scaling((0 + 22)) = 1.00;
    hourly_scaling((0 + 23)) = 1.00;
  }
  else if (_c1 == "TNO_MACC_EU_SNAP06") {
    hourly_scaling((0 + 0)) = 0.50;
    hourly_scaling((0 + 1)) = 0.35;
    hourly_scaling((0 + 2)) = 0.20;
    hourly_scaling((0 + 3)) = 0.10;
    hourly_scaling((0 + 4)) = 0.10;
    hourly_scaling((0 + 5)) = 0.20;
    hourly_scaling((0 + 6)) = 0.75;
    hourly_scaling((0 + 7)) = 1.25;
    hourly_scaling((0 + 8)) = 1.40;
    hourly_scaling((0 + 9)) = 1.50;
    hourly_scaling((0 + 10)) = 1.50;
    hourly_scaling((0 + 11)) = 1.50;
    hourly_scaling((0 + 12)) = 1.50;
    hourly_scaling((0 + 13)) = 1.50;
    hourly_scaling((0 + 14)) = 1.50;
    hourly_scaling((0 + 15)) = 1.50;
    hourly_scaling((0 + 16)) = 1.50;
    hourly_scaling((0 + 17)) = 1.40;
    hourly_scaling((0 + 18)) = 1.25;
    hourly_scaling((0 + 19)) = 1.10;
    hourly_scaling((0 + 20)) = 1.00;
    hourly_scaling((0 + 21)) = 0.90;
    hourly_scaling((0 + 22)) = 0.80;
    hourly_scaling((0 + 23)) = 0.70;
  }
  else if (_c1 == "TNO_MACC_EU_SNAP07") {
    hourly_scaling((0 + 0)) = 0.19;
    hourly_scaling((0 + 1)) = 0.09;
    hourly_scaling((0 + 2)) = 0.06;
    hourly_scaling((0 + 3)) = 0.05;
    hourly_scaling((0 + 4)) = 0.09;
    hourly_scaling((0 + 5)) = 0.22;
    hourly_scaling((0 + 6)) = 0.86;
    hourly_scaling((0 + 7)) = 1.84;
    hourly_scaling((0 + 8)) = 1.86;
    hourly_scaling((0 + 9)) = 1.41;
    hourly_scaling((0 + 10)) = 1.24;
    hourly_scaling((0 + 11)) = 1.20;
    hourly_scaling((0 + 12)) = 1.32;
    hourly_scaling((0 + 13)) = 1.44;
    hourly_scaling((0 + 14)) = 1.45;
    hourly_scaling((0 + 15)) = 1.59;
    hourly_scaling((0 + 16)) = 2.03;
    hourly_scaling((0 + 17)) = 2.08;
    hourly_scaling((0 + 18)) = 1.51;
    hourly_scaling((0 + 19)) = 1.06;
    hourly_scaling((0 + 20)) = 0.74;
    hourly_scaling((0 + 21)) = 0.62;
    hourly_scaling((0 + 22)) = 0.61;
    hourly_scaling((0 + 23)) = 0.44;
  }
  else if (_c1 == "TNO_MACC_EU_SNAP08") {
    hourly_scaling((0 + 0)) = 1.00;
    hourly_scaling((0 + 1)) = 1.00;
    hourly_scaling((0 + 2)) = 1.00;
    hourly_scaling((0 + 3)) = 1.00;
    hourly_scaling((0 + 4)) = 1.00;
    hourly_scaling((0 + 5)) = 1.00;
    hourly_scaling((0 + 6)) = 1.00;
    hourly_scaling((0 + 7)) = 1.00;
    hourly_scaling((0 + 8)) = 1.00;
    hourly_scaling((0 + 9)) = 1.00;
    hourly_scaling((0 + 10)) = 1.00;
    hourly_scaling((0 + 11)) = 1.00;
    hourly_scaling((0 + 12)) = 1.00;
    hourly_scaling((0 + 13)) = 1.00;
    hourly_scaling((0 + 14)) = 1.00;
    hourly_scaling((0 + 15)) = 1.00;
    hourly_scaling((0 + 16)) = 1.00;
    hourly_scaling((0 + 17)) = 1.00;
    hourly_scaling((0 + 18)) = 1.00;
    hourly_scaling((0 + 19)) = 1.00;
    hourly_scaling((0 + 20)) = 1.00;
    hourly_scaling((0 + 21)) = 1.00;
    hourly_scaling((0 + 22)) = 1.00;
    hourly_scaling((0 + 23)) = 1.00;
  }
  else if (_c1 == "TNO_MACC_EU_SNAP09") {
    hourly_scaling((0 + 0)) = 1.00;
    hourly_scaling((0 + 1)) = 1.00;
    hourly_scaling((0 + 2)) = 1.00;
    hourly_scaling((0 + 3)) = 1.00;
    hourly_scaling((0 + 4)) = 1.00;
    hourly_scaling((0 + 5)) = 1.00;
    hourly_scaling((0 + 6)) = 1.00;
    hourly_scaling((0 + 7)) = 1.00;
    hourly_scaling((0 + 8)) = 1.00;
    hourly_scaling((0 + 9)) = 1.00;
    hourly_scaling((0 + 10)) = 1.00;
    hourly_scaling((0 + 11)) = 1.00;
    hourly_scaling((0 + 12)) = 1.00;
    hourly_scaling((0 + 13)) = 1.00;
    hourly_scaling((0 + 14)) = 1.00;
    hourly_scaling((0 + 15)) = 1.00;
    hourly_scaling((0 + 16)) = 1.00;
    hourly_scaling((0 + 17)) = 1.00;
    hourly_scaling((0 + 18)) = 1.00;
    hourly_scaling((0 + 19)) = 1.00;
    hourly_scaling((0 + 20)) = 1.00;
    hourly_scaling((0 + 21)) = 1.00;
    hourly_scaling((0 + 22)) = 1.00;
    hourly_scaling((0 + 23)) = 1.00;
  }
  else if (_c1 == "TNO_MACC_EU_SNAP10") {
    hourly_scaling((0 + 0)) = 0.60;
    hourly_scaling((0 + 1)) = 0.60;
    hourly_scaling((0 + 2)) = 0.60;
    hourly_scaling((0 + 3)) = 0.60;
    hourly_scaling((0 + 4)) = 0.60;
    hourly_scaling((0 + 5)) = 0.65;
    hourly_scaling((0 + 6)) = 0.75;
    hourly_scaling((0 + 7)) = 0.90;
    hourly_scaling((0 + 8)) = 1.10;
    hourly_scaling((0 + 9)) = 1.35;
    hourly_scaling((0 + 10)) = 1.45;
    hourly_scaling((0 + 11)) = 1.60;
    hourly_scaling((0 + 12)) = 1.65;
    hourly_scaling((0 + 13)) = 1.75;
    hourly_scaling((0 + 14)) = 1.70;
    hourly_scaling((0 + 15)) = 1.55;
    hourly_scaling((0 + 16)) = 1.35;
    hourly_scaling((0 + 17)) = 1.10;
    hourly_scaling((0 + 18)) = 0.90;
    hourly_scaling((0 + 19)) = 0.75;
    hourly_scaling((0 + 20)) = 0.65;
    hourly_scaling((0 + 21)) = 0.60;
    hourly_scaling((0 + 22)) = 0.60;
    hourly_scaling((0 + 23)) = 0.60;
  }
  else if (_c1 == "TNO_MACC_EU_SNAP11") {
    hourly_scaling((0 + 0)) = 1.00;
    hourly_scaling((0 + 1)) = 1.00;
    hourly_scaling((0 + 2)) = 1.00;
    hourly_scaling((0 + 3)) = 1.00;
    hourly_scaling((0 + 4)) = 1.00;
    hourly_scaling((0 + 5)) = 1.00;
    hourly_scaling((0 + 6)) = 1.00;
    hourly_scaling((0 + 7)) = 1.00;
    hourly_scaling((0 + 8)) = 1.00;
    hourly_scaling((0 + 9)) = 1.00;
    hourly_scaling((0 + 10)) = 1.00;
    hourly_scaling((0 + 11)) = 1.00;
    hourly_scaling((0 + 12)) = 1.00;
    hourly_scaling((0 + 13)) = 1.00;
    hourly_scaling((0 + 14)) = 1.00;
    hourly_scaling((0 + 15)) = 1.00;
    hourly_scaling((0 + 16)) = 1.00;
    hourly_scaling((0 + 17)) = 1.00;
    hourly_scaling((0 + 18)) = 1.00;
    hourly_scaling((0 + 19)) = 1.00;
    hourly_scaling((0 + 20)) = 1.00;
    hourly_scaling((0 + 21)) = 1.00;
    hourly_scaling((0 + 22)) = 1.00;
    hourly_scaling((0 + 23)) = 1.00;
  }
  else if (_c1 == "diurnal_isopems") {
    hourly_scaling((0 + 0)) = 1.00;
    hourly_scaling((0 + 1)) = 1.00;
    hourly_scaling((0 + 2)) = 1.00;
    hourly_scaling((0 + 3)) = 1.00;
    hourly_scaling((0 + 4)) = 1.00;
    hourly_scaling((0 + 5)) = 1.00;
    hourly_scaling((0 + 6)) = 1.00;
    hourly_scaling((0 + 7)) = 1.00;
    hourly_scaling((0 + 8)) = 1.00;
    hourly_scaling((0 + 9)) = 1.00;
    hourly_scaling((0 + 10)) = 1.00;
    hourly_scaling((0 + 11)) = 1.00;
    hourly_scaling((0 + 12)) = 1.00;
    hourly_scaling((0 + 13)) = 1.00;
    hourly_scaling((0 + 14)) = 1.00;
    hourly_scaling((0 + 15)) = 1.00;
    hourly_scaling((0 + 16)) = 1.00;
    hourly_scaling((0 + 17)) = 1.00;
    hourly_scaling((0 + 18)) = 1.00;
    hourly_scaling((0 + 19)) = 1.00;
    hourly_scaling((0 + 20)) = 1.00;
    hourly_scaling((0 + 21)) = 1.00;
    hourly_scaling((0 + 22)) = 1.00;
    hourly_scaling((0 + 23)) = 1.00;
  }
  else {
    ierror = 1;
  }
  }
  if ((ierror > 0)) {
    throw std::runtime_error("hourly_emiss_factors: lines 536-538 not ported (not run in the BOMEX reference)");
  }
  return;
}

// daily_emiss_factors (ukca_emiss_factors.f90 lines 555-675)
void daily_emiss_factors(std::string daily_fact, std::string field_name, double* daily_scaling_p) {
  V1<double> daily_scaling{daily_scaling_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "DAILY_EMISS_FACTORS";
  [[maybe_unused]] int ierror = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  ierror = 0;
  { const auto _c1 = ftrim(std::string(daily_fact));
  if (_c1 == "none" || _c1 == "") {
    daily_scaling((1 + 0)) = 1.000000;
    daily_scaling((1 + 1)) = 1.000000;
    daily_scaling((1 + 2)) = 1.000000;
    daily_scaling((1 + 3)) = 1.000000;
    daily_scaling((1 + 4)) = 1.000000;
    daily_scaling((1 + 5)) = 1.000000;
    daily_scaling((1 + 6)) = 1.000000;
  }
  else if (_c1 == "traffic_uk") {
    daily_scaling((1 + 0)) = 0.653264;
    daily_scaling((1 + 1)) = 1.063470;
    daily_scaling((1 + 2)) = 1.095050;
    daily_scaling((1 + 3)) = 1.126510;
    daily_scaling((1 + 4)) = 1.126810;
    daily_scaling((1 + 5)) = 1.200730;
    daily_scaling((1 + 6)) = 0.734164;
  }
  else if (_c1 == "TNO_MACC_GB_SNAP01") {
    daily_scaling((1 + 0)) = 0.794600;
    daily_scaling((1 + 1)) = 1.023600;
    daily_scaling((1 + 2)) = 1.053500;
    daily_scaling((1 + 3)) = 1.089400;
    daily_scaling((1 + 4)) = 1.093600;
    daily_scaling((1 + 5)) = 1.065500;
    daily_scaling((1 + 6)) = 0.879800;
  }
  else if (_c1 == "TNO_MACC_GB_SNAP02") {
    daily_scaling((1 + 0)) = 0.941900;
    daily_scaling((1 + 1)) = 0.992100;
    daily_scaling((1 + 2)) = 1.028200;
    daily_scaling((1 + 3)) = 1.080600;
    daily_scaling((1 + 4)) = 1.028800;
    daily_scaling((1 + 5)) = 0.968800;
    daily_scaling((1 + 6)) = 0.959600;
  }
  else if (_c1 == "TNO_MACC_GB_SNAP03") {
    daily_scaling((1 + 0)) = 0.802200;
    daily_scaling((1 + 1)) = 1.050800;
    daily_scaling((1 + 2)) = 1.088800;
    daily_scaling((1 + 3)) = 1.094500;
    daily_scaling((1 + 4)) = 1.084800;
    daily_scaling((1 + 5)) = 1.075500;
    daily_scaling((1 + 6)) = 0.803400;
  }
  else if (_c1 == "TNO_MACC_GB_SNAP04") {
    daily_scaling((1 + 0)) = 0.803708;
    daily_scaling((1 + 1)) = 1.058310;
    daily_scaling((1 + 2)) = 1.086110;
    daily_scaling((1 + 3)) = 1.087611;
    daily_scaling((1 + 4)) = 1.081810;
    daily_scaling((1 + 5)) = 1.079810;
    daily_scaling((1 + 6)) = 0.802641;
  }
  else if (_c1 == "TNO_MACC_GB_SNAP05") {
    daily_scaling((1 + 0)) = 1.014486;
    daily_scaling((1 + 1)) = 1.015886;
    daily_scaling((1 + 2)) = 1.016985;
    daily_scaling((1 + 3)) = 1.015885;
    daily_scaling((1 + 4)) = 0.962186;
    daily_scaling((1 + 5)) = 0.962186;
    daily_scaling((1 + 6)) = 1.012386;
  }
  else if (_c1 == "TNO_MACC_GB_SNAP06") {
    daily_scaling((1 + 0)) = 0.267067;
    daily_scaling((1 + 1)) = 1.209367;
    daily_scaling((1 + 2)) = 1.210600;
    daily_scaling((1 + 3)) = 1.212033;
    daily_scaling((1 + 4)) = 1.211733;
    daily_scaling((1 + 5)) = 1.210967;
    daily_scaling((1 + 6)) = 0.678233;
  }
  else if (_c1 == "TNO_MACC_GB_SNAP07") {
    daily_scaling((1 + 0)) = 0.886409;
    daily_scaling((1 + 1)) = 1.040343;
    daily_scaling((1 + 2)) = 1.017710;
    daily_scaling((1 + 3)) = 1.033410;
    daily_scaling((1 + 4)) = 1.037143;
    daily_scaling((1 + 5)) = 1.105577;
    daily_scaling((1 + 6)) = 0.879408;
  }
  else if (_c1 == "TNO_MACC_GB_SNAP08") {
    daily_scaling((1 + 0)) = 0.997385;
    daily_scaling((1 + 1)) = 1.000486;
    daily_scaling((1 + 2)) = 1.002086;
    daily_scaling((1 + 3)) = 1.003686;
    daily_scaling((1 + 4)) = 1.002586;
    daily_scaling((1 + 5)) = 1.001086;
    daily_scaling((1 + 6)) = 0.992685;
  }
  else if (_c1 == "TNO_MACC_GB_SNAP09") {
    daily_scaling((1 + 0)) = 1.000000;
    daily_scaling((1 + 1)) = 1.000000;
    daily_scaling((1 + 2)) = 1.000000;
    daily_scaling((1 + 3)) = 1.000000;
    daily_scaling((1 + 4)) = 1.000000;
    daily_scaling((1 + 5)) = 1.000000;
    daily_scaling((1 + 6)) = 1.000000;
  }
  else if (_c1 == "TNO_MACC_GB_SNAP10") {
    daily_scaling((1 + 0)) = 1.007833;
    daily_scaling((1 + 1)) = 0.999600;
    daily_scaling((1 + 2)) = 0.991467;
    daily_scaling((1 + 3)) = 0.991500;
    daily_scaling((1 + 4)) = 1.003967;
    daily_scaling((1 + 5)) = 1.012100;
    daily_scaling((1 + 6)) = 0.993533;
  }
  else if (_c1 == "TNO_MACC_GB_SNAP11") {
    daily_scaling((1 + 0)) = 1.000000;
    daily_scaling((1 + 1)) = 1.000000;
    daily_scaling((1 + 2)) = 1.000000;
    daily_scaling((1 + 3)) = 1.000000;
    daily_scaling((1 + 4)) = 1.000000;
    daily_scaling((1 + 5)) = 1.000000;
    daily_scaling((1 + 6)) = 1.000000;
  }
  else {
    ierror = 1;
  }
  }
  if ((ierror > 0)) {
    throw std::runtime_error("daily_emiss_factors: lines 667-669 not ported (not run in the BOMEX reference)");
  }
  return;
}

}  // namespace lfric::physics::uk
