// asad_inicnt_col_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/asad_inicnt_col_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/ukca_constants.hpp"
#include "physics/ukca/modules/ukca_environment_fields_mod.hpp"

namespace lfric::physics::uk {

// asad_inicnt_col (asad_inicnt_col_mod.f90 lines 61-167)
void asad_inicnt_col(std::string species, double* y_out_p, int klen, int ix, int jy) {
  using asad_mod::wp;
  using asad_mod::co2;
  using asad_mod::tnd;
  using ukca_config_specification_mod::ukca_config;
  using ukca_constants::c_oh;
  using ukca_constants::c_o3;
  using ukca_constants::c_no3;
  using ukca_constants::c_ho2;
  using ukca_environment_fields_mod::o3_offline;
  using ukca_environment_fields_mod::oh_offline;
  using ukca_environment_fields_mod::no3_offline;
  using ukca_environment_fields_mod::ho2_offline;
  V1<double> y_out{y_out_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ASAD_INICNT_COL";
  [[maybe_unused]] int errcode = uninit_value<int>();
  [[maybe_unused]] int iro2 = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  [[maybe_unused]] A1<double> fro2(1, klen);
  if (((fstreq(std::string(fsubstr(species, 1, 4)), std::string("CO2 "))) && ukca_config.l_chem_environ_co2_fld)) {
    for (int _i1 = 1; _i1 <= klen; ++_i1)
      y_out(_i1) = co2((_i1 - (1) + (co2.lb(1))));
  } else if ((fstreq(std::string(fsubstr(species, 1, 4)), std::string("H2O ")))) {
    for (int _i2 = 1; _i2 <= klen; ++_i2)
      y_out(_i2) = wp((_i2 - (1) + (wp.lb(1))));
  } else if ((fstreq(std::string(fsubstr(species, 1, 4)), std::string("RO2 ")))) {
    throw std::runtime_error("asad_inicnt_col: lines 120-134 not ported (not run in the BOMEX reference)");
  } else if ((ukca_config.l_ukca_offline || ukca_config.l_ukca_offline_be)) {
    if ((fstreq(std::string(fsubstr(species, 1, 4)), std::string("OH  ")))) {
      for (int _i3 = 1; _i3 <= klen; ++_i3)
        y_out(_i3) = oh_offline(ix, jy, (_i3 - (1) + (oh_offline.lb(3))));
      for (int _i4 = 1; _i4 <= klen; ++_i4)
        y_out(_i4) = (y_out(_i4) / c_oh);
    } else if ((fstreq(std::string(fsubstr(species, 1, 4)), std::string("O3  ")))) {
      for (int _i5 = 1; _i5 <= klen; ++_i5)
        y_out(_i5) = o3_offline(ix, jy, (_i5 - (1) + (o3_offline.lb(3))));
      for (int _i6 = 1; _i6 <= klen; ++_i6)
        y_out(_i6) = (y_out(_i6) / c_o3);
    } else if ((fstreq(std::string(fsubstr(species, 1, 4)), std::string("NO3 ")))) {
      for (int _i7 = 1; _i7 <= klen; ++_i7)
        y_out(_i7) = no3_offline(ix, jy, (_i7 - (1) + (no3_offline.lb(3))));
      for (int _i8 = 1; _i8 <= klen; ++_i8)
        y_out(_i8) = (y_out(_i8) / c_no3);
    } else if ((fstreq(std::string(fsubstr(species, 1, 4)), std::string("HO2 ")))) {
      for (int _i9 = 1; _i9 <= klen; ++_i9)
        y_out(_i9) = ho2_offline(ix, jy, (_i9 - (1) + (ho2_offline.lb(3))));
      for (int _i10 = 1; _i10 <= klen; ++_i10)
        y_out(_i10) = (y_out(_i10) / c_ho2);
    } else {
      throw std::runtime_error("asad_inicnt_col: lines 151-153 not ported (not run in the BOMEX reference)");
    }
  } else {
    throw std::runtime_error("asad_inicnt_col: lines 156-158 not ported (not run in the BOMEX reference)");
  }
  for (int _i11 = 1; _i11 <= klen; ++_i11)
    y_out(_i11) = (y_out(_i11) * tnd((_i11 - (1) + (tnd.lb(1)))));
  return;
}

}  // namespace lfric::physics::uk
