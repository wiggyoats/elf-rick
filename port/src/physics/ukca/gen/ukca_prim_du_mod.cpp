// ukca_prim_du_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_prim_du_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"
#include "physics/ukca/modules/ukca_config_constants_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/ukca_mode_setup.hpp"
#include "physics/ukca/modules/ukca_constants.hpp"
#include "physics/fortran.hpp"
#include "physics/ukca/modules/ukca_environment_fields_mod.hpp"

namespace lfric::physics::uk {

// ukca_prim_du (ukca_prim_du_mod.f90 lines 48-238)
void ukca_prim_du(int row_length, int rows, int model_levels, int ndiv, int verbose, double* dust_flux_p, double* aer_num_primdu_p, double* aer_mas_du_primdu_p) {
  const auto& rgas = planet_constants_mod::r;
  using ukca_config_constants_mod::avogadro;
  using ukca_config_constants_mod::boltzmann;
  using ukca_config_specification_mod::glomap_variables;
  using ukca_mode_setup::nmodes;
  using ukca_mode_setup::mode_sup_insol;
  using ukca_mode_setup::cp_du;
  V3<double> dust_flux{dust_flux_p, 1, (row_length), 1, (rows), 1, (ndiv)};
  V4<double> aer_num_primdu{aer_num_primdu_p, 1, (row_length), 1, (rows), 1, (model_levels), 1, (nmodes)};
  V4<double> aer_mas_du_primdu{aer_mas_du_primdu_p, 1, (row_length), 1, (rows), 1, (model_levels), 1, (nmodes)};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_PRIM_DU";
  [[maybe_unused]] int imode = uninit_value<int>();
  [[maybe_unused]] int idiv = uninit_value<int>();
  [[maybe_unused]] double ms_part_to_kg = uninit_value<double>();
  [[maybe_unused]] A2<double> emcdu_emit(1, row_length, 1, rows);
  [[maybe_unused]] A2<double> deln(1, row_length, 1, rows);
  [[maybe_unused]] A2<double> totnum(1, row_length, 1, rows);
  [[maybe_unused]] A2<double> emcvol(1, row_length, 1, rows);
  [[maybe_unused]] double mm_da = uninit_value<double>();
  [[maybe_unused]] A2<double> fracduem(1, ndiv, 1, nmodes);
  [[maybe_unused]] int errcode = uninit_value<int>();
  using ukca_constants::pi;
  using ukca_environment_fields_mod::drep;
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  mm_da = ((avogadro * boltzmann) / rgas);
  if ((ndiv != 6)) {
    throw std::runtime_error("ukca_prim_du: lines 160-164 not ported (not run in the BOMEX reference)");
  }
  if (glomap_variables.mode(mode_sup_insol)) {
    throw std::runtime_error("ukca_prim_du: lines 172-177 not ported (not run in the BOMEX reference)");
  } else {
    fracduem(1, (1 + 0)) = 0.0;
    fracduem(1, (1 + 1)) = 0.0;
    fracduem(1, (1 + 2)) = 0.0;
    fracduem(1, (1 + 3)) = 0.0;
    fracduem(1, (1 + 4)) = 0.0;
    fracduem(1, (1 + 5)) = 0.0;
    fracduem(1, (1 + 6)) = 0.0;
    fracduem(1, (1 + 7)) = 0.0;
    fracduem(2, (1 + 0)) = 0.0;
    fracduem(2, (1 + 1)) = 0.0;
    fracduem(2, (1 + 2)) = 0.0;
    fracduem(2, (1 + 3)) = 0.0;
    fracduem(2, (1 + 4)) = 0.0;
    fracduem(2, (1 + 5)) = 1.0;
    fracduem(2, (1 + 6)) = 0.0;
    fracduem(2, (1 + 7)) = 0.0;
    fracduem(3, (1 + 0)) = 0.0;
    fracduem(3, (1 + 1)) = 0.0;
    fracduem(3, (1 + 2)) = 0.0;
    fracduem(3, (1 + 3)) = 0.0;
    fracduem(3, (1 + 4)) = 0.0;
    fracduem(3, (1 + 5)) = 0.5;
    fracduem(3, (1 + 6)) = 0.5;
    fracduem(3, (1 + 7)) = 0.0;
    fracduem(4, (1 + 0)) = 0.0;
    fracduem(4, (1 + 1)) = 0.0;
    fracduem(4, (1 + 2)) = 0.0;
    fracduem(4, (1 + 3)) = 0.0;
    fracduem(4, (1 + 4)) = 0.0;
    fracduem(4, (1 + 5)) = 0.0;
    fracduem(4, (1 + 6)) = 1.0;
    fracduem(4, (1 + 7)) = 0.0;
    fracduem(5, (1 + 0)) = 0.0;
    fracduem(5, (1 + 1)) = 0.0;
    fracduem(5, (1 + 2)) = 0.0;
    fracduem(5, (1 + 3)) = 0.0;
    fracduem(5, (1 + 4)) = 0.0;
    fracduem(5, (1 + 5)) = 0.0;
    fracduem(5, (1 + 6)) = 1.0;
    fracduem(5, (1 + 7)) = 0.0;
    fracduem(6, (1 + 0)) = 0.0;
    fracduem(6, (1 + 1)) = 0.0;
    fracduem(6, (1 + 2)) = 0.0;
    fracduem(6, (1 + 3)) = 0.0;
    fracduem(6, (1 + 4)) = 0.0;
    fracduem(6, (1 + 5)) = 0.0;
    fracduem(6, (1 + 6)) = 0.0;
    fracduem(6, (1 + 7)) = 0.0;
  }
  ms_part_to_kg = (mm_da / avogadro);
  { const int _e7 = ndiv;
  for (idiv = 1; idiv <= _e7; ++idiv) {
    if ((verbose > 2)) {
      throw std::runtime_error("ukca_prim_du: lines 197-202 not ported (not run in the BOMEX reference)");
    }
    { const int _e8 = nmodes;
    for (imode = 1; imode <= _e8; ++imode) {
      if (glomap_variables.mode(imode)) {
        if (((fracduem(idiv, imode) > 0.0) && [&]() { for (int _i9 = 1; _i9 <= row_length; ++_i9) for (int _i10 = 1; _i10 <= rows; ++_i10) if ((dust_flux(_i9, _i10, idiv) > 1.0e-20)) return true; return false; }())) {
          // dust volume emission flux, then the number emission flux in kg(air) m-2 s-1 (drep: ukca_environment_fields_mod)
          static const double drep[6] = {0.112468e-06, 0.355656e-06, 0.112468e-05, 0.355656e-05, 0.112468e-04, 0.355656e-04};
          const double rhodu = glomap_variables.rhocomp(cp_du);
          for (int j = 1; j <= rows; ++j)
            for (int i = 1; i <= row_length; ++i) {
              const double emcdu = dust_flux(i, j, idiv) * fracduem(idiv, imode);
              const double emcv = emcdu / rhodu;
              const double totn = emcv * 6.0 / (ukca_constants::pi * frpow(drep[idiv - 1], 3.0));
              const double deln = ms_part_to_kg * totn;
              aer_num_primdu(i, j, 1, imode) = aer_num_primdu(i, j, 1, imode) + deln;
              aer_mas_du_primdu(i, j, 1, imode) = aer_mas_du_primdu(i, j, 1, imode) + emcdu;
            }
        }
      }
    } }
  } }
  return;
}

}  // namespace lfric::physics::uk
