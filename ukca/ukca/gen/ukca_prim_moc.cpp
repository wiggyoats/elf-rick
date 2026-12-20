// ukca_prim_moc (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_prim_moc.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_mode_setup.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"
#include "physics/ukca/modules/ukca_constants.hpp"
#include "physics/ukca/modules/ukca_config_constants_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"

namespace lfric::physics::uk {

// ukca_prim_moc (ukca_prim_moc.f90 lines 46-237)
void ukca_prim_moc(int row_length, int rows, int model_levels, double* aer_emmas_p, double* aer_emnum_p, double* chla_p, double* u_scalar_10m_p, double* mass_pmoc_p) {
  using ukca_mode_setup::nmodes;
  using ukca_mode_setup::cp_cl;
  using ukca_mode_setup::cp_oc;
  const auto& rgas = planet_constants_mod::r;
  using ukca_constants::pi;
  using ukca_config_constants_mod::avogadro;
  using ukca_config_constants_mod::boltzmann;
  using ukca_config_specification_mod::glomap_config;
  using ukca_config_specification_mod::glomap_variables;
  V4<double> aer_emmas{aer_emmas_p, 1, (row_length), 1, (rows), 1, (model_levels), 1, (nmodes)};
  V4<double> aer_emnum{aer_emnum_p, 1, (row_length), 1, (rows), 1, (model_levels), 1, (nmodes)};
  V2<double> chla{chla_p, 1, (row_length), 1, (rows)};
  V2<double> u_scalar_10m{u_scalar_10m_p, 1, (row_length), 1, (rows)};
  V3<double> mass_pmoc{mass_pmoc_p, 1, (row_length), 1, (rows), 1, (1)};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_PRIM_MOC";
  [[maybe_unused]] int imode = uninit_value<int>();
  [[maybe_unused]] double mm_da = uninit_value<double>();
  [[maybe_unused]] double lsigmag = uninit_value<double>();
  [[maybe_unused]] A2<double> ssvol(1, row_length, 1, rows);
  [[maybe_unused]] A2<double> ssnum(1, row_length, 1, rows);
  [[maybe_unused]] A2<double> ss_dp(1, row_length, 1, rows);
  [[maybe_unused]] double factor = uninit_value<double>();
  [[maybe_unused]] A2<double> gantt1(1, row_length, 1, rows);
  [[maybe_unused]] A2<double> gantt2(1, row_length, 1, rows);
  [[maybe_unused]] A2<double> frac_om_ssa(1, row_length, 1, rows);
  [[maybe_unused]] A2<double> dens_ssa(1, row_length, 1, rows);
  [[maybe_unused]] double scale_emiss = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  mm_da = ((avogadro * boltzmann) / rgas);
  factor = (mm_da / avogadro);
  if (glomap_config.l_ukca_scale_marine_pom_ems) {
    scale_emiss = glomap_config.marine_pom_ems_scaling;
  } else {
    scale_emiss = 1.0;
  }
  for (int _i3 = 1; _i3 <= 1; ++_i3)
    for (int _i2 = 1; _i2 <= rows; ++_i2)
      for (int _i1 = 1; _i1 <= row_length; ++_i1)
        mass_pmoc(_i1, _i2, _i3) = 0.0;
  { const int _e4 = nmodes;
  for (imode = 1; imode <= _e4; ++imode) {
    if (glomap_variables.mode(imode)) {
      lsigmag = std::log(glomap_variables.sigmag(imode));
      for (int _i6 = 1; _i6 <= rows; ++_i6)
        for (int _i5 = 1; _i5 <= row_length; ++_i5)
          if (((aer_emmas(_i5, _i6, 1, imode) > 0.0))) ssvol(_i5, _i6) = ((1e18 * aer_emmas(_i5, _i6, 1, imode)) / glomap_variables.rhocomp(cp_cl));
      for (int _i8 = 1; _i8 <= rows; ++_i8)
        for (int _i7 = 1; _i7 <= row_length; ++_i7)
          if (((aer_emmas(_i7, _i8, 1, imode) > 0.0))) ssnum(_i7, _i8) = aer_emnum(_i7, _i8, 1, imode);
      for (int _i10 = 1; _i10 <= rows; ++_i10)
        for (int _i9 = 1; _i9 <= row_length; ++_i9)
          if (((aer_emmas(_i9, _i10, 1, imode) > 0.0))) ss_dp(_i9, _i10) = frpow((((((((factor * ssvol(_i9, _i10)) / ssnum(_i9, _i10))) / ((pi / 6.0)))) / (std::exp(((4.5 * lsigmag) * lsigmag))))), ((1.0 / 3.0)));
      for (int _i12 = 1; _i12 <= rows; ++_i12)
        for (int _i11 = 1; _i11 <= row_length; ++_i11)
          if (((aer_emmas(_i11, _i12, 1, imode) > 0.0))) gantt1(_i11, _i12) = (1.0 + std::exp((((3.0 * ((-(2.63 * chla(_i11, _i12)))))) + (((3.0 * 0.18) * u_scalar_10m(_i11, _i12))))));
      for (int _i14 = 1; _i14 <= rows; ++_i14)
        for (int _i13 = 1; _i13 <= row_length; ++_i13)
          if (((aer_emmas(_i13, _i14, 1, imode) > 0.0))) gantt2(_i13, _i14) = (1.0 + ((0.03 * std::exp((6.81 * ss_dp(_i13, _i14))))));
      for (int _i16 = 1; _i16 <= rows; ++_i16)
        for (int _i15 = 1; _i15 <= row_length; ++_i15)
          if (((aer_emmas(_i15, _i16, 1, imode) > 0.0))) frac_om_ssa(_i15, _i16) = (((((1.0 / gantt1(_i15, _i16))) / gantt2(_i15, _i16))) + ((0.03 / gantt1(_i15, _i16))));
      for (int _i18 = 1; _i18 <= rows; ++_i18)
        for (int _i17 = 1; _i17 <= row_length; ++_i17)
          if (((aer_emmas(_i17, _i18, 1, imode) > 0.0))) dens_ssa(_i17, _i18) = (((((frac_om_ssa(_i17, _i18) * glomap_variables.rhocomp(cp_oc))) + ((((1.0 - frac_om_ssa(_i17, _i18))) * glomap_variables.rhocomp(cp_cl))))) * 1e-3);
      for (int _i20 = 1; _i20 <= rows; ++_i20)
        for (int _i19 = 1; _i19 <= row_length; ++_i19)
          if (((aer_emmas(_i19, _i20, 1, imode) > 0.0))) mass_pmoc(_i19, _i20, 1) = (mass_pmoc(_i19, _i20, 1) + (((((scale_emiss * ((ssvol(_i19, _i20) * 1e-12))) * frac_om_ssa(_i19, _i20)) * dens_ssa(_i19, _i20)) * 1e-3)));
    }
  } }
  return;
}

}  // namespace lfric::physics::uk
