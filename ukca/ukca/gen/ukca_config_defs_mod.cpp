// ukca_config_defs_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_config_defs_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/ukca_missing_data_mod.hpp"
#include "physics/ukca/modules/ukca_config_defs_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"

namespace lfric::physics::uk {

// ukca_set_config_defs (ukca_config_defs_mod.f90 lines 81-576)
void ukca_set_config_defs() {
  using ukca_config_specification_mod::ukca_config;
  using ukca_config_specification_mod::glomap_config;
  using ukca_missing_data_mod::rmdi;
  using ukca_config_defs_mod::n_use_tracers;
  using ukca_config_defs_mod::n_use_emissions;
  using ukca_config_defs_mod::n_3d_emissions;
  using ukca_config_defs_mod::n_chem_tracers;
  using ukca_config_defs_mod::n_aero_tracers;
  using ukca_config_defs_mod::n_mode_tracers;
  using ukca_config_defs_mod::n_nonchem_tracers;
  using ukca_config_defs_mod::n_chem_emissions;
  using ukca_config_defs_mod::nmax_strat_fluxdiags;
  using ukca_config_defs_mod::nmax_mode_diags;
  using ukca_config_defs_mod::nr_therm;
  using ukca_config_defs_mod::nr_phot;
  using ukca_config_defs_mod::em_chem_spec;
  using ukca_config_defs_mod::microplastic_spec;
  using ukca_config_defs_mod::lbc_spec;
  using ukca_config_defs_mod::cfc_lumped;
  using ukca_config_defs_mod::lbc_mmr;
  const int ichem_ver132 = 132;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_SET_CONFIG_DEFS";
  [[maybe_unused]] int n_mode_emissions = uninit_value<int>();
  [[maybe_unused]] int errcode = uninit_value<int>();
  using asad_mod::jpro2;
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  nmax_strat_fluxdiags = 0;
  nmax_mode_diags = 0;
  n_nonchem_tracers = 0;
  for (int _i1 = 1; _i1 <= (7); ++_i1)
    lbc_mmr(_i1) = rmdi;
  lbc_spec((1 + 0)) = "N2O       ";
  lbc_spec((1 + 1)) = "CF2Cl2    ";
  lbc_spec((1 + 2)) = "CFCl3     ";
  lbc_spec((1 + 3)) = "MeBr      ";
  lbc_spec((1 + 4)) = "H2        ";
  lbc_spec((1 + 5)) = "CH4       ";
  lbc_spec((1 + 6)) = "COS       ";
  cfc_lumped((1 + 0)) = "CF2ClCFCl2";
  cfc_lumped((1 + 1)) = "CF2ClCF2Cl";
  cfc_lumped((1 + 2)) = "CF2ClCF3  ";
  cfc_lumped((1 + 3)) = "CCl4      ";
  cfc_lumped((1 + 4)) = "MeCCl3    ";
  cfc_lumped((1 + 5)) = "CHF2Cl    ";
  cfc_lumped((1 + 6)) = "MeCFCl2   ";
  cfc_lumped((1 + 7)) = "MeCF2Cl   ";
  cfc_lumped((1 + 8)) = "CF2ClBr   ";
  cfc_lumped((1 + 9)) = "CF2Br2    ";
  cfc_lumped((1 + 10)) = "CF3Br     ";
  cfc_lumped((1 + 11)) = "CF2BrCF2Br";
  cfc_lumped((1 + 12)) = "MeCl      ";
  microplastic_spec((1 + 0)) = "MP_frgmnts";
  microplastic_spec((1 + 1)) = "MP_fibres ";
  if (ukca_config.l_ukca_trop) {
    throw std::runtime_error("ukca_set_config_defs: lines 136-147 not ported (not run in the BOMEX reference)");
  } else if ((ukca_config.l_ukca_tropisop && ukca_config.l_ukca_achem)) {
    throw std::runtime_error("ukca_set_config_defs: lines 152-179 not ported (not run in the BOMEX reference)");
  } else if ((ukca_config.l_ukca_tropisop && (!ukca_config.l_ukca_achem))) {
    throw std::runtime_error("ukca_set_config_defs: lines 185-196 not ported (not run in the BOMEX reference)");
  } else if (ukca_config.l_ukca_aerchem) {
    throw std::runtime_error("ukca_set_config_defs: lines 201-227 not ported (not run in the BOMEX reference)");
  } else if (ukca_config.l_ukca_raq) {
    throw std::runtime_error("ukca_set_config_defs: lines 233-246 not ported (not run in the BOMEX reference)");
  } else if (ukca_config.l_ukca_raqaero) {
    throw std::runtime_error("ukca_set_config_defs: lines 251-291 not ported (not run in the BOMEX reference)");
  } else if (ukca_config.l_ukca_offline_be) {
    throw std::runtime_error("ukca_set_config_defs: lines 297-322 not ported (not run in the BOMEX reference)");
  } else if (((ukca_config.l_ukca_strat || ukca_config.l_ukca_strattrop) || ukca_config.l_ukca_stratcfc)) {
    n_nonchem_tracers = 1;
    if (ukca_config.l_ukca_strat) {
      throw std::runtime_error("ukca_set_config_defs: lines 332-362 not ported (not run in the BOMEX reference)");
    } else if (ukca_config.l_ukca_strattrop) {
      if ((!ukca_config.l_ukca_achem)) {
        throw std::runtime_error("ukca_set_config_defs: lines 368-378 not ported (not run in the BOMEX reference)");
      } else {
        n_chem_emissions = 19;
        n_3d_emissions = 4;
        if ((ukca_config.l_ukca_mode && (glomap_config.i_mode_setup == 13))) {
          n_chem_emissions = (n_chem_emissions + 2);
        }
        em_chem_spec = A1<std::string>(1, (n_chem_emissions + n_3d_emissions));
        em_chem_spec((1 + 0)) = "NO        ";
        em_chem_spec((1 + 1)) = "CH4       ";
        em_chem_spec((1 + 2)) = "CO        ";
        em_chem_spec((1 + 3)) = "HCHO      ";
        em_chem_spec((1 + 4)) = "C2H6      ";
        em_chem_spec((1 + 5)) = "C3H8      ";
        em_chem_spec((1 + 6)) = "Me2CO     ";
        em_chem_spec((1 + 7)) = "MeCHO     ";
        em_chem_spec((1 + 8)) = "C5H8      ";
        em_chem_spec((1 + 9)) = "BC_fossil ";
        em_chem_spec((1 + 10)) = "BC_biofuel";
        em_chem_spec((1 + 11)) = "OM_fossil ";
        em_chem_spec((1 + 12)) = "OM_biofuel";
        em_chem_spec((1 + 13)) = "Monoterp  ";
        em_chem_spec((1 + 14)) = "MeOH      ";
        em_chem_spec((1 + 15)) = "SO2_low   ";
        em_chem_spec((1 + 16)) = "SO2_high  ";
        em_chem_spec((1 + 17)) = "NH3       ";
        em_chem_spec((1 + 18)) = "DMS       ";
        em_chem_spec((1 + 19)) = "SO2_nat   ";
        em_chem_spec((1 + 20)) = "BC_biomass";
        em_chem_spec((1 + 21)) = "OM_biomass";
        em_chem_spec((1 + 22)) = "NO_aircrft";
        if ((ukca_config.i_ukca_chem_version >= ichem_ver132)) {
          n_aero_tracers = 13;
        } else {
          n_aero_tracers = 12;
        }
        n_chem_tracers = 71;
        if (ukca_config.l_ukca_trophet) {
          nr_therm = 241;
        } else {
          nr_therm = 239;
        }
        nr_phot = 59;
        if ((ukca_config.l_ukca_mode && (glomap_config.i_mode_setup == 13))) {
          em_chem_spec(24) = microplastic_spec(1);
          em_chem_spec(25) = microplastic_spec(2);
        }
      }
      if (ukca_config.l_ukca_ro2_ntp) {
        n_chem_tracers = (n_chem_tracers - jpro2);
      }
    } else if (ukca_config.l_ukca_stratcfc) {
      n_chem_tracers = 43;
    }
    nr_therm = 102;
    nr_phot = 27;
    nmax_strat_fluxdiags = n_chem_tracers;
  } else if (ukca_config.l_ukca_offline) {
    n_chem_emissions = 8;
    n_3d_emissions = 3;
    n_aero_tracers = 7;
    n_chem_tracers = 0;
    if ((ukca_config.l_ukca_mode && (glomap_config.i_mode_setup == 13))) {
      n_chem_emissions = (n_chem_emissions + 2);
    }
    em_chem_spec = A1<std::string>(1, (n_chem_emissions + n_3d_emissions));
    nr_therm = 11;
    nr_phot = 0;
    nmax_strat_fluxdiags = n_chem_tracers;
    em_chem_spec((1 + 0)) = "BC_fossil ";
    em_chem_spec((1 + 1)) = "BC_biofuel";
    em_chem_spec((1 + 2)) = "OM_fossil ";
    em_chem_spec((1 + 3)) = "OM_biofuel";
    em_chem_spec((1 + 4)) = "Monoterp  ";
    em_chem_spec((1 + 5)) = "SO2_low   ";
    em_chem_spec((1 + 6)) = "SO2_high  ";
    em_chem_spec((1 + 7)) = "DMS       ";
    em_chem_spec((1 + 8)) = "SO2_nat   ";
    em_chem_spec((1 + 9)) = "BC_biomass";
    em_chem_spec((1 + 10)) = "OM_biomass";
    if ((ukca_config.l_ukca_mode && (glomap_config.i_mode_setup == 13))) {
      em_chem_spec(12) = microplastic_spec(1);
      em_chem_spec(13) = microplastic_spec(2);
    }
  } else if (ukca_config.l_ukca_cristrat) {
    throw std::runtime_error("ukca_set_config_defs: lines 465-535 not ported (not run in the BOMEX reference)");
  } else {
    n_chem_emissions = 0;
    n_chem_tracers = 0;
    n_aero_tracers = 0;
    n_3d_emissions = 0;
    em_chem_spec = A1<std::string>(1, 1);
    for (int _i6 = em_chem_spec.lb(1); _i6 <= em_chem_spec.ub(1); ++_i6)
      em_chem_spec(_i6) = "          ";
  }
  if (ukca_config.l_ukca_ageair) {
    n_nonchem_tracers = (n_nonchem_tracers + 1);
  }
  if (ukca_config.l_ukca_mode) {
    n_mode_emissions = 0;
    nmax_mode_diags = 359;
  } else {
    n_mode_emissions = 0;
  }
  if (glomap_config.l_ukca_primdu) {
    glomap_config.n_dust_emissions = 6;
  } else {
    glomap_config.n_dust_emissions = 0;
  }
  n_use_tracers = (((n_chem_tracers + n_mode_tracers) + n_aero_tracers) + n_nonchem_tracers);
  n_use_emissions = ((n_chem_emissions + n_mode_emissions) + n_3d_emissions);
  return;
}

}  // namespace lfric::physics::uk
