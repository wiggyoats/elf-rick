// asad_flux_dat (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/asad_flux_dat.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics::uk {

// asad_load_default_fluxes (asad_flux_dat.f90 lines 8804-9576)
void asad_load_default_fluxes() {
  const std::string initstring = "XXXXXXXXXX";
  const int ichem_version_117 = 117;
  const int ichem_version_119 = 119;
  const int ichem_version_121 = 121;
  const int ichem_version_132 = 132;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ASAD_LOAD_DEFAULT_FLUXES";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] static A1<asad_flux_defn> aa_trop_ox_budget_prod01;
  [[maybe_unused]] static A1<asad_flux_defn> aa_trop_ox_budget_prod02;
  [[maybe_unused]] static A1<asad_flux_defn> aa_trop_ox_budget_loss01;
  [[maybe_unused]] static A1<asad_flux_defn> aa_trop_ox_budget_loss02;
  [[maybe_unused]] static A1<asad_flux_defn> aa_trop_ox_budget_drydep;
  [[maybe_unused]] static A1<asad_flux_defn> aa_trop_ox_budget_wetdep;
  [[maybe_unused]] static A1<asad_flux_defn> aa_oxidn_drydep;
  [[maybe_unused]] static A1<asad_flux_defn> aa_oxidn_wetdep;
  [[maybe_unused]] static A1<asad_flux_defn> aa_trop_other_fluxes;
  [[maybe_unused]] static A1<asad_flux_defn> aa_general_interest;
  [[maybe_unused]] static A1<asad_flux_defn> aa_trop_co_budget;
  [[maybe_unused]] static A1<asad_flux_defn> aa_lightning_diags;
  [[maybe_unused]] static A1<asad_flux_defn> aa_strat_oh_prod;
  [[maybe_unused]] static A1<asad_flux_defn> aa_strat_oh_loss;
  [[maybe_unused]] static A1<asad_flux_defn> aa_strat_o3_budget;
  [[maybe_unused]] static A1<asad_flux_defn> aa_strat_o3_misc;
  [[maybe_unused]] static A1<asad_flux_defn> aa_rco2no2_pan_prod;
  [[maybe_unused]] static A1<asad_flux_defn> aa_ro2ho2_reacn;
  [[maybe_unused]] static A1<asad_flux_defn> aa_ro2no3_reacn;
  [[maybe_unused]] static A1<asad_flux_defn> aa_ro2ro2_reacn;
  [[maybe_unused]] static A1<asad_flux_defn> aa_ch4_oxidn;
  [[maybe_unused]] static A1<asad_flux_defn> aa_o1d_prod;
  [[maybe_unused]] static A1<asad_flux_defn> aa_aerosol_chem;
  [[maybe_unused]] static A1<asad_flux_defn> aa_h2o_budget;
  [[maybe_unused]] static A1<asad_flux_defn> aa_ch4_budget_loss;
  [[maybe_unused]] static A1<asad_flux_defn> aa_ch4_drydep;
  [[maybe_unused]] static A1<asad_flux_defn> aa_ch4_ste;
  [[maybe_unused]] static A1<asad_flux_defn> aa_het_chem_n2o5_h2o;
  [[maybe_unused]] int p1 = uninit_value<int>();
  [[maybe_unused]] int p2 = uninit_value<int>();
  [[maybe_unused]] int errcode = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  std::string cmessage;
  throw std::runtime_error("asad_load_default_fluxes: lines 8894-9574 not ported (not run in the BOMEX reference)");
}

}  // namespace lfric::physics::uk
