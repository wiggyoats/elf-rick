// asad_flux_dat (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/asad_flux_dat.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/um/modules/umprintmgr.hpp"
#include "physics/ukca/modules/asad_flux_dat.hpp"

namespace lfric::physics::uk {

// asad_load_default_fluxes (asad_flux_dat.f90 lines 8804-9576)
void asad_load_default_fluxes() {
  using ukca_config_specification_mod::ukca_config;
  using umprintmgr::printstatus;
  using umprintmgr::prstatus_normal;
  using asad_flux_dat::n_chemical_fluxes;
  using asad_flux_dat::asad_chemical_fluxes;
  using asad_flux_dat::asad_trop_ox_budget_prod;
  using asad_flux_dat::asad_trop_ox_budget_loss01;
  using asad_flux_dat::asad_trop_ox_budget_loss02;
  using asad_flux_dat::asad_trop_ox_budget_drydep;
  using asad_flux_dat::asad_trop_ox_budget_wetdep;
  using asad_flux_dat::asad_oxidn_wetdep;
  using asad_flux_dat::asad_oxidn_drydep;
  using asad_flux_dat::asad_trop_other_fluxes;
  using asad_flux_dat::asad_general_interest;
  using asad_flux_dat::asad_trop_co_budget;
  using asad_flux_dat::asad_lightning_diags;
  using asad_flux_dat::asad_strat_oh_prod;
  using asad_flux_dat::asad_strat_oh_loss;
  using asad_flux_dat::asad_strat_o3_budget;
  using asad_flux_dat::asad_strat_o3_misc;
  using asad_flux_dat::asad_rco2no2_pan_prod;
  using asad_flux_dat::asad_ro2ho2_reacn;
  using asad_flux_dat::asad_ro2no3_reacn;
  using asad_flux_dat::asad_ro2ro2_reacn;
  using asad_flux_dat::asad_ch4_oxidn;
  using asad_flux_dat::asad_o1d_prod;
  using asad_flux_dat::asad_h2o_budget;
  using asad_flux_dat::asad_aerosol_chem_strattrop_117;
  using asad_flux_dat::het_chem_n2o5_h2o;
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
  if (ukca_config.l_ukca_strattrop) {
    aa_trop_ox_budget_prod01 = A1<asad_flux_defn>(1, (((20) - (1) + 1)));
    for (int _i1 = aa_trop_ox_budget_prod01.lb(1); _i1 <= aa_trop_ox_budget_prod01.ub(1); ++_i1)
      aa_trop_ox_budget_prod01(_i1) = asad_trop_ox_budget_prod((_i1 - (aa_trop_ox_budget_prod01.lb(1)) + (1)));
    if ((ukca_config.i_ukca_chem_version >= ichem_version_132)) {
      throw std::runtime_error("asad_load_default_fluxes: lines 8906-8907 not ported (not run in the BOMEX reference)");
    } else {
      aa_trop_ox_budget_loss01 = A1<asad_flux_defn>(1, (((23) - (1) + 1)));
      for (int _i2 = aa_trop_ox_budget_loss01.lb(1); _i2 <= aa_trop_ox_budget_loss01.ub(1); ++_i2)
        aa_trop_ox_budget_loss01(_i2) = asad_trop_ox_budget_loss01((_i2 - (aa_trop_ox_budget_loss01.lb(1)) + (1)));
    }
    if ((ukca_config.i_ukca_chem_version >= ichem_version_132)) {
      throw std::runtime_error("asad_load_default_fluxes: lines 8914-8915 not ported (not run in the BOMEX reference)");
    } else {
      aa_trop_ox_budget_loss02 = A1<asad_flux_defn>(1, (((12) - (1) + 1)));
      for (int _i3 = aa_trop_ox_budget_loss02.lb(1); _i3 <= aa_trop_ox_budget_loss02.ub(1); ++_i3)
        aa_trop_ox_budget_loss02(_i3) = asad_trop_ox_budget_loss02((_i3 - (aa_trop_ox_budget_loss02.lb(1)) + (1)));
    }
    aa_trop_ox_budget_drydep = A1<asad_flux_defn>(1, (((11) - (1) + 1)));
    for (int _i4 = aa_trop_ox_budget_drydep.lb(1); _i4 <= aa_trop_ox_budget_drydep.ub(1); ++_i4)
      aa_trop_ox_budget_drydep(_i4) = asad_trop_ox_budget_drydep((_i4 - (aa_trop_ox_budget_drydep.lb(1)) + (1)));
    aa_trop_ox_budget_wetdep = A1<asad_flux_defn>(1, (((7) - (1) + 1)));
    for (int _i5 = aa_trop_ox_budget_wetdep.lb(1); _i5 <= aa_trop_ox_budget_wetdep.ub(1); ++_i5)
      aa_trop_ox_budget_wetdep(_i5) = asad_trop_ox_budget_wetdep((_i5 - (aa_trop_ox_budget_wetdep.lb(1)) + (1)));
    if ((ukca_config.i_ukca_chem_version >= ichem_version_132)) {
      throw std::runtime_error("asad_load_default_fluxes: lines 8928-8929 not ported (not run in the BOMEX reference)");
    } else {
      aa_trop_other_fluxes = A1<asad_flux_defn>(1, (((16) - (1) + 1)));
      for (int _i6 = aa_trop_other_fluxes.lb(1); _i6 <= aa_trop_other_fluxes.ub(1); ++_i6)
        aa_trop_other_fluxes(_i6) = asad_trop_other_fluxes((_i6 - (aa_trop_other_fluxes.lb(1)) + (1)));
    }
    aa_general_interest = A1<asad_flux_defn>(1, (((8) - (1) + 1)));
    for (int _i7 = aa_general_interest.lb(1); _i7 <= aa_general_interest.ub(1); ++_i7)
      aa_general_interest(_i7) = asad_general_interest((_i7 - (aa_general_interest.lb(1)) + (1)));
    if (ukca_config.l_ukca_ro2_perm) {
      throw std::runtime_error("asad_load_default_fluxes: lines 8939-8945 not ported (not run in the BOMEX reference)");
    } else {
      if ((ukca_config.i_ukca_chem_version >= ichem_version_121)) {
        throw std::runtime_error("asad_load_default_fluxes: lines 8948-8949 not ported (not run in the BOMEX reference)");
      } else {
        aa_trop_co_budget = A1<asad_flux_defn>(1, (((21) - (1) + 1)));
        for (int _i8 = aa_trop_co_budget.lb(1); _i8 <= aa_trop_co_budget.ub(1); ++_i8)
          aa_trop_co_budget(_i8) = asad_trop_co_budget((_i8 - (aa_trop_co_budget.lb(1)) + (1)));
      }
    }
    aa_lightning_diags = A1<asad_flux_defn>(1, (((5) - (1) + 1)));
    for (int _i9 = aa_lightning_diags.lb(1); _i9 <= aa_lightning_diags.ub(1); ++_i9)
      aa_lightning_diags(_i9) = asad_lightning_diags((_i9 - (aa_lightning_diags.lb(1)) + (1)));
    if ((ukca_config.i_ukca_chem_version >= ichem_version_121)) {
      throw std::runtime_error("asad_load_default_fluxes: lines 8960-8961 not ported (not run in the BOMEX reference)");
    } else {
      aa_strat_oh_prod = A1<asad_flux_defn>(1, (((31) - (1) + 1)));
      for (int _i10 = aa_strat_oh_prod.lb(1); _i10 <= aa_strat_oh_prod.ub(1); ++_i10)
        aa_strat_oh_prod(_i10) = asad_strat_oh_prod((_i10 - (aa_strat_oh_prod.lb(1)) + (1)));
    }
    if ((ukca_config.i_ukca_chem_version >= ichem_version_121)) {
      throw std::runtime_error("asad_load_default_fluxes: lines 8968-8969 not ported (not run in the BOMEX reference)");
    } else {
      aa_strat_oh_loss = A1<asad_flux_defn>(1, (((26) - (1) + 1)));
      for (int _i11 = aa_strat_oh_loss.lb(1); _i11 <= aa_strat_oh_loss.ub(1); ++_i11)
        aa_strat_oh_loss(_i11) = asad_strat_oh_loss((_i11 - (aa_strat_oh_loss.lb(1)) + (1)));
    }
    if (ukca_config.l_ukca_strat) {
      throw std::runtime_error("asad_load_default_fluxes: lines 8976-8977 not ported (not run in the BOMEX reference)");
    } else {
      aa_strat_o3_budget = A1<asad_flux_defn>(1, (((20) - (1) + 1)));
      for (int _i12 = aa_strat_o3_budget.lb(1); _i12 <= aa_strat_o3_budget.ub(1); ++_i12)
        aa_strat_o3_budget(_i12) = asad_strat_o3_budget((_i12 - (aa_strat_o3_budget.lb(1)) + (1)));
    }
    aa_strat_o3_misc = A1<asad_flux_defn>(1, (((15) - (1) + 1)));
    for (int _i13 = aa_strat_o3_misc.lb(1); _i13 <= aa_strat_o3_misc.ub(1); ++_i13)
      aa_strat_o3_misc(_i13) = asad_strat_o3_misc((_i13 - (aa_strat_o3_misc.lb(1)) + (1)));
    if (ukca_config.l_ukca_chem_aero) {
      if ((ukca_config.i_ukca_chem_version >= ichem_version_132)) {
        throw std::runtime_error("asad_load_default_fluxes: lines 8988-8989 not ported (not run in the BOMEX reference)");
      } else if ((ukca_config.i_ukca_chem_version >= ichem_version_121)) {
        throw std::runtime_error("asad_load_default_fluxes: lines 8991-8992 not ported (not run in the BOMEX reference)");
      } else if ((((ukca_config.i_ukca_chem_version < ichem_version_121)) && ((ukca_config.i_ukca_chem_version >= ichem_version_117)))) {
        aa_aerosol_chem = A1<asad_flux_defn>(1, (((23) - (1) + 1)));
        for (int _i14 = aa_aerosol_chem.lb(1); _i14 <= aa_aerosol_chem.ub(1); ++_i14)
          aa_aerosol_chem(_i14) = asad_aerosol_chem_strattrop_117((_i14 - (aa_aerosol_chem.lb(1)) + (1)));
      } else {
        throw std::runtime_error("asad_load_default_fluxes: lines 8998-8999 not ported (not run in the BOMEX reference)");
      }
    }
    aa_rco2no2_pan_prod = A1<asad_flux_defn>(1, (((3) - (1) + 1)));
    for (int _i15 = aa_rco2no2_pan_prod.lb(1); _i15 <= aa_rco2no2_pan_prod.ub(1); ++_i15)
      aa_rco2no2_pan_prod(_i15) = asad_rco2no2_pan_prod((_i15 - (aa_rco2no2_pan_prod.lb(1)) + (1)));
    aa_ro2ho2_reacn = A1<asad_flux_defn>(1, (((13) - (1) + 1)));
    for (int _i16 = aa_ro2ho2_reacn.lb(1); _i16 <= aa_ro2ho2_reacn.ub(1); ++_i16)
      aa_ro2ho2_reacn(_i16) = asad_ro2ho2_reacn((_i16 - (aa_ro2ho2_reacn.lb(1)) + (1)));
    aa_ro2no3_reacn = A1<asad_flux_defn>(1, (((7) - (1) + 1)));
    for (int _i17 = aa_ro2no3_reacn.lb(1); _i17 <= aa_ro2no3_reacn.ub(1); ++_i17)
      aa_ro2no3_reacn(_i17) = asad_ro2no3_reacn((_i17 - (aa_ro2no3_reacn.lb(1)) + (1)));
    if (ukca_config.l_ukca_ro2_perm) {
      throw std::runtime_error("asad_load_default_fluxes: lines 9013-9014 not ported (not run in the BOMEX reference)");
    } else {
      aa_ro2ro2_reacn = A1<asad_flux_defn>(1, (((8) - (1) + 1)));
      for (int _i18 = aa_ro2ro2_reacn.lb(1); _i18 <= aa_ro2ro2_reacn.ub(1); ++_i18)
        aa_ro2ro2_reacn(_i18) = asad_ro2ro2_reacn((_i18 - (aa_ro2ro2_reacn.lb(1)) + (1)));
    }
    aa_ch4_oxidn = A1<asad_flux_defn>(1, (((6) - (1) + 1)));
    for (int _i19 = aa_ch4_oxidn.lb(1); _i19 <= aa_ch4_oxidn.ub(1); ++_i19)
      aa_ch4_oxidn(_i19) = asad_ch4_oxidn((_i19 - (aa_ch4_oxidn.lb(1)) + (1)));
    aa_o1d_prod = A1<asad_flux_defn>(1, (((3) - (1) + 1)));
    for (int _i20 = aa_o1d_prod.lb(1); _i20 <= aa_o1d_prod.ub(1); ++_i20)
      aa_o1d_prod(_i20) = asad_o1d_prod((_i20 - (aa_o1d_prod.lb(1)) + (1)));
    if ((ukca_config.i_ukca_chem_version >= ichem_version_121)) {
      throw std::runtime_error("asad_load_default_fluxes: lines 9027-9028 not ported (not run in the BOMEX reference)");
    } else {
      aa_h2o_budget = A1<asad_flux_defn>(1, (((38) - (1) + 1)));
      for (int _i21 = aa_h2o_budget.lb(1); _i21 <= aa_h2o_budget.ub(1); ++_i21)
        aa_h2o_budget(_i21) = asad_h2o_budget((_i21 - (aa_h2o_budget.lb(1)) + (1)));
    }
    aa_oxidn_drydep = A1<asad_flux_defn>(1, (((13) - (1) + 1)));
    for (int _i22 = aa_oxidn_drydep.lb(1); _i22 <= aa_oxidn_drydep.ub(1); ++_i22)
      aa_oxidn_drydep(_i22) = asad_oxidn_drydep((_i22 - (aa_oxidn_drydep.lb(1)) + (1)));
    aa_oxidn_wetdep = A1<asad_flux_defn>(1, (((9) - (1) + 1)));
    for (int _i23 = aa_oxidn_wetdep.lb(1); _i23 <= aa_oxidn_wetdep.ub(1); ++_i23)
      aa_oxidn_wetdep(_i23) = asad_oxidn_wetdep((_i23 - (aa_oxidn_wetdep.lb(1)) + (1)));
    if (ukca_config.l_ukca_emsdrvn_ch4) {
      throw std::runtime_error("asad_load_default_fluxes: lines 9041-9042 not ported (not run in the BOMEX reference)");
    }
    if (ukca_config.l_ukca_emsdrvn_ch4) {
      throw std::runtime_error("asad_load_default_fluxes: lines 9046-9047 not ported (not run in the BOMEX reference)");
    }
    if (ukca_config.l_ukca_emsdrvn_ch4) {
      throw std::runtime_error("asad_load_default_fluxes: lines 9051-9052 not ported (not run in the BOMEX reference)");
    }
    aa_het_chem_n2o5_h2o = A1<asad_flux_defn>(1, (((2) - (1) + 1)));
    for (int _i24 = aa_het_chem_n2o5_h2o.lb(1); _i24 <= aa_het_chem_n2o5_h2o.ub(1); ++_i24)
      aa_het_chem_n2o5_h2o(_i24) = het_chem_n2o5_h2o((_i24 - (aa_het_chem_n2o5_h2o.lb(1)) + (1)));
  } else if (ukca_config.l_ukca_cristrat) {
    throw std::runtime_error("asad_load_default_fluxes: lines 9064-9267 not ported (not run in the BOMEX reference)");
  } else if ((ukca_config.l_ukca_offline || ukca_config.l_ukca_offline_be)) {
    throw std::runtime_error("asad_load_default_fluxes: lines 9276-9277 not ported (not run in the BOMEX reference)");
  } else {
    throw std::runtime_error("asad_load_default_fluxes: lines 9279-9281 not ported (not run in the BOMEX reference)");
  }
  n_chemical_fluxes = 0;
  if (aa_trop_ox_budget_prod01.allocated()) n_chemical_fluxes = (n_chemical_fluxes + aa_trop_ox_budget_prod01.size());
  if (aa_trop_ox_budget_prod02.allocated()) n_chemical_fluxes = (n_chemical_fluxes + aa_trop_ox_budget_prod02.size());
  if (aa_trop_ox_budget_loss01.allocated()) n_chemical_fluxes = (n_chemical_fluxes + aa_trop_ox_budget_loss01.size());
  if (aa_trop_ox_budget_loss02.allocated()) n_chemical_fluxes = (n_chemical_fluxes + aa_trop_ox_budget_loss02.size());
  if (aa_trop_ox_budget_drydep.allocated()) n_chemical_fluxes = (n_chemical_fluxes + aa_trop_ox_budget_drydep.size());
  if (aa_trop_ox_budget_wetdep.allocated()) n_chemical_fluxes = (n_chemical_fluxes + aa_trop_ox_budget_wetdep.size());
  if (aa_oxidn_drydep.allocated()) n_chemical_fluxes = (n_chemical_fluxes + aa_oxidn_drydep.size());
  if (aa_oxidn_wetdep.allocated()) n_chemical_fluxes = (n_chemical_fluxes + aa_oxidn_wetdep.size());
  if (aa_trop_other_fluxes.allocated()) n_chemical_fluxes = (n_chemical_fluxes + aa_trop_other_fluxes.size());
  if (aa_general_interest.allocated()) n_chemical_fluxes = (n_chemical_fluxes + aa_general_interest.size());
  if (aa_trop_co_budget.allocated()) n_chemical_fluxes = (n_chemical_fluxes + aa_trop_co_budget.size());
  if (aa_lightning_diags.allocated()) n_chemical_fluxes = (n_chemical_fluxes + aa_lightning_diags.size());
  if (aa_strat_oh_prod.allocated()) n_chemical_fluxes = (n_chemical_fluxes + aa_strat_oh_prod.size());
  if (aa_strat_oh_loss.allocated()) n_chemical_fluxes = (n_chemical_fluxes + aa_strat_oh_loss.size());
  if (aa_strat_o3_budget.allocated()) n_chemical_fluxes = (n_chemical_fluxes + aa_strat_o3_budget.size());
  if (aa_strat_o3_misc.allocated()) n_chemical_fluxes = (n_chemical_fluxes + aa_strat_o3_misc.size());
  if (aa_rco2no2_pan_prod.allocated()) n_chemical_fluxes = (n_chemical_fluxes + aa_rco2no2_pan_prod.size());
  if (aa_ro2ho2_reacn.allocated()) n_chemical_fluxes = (n_chemical_fluxes + aa_ro2ho2_reacn.size());
  if (aa_ro2no3_reacn.allocated()) n_chemical_fluxes = (n_chemical_fluxes + aa_ro2no3_reacn.size());
  if (aa_ro2ro2_reacn.allocated()) n_chemical_fluxes = (n_chemical_fluxes + aa_ro2ro2_reacn.size());
  if (aa_ch4_oxidn.allocated()) n_chemical_fluxes = (n_chemical_fluxes + aa_ch4_oxidn.size());
  if (aa_o1d_prod.allocated()) n_chemical_fluxes = (n_chemical_fluxes + aa_o1d_prod.size());
  if (aa_aerosol_chem.allocated()) n_chemical_fluxes = (n_chemical_fluxes + aa_aerosol_chem.size());
  if (aa_h2o_budget.allocated()) n_chemical_fluxes = (n_chemical_fluxes + aa_h2o_budget.size());
  if (aa_ch4_budget_loss.allocated()) n_chemical_fluxes = (n_chemical_fluxes + aa_ch4_budget_loss.size());
  if (aa_ch4_drydep.allocated()) n_chemical_fluxes = (n_chemical_fluxes + aa_ch4_drydep.size());
  if (aa_ch4_ste.allocated()) n_chemical_fluxes = (n_chemical_fluxes + aa_ch4_ste.size());
  if (aa_het_chem_n2o5_h2o.allocated()) n_chemical_fluxes = (n_chemical_fluxes + aa_het_chem_n2o5_h2o.size());
  asad_chemical_fluxes = A1<asad_flux_defn>(1, n_chemical_fluxes);
  for (int i_ = asad_chemical_fluxes.lb(1); i_ <= asad_chemical_fluxes.ub(1); ++i_) asad_chemical_fluxes(i_).reactants(1) = initstring;  // hand: 9347
  p1 = 1;
  if (aa_trop_ox_budget_prod01.allocated()) {
    p2 = ((p1 + aa_trop_ox_budget_prod01.size()) - 1);
    for (int _i25 = p1; _i25 <= p2; ++_i25)
      asad_chemical_fluxes(_i25) = aa_trop_ox_budget_prod01((_i25 - (p1) + (aa_trop_ox_budget_prod01.lb(1))));
    p1 = (p2 + 1);
  }
  if (aa_trop_ox_budget_prod02.allocated()) {
    p2 = ((p1 + aa_trop_ox_budget_prod02.size()) - 1);
    for (int _i26 = p1; _i26 <= p2; ++_i26)
      asad_chemical_fluxes(_i26) = aa_trop_ox_budget_prod02((_i26 - (p1) + (aa_trop_ox_budget_prod02.lb(1))));
    p1 = (p2 + 1);
  }
  if (aa_trop_ox_budget_loss01.allocated()) {
    p2 = ((p1 + aa_trop_ox_budget_loss01.size()) - 1);
    for (int _i27 = p1; _i27 <= p2; ++_i27)
      asad_chemical_fluxes(_i27) = aa_trop_ox_budget_loss01((_i27 - (p1) + (aa_trop_ox_budget_loss01.lb(1))));
    p1 = (p2 + 1);
  }
  if (aa_trop_ox_budget_loss02.allocated()) {
    p2 = ((p1 + aa_trop_ox_budget_loss02.size()) - 1);
    for (int _i28 = p1; _i28 <= p2; ++_i28)
      asad_chemical_fluxes(_i28) = aa_trop_ox_budget_loss02((_i28 - (p1) + (aa_trop_ox_budget_loss02.lb(1))));
    p1 = (p2 + 1);
  }
  if (aa_trop_ox_budget_drydep.allocated()) {
    p2 = ((p1 + aa_trop_ox_budget_drydep.size()) - 1);
    for (int _i29 = p1; _i29 <= p2; ++_i29)
      asad_chemical_fluxes(_i29) = aa_trop_ox_budget_drydep((_i29 - (p1) + (aa_trop_ox_budget_drydep.lb(1))));
    p1 = (p2 + 1);
  }
  if (aa_trop_ox_budget_wetdep.allocated()) {
    p2 = ((p1 + aa_trop_ox_budget_wetdep.size()) - 1);
    for (int _i30 = p1; _i30 <= p2; ++_i30)
      asad_chemical_fluxes(_i30) = aa_trop_ox_budget_wetdep((_i30 - (p1) + (aa_trop_ox_budget_wetdep.lb(1))));
    p1 = (p2 + 1);
  }
  if (aa_oxidn_drydep.allocated()) {
    p2 = ((p1 + aa_oxidn_drydep.size()) - 1);
    for (int _i31 = p1; _i31 <= p2; ++_i31)
      asad_chemical_fluxes(_i31) = aa_oxidn_drydep((_i31 - (p1) + (aa_oxidn_drydep.lb(1))));
    p1 = (p2 + 1);
  }
  if (aa_oxidn_wetdep.allocated()) {
    p2 = ((p1 + aa_oxidn_wetdep.size()) - 1);
    for (int _i32 = p1; _i32 <= p2; ++_i32)
      asad_chemical_fluxes(_i32) = aa_oxidn_wetdep((_i32 - (p1) + (aa_oxidn_wetdep.lb(1))));
    p1 = (p2 + 1);
  }
  if (aa_trop_other_fluxes.allocated()) {
    p2 = ((p1 + aa_trop_other_fluxes.size()) - 1);
    for (int _i33 = p1; _i33 <= p2; ++_i33)
      asad_chemical_fluxes(_i33) = aa_trop_other_fluxes((_i33 - (p1) + (aa_trop_other_fluxes.lb(1))));
    p1 = (p2 + 1);
  }
  if (aa_general_interest.allocated()) {
    p2 = ((p1 + aa_general_interest.size()) - 1);
    for (int _i34 = p1; _i34 <= p2; ++_i34)
      asad_chemical_fluxes(_i34) = aa_general_interest((_i34 - (p1) + (aa_general_interest.lb(1))));
    p1 = (p2 + 1);
  }
  if (aa_trop_co_budget.allocated()) {
    p2 = ((p1 + aa_trop_co_budget.size()) - 1);
    for (int _i35 = p1; _i35 <= p2; ++_i35)
      asad_chemical_fluxes(_i35) = aa_trop_co_budget((_i35 - (p1) + (aa_trop_co_budget.lb(1))));
    p1 = (p2 + 1);
  }
  if (aa_lightning_diags.allocated()) {
    p2 = ((p1 + aa_lightning_diags.size()) - 1);
    for (int _i36 = p1; _i36 <= p2; ++_i36)
      asad_chemical_fluxes(_i36) = aa_lightning_diags((_i36 - (p1) + (aa_lightning_diags.lb(1))));
    p1 = (p2 + 1);
  }
  if (aa_strat_oh_prod.allocated()) {
    p2 = ((p1 + aa_strat_oh_prod.size()) - 1);
    for (int _i37 = p1; _i37 <= p2; ++_i37)
      asad_chemical_fluxes(_i37) = aa_strat_oh_prod((_i37 - (p1) + (aa_strat_oh_prod.lb(1))));
    p1 = (p2 + 1);
  }
  if (aa_strat_oh_loss.allocated()) {
    p2 = ((p1 + aa_strat_oh_loss.size()) - 1);
    for (int _i38 = p1; _i38 <= p2; ++_i38)
      asad_chemical_fluxes(_i38) = aa_strat_oh_loss((_i38 - (p1) + (aa_strat_oh_loss.lb(1))));
    p1 = (p2 + 1);
  }
  if (aa_strat_o3_budget.allocated()) {
    p2 = ((p1 + aa_strat_o3_budget.size()) - 1);
    for (int _i39 = p1; _i39 <= p2; ++_i39)
      asad_chemical_fluxes(_i39) = aa_strat_o3_budget((_i39 - (p1) + (aa_strat_o3_budget.lb(1))));
    p1 = (p2 + 1);
  }
  if (aa_strat_o3_misc.allocated()) {
    p2 = ((p1 + aa_strat_o3_misc.size()) - 1);
    for (int _i40 = p1; _i40 <= p2; ++_i40)
      asad_chemical_fluxes(_i40) = aa_strat_o3_misc((_i40 - (p1) + (aa_strat_o3_misc.lb(1))));
    p1 = (p2 + 1);
  }
  if (aa_rco2no2_pan_prod.allocated()) {
    p2 = ((p1 + aa_rco2no2_pan_prod.size()) - 1);
    for (int _i41 = p1; _i41 <= p2; ++_i41)
      asad_chemical_fluxes(_i41) = aa_rco2no2_pan_prod((_i41 - (p1) + (aa_rco2no2_pan_prod.lb(1))));
    p1 = (p2 + 1);
  }
  if (aa_ro2ho2_reacn.allocated()) {
    p2 = ((p1 + aa_ro2ho2_reacn.size()) - 1);
    for (int _i42 = p1; _i42 <= p2; ++_i42)
      asad_chemical_fluxes(_i42) = aa_ro2ho2_reacn((_i42 - (p1) + (aa_ro2ho2_reacn.lb(1))));
    p1 = (p2 + 1);
  }
  if (aa_ro2no3_reacn.allocated()) {
    p2 = ((p1 + aa_ro2no3_reacn.size()) - 1);
    for (int _i43 = p1; _i43 <= p2; ++_i43)
      asad_chemical_fluxes(_i43) = aa_ro2no3_reacn((_i43 - (p1) + (aa_ro2no3_reacn.lb(1))));
    p1 = (p2 + 1);
  }
  if (aa_ro2ro2_reacn.allocated()) {
    p2 = ((p1 + aa_ro2ro2_reacn.size()) - 1);
    for (int _i44 = p1; _i44 <= p2; ++_i44)
      asad_chemical_fluxes(_i44) = aa_ro2ro2_reacn((_i44 - (p1) + (aa_ro2ro2_reacn.lb(1))));
    p1 = (p2 + 1);
  }
  if (aa_ch4_oxidn.allocated()) {
    p2 = ((p1 + aa_ch4_oxidn.size()) - 1);
    for (int _i45 = p1; _i45 <= p2; ++_i45)
      asad_chemical_fluxes(_i45) = aa_ch4_oxidn((_i45 - (p1) + (aa_ch4_oxidn.lb(1))));
    p1 = (p2 + 1);
  }
  if (aa_o1d_prod.allocated()) {
    p2 = ((p1 + aa_o1d_prod.size()) - 1);
    for (int _i46 = p1; _i46 <= p2; ++_i46)
      asad_chemical_fluxes(_i46) = aa_o1d_prod((_i46 - (p1) + (aa_o1d_prod.lb(1))));
    p1 = (p2 + 1);
  }
  if (aa_aerosol_chem.allocated()) {
    p2 = ((p1 + aa_aerosol_chem.size()) - 1);
    for (int _i47 = p1; _i47 <= p2; ++_i47)
      asad_chemical_fluxes(_i47) = aa_aerosol_chem((_i47 - (p1) + (aa_aerosol_chem.lb(1))));
    p1 = (p2 + 1);
  }
  if (aa_h2o_budget.allocated()) {
    p2 = ((p1 + aa_h2o_budget.size()) - 1);
    for (int _i48 = p1; _i48 <= p2; ++_i48)
      asad_chemical_fluxes(_i48) = aa_h2o_budget((_i48 - (p1) + (aa_h2o_budget.lb(1))));
    p1 = (p2 + 1);
  }
  if (aa_ch4_budget_loss.allocated()) {
    p2 = ((p1 + aa_ch4_budget_loss.size()) - 1);
    for (int _i49 = p1; _i49 <= p2; ++_i49)
      asad_chemical_fluxes(_i49) = aa_ch4_budget_loss((_i49 - (p1) + (aa_ch4_budget_loss.lb(1))));
    p1 = (p2 + 1);
  }
  if (aa_ch4_drydep.allocated()) {
    p2 = ((p1 + aa_ch4_drydep.size()) - 1);
    for (int _i50 = p1; _i50 <= p2; ++_i50)
      asad_chemical_fluxes(_i50) = aa_ch4_drydep((_i50 - (p1) + (aa_ch4_drydep.lb(1))));
    p1 = (p2 + 1);
  }
  if (aa_ch4_ste.allocated()) {
    p2 = ((p1 + aa_ch4_ste.size()) - 1);
    for (int _i51 = p1; _i51 <= p2; ++_i51)
      asad_chemical_fluxes(_i51) = aa_ch4_ste((_i51 - (p1) + (aa_ch4_ste.lb(1))));
    p1 = (p2 + 1);
  }
  if (aa_het_chem_n2o5_h2o.allocated()) {
    p2 = ((p1 + aa_het_chem_n2o5_h2o.size()) - 1);
    for (int _i52 = p1; _i52 <= p2; ++_i52)
      asad_chemical_fluxes(_i52) = aa_het_chem_n2o5_h2o((_i52 - (p1) + (aa_het_chem_n2o5_h2o.lb(1))));
    p1 = (p2 + 1);
  }
  if ((p2 != n_chemical_fluxes)) {
    throw std::runtime_error("asad_load_default_fluxes: lines 9493-9499 not ported (not run in the BOMEX reference)");
  }
  for (int i_ = asad_chemical_fluxes.lb(1); i_ <= asad_chemical_fluxes.ub(1); ++i_)  // hand: 9502 ANY(%reactants(1) == initstring)
    if (asad_chemical_fluxes(i_).reactants(1) == initstring)
      throw std::runtime_error("asad_flux_dat: Updating asad_chemical_fluxes failed - array not completely filled");
  if ((printstatus > prstatus_normal)) {
    throw std::runtime_error("asad_load_default_fluxes: lines 9511-9540 not ported (not run in the BOMEX reference)");
  }
  if (aa_het_chem_n2o5_h2o.allocated()) aa_het_chem_n2o5_h2o = decltype(aa_het_chem_n2o5_h2o)();
  if (aa_ch4_ste.allocated()) aa_ch4_ste = decltype(aa_ch4_ste)();
  if (aa_ch4_drydep.allocated()) aa_ch4_drydep = decltype(aa_ch4_drydep)();
  if (aa_ch4_budget_loss.allocated()) aa_ch4_budget_loss = decltype(aa_ch4_budget_loss)();
  if (aa_oxidn_wetdep.allocated()) aa_oxidn_wetdep = decltype(aa_oxidn_wetdep)();
  if (aa_oxidn_drydep.allocated()) aa_oxidn_drydep = decltype(aa_oxidn_drydep)();
  if (aa_h2o_budget.allocated()) aa_h2o_budget = decltype(aa_h2o_budget)();
  if (aa_o1d_prod.allocated()) aa_o1d_prod = decltype(aa_o1d_prod)();
  if (aa_ch4_oxidn.allocated()) aa_ch4_oxidn = decltype(aa_ch4_oxidn)();
  if (aa_ro2ro2_reacn.allocated()) aa_ro2ro2_reacn = decltype(aa_ro2ro2_reacn)();
  if (aa_ro2no3_reacn.allocated()) aa_ro2no3_reacn = decltype(aa_ro2no3_reacn)();
  if (aa_ro2ho2_reacn.allocated()) aa_ro2ho2_reacn = decltype(aa_ro2ho2_reacn)();
  if (aa_rco2no2_pan_prod.allocated()) aa_rco2no2_pan_prod = decltype(aa_rco2no2_pan_prod)();
  if (aa_aerosol_chem.allocated()) aa_aerosol_chem = decltype(aa_aerosol_chem)();
  if (aa_strat_o3_misc.allocated()) aa_strat_o3_misc = decltype(aa_strat_o3_misc)();
  if (aa_strat_o3_budget.allocated()) aa_strat_o3_budget = decltype(aa_strat_o3_budget)();
  if (aa_strat_oh_loss.allocated()) aa_strat_oh_loss = decltype(aa_strat_oh_loss)();
  if (aa_strat_oh_prod.allocated()) aa_strat_oh_prod = decltype(aa_strat_oh_prod)();
  if (aa_lightning_diags.allocated()) aa_lightning_diags = decltype(aa_lightning_diags)();
  if (aa_trop_co_budget.allocated()) aa_trop_co_budget = decltype(aa_trop_co_budget)();
  if (aa_general_interest.allocated()) aa_general_interest = decltype(aa_general_interest)();
  if (aa_trop_other_fluxes.allocated()) aa_trop_other_fluxes = decltype(aa_trop_other_fluxes)();
  if (aa_trop_ox_budget_wetdep.allocated()) aa_trop_ox_budget_wetdep = decltype(aa_trop_ox_budget_wetdep)();
  if (aa_trop_ox_budget_drydep.allocated()) aa_trop_ox_budget_drydep = decltype(aa_trop_ox_budget_drydep)();
  if (aa_trop_ox_budget_loss02.allocated()) aa_trop_ox_budget_loss02 = decltype(aa_trop_ox_budget_loss02)();
  if (aa_trop_ox_budget_loss01.allocated()) aa_trop_ox_budget_loss01 = decltype(aa_trop_ox_budget_loss01)();
  if (aa_trop_ox_budget_prod02.allocated()) aa_trop_ox_budget_prod02 = decltype(aa_trop_ox_budget_prod02)();
  if (aa_trop_ox_budget_prod01.allocated()) aa_trop_ox_budget_prod01 = decltype(aa_trop_ox_budget_prod01)();
}

}  // namespace lfric::physics::uk
