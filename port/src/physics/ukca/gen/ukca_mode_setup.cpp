// ukca_mode_setup (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_mode_setup.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_constants.hpp"
#include "physics/ukca/modules/ukca_config_constants_mod.hpp"
#include "physics/ukca/modules/ukca_mode_setup.hpp"

namespace lfric::physics::uk {

// ukca_mode_duonly_2mode (ukca_mode_setup.f90 lines 1958-2159)
void ukca_mode_duonly_2mode(glomap_variables_type& glomap_variables_local, lg l_radaer_in, int i_tune_bc_in, lg l_fix_nacl_density_in, lg l_fix_ukca_hygroscopicities_in, lg l_dust_mp_ageing) {
  using ukca_constants::pi;
  using ukca_config_constants_mod::avogadro;
  using ukca_mode_setup::nmodes;
  using ukca_mode_setup::cp_cl;
  using ukca_mode_setup::mode_ait_insol;
  using ukca_mode_setup::rho_nacl;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_MODE_DUONLY_2MODE";
  [[maybe_unused]] int imode = uninit_value<int>();
  [[maybe_unused]] int icp = uninit_value<int>();
  [[maybe_unused]] int ncp = uninit_value<int>();
  [[maybe_unused]] double rhommav = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  glomap_variables_local.ncp = 6;
  ncp = glomap_variables_local.ncp;
  ukca_mode_allocate_ctl_vars(ncp, glomap_variables_local);
  for (int _i1 = glomap_variables_local.mode.lb(1); _i1 <= glomap_variables_local.mode.ub(1); ++_i1)
    glomap_variables_local.mode(_i1) = false;
  glomap_variables_local.component_names((1 + 0)) = "h2so4  ";
  glomap_variables_local.component_names((1 + 1)) = "bcarbon";
  glomap_variables_local.component_names((1 + 2)) = "ocarbon";
  glomap_variables_local.component_names((1 + 3)) = "nacl   ";
  glomap_variables_local.component_names((1 + 4)) = "dust   ";
  glomap_variables_local.component_names((1 + 5)) = "sec_org";
  glomap_variables_local.mode_choice((glomap_variables_local.mode_choice.lb(1) + 0)) = 0;
  glomap_variables_local.mode_choice((glomap_variables_local.mode_choice.lb(1) + 1)) = 0;
  glomap_variables_local.mode_choice((glomap_variables_local.mode_choice.lb(1) + 2)) = 0;
  glomap_variables_local.mode_choice((glomap_variables_local.mode_choice.lb(1) + 3)) = 0;
  glomap_variables_local.mode_choice((glomap_variables_local.mode_choice.lb(1) + 4)) = 0;
  glomap_variables_local.mode_choice((glomap_variables_local.mode_choice.lb(1) + 5)) = 1;
  glomap_variables_local.mode_choice((glomap_variables_local.mode_choice.lb(1) + 6)) = 1;
  glomap_variables_local.mode_choice((glomap_variables_local.mode_choice.lb(1) + 7)) = 0;
  glomap_variables_local.modesol((glomap_variables_local.modesol.lb(1) + 0)) = 1;
  glomap_variables_local.modesol((glomap_variables_local.modesol.lb(1) + 1)) = 1;
  glomap_variables_local.modesol((glomap_variables_local.modesol.lb(1) + 2)) = 1;
  glomap_variables_local.modesol((glomap_variables_local.modesol.lb(1) + 3)) = 1;
  glomap_variables_local.modesol((glomap_variables_local.modesol.lb(1) + 4)) = 0;
  glomap_variables_local.modesol((glomap_variables_local.modesol.lb(1) + 5)) = 0;
  glomap_variables_local.modesol((glomap_variables_local.modesol.lb(1) + 6)) = 0;
  glomap_variables_local.modesol((glomap_variables_local.modesol.lb(1) + 7)) = 0;
  glomap_variables_local.component_choice((1 + 0)) = 0;
  glomap_variables_local.component_choice((1 + 1)) = 0;
  glomap_variables_local.component_choice((1 + 2)) = 0;
  glomap_variables_local.component_choice((1 + 3)) = 0;
  glomap_variables_local.component_choice((1 + 4)) = 1;
  glomap_variables_local.component_choice((1 + 5)) = 0;
  glomap_variables_local.soluble_choice((1 + 0)) = 1;
  glomap_variables_local.soluble_choice((1 + 1)) = 0;
  glomap_variables_local.soluble_choice((1 + 2)) = 0;
  glomap_variables_local.soluble_choice((1 + 3)) = 1;
  glomap_variables_local.soluble_choice((1 + 4)) = 0;
  glomap_variables_local.soluble_choice((1 + 5)) = 0;
  glomap_variables_local.component_mode(1, (1 + 0)) = 1;
  glomap_variables_local.component_mode(1, (1 + 1)) = 0;
  glomap_variables_local.component_mode(1, (1 + 2)) = 1;
  glomap_variables_local.component_mode(1, (1 + 3)) = 0;
  glomap_variables_local.component_mode(1, (1 + 4)) = 0;
  glomap_variables_local.component_mode(1, (1 + 5)) = 1;
  glomap_variables_local.component_mode(2, (1 + 0)) = 1;
  glomap_variables_local.component_mode(2, (1 + 1)) = 1;
  glomap_variables_local.component_mode(2, (1 + 2)) = 1;
  glomap_variables_local.component_mode(2, (1 + 3)) = 0;
  glomap_variables_local.component_mode(2, (1 + 4)) = 0;
  glomap_variables_local.component_mode(2, (1 + 5)) = 1;
  glomap_variables_local.component_mode(3, (1 + 0)) = 1;
  glomap_variables_local.component_mode(3, (1 + 1)) = 1;
  glomap_variables_local.component_mode(3, (1 + 2)) = 1;
  glomap_variables_local.component_mode(3, (1 + 3)) = 1;
  glomap_variables_local.component_mode(3, (1 + 4)) = 1;
  glomap_variables_local.component_mode(3, (1 + 5)) = 1;
  glomap_variables_local.component_mode(4, (1 + 0)) = 1;
  glomap_variables_local.component_mode(4, (1 + 1)) = 1;
  glomap_variables_local.component_mode(4, (1 + 2)) = 1;
  glomap_variables_local.component_mode(4, (1 + 3)) = 1;
  glomap_variables_local.component_mode(4, (1 + 4)) = 1;
  glomap_variables_local.component_mode(4, (1 + 5)) = 1;
  glomap_variables_local.component_mode(5, (1 + 0)) = 0;
  glomap_variables_local.component_mode(5, (1 + 1)) = 1;
  glomap_variables_local.component_mode(5, (1 + 2)) = 1;
  glomap_variables_local.component_mode(5, (1 + 3)) = 0;
  glomap_variables_local.component_mode(5, (1 + 4)) = 0;
  glomap_variables_local.component_mode(5, (1 + 5)) = 0;
  glomap_variables_local.component_mode(6, (1 + 0)) = 0;
  glomap_variables_local.component_mode(6, (1 + 1)) = 0;
  glomap_variables_local.component_mode(6, (1 + 2)) = 0;
  glomap_variables_local.component_mode(6, (1 + 3)) = 0;
  glomap_variables_local.component_mode(6, (1 + 4)) = 1;
  glomap_variables_local.component_mode(6, (1 + 5)) = 0;
  glomap_variables_local.component_mode(7, (1 + 0)) = 0;
  glomap_variables_local.component_mode(7, (1 + 1)) = 0;
  glomap_variables_local.component_mode(7, (1 + 2)) = 0;
  glomap_variables_local.component_mode(7, (1 + 3)) = 0;
  glomap_variables_local.component_mode(7, (1 + 4)) = 1;
  glomap_variables_local.component_mode(7, (1 + 5)) = 0;
  glomap_variables_local.component_mode(8, (1 + 0)) = 0;
  glomap_variables_local.component_mode(8, (1 + 1)) = 0;
  glomap_variables_local.component_mode(8, (1 + 2)) = 0;
  glomap_variables_local.component_mode(8, (1 + 3)) = 0;
  glomap_variables_local.component_mode(8, (1 + 4)) = 1;
  glomap_variables_local.component_mode(8, (1 + 5)) = 0;
  glomap_variables_local.ddplim0((glomap_variables_local.ddplim0.lb(1) + 0)) = 1.0e-9;
  glomap_variables_local.ddplim0((glomap_variables_local.ddplim0.lb(1) + 1)) = 1.0e-8;
  glomap_variables_local.ddplim0((glomap_variables_local.ddplim0.lb(1) + 2)) = 1.0e-7;
  glomap_variables_local.ddplim0((glomap_variables_local.ddplim0.lb(1) + 3)) = 0.5e-6;
  glomap_variables_local.ddplim0((glomap_variables_local.ddplim0.lb(1) + 4)) = 1.0e-8;
  glomap_variables_local.ddplim0((glomap_variables_local.ddplim0.lb(1) + 5)) = 1.0e-7;
  glomap_variables_local.ddplim0((glomap_variables_local.ddplim0.lb(1) + 6)) = 1.0e-6;
  glomap_variables_local.ddplim0((glomap_variables_local.ddplim0.lb(1) + 7)) = 1.0e-6;
  glomap_variables_local.ddplim1((glomap_variables_local.ddplim1.lb(1) + 0)) = 1.0e-8;
  glomap_variables_local.ddplim1((glomap_variables_local.ddplim1.lb(1) + 1)) = 1.0e-7;
  glomap_variables_local.ddplim1((glomap_variables_local.ddplim1.lb(1) + 2)) = 0.5e-6;
  glomap_variables_local.ddplim1((glomap_variables_local.ddplim1.lb(1) + 3)) = 1.0e-5;
  glomap_variables_local.ddplim1((glomap_variables_local.ddplim1.lb(1) + 4)) = 1.0e-7;
  glomap_variables_local.ddplim1((glomap_variables_local.ddplim1.lb(1) + 5)) = 1.0e-6;
  glomap_variables_local.ddplim1((glomap_variables_local.ddplim1.lb(1) + 6)) = 1.0e-5;
  glomap_variables_local.ddplim1((glomap_variables_local.ddplim1.lb(1) + 7)) = 5.0e-5;
  glomap_variables_local.sigmag((glomap_variables_local.sigmag.lb(1) + 0)) = 1.59;
  glomap_variables_local.sigmag((glomap_variables_local.sigmag.lb(1) + 1)) = 1.59;
  glomap_variables_local.sigmag((glomap_variables_local.sigmag.lb(1) + 2)) = 1.40;
  glomap_variables_local.sigmag((glomap_variables_local.sigmag.lb(1) + 3)) = 2.0;
  glomap_variables_local.sigmag((glomap_variables_local.sigmag.lb(1) + 4)) = 1.59;
  glomap_variables_local.sigmag((glomap_variables_local.sigmag.lb(1) + 5)) = 1.59;
  glomap_variables_local.sigmag((glomap_variables_local.sigmag.lb(1) + 6)) = 2.0;
  glomap_variables_local.sigmag((glomap_variables_local.sigmag.lb(1) + 7)) = 1.8;
  { const int _e18 = nmodes;
  for (imode = 1; imode <= _e18; ++imode) {
    glomap_variables_local.x(imode) = std::exp(((4.5 * std::log(glomap_variables_local.sigmag(imode))) * std::log(glomap_variables_local.sigmag(imode))));
  } }
  glomap_variables_local.num_eps((glomap_variables_local.num_eps.lb(1) + 0)) = 1.0e-8;
  glomap_variables_local.num_eps((glomap_variables_local.num_eps.lb(1) + 1)) = 1.0e-8;
  glomap_variables_local.num_eps((glomap_variables_local.num_eps.lb(1) + 2)) = 1.0e-8;
  glomap_variables_local.num_eps((glomap_variables_local.num_eps.lb(1) + 3)) = 1.0e-14;
  glomap_variables_local.num_eps((glomap_variables_local.num_eps.lb(1) + 4)) = 1.0e-8;
  glomap_variables_local.num_eps((glomap_variables_local.num_eps.lb(1) + 5)) = 1.0e-14;
  glomap_variables_local.num_eps((glomap_variables_local.num_eps.lb(1) + 6)) = 1.0e-14;
  glomap_variables_local.num_eps((glomap_variables_local.num_eps.lb(1) + 7)) = 1.0e-20;
  glomap_variables_local.mfrac_0(1, (1 + 0)) = 1.0;
  glomap_variables_local.mfrac_0(1, (1 + 1)) = 0.0;
  glomap_variables_local.mfrac_0(1, (1 + 2)) = 0.0;
  glomap_variables_local.mfrac_0(1, (1 + 3)) = 0.0;
  glomap_variables_local.mfrac_0(1, (1 + 4)) = 0.0;
  glomap_variables_local.mfrac_0(1, (1 + 5)) = 0.0;
  glomap_variables_local.mfrac_0(2, (1 + 0)) = 1.0;
  glomap_variables_local.mfrac_0(2, (1 + 1)) = 0.0;
  glomap_variables_local.mfrac_0(2, (1 + 2)) = 0.0;
  glomap_variables_local.mfrac_0(2, (1 + 3)) = 0.0;
  glomap_variables_local.mfrac_0(2, (1 + 4)) = 0.0;
  glomap_variables_local.mfrac_0(2, (1 + 5)) = 0.0;
  glomap_variables_local.mfrac_0(3, (1 + 0)) = 1.0;
  glomap_variables_local.mfrac_0(3, (1 + 1)) = 0.0;
  glomap_variables_local.mfrac_0(3, (1 + 2)) = 0.0;
  glomap_variables_local.mfrac_0(3, (1 + 3)) = 0.0;
  glomap_variables_local.mfrac_0(3, (1 + 4)) = 0.0;
  glomap_variables_local.mfrac_0(3, (1 + 5)) = 0.0;
  glomap_variables_local.mfrac_0(4, (1 + 0)) = 0.0;
  glomap_variables_local.mfrac_0(4, (1 + 1)) = 0.0;
  glomap_variables_local.mfrac_0(4, (1 + 2)) = 0.0;
  glomap_variables_local.mfrac_0(4, (1 + 3)) = 1.0;
  glomap_variables_local.mfrac_0(4, (1 + 4)) = 0.0;
  glomap_variables_local.mfrac_0(4, (1 + 5)) = 0.0;
  glomap_variables_local.mfrac_0(5, (1 + 0)) = 0.0;
  glomap_variables_local.mfrac_0(5, (1 + 1)) = 0.5;
  glomap_variables_local.mfrac_0(5, (1 + 2)) = 0.5;
  glomap_variables_local.mfrac_0(5, (1 + 3)) = 0.0;
  glomap_variables_local.mfrac_0(5, (1 + 4)) = 0.0;
  glomap_variables_local.mfrac_0(5, (1 + 5)) = 0.0;
  glomap_variables_local.mfrac_0(6, (1 + 0)) = 0.0;
  glomap_variables_local.mfrac_0(6, (1 + 1)) = 0.0;
  glomap_variables_local.mfrac_0(6, (1 + 2)) = 0.0;
  glomap_variables_local.mfrac_0(6, (1 + 3)) = 0.0;
  glomap_variables_local.mfrac_0(6, (1 + 4)) = 1.0;
  glomap_variables_local.mfrac_0(6, (1 + 5)) = 0.0;
  glomap_variables_local.mfrac_0(7, (1 + 0)) = 0.0;
  glomap_variables_local.mfrac_0(7, (1 + 1)) = 0.0;
  glomap_variables_local.mfrac_0(7, (1 + 2)) = 0.0;
  glomap_variables_local.mfrac_0(7, (1 + 3)) = 0.0;
  glomap_variables_local.mfrac_0(7, (1 + 4)) = 1.0;
  glomap_variables_local.mfrac_0(7, (1 + 5)) = 0.0;
  glomap_variables_local.mfrac_0(8, (1 + 0)) = 0.0;
  glomap_variables_local.mfrac_0(8, (1 + 1)) = 0.0;
  glomap_variables_local.mfrac_0(8, (1 + 2)) = 0.0;
  glomap_variables_local.mfrac_0(8, (1 + 3)) = 0.0;
  glomap_variables_local.mfrac_0(8, (1 + 4)) = 1.0;
  glomap_variables_local.mfrac_0(8, (1 + 5)) = 0.0;
  glomap_variables_local.mm((1 + 0)) = 0.098;
  glomap_variables_local.mm((1 + 1)) = 0.012;
  glomap_variables_local.mm((1 + 2)) = 0.0168;
  glomap_variables_local.mm((1 + 3)) = 0.05844;
  glomap_variables_local.mm((1 + 4)) = 0.100;
  glomap_variables_local.mm((1 + 5)) = 0.0168;
  glomap_variables_local.rhocomp((1 + 0)) = 1769.0;
  glomap_variables_local.rhocomp((1 + 1)) = 1500.0;
  glomap_variables_local.rhocomp((1 + 2)) = 1500.0;
  glomap_variables_local.rhocomp((1 + 3)) = 1600.0;
  glomap_variables_local.rhocomp((1 + 4)) = 2650.0;
  glomap_variables_local.rhocomp((1 + 5)) = 1500.0;
  if (l_dust_mp_ageing) {
    glomap_variables_local.topmode = nmodes;
  } else {
    glomap_variables_local.topmode = mode_ait_insol;
  }
  if (l_radaer_in) {
    throw std::runtime_error("ukca_mode_duonly_2mode: lines 2075-2080 not ported (not run in the BOMEX reference)");
  }
  if (l_fix_nacl_density_in) {
    glomap_variables_local.rhocomp(cp_cl) = rho_nacl;
  }
  { const int _e30 = nmodes;
  for (imode = 1; imode <= _e30; ++imode) {
    glomap_variables_local.ddpmid(imode) = std::exp((0.5 * ((std::log(glomap_variables_local.ddplim0(imode)) + std::log(glomap_variables_local.ddplim1(imode))))));
  } }
  { const int _e31 = nmodes;
  for (imode = 1; imode <= _e31; ++imode) {
    rhommav = 0.0;
    { const int _e32 = ncp;
    for (icp = 1; icp <= _e32; ++icp) {
      rhommav = (rhommav + (glomap_variables_local.mfrac_0(imode, icp) * ((glomap_variables_local.rhocomp(icp) / glomap_variables_local.mm(icp)))));
    } }
    glomap_variables_local.mmid(imode) = (((((pi / 6.0)) * (fipow(glomap_variables_local.ddpmid(imode), 3))) * ((rhommav * avogadro))) * glomap_variables_local.x(imode));
    glomap_variables_local.mlo(imode) = (((((pi / 6.0)) * (fipow(glomap_variables_local.ddplim0(imode), 3))) * ((rhommav * avogadro))) * glomap_variables_local.x(imode));
    glomap_variables_local.mhi(imode) = (((((pi / 6.0)) * (fipow(glomap_variables_local.ddplim1(imode), 3))) * ((rhommav * avogadro))) * glomap_variables_local.x(imode));
  } }
  if ((l_fix_ukca_hygroscopicities_in && l_fix_nacl_density_in)) {
    glomap_variables_local.no_ions((1 + 0)) = 1.88;
    glomap_variables_local.no_ions((1 + 1)) = 0.0;
    glomap_variables_local.no_ions((1 + 2)) = 0.06;
    glomap_variables_local.no_ions((1 + 3)) = 2.23;
    glomap_variables_local.no_ions((1 + 4)) = 0.0;
    glomap_variables_local.no_ions((1 + 5)) = 0.06;
  } else if (l_fix_ukca_hygroscopicities_in) {
    glomap_variables_local.no_ions((1 + 0)) = 1.88;
    glomap_variables_local.no_ions((1 + 1)) = 0.0;
    glomap_variables_local.no_ions((1 + 2)) = 0.06;
    glomap_variables_local.no_ions((1 + 3)) = 3.04;
    glomap_variables_local.no_ions((1 + 4)) = 0.0;
    glomap_variables_local.no_ions((1 + 5)) = 0.06;
  } else {
    glomap_variables_local.no_ions((1 + 0)) = 3.0;
    glomap_variables_local.no_ions((1 + 1)) = 0.0;
    glomap_variables_local.no_ions((1 + 2)) = 0.0;
    glomap_variables_local.no_ions((1 + 3)) = 2.0;
    glomap_variables_local.no_ions((1 + 4)) = 0.0;
    glomap_variables_local.no_ions((1 + 5)) = 0.0;
  }
  glomap_variables_local.fracbcem((glomap_variables_local.fracbcem.lb(1) + 0)) = 0.0;
  glomap_variables_local.fracbcem((glomap_variables_local.fracbcem.lb(1) + 1)) = 0.0;
  glomap_variables_local.fracbcem((glomap_variables_local.fracbcem.lb(1) + 2)) = 0.0;
  glomap_variables_local.fracbcem((glomap_variables_local.fracbcem.lb(1) + 3)) = 0.0;
  glomap_variables_local.fracbcem((glomap_variables_local.fracbcem.lb(1) + 4)) = 1.0;
  glomap_variables_local.fracbcem((glomap_variables_local.fracbcem.lb(1) + 5)) = 0.0;
  glomap_variables_local.fracbcem((glomap_variables_local.fracbcem.lb(1) + 6)) = 0.0;
  glomap_variables_local.fracbcem((glomap_variables_local.fracbcem.lb(1) + 7)) = 0.0;
  glomap_variables_local.fracocem((glomap_variables_local.fracocem.lb(1) + 0)) = 0.0;
  glomap_variables_local.fracocem((glomap_variables_local.fracocem.lb(1) + 1)) = 0.0;
  glomap_variables_local.fracocem((glomap_variables_local.fracocem.lb(1) + 2)) = 0.0;
  glomap_variables_local.fracocem((glomap_variables_local.fracocem.lb(1) + 3)) = 0.0;
  glomap_variables_local.fracocem((glomap_variables_local.fracocem.lb(1) + 4)) = 1.0;
  glomap_variables_local.fracocem((glomap_variables_local.fracocem.lb(1) + 5)) = 0.0;
  glomap_variables_local.fracocem((glomap_variables_local.fracocem.lb(1) + 6)) = 0.0;
  glomap_variables_local.fracocem((glomap_variables_local.fracocem.lb(1) + 7)) = 0.0;
  for (int _i38 = glomap_variables_local.mode.lb(1); _i38 <= glomap_variables_local.mode.ub(1); ++_i38)
    glomap_variables_local.mode(_i38) = ((glomap_variables_local.mode_choice((_i38 - (glomap_variables_local.mode.lb(1)) + (glomap_variables_local.mode_choice.lb(1)))) > 0));
  for (int _i40 = glomap_variables_local.component.lb(2); _i40 <= glomap_variables_local.component.ub(2); ++_i40)
    for (int _i39 = glomap_variables_local.component.lb(1); _i39 <= glomap_variables_local.component.ub(1); ++_i39)
      glomap_variables_local.component(_i39, _i40) = false;
  for (int _i41 = glomap_variables_local.soluble.lb(1); _i41 <= glomap_variables_local.soluble.ub(1); ++_i41)
    glomap_variables_local.soluble(_i41) = false;
  { const int _e42 = nmodes;
  for (imode = 1; imode <= _e42; ++imode) {
    { const int _e43 = ncp;
    for (icp = 1; icp <= _e43; ++icp) {
      if ((((((glomap_variables_local.component_mode(imode, icp) == 1)) && ((glomap_variables_local.component_choice(icp) == 1)))) && ((glomap_variables_local.mode_choice(imode) == 1)))) {
        glomap_variables_local.component(imode, icp) = true;
      }
      if ((glomap_variables_local.soluble_choice(icp) == 1)) {
        glomap_variables_local.soluble(icp) = true;
      }
    } }
  } }
  return;
}

// ukca_mode_sussbcocdu_7mode (ukca_mode_setup.f90 lines 933-1135)
void ukca_mode_sussbcocdu_7mode(glomap_variables_type& glomap_variables_local, lg l_radaer_in, int i_tune_bc_in, lg l_fix_nacl_density_in, lg l_fix_ukca_hygroscopicities_in, lg l_dust_mp_ageing) {
  using ukca_constants::pi;
  using ukca_config_constants_mod::avogadro;
  using ukca_mode_setup::nmodes;
  using ukca_mode_setup::cp_bc;
  using ukca_mode_setup::cp_cl;
  using ukca_mode_setup::mode_ait_insol;
  using ukca_mode_setup::i_ukca_bc_tuned;
  using ukca_mode_setup::i_ukca_bc_mg_mix;
  using ukca_mode_setup::rho_nacl;
  using ukca_mode_setup::rho_bc_mg_mix;
  using ukca_mode_setup::rho_bc_tuned;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_MODE_SUSSBCOCDU_7MODE";
  [[maybe_unused]] int imode = uninit_value<int>();
  [[maybe_unused]] int icp = uninit_value<int>();
  [[maybe_unused]] int ncp = uninit_value<int>();
  [[maybe_unused]] double rhommav = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  glomap_variables_local.ncp = 6;
  ncp = glomap_variables_local.ncp;
  ukca_mode_allocate_ctl_vars(ncp, glomap_variables_local);
  for (int _i1 = glomap_variables_local.mode.lb(1); _i1 <= glomap_variables_local.mode.ub(1); ++_i1)
    glomap_variables_local.mode(_i1) = false;
  glomap_variables_local.component_names((1 + 0)) = "h2so4  ";
  glomap_variables_local.component_names((1 + 1)) = "bcarbon";
  glomap_variables_local.component_names((1 + 2)) = "ocarbon";
  glomap_variables_local.component_names((1 + 3)) = "nacl   ";
  glomap_variables_local.component_names((1 + 4)) = "dust   ";
  glomap_variables_local.component_names((1 + 5)) = "sec_org";
  glomap_variables_local.mode_choice((glomap_variables_local.mode_choice.lb(1) + 0)) = 1;
  glomap_variables_local.mode_choice((glomap_variables_local.mode_choice.lb(1) + 1)) = 1;
  glomap_variables_local.mode_choice((glomap_variables_local.mode_choice.lb(1) + 2)) = 1;
  glomap_variables_local.mode_choice((glomap_variables_local.mode_choice.lb(1) + 3)) = 1;
  glomap_variables_local.mode_choice((glomap_variables_local.mode_choice.lb(1) + 4)) = 1;
  glomap_variables_local.mode_choice((glomap_variables_local.mode_choice.lb(1) + 5)) = 1;
  glomap_variables_local.mode_choice((glomap_variables_local.mode_choice.lb(1) + 6)) = 1;
  glomap_variables_local.mode_choice((glomap_variables_local.mode_choice.lb(1) + 7)) = 0;
  glomap_variables_local.modesol((glomap_variables_local.modesol.lb(1) + 0)) = 1;
  glomap_variables_local.modesol((glomap_variables_local.modesol.lb(1) + 1)) = 1;
  glomap_variables_local.modesol((glomap_variables_local.modesol.lb(1) + 2)) = 1;
  glomap_variables_local.modesol((glomap_variables_local.modesol.lb(1) + 3)) = 1;
  glomap_variables_local.modesol((glomap_variables_local.modesol.lb(1) + 4)) = 0;
  glomap_variables_local.modesol((glomap_variables_local.modesol.lb(1) + 5)) = 0;
  glomap_variables_local.modesol((glomap_variables_local.modesol.lb(1) + 6)) = 0;
  glomap_variables_local.modesol((glomap_variables_local.modesol.lb(1) + 7)) = 0;
  glomap_variables_local.component_choice((1 + 0)) = 1;
  glomap_variables_local.component_choice((1 + 1)) = 1;
  glomap_variables_local.component_choice((1 + 2)) = 1;
  glomap_variables_local.component_choice((1 + 3)) = 1;
  glomap_variables_local.component_choice((1 + 4)) = 1;
  glomap_variables_local.component_choice((1 + 5)) = 0;
  glomap_variables_local.soluble_choice((1 + 0)) = 1;
  glomap_variables_local.soluble_choice((1 + 1)) = 0;
  glomap_variables_local.soluble_choice((1 + 2)) = 0;
  glomap_variables_local.soluble_choice((1 + 3)) = 1;
  glomap_variables_local.soluble_choice((1 + 4)) = 0;
  glomap_variables_local.soluble_choice((1 + 5)) = 0;
  glomap_variables_local.component_mode(1, (1 + 0)) = 1;
  glomap_variables_local.component_mode(1, (1 + 1)) = 0;
  glomap_variables_local.component_mode(1, (1 + 2)) = 1;
  glomap_variables_local.component_mode(1, (1 + 3)) = 0;
  glomap_variables_local.component_mode(1, (1 + 4)) = 0;
  glomap_variables_local.component_mode(1, (1 + 5)) = 1;
  glomap_variables_local.component_mode(2, (1 + 0)) = 1;
  glomap_variables_local.component_mode(2, (1 + 1)) = 1;
  glomap_variables_local.component_mode(2, (1 + 2)) = 1;
  glomap_variables_local.component_mode(2, (1 + 3)) = 0;
  glomap_variables_local.component_mode(2, (1 + 4)) = 0;
  glomap_variables_local.component_mode(2, (1 + 5)) = 1;
  glomap_variables_local.component_mode(3, (1 + 0)) = 1;
  glomap_variables_local.component_mode(3, (1 + 1)) = 1;
  glomap_variables_local.component_mode(3, (1 + 2)) = 1;
  glomap_variables_local.component_mode(3, (1 + 3)) = 1;
  glomap_variables_local.component_mode(3, (1 + 4)) = 1;
  glomap_variables_local.component_mode(3, (1 + 5)) = 1;
  glomap_variables_local.component_mode(4, (1 + 0)) = 1;
  glomap_variables_local.component_mode(4, (1 + 1)) = 1;
  glomap_variables_local.component_mode(4, (1 + 2)) = 1;
  glomap_variables_local.component_mode(4, (1 + 3)) = 1;
  glomap_variables_local.component_mode(4, (1 + 4)) = 1;
  glomap_variables_local.component_mode(4, (1 + 5)) = 1;
  glomap_variables_local.component_mode(5, (1 + 0)) = 0;
  glomap_variables_local.component_mode(5, (1 + 1)) = 1;
  glomap_variables_local.component_mode(5, (1 + 2)) = 1;
  glomap_variables_local.component_mode(5, (1 + 3)) = 0;
  glomap_variables_local.component_mode(5, (1 + 4)) = 0;
  glomap_variables_local.component_mode(5, (1 + 5)) = 0;
  glomap_variables_local.component_mode(6, (1 + 0)) = 0;
  glomap_variables_local.component_mode(6, (1 + 1)) = 0;
  glomap_variables_local.component_mode(6, (1 + 2)) = 0;
  glomap_variables_local.component_mode(6, (1 + 3)) = 0;
  glomap_variables_local.component_mode(6, (1 + 4)) = 1;
  glomap_variables_local.component_mode(6, (1 + 5)) = 0;
  glomap_variables_local.component_mode(7, (1 + 0)) = 0;
  glomap_variables_local.component_mode(7, (1 + 1)) = 0;
  glomap_variables_local.component_mode(7, (1 + 2)) = 0;
  glomap_variables_local.component_mode(7, (1 + 3)) = 0;
  glomap_variables_local.component_mode(7, (1 + 4)) = 1;
  glomap_variables_local.component_mode(7, (1 + 5)) = 0;
  glomap_variables_local.component_mode(8, (1 + 0)) = 0;
  glomap_variables_local.component_mode(8, (1 + 1)) = 0;
  glomap_variables_local.component_mode(8, (1 + 2)) = 0;
  glomap_variables_local.component_mode(8, (1 + 3)) = 0;
  glomap_variables_local.component_mode(8, (1 + 4)) = 1;
  glomap_variables_local.component_mode(8, (1 + 5)) = 0;
  glomap_variables_local.ddplim0((glomap_variables_local.ddplim0.lb(1) + 0)) = 1.0e-9;
  glomap_variables_local.ddplim0((glomap_variables_local.ddplim0.lb(1) + 1)) = 1.0e-8;
  glomap_variables_local.ddplim0((glomap_variables_local.ddplim0.lb(1) + 2)) = 1.0e-7;
  glomap_variables_local.ddplim0((glomap_variables_local.ddplim0.lb(1) + 3)) = 0.5e-6;
  glomap_variables_local.ddplim0((glomap_variables_local.ddplim0.lb(1) + 4)) = 1.0e-8;
  glomap_variables_local.ddplim0((glomap_variables_local.ddplim0.lb(1) + 5)) = 1.0e-7;
  glomap_variables_local.ddplim0((glomap_variables_local.ddplim0.lb(1) + 6)) = 1.0e-6;
  glomap_variables_local.ddplim0((glomap_variables_local.ddplim0.lb(1) + 7)) = 1.0e-6;
  glomap_variables_local.ddplim1((glomap_variables_local.ddplim1.lb(1) + 0)) = 1.0e-8;
  glomap_variables_local.ddplim1((glomap_variables_local.ddplim1.lb(1) + 1)) = 1.0e-7;
  glomap_variables_local.ddplim1((glomap_variables_local.ddplim1.lb(1) + 2)) = 0.5e-6;
  glomap_variables_local.ddplim1((glomap_variables_local.ddplim1.lb(1) + 3)) = 1.0e-5;
  glomap_variables_local.ddplim1((glomap_variables_local.ddplim1.lb(1) + 4)) = 1.0e-7;
  glomap_variables_local.ddplim1((glomap_variables_local.ddplim1.lb(1) + 5)) = 1.0e-6;
  glomap_variables_local.ddplim1((glomap_variables_local.ddplim1.lb(1) + 6)) = 1.0e-5;
  glomap_variables_local.ddplim1((glomap_variables_local.ddplim1.lb(1) + 7)) = 5.0e-5;
  glomap_variables_local.sigmag((glomap_variables_local.sigmag.lb(1) + 0)) = 1.59;
  glomap_variables_local.sigmag((glomap_variables_local.sigmag.lb(1) + 1)) = 1.59;
  glomap_variables_local.sigmag((glomap_variables_local.sigmag.lb(1) + 2)) = 1.40;
  glomap_variables_local.sigmag((glomap_variables_local.sigmag.lb(1) + 3)) = 2.0;
  glomap_variables_local.sigmag((glomap_variables_local.sigmag.lb(1) + 4)) = 1.59;
  glomap_variables_local.sigmag((glomap_variables_local.sigmag.lb(1) + 5)) = 1.59;
  glomap_variables_local.sigmag((glomap_variables_local.sigmag.lb(1) + 6)) = 2.0;
  glomap_variables_local.sigmag((glomap_variables_local.sigmag.lb(1) + 7)) = 1.8;
  { const int _e18 = nmodes;
  for (imode = 1; imode <= _e18; ++imode) {
    glomap_variables_local.x(imode) = std::exp(((4.5 * std::log(glomap_variables_local.sigmag(imode))) * std::log(glomap_variables_local.sigmag(imode))));
  } }
  glomap_variables_local.num_eps((glomap_variables_local.num_eps.lb(1) + 0)) = 1.0e-8;
  glomap_variables_local.num_eps((glomap_variables_local.num_eps.lb(1) + 1)) = 1.0e-8;
  glomap_variables_local.num_eps((glomap_variables_local.num_eps.lb(1) + 2)) = 1.0e-8;
  glomap_variables_local.num_eps((glomap_variables_local.num_eps.lb(1) + 3)) = 1.0e-14;
  glomap_variables_local.num_eps((glomap_variables_local.num_eps.lb(1) + 4)) = 1.0e-8;
  glomap_variables_local.num_eps((glomap_variables_local.num_eps.lb(1) + 5)) = 1.0e-14;
  glomap_variables_local.num_eps((glomap_variables_local.num_eps.lb(1) + 6)) = 1.0e-14;
  glomap_variables_local.num_eps((glomap_variables_local.num_eps.lb(1) + 7)) = 1.0e-20;
  glomap_variables_local.mfrac_0(1, (1 + 0)) = 1.0;
  glomap_variables_local.mfrac_0(1, (1 + 1)) = 0.0;
  glomap_variables_local.mfrac_0(1, (1 + 2)) = 0.0;
  glomap_variables_local.mfrac_0(1, (1 + 3)) = 0.0;
  glomap_variables_local.mfrac_0(1, (1 + 4)) = 0.0;
  glomap_variables_local.mfrac_0(1, (1 + 5)) = 0.0;
  glomap_variables_local.mfrac_0(2, (1 + 0)) = 1.0;
  glomap_variables_local.mfrac_0(2, (1 + 1)) = 0.0;
  glomap_variables_local.mfrac_0(2, (1 + 2)) = 0.0;
  glomap_variables_local.mfrac_0(2, (1 + 3)) = 0.0;
  glomap_variables_local.mfrac_0(2, (1 + 4)) = 0.0;
  glomap_variables_local.mfrac_0(2, (1 + 5)) = 0.0;
  glomap_variables_local.mfrac_0(3, (1 + 0)) = 1.0;
  glomap_variables_local.mfrac_0(3, (1 + 1)) = 0.0;
  glomap_variables_local.mfrac_0(3, (1 + 2)) = 0.0;
  glomap_variables_local.mfrac_0(3, (1 + 3)) = 0.0;
  glomap_variables_local.mfrac_0(3, (1 + 4)) = 0.0;
  glomap_variables_local.mfrac_0(3, (1 + 5)) = 0.0;
  glomap_variables_local.mfrac_0(4, (1 + 0)) = 0.0;
  glomap_variables_local.mfrac_0(4, (1 + 1)) = 0.0;
  glomap_variables_local.mfrac_0(4, (1 + 2)) = 0.0;
  glomap_variables_local.mfrac_0(4, (1 + 3)) = 1.0;
  glomap_variables_local.mfrac_0(4, (1 + 4)) = 0.0;
  glomap_variables_local.mfrac_0(4, (1 + 5)) = 0.0;
  glomap_variables_local.mfrac_0(5, (1 + 0)) = 0.0;
  glomap_variables_local.mfrac_0(5, (1 + 1)) = 0.5;
  glomap_variables_local.mfrac_0(5, (1 + 2)) = 0.5;
  glomap_variables_local.mfrac_0(5, (1 + 3)) = 0.0;
  glomap_variables_local.mfrac_0(5, (1 + 4)) = 0.0;
  glomap_variables_local.mfrac_0(5, (1 + 5)) = 0.0;
  glomap_variables_local.mfrac_0(6, (1 + 0)) = 0.0;
  glomap_variables_local.mfrac_0(6, (1 + 1)) = 0.0;
  glomap_variables_local.mfrac_0(6, (1 + 2)) = 0.0;
  glomap_variables_local.mfrac_0(6, (1 + 3)) = 0.0;
  glomap_variables_local.mfrac_0(6, (1 + 4)) = 1.0;
  glomap_variables_local.mfrac_0(6, (1 + 5)) = 0.0;
  glomap_variables_local.mfrac_0(7, (1 + 0)) = 0.0;
  glomap_variables_local.mfrac_0(7, (1 + 1)) = 0.0;
  glomap_variables_local.mfrac_0(7, (1 + 2)) = 0.0;
  glomap_variables_local.mfrac_0(7, (1 + 3)) = 0.0;
  glomap_variables_local.mfrac_0(7, (1 + 4)) = 1.0;
  glomap_variables_local.mfrac_0(7, (1 + 5)) = 0.0;
  glomap_variables_local.mfrac_0(8, (1 + 0)) = 0.0;
  glomap_variables_local.mfrac_0(8, (1 + 1)) = 0.0;
  glomap_variables_local.mfrac_0(8, (1 + 2)) = 0.0;
  glomap_variables_local.mfrac_0(8, (1 + 3)) = 0.0;
  glomap_variables_local.mfrac_0(8, (1 + 4)) = 1.0;
  glomap_variables_local.mfrac_0(8, (1 + 5)) = 0.0;
  glomap_variables_local.mm((1 + 0)) = 0.098;
  glomap_variables_local.mm((1 + 1)) = 0.012;
  glomap_variables_local.mm((1 + 2)) = 0.0168;
  glomap_variables_local.mm((1 + 3)) = 0.05844;
  glomap_variables_local.mm((1 + 4)) = 0.100;
  glomap_variables_local.mm((1 + 5)) = 0.0168;
  glomap_variables_local.rhocomp((1 + 0)) = 1769.0;
  glomap_variables_local.rhocomp((1 + 1)) = 1500.0;
  glomap_variables_local.rhocomp((1 + 2)) = 1500.0;
  glomap_variables_local.rhocomp((1 + 3)) = 1600.0;
  glomap_variables_local.rhocomp((1 + 4)) = 2650.0;
  glomap_variables_local.rhocomp((1 + 5)) = 1500.0;
  if (l_dust_mp_ageing) {
    glomap_variables_local.topmode = nmodes;
  } else {
    glomap_variables_local.topmode = mode_ait_insol;
  }
  if (l_radaer_in) {
    { const auto _c30 = i_tune_bc_in;
    if (_c30 == i_ukca_bc_tuned) {
      glomap_variables_local.rhocomp(cp_bc) = rho_bc_tuned;
    }
    else if (_c30 == i_ukca_bc_mg_mix) {
      glomap_variables_local.rhocomp(cp_bc) = rho_bc_mg_mix;
    }
    }
  }
  if (l_fix_nacl_density_in) {
    glomap_variables_local.rhocomp(cp_cl) = rho_nacl;
  }
  { const int _e31 = nmodes;
  for (imode = 1; imode <= _e31; ++imode) {
    glomap_variables_local.ddpmid(imode) = std::exp((0.5 * ((std::log(glomap_variables_local.ddplim0(imode)) + std::log(glomap_variables_local.ddplim1(imode))))));
  } }
  { const int _e32 = nmodes;
  for (imode = 1; imode <= _e32; ++imode) {
    rhommav = 0.0;
    { const int _e33 = ncp;
    for (icp = 1; icp <= _e33; ++icp) {
      rhommav = (rhommav + (glomap_variables_local.mfrac_0(imode, icp) * ((glomap_variables_local.rhocomp(icp) / glomap_variables_local.mm(icp)))));
    } }
    glomap_variables_local.mmid(imode) = (((((pi / 6.0)) * (fipow(glomap_variables_local.ddpmid(imode), 3))) * ((rhommav * avogadro))) * glomap_variables_local.x(imode));
    glomap_variables_local.mlo(imode) = (((((pi / 6.0)) * (fipow(glomap_variables_local.ddplim0(imode), 3))) * ((rhommav * avogadro))) * glomap_variables_local.x(imode));
    glomap_variables_local.mhi(imode) = (((((pi / 6.0)) * (fipow(glomap_variables_local.ddplim1(imode), 3))) * ((rhommav * avogadro))) * glomap_variables_local.x(imode));
  } }
  if ((l_fix_ukca_hygroscopicities_in && l_fix_nacl_density_in)) {
    glomap_variables_local.no_ions((1 + 0)) = 1.88;
    glomap_variables_local.no_ions((1 + 1)) = 0.0;
    glomap_variables_local.no_ions((1 + 2)) = 0.06;
    glomap_variables_local.no_ions((1 + 3)) = 2.23;
    glomap_variables_local.no_ions((1 + 4)) = 0.0;
    glomap_variables_local.no_ions((1 + 5)) = 0.06;
  } else if (l_fix_ukca_hygroscopicities_in) {
    glomap_variables_local.no_ions((1 + 0)) = 1.88;
    glomap_variables_local.no_ions((1 + 1)) = 0.0;
    glomap_variables_local.no_ions((1 + 2)) = 0.06;
    glomap_variables_local.no_ions((1 + 3)) = 3.04;
    glomap_variables_local.no_ions((1 + 4)) = 0.0;
    glomap_variables_local.no_ions((1 + 5)) = 0.06;
  } else {
    glomap_variables_local.no_ions((1 + 0)) = 3.0;
    glomap_variables_local.no_ions((1 + 1)) = 0.0;
    glomap_variables_local.no_ions((1 + 2)) = 0.0;
    glomap_variables_local.no_ions((1 + 3)) = 2.0;
    glomap_variables_local.no_ions((1 + 4)) = 0.0;
    glomap_variables_local.no_ions((1 + 5)) = 0.0;
  }
  glomap_variables_local.fracbcem((glomap_variables_local.fracbcem.lb(1) + 0)) = 0.0;
  glomap_variables_local.fracbcem((glomap_variables_local.fracbcem.lb(1) + 1)) = 0.0;
  glomap_variables_local.fracbcem((glomap_variables_local.fracbcem.lb(1) + 2)) = 0.0;
  glomap_variables_local.fracbcem((glomap_variables_local.fracbcem.lb(1) + 3)) = 0.0;
  glomap_variables_local.fracbcem((glomap_variables_local.fracbcem.lb(1) + 4)) = 1.0;
  glomap_variables_local.fracbcem((glomap_variables_local.fracbcem.lb(1) + 5)) = 0.0;
  glomap_variables_local.fracbcem((glomap_variables_local.fracbcem.lb(1) + 6)) = 0.0;
  glomap_variables_local.fracbcem((glomap_variables_local.fracbcem.lb(1) + 7)) = 0.0;
  glomap_variables_local.fracocem((glomap_variables_local.fracocem.lb(1) + 0)) = 0.0;
  glomap_variables_local.fracocem((glomap_variables_local.fracocem.lb(1) + 1)) = 0.0;
  glomap_variables_local.fracocem((glomap_variables_local.fracocem.lb(1) + 2)) = 0.0;
  glomap_variables_local.fracocem((glomap_variables_local.fracocem.lb(1) + 3)) = 0.0;
  glomap_variables_local.fracocem((glomap_variables_local.fracocem.lb(1) + 4)) = 1.0;
  glomap_variables_local.fracocem((glomap_variables_local.fracocem.lb(1) + 5)) = 0.0;
  glomap_variables_local.fracocem((glomap_variables_local.fracocem.lb(1) + 6)) = 0.0;
  glomap_variables_local.fracocem((glomap_variables_local.fracocem.lb(1) + 7)) = 0.0;
  for (int _i39 = glomap_variables_local.mode.lb(1); _i39 <= glomap_variables_local.mode.ub(1); ++_i39)
    glomap_variables_local.mode(_i39) = ((glomap_variables_local.mode_choice((_i39 - (glomap_variables_local.mode.lb(1)) + (glomap_variables_local.mode_choice.lb(1)))) > 0));
  for (int _i41 = glomap_variables_local.component.lb(2); _i41 <= glomap_variables_local.component.ub(2); ++_i41)
    for (int _i40 = glomap_variables_local.component.lb(1); _i40 <= glomap_variables_local.component.ub(1); ++_i40)
      glomap_variables_local.component(_i40, _i41) = false;
  for (int _i42 = glomap_variables_local.soluble.lb(1); _i42 <= glomap_variables_local.soluble.ub(1); ++_i42)
    glomap_variables_local.soluble(_i42) = false;
  { const int _e43 = nmodes;
  for (imode = 1; imode <= _e43; ++imode) {
    { const int _e44 = ncp;
    for (icp = 1; icp <= _e44; ++icp) {
      if ((((((glomap_variables_local.component_mode(imode, icp) == 1)) && ((glomap_variables_local.component_choice(icp) == 1)))) && ((glomap_variables_local.mode_choice(imode) == 1)))) {
        glomap_variables_local.component(imode, icp) = true;
      }
      if ((glomap_variables_local.soluble_choice(icp) == 1)) {
        glomap_variables_local.soluble(icp) = true;
      }
    } }
  } }
  return;
}

// ukca_mode_allocate_ctl_vars (ukca_mode_setup.f90 lines 3067-3113)
void ukca_mode_allocate_ctl_vars(int ncp, glomap_variables_type& glomap_variables_local) {
  using ukca_mode_setup::nmodes;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_MODE_ALLOCATE_CTL_VARS";
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if ((!glomap_variables_local.component_choice.allocated())) glomap_variables_local.component_choice = A1<int>(1, ncp);
  if ((!glomap_variables_local.soluble_choice.allocated())) glomap_variables_local.soluble_choice = A1<int>(1, ncp);
  if ((!glomap_variables_local.mm.allocated())) glomap_variables_local.mm = A1<double>(1, ncp);
  if ((!glomap_variables_local.rhocomp.allocated())) glomap_variables_local.rhocomp = A1<double>(1, ncp);
  if ((!glomap_variables_local.no_ions.allocated())) glomap_variables_local.no_ions = A1<double>(1, ncp);
  if ((!glomap_variables_local.component_names.allocated())) glomap_variables_local.component_names = A1<std::string>(1, ncp);
  if ((!glomap_variables_local.soluble.allocated())) glomap_variables_local.soluble = A1<lg>(1, ncp);
  if ((!glomap_variables_local.component_mode.allocated())) glomap_variables_local.component_mode = A2<int>(1, nmodes, 1, ncp);
  if ((!glomap_variables_local.mfrac_0.allocated())) glomap_variables_local.mfrac_0 = A2<double>(1, nmodes, 1, ncp);
  if ((!glomap_variables_local.component.allocated())) glomap_variables_local.component = A2<lg>(1, nmodes, 1, ncp);
  return;
}

}  // namespace lfric::physics::uk
