// casim_init: the CASIM part of um_physics_init_mod.f90 (the `if (microphysics_casim)` block).
#include "interfaces/physics_schemes_interface/casim/casim_init.hpp"

#include <stdexcept>

#include "casim/casim_parent.hpp"
#include "science/physics_schemes/casim/casim_set_dependent_switches_mod.hpp"
#include "casim/casim_stph.hpp"
#include "science/physics_schemes/casim/casim_switches.hpp"
#include "casim/generic_diagnostic_variables.hpp"
#include "casim/initialize.hpp"
#include "casim/mphys_switches.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/microphysics_config_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/ukca_option_mod.hpp"

namespace lfric::physics::casim {

void casim_init(const lfric::NamelistFile& nml) {
  static bool done = false;
  if (done) return;
  done = true;

  if (!nml.get_logical("microphysics", "microphysics_casim", false)) return;

  namespace mi = lfric::physics::mphys_inputs_mod;
  namespace mc = lfric::physics::microphysics_config_mod;
  namespace ci = lfric::physics::cloud_inputs_mod;
  using namespace casim_switches;
  using casim_parent_mod::casim_parent;
  using casim_parent_mod::parent_um;
  using generic_diagnostic_variables::casdiags;

  // The UM inputs that feed the block (um_physics_init_mod, microphysics == microphysics_um)
  mi::init(nml);  // ai, bi, cx, constp, mp_czero, mp_tau_lim, mp_dz_scal
  mi::x1r = 2.2000e-1;
  mi::x2r = 2.2000;
  mi::l_mcr_qrain = true;
  mi::l_mphys_nonshallow = true;
  mi::l_rain = true;
  mi::l_subgrid_qcl_mp = nml.get_logical("microphysics", "turb_gen_mixph", false);
  mc::init_casim(nml);  // casim_activation, casim_cdnc_opt
  ci::init_precip_cloud(nml);  // i_cld_vn

  // UM options needed if CASIM is being used
  mi::l_casim = true;
  mi::l_psd = false;
  mi::graupel_option = 2;
  mi::l_mcr_qcf2 = true;
  mi::l_mcr_qgraup = true;
  mi::wvarfac = 1.0;

  casim_moments_option = 22222;  // all double moment
  mi::casim_aerosol_option = 0;  // no soluble or insoluble aerosol modes
  mi::casim_aerosol_process_level = 0;
  mi::casim_aerosol_couple_choice = 0;
  l_ukca_aerosol = false;

  if (mc::casim_activation == mc::casim_activation_fixed) {
    mi::casim_iopt_act = mi::fixed_number;
  } else if (mc::casim_activation == mc::casim_activation_arg) {
    // Mechanistic activation following Abdul-Razzak and Ghan, driven by the GLOMAP modal aerosol
    if (nml.get_string("aerosol", "glomap_mode", "climatology") != "ukca")
      throw std::runtime_error("casim_init: CASIM Abdul-Razzak and Ghan activation requires the UKCA GLOMAP aerosol, stopping");
    mi::casim_iopt_act = mi::abdul_razzak_ghan;
  } else {
    throw std::runtime_error("casim_init: Invalid CASIM activation option, stopping");
  }

  mi::casim_moments_choice = 1;
  // um_physics_init sets l_ukca (ukca_option_mod) before the CASIM block: with UKCA the aerosol is coupled in
  ukca_option_mod::init(nml);
  casim_set_dependent_switches();

  if (mi::casim_iopt_act == mi::abdul_razzak_ghan) {
    mi::casim_aerosol_option = soluble_insoluble_modes;
  }

  // Tell CASIM that its parent model is the UM
  casim_parent = parent_um;

  // Tell CASIM that it needs to output rain and snowfall rates
  casdiags.l_surface_rain = true;
  casdiags.l_surface_snow = true;
  casdiags.l_surface_graup = true;
  casdiags.l_rainfall_3d = true;
  casdiags.l_snowonly_3d = true;

  // max_step_length = real(timestep_mp_in): timestep_mp_in is only set for the non-CASIM UM microphysics, so it
  // is still imdi here (the value is overridden by set_mphys_switches for casim_parent == parent_um)
  mphys_switches::max_step_length = double(mi::timestep_mp_in);

  // Set up microphysics sedimentation substep
  mphys_switches::max_sed_length = mi::casim_max_sed_length;

  // Set up options for activation and deposition
  mphys_switches::iopt_act = mi::casim_iopt_act;
  mphys_switches::iopt_inuc = mi::casim_iopt_inuc;

  // Set up microphysics switches
  if (l_casim_warm_only) mphys_switches::l_warm = true;

  mphys_switches::process_level = mi::casim_aerosol_process_level;
  mphys_switches::l_separate_rain = mi::l_separate_process_rain;
  mphys_switches::l_ukca_casim = l_ukca_aerosol;

  // Option for Abel and Shipway (2007) rain fall speeds
  mphys_switches::l_abelshipway = false;

  // Stochastic physics options (l_rp2 = use_random_parameters = false in the tested cases)
  casim_stph::l_rp2_casim = false;

  // Options for CASIM cloud fraction scheme
  mphys_switches::l_cfrac_casim_diag_scheme = false;

  // Cloud fraction scheme coupling (Smith or PC2)
  if (ci::i_cld_vn == ci::i_cld_smith || ci::i_cld_vn == ci::i_cld_pc2 || ci::i_cld_vn == ci::i_cld_bimodal) {
    mphys_switches::l_prf_cfrac = true;
    mphys_switches::l_abelshipway = true;
  }

  set_mphys_switches(casim_moments_option, mi::casim_aerosol_option);

  // Initialise and allocate the space required (CASIM is written k-first)
  its = 1;
  ite = 1;
  jts = 1;
  jte = 1;
  kts = 1;
  kte = nml.get_int("extrusion", "number_of_layers");

  ils = its;
  ile = ite;
  jls = jts;
  jle = jte;
  kls = kts;
  if (ci::i_cld_vn == ci::i_cld_smith || ci::i_cld_vn == ci::i_cld_pc2 || ci::i_cld_vn == ci::i_cld_bimodal) {
    kle = kte;
  } else {
    kle = kte - 2;
  }

  irs = its;
  ire = ite;
  jrs = jts;
  jre = jte;
  krs = kts;
  if (ci::i_cld_vn == ci::i_cld_smith || ci::i_cld_vn == ci::i_cld_pc2 || ci::i_cld_vn == ci::i_cld_bimodal) {
    kre = kte;
  } else {
    kre = kte - 2;
  }

  mphys_init(its, ite, jts, jte, kts, kte, ils, ile, jls, jle, kls, kle, false);
}

}  // namespace lfric::physics::casim
