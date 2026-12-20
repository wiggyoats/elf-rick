// Port of large_scale_precipitation/CASIM/casim_set_dependent_switches_mod.f90.
// ereport with a negative status (a warning that the input was corrected) only prints in the Fortran:
// here the correction is applied silently; a positive status (error) throws.
#include "science/physics_schemes/casim/casim_set_dependent_switches_mod.hpp"

#include <stdexcept>
#include <string>

#include "science/physics_schemes/casim/casim_switches.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/model_domain_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/ukca_option_mod.hpp"

namespace lfric::physics::casim {

void casim_set_dependent_switches() {
  using namespace casim_switches;
  using casim_set_dependent_switches_mod::l_passivenumbers;
  using casim_set_dependent_switches_mod::l_passivenumbers_ice;
  using casim_set_dependent_switches_mod::l_process;
  using cloud_inputs_mod::i_cld_off;
  using cloud_inputs_mod::i_cld_vn;
  using model_domain_mod::model_type;
  using model_domain_mod::mt_lam;
  using mphys_inputs_mod::abdul_razzak_ghan;
  using mphys_inputs_mod::casim_aerosol_couple_choice;
  using mphys_inputs_mod::casim_aerosol_option;
  using mphys_inputs_mod::casim_aerosol_process_level;
  using mphys_inputs_mod::casim_iopt_act;
  using mphys_inputs_mod::casim_iopt_inuc;
  using mphys_inputs_mod::casim_moments_choice;
  using mphys_inputs_mod::fixed_number;
  using mphys_inputs_mod::graupel_option;
  using mphys_inputs_mod::l_mcr_qcf2;
  using mphys_inputs_mod::l_mcr_qgraup;
  using mphys_inputs_mod::l_mcr_qrain;
  using mphys_inputs_mod::l_psd;
  using mphys_inputs_mod::l_separate_process_rain;
  using mphys_inputs_mod::no_graupel;
  using ukca_option_mod::l_ukca;

  // Parameters for casim_moments_choice
  constexpr int all_single_moment = 0;
  constexpr int all_double_moment = 1;
  constexpr int warm_cloud2_rain3 = 2;
  constexpr int warm_cloud1_rain2 = 3;
  constexpr int warm_cloud1_rain1 = 4;
  constexpr int warm_cloud1_rain3 = 5;
  constexpr int warm_cloud2_rain2 = 6;
  constexpr int double_no_graupel = 7;
  constexpr int all_moments_on = 8;

  // Parameters for casim_aerosol_couple_choice
  constexpr int fixed_aerosol = 0;
  constexpr int tracer_aerosol = 1;
  constexpr int ukca_aerosol_in = 2;
  constexpr int ukca_aerosol_inout = 3;

  //-------------------------------------------------------------------------
  // 1. Initialization of variables
  //-------------------------------------------------------------------------
  n_casim_progs = 0;

  // Set all moments to zero initially and then modify depending on casim_moments_choice
  cloud_mom = 0;
  rain_mom = 0;
  ice_mom = 0;
  snow_mom = 0;
  graup_mom = 0;

  // Set l_mcr_qgraup based on graupel option (as required later)
  if (graupel_option > no_graupel) l_mcr_qgraup = true;

  //-------------------------------------------------------------------------
  // 2.1 Select moments for microphysical species dependent on casim_moments_choice
  //-------------------------------------------------------------------------
  switch (casim_moments_choice) {
    case all_single_moment:
      // Equivalent to current 3D setup in convective-scale models
      casim_moments_option = 11111;
      cloud_mom = 1;
      rain_mom = 1;
      ice_mom = 1;
      snow_mom = 1;
      graup_mom = 1;
      // Logical switch for single moment code within the UM
      l_kfsm = true;
      break;

    case all_double_moment:
      // All species active and double-moment
      casim_moments_option = 22222;
      cloud_mom = 2;
      rain_mom = 2;
      ice_mom = 2;
      snow_mom = 2;
      graup_mom = 2;
      break;

    case warm_cloud2_rain3:
      casim_moments_option = 23000;
      cloud_mom = 2;
      rain_mom = 3;
      l_casim_warm_only = true;
      break;

    case warm_cloud1_rain2:
      casim_moments_option = 12000;
      cloud_mom = 1;
      rain_mom = 2;
      l_casim_warm_only = true;
      break;

    case warm_cloud1_rain1:
      casim_moments_option = 11000;
      cloud_mom = 1;
      rain_mom = 1;
      l_casim_warm_only = true;
      break;

    case warm_cloud1_rain3:
      casim_moments_option = 13000;
      cloud_mom = 1;
      rain_mom = 3;
      l_casim_warm_only = true;
      break;

    case warm_cloud2_rain2:
      casim_moments_option = 22000;
      cloud_mom = 2;
      rain_mom = 2;
      l_casim_warm_only = true;
      break;

    case double_no_graupel:
      casim_moments_option = 22220;
      cloud_mom = 2;
      rain_mom = 2;
      ice_mom = 2;
      snow_mom = 2;
      break;

    case all_moments_on:
      casim_moments_option = 23233;
      cloud_mom = 2;
      rain_mom = 3;
      ice_mom = 2;
      snow_mom = 3;
      graup_mom = 3;
      break;

    default:
      throw std::runtime_error(
          "casim_set_dependent_switches: casim_moments_choice set incorrectly, casim_moments_choice = " +
          std::to_string(casim_moments_choice));
  }

  //-------------------------------------------------------------------------
  // 2.2 Select aerosol modes dependent on activation scheme in use.
  //-------------------------------------------------------------------------
  if (casim_iopt_act >= abdul_razzak_ghan) {
    if (casim_iopt_act == 4) {
      casim_iopt_inuc = 4;
      casim_aerosol_process_level = passive_ice_only;
      casim_aerosol_couple_choice = 1;
    }

    if (casim_iopt_inuc >= 4) {
      // Need soluble and insoluble modes for more complex ice nucleation schemes
      casim_aerosol_option = soluble_insoluble_modes;  // ( = 3)
    } else {
      // Revert to just soluble modes for simpler ice nucleation schemes
      casim_aerosol_option = soluble_all_modes;  // ( = 2)
    }

    // Can use this for murk or arcl aerosol. But if this is a UKCA coupled run too, so set this up.
    if (l_ukca) {
      casim_aerosol_couple_choice = ukca_aerosol_in;
    }
  } else if (casim_iopt_act == fixed_number) {
    casim_aerosol_option = no_aerosol_modes;  // ( = 0)
  }

  //-------------------------------------------------------------------------
  // 2.3 Select level of aerosol coupling based on casim_aerosol_couple_choice
  //-------------------------------------------------------------------------
  // First, define fixed aerosol if using no_aerosol modes
  if (casim_aerosol_option == no_aerosol_modes) {
    casim_aerosol_couple_choice = fixed_aerosol;
  }

  switch (casim_aerosol_couple_choice) {
    case fixed_aerosol:
      // Use a fixed value read from mphys_inputs_mod
      l_fix_aerosol = true;
      break;

    case tracer_aerosol:
      l_tracer_aerosol = true;
      break;

    case ukca_aerosol_in:
      l_ukca_aerosol = true;
      l_ukca_feeding_in = true;
      break;

    case ukca_aerosol_inout:
      l_ukca_aerosol = true;
      l_ukca_feeding_in = true;
      l_ukca_feeding_out = true;
      break;

    default:
      throw std::runtime_error(
          "casim_set_dependent_switches: casim_aerosol_couple_choice set incorrectly, casim_aerosol_couple_choice = " +
          std::to_string(casim_aerosol_couple_choice));
  }

  if (l_ukca_feeding_out || (l_ukca_aerosol && casim_aerosol_process_level > 0)) {
    // UKCA has not yet been coupled to accept processed aerosol from CASIM.
    throw std::runtime_error(
        "casim_set_dependent_switches: CASIM has been set to feed back to UKCA aerosol or UKCA is feeding in "
        "and processing is on. These options are not yet available");
  }

  //-------------------------------------------------------------------------
  // 2.4 Select moments for microphysical species dependent on casim_aerosol_choice
  //-------------------------------------------------------------------------
  if (casim_aerosol_option == no_aerosol_modes || casim_aerosol_couple_choice == fixed_aerosol) {
    casim_aerosol_process_level = no_processing;
  }

  switch (casim_aerosol_process_level) {
    case no_processing:
      l_process = false;
      l_passivenumbers = false;
      l_passivenumbers_ice = false;
      break;

    case passive_processing:
      l_process = true;
      l_passivenumbers = true;
      l_passivenumbers_ice = true;
      break;

    case full_processing:
      l_process = true;
      l_passivenumbers = false;
      l_passivenumbers_ice = false;
      break;

    case passive_ice_only:
      l_process = true;
      l_passivenumbers = false;
      l_passivenumbers_ice = true;
      break;

    case passive_liquid_only:
      l_process = true;
      l_passivenumbers = true;
      l_passivenumbers_ice = false;
      break;

    default:
      throw std::runtime_error(
          "casim_set_dependent_switches: casim_aerosol_process_level set incorrectly, "
          "casim_aerosol_process_level = " +
          std::to_string(casim_aerosol_process_level));
  }

  // Set up prognostic switches based on level of aerosol procesing selected
  if (l_process) {
    if (l_casim_warm_only) {
      l_mp_activesolliquid = true;
      l_mp_activeinsolliquid = false;
      l_mp_activesolice = false;
      l_mp_activeinsolice = false;

      n_casim_progs = n_casim_progs + 1;
    } else {
      l_mp_activesolliquid = true;
      l_mp_activeinsolliquid = true;
      l_mp_activesolice = true;
      l_mp_activeinsolice = true;

      n_casim_progs = n_casim_progs + 4;
    }

    if (l_passivenumbers) {
      l_mp_activesolnumber = true;
      n_casim_progs = n_casim_progs + 1;
    } else {
      l_mp_activesolnumber = false;
    }

    if (l_passivenumbers_ice) {
      l_mp_activeinsolnumber = true;
      n_casim_progs = n_casim_progs + 1;
    } else {
      l_mp_activeinsolnumber = false;
    }

    if (l_separate_process_rain) {
      // Rain is in its own category for processing
      l_mp_activesolrain = true;
      n_casim_progs = n_casim_progs + 1;
    } else {
      l_mp_activesolrain = false;
    }
  } else {
    l_mp_activesolliquid = false;
    l_mp_activesolrain = false;
    l_mp_activeinsolice = false;
    l_mp_activesolice = false;
    l_mp_activeinsolliquid = false;
    l_mp_activesolnumber = false;
    l_mp_activeinsolnumber = false;
  }

  //-------------------------------------------------------------------------
  // 3. User input error checking and correction (warnings in the Fortran: corrected silently)
  //-------------------------------------------------------------------------
  if (rain_mom == no_moments && l_mcr_qrain) {
    l_mcr_qrain = false;  // Correct the error
  } else if (rain_mom > no_moments && casim_moments_choice > all_single_moment && !l_mcr_qrain) {
    l_mcr_qrain = true;  // Correct the error
  }

  if (graup_mom == no_moments && l_mcr_qgraup) {
    l_mcr_qgraup = false;  // Correct the error
  } else if (graup_mom > no_moments && casim_moments_choice > all_single_moment && !l_mcr_qgraup) {
    l_mcr_qgraup = true;  // Correct the error
  }

  // CASIM uses the second ice cloud prognostic: always on for ice_mom > 0
  if (ice_mom > no_moments) l_mcr_qcf2 = true;

  // The generic ice particle size distribution does not work with CASIM
  if (l_psd) {
    l_psd = false;
  }

  //-------------------------------------------------------------------------
  // 4.1 Determine (liquid) cloud moment and initialise switches
  //-------------------------------------------------------------------------
  if (cloud_mom == double_moment) {
    l_mp_cloudnumber = true;
    n_casim_progs = n_casim_progs + 1;
  }

  // 4.2 Determine ice cloud moment and initialise switches
  if (ice_mom == double_moment) {
    l_mp_icenumber = true;
    n_casim_progs = n_casim_progs + 1;
  }

  // 4.3 Determine rain moment and initialise switches
  switch (rain_mom) {
    case single_moment:
      l_mp_rainnumber = false;
      l_mp_rain3mom = false;
      break;
    case double_moment:
      l_mp_rainnumber = true;
      l_mp_rain3mom = false;
      n_casim_progs = n_casim_progs + 1;
      break;
    case triple_moment:
      l_mp_rainnumber = true;
      l_mp_rain3mom = true;
      n_casim_progs = n_casim_progs + 2;
      break;
    default:
      break;
  }

  // 4.4 Determine snow moment and initialise switches
  switch (snow_mom) {
    case no_moments:
      l_mp_snownumber = false;
      l_mp_snow3mom = false;
      break;
    case single_moment:
      l_mp_snownumber = false;
      l_mp_snow3mom = false;
      break;
    case double_moment:
      l_mp_snownumber = true;
      l_mp_snow3mom = false;
      n_casim_progs = n_casim_progs + 1;
      break;
    case triple_moment:
      l_mp_snownumber = true;
      l_mp_snow3mom = true;
      n_casim_progs = n_casim_progs + 2;
      break;
    default:
      break;
  }

  // 4.5 Determine graupel moment and initialise switches
  switch (graup_mom) {
    case no_moments:
      l_mp_graupnumber = false;
      l_mp_graup3mom = false;
      break;
    case single_moment:
      l_mp_graupnumber = false;
      l_mp_graup3mom = false;
      break;
    case double_moment:
      l_mp_graupnumber = true;
      l_mp_graup3mom = false;
      n_casim_progs = n_casim_progs + 1;
      break;
    case triple_moment:
      l_mp_graupnumber = true;
      l_mp_graup3mom = true;
      n_casim_progs = n_casim_progs + 2;
      break;
    default:
      break;
  }

  // set l_set_casim_lbc_number based on global or lam
  if ((model_type == mt_lam) && (i_cld_vn != i_cld_off)) {
    l_set_casim_lbc_number = true;
  } else {
    l_set_casim_lbc_number = false;
  }
}

}  // namespace lfric::physics::casim
