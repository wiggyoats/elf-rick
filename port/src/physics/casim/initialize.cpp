// Port of casim/initialize.f90 (module initialize).
#include "physics/casim/initialize.hpp"

#include <stdexcept>
#include <string>

#include "physics/casim/derived_constants.hpp"
#include "physics/casim/gauss_4A_func.hpp"
#include "physics/casim/lookup.hpp"
#include "physics/casim/micro_main.hpp"
#include "physics/casim/mphys_parameters.hpp"
#include "physics/casim/mphys_switches.hpp"
#include "physics/casim/sedimentation.hpp"
#include "physics/casim/special.hpp"

namespace lfric::physics::casim {

// mphys_init (initialize.f90)
void mphys_init(int il, int iu, int jl, int ju, int kl, int ku, int is_in, int ie_in, int js_in, int je_in,
                int ks_in, int ke_in, bool l_tendency) {
  using mphys_parameters::snow_params;
  double tmp = uninit_value<double>();

  check_options();
  set_constants();

  // Set grid extents to operate on (all optional arguments are present)
  const int i_start = is_in;
  const int i_end = ie_in;
  const int j_start = js_in;
  const int j_end = je_in;
  const int k_start = ks_in;
  const int k_end = ke_in;
  const bool l_tendency_loc = l_tendency;

  initialise_micromain(il, iu, jl, ju, kl, ku, i_start, i_end, j_start, j_end, k_start, k_end, l_tendency_loc);

  initialise_sedr();

  initialise_lookup_tables();

  // Gaussfunc
  gaussfunclookup(snow_params.id, tmp, &snow_params.fix_mu, &snow_params.b_x);

  // Initialise the gamma function so not calced on every timestep
  gamma_initialize();
}

// mphys_finalise (initialize.f90)
void mphys_finalise() {
  finalise_sedr();
  finalise_micromain();
}

// initialise_lookup_tables (initialize.f90)
void initialise_lookup_tables() {
  using lookup::mu_g;
  using lookup::mu_g_sed;
  using lookup::mu_i;
  using lookup::mu_i_sed;
  using lookup::nmu;
  using mphys_parameters::p1;
  using mphys_parameters::p2;
  using mphys_parameters::p3;
  using mphys_parameters::sp1;
  using mphys_parameters::sp2;
  using mphys_parameters::sp3;

  // mu lookup
  mu_i = A1<double>(1, nmu);
  mu_g = A1<double>(1, nmu);
  set_mu_lookup(p1, p2, p3, mu_i, mu_g);
  mu_i_sed = A1<double>(1, nmu);
  mu_g_sed = A1<double>(1, nmu);
  set_mu_lookup(sp1, sp2, sp3, mu_i_sed, mu_g_sed);
}

// Check that the options that have been selected are consistent (check_options, initialize.f90).
// throw_mphys_error(incorrect_opt, ...) is a std::runtime_error.
void check_options() {
  using namespace mphys_switches;
  using mphys_parameters::cloud_params;
  using mphys_parameters::ice_params;

  if (!l_override_checks) {
    if (l_warm && l_process) {
      throw std::runtime_error("initialize:check_options: processing does not currently work with l_warm=.true.");
    }

    if (!ice_params.l_1m && !l_warm) {
      throw std::runtime_error("initialize:check_options: l_warm must be true if not using ice");
    }

    if (cloud_params.l_2m && aerosol_option == 0 && (iopt_act == 1 || iopt_act == 3)) {
      throw std::runtime_error(
          "initialize:check_options: for double moment cloud you must have aerosol_option>0"
          "or else activation should be independent of aerosol");
    }

    if (!cloud_params.l_2m && aerosol_option > 0) {
      throw std::runtime_error(
          "initialize:check_options: aerosol_option must be 0 if not using double moment microphysics");
    }

    if (l_g && !l_sg) {
      throw std::runtime_error("initialize:check_options: Cannot run with graupel but not with snow");
    }

    // Some options are not yet working or well tested so don't let anyone use these
    if (i_am10 > 0 || i_an10 > 0) {
      throw std::runtime_error("initialize:check_options: Accumulation mode dust is not yet used.");
    }

    // Aerosol consistency
    if (active_rain(isol) && !active_cloud(isol)) {
      throw std::runtime_error("initialize:check_options: active_rain(isol) .and. .not. active_cloud(isol)");
    }

    // Aerosol consistency
    if (aero_index.i_accum == 0 && aero_index.i_coarse == 0 && (iopt_act == 1 || iopt_act == 3)) {
      throw std::runtime_error(
          "initialize:check_options: Must have accumulation or coarse mode aerosol for chosen activation option");
    }

    // Aerosol consistency
    if (aero_index.i_accum == 0 && aero_index.nccn != 1 && active_number(isol)) {
      throw std::runtime_error(
          "initialize:check_options: Soluble modes must only be accumulation mode with soluble active_number");
    }

    // Aerosol consistency
    if (aero_index.nin > 0) {
      if (aero_index.i_accum_dust == 0 && aero_index.nin != 1 && active_number(iinsol)) {
        throw std::runtime_error(
            "initialize:check_options: Dust modes must only be accumulation mode with insoluble active_number");
      }
    }

    // Aerosol processing consistency
    if (process_level > 0 && iopt_act < 3) {
      throw std::runtime_error(
          "initialize:check_options: If processing aerosol, must use higher level activation code, i.e check iopt_act");
    }
  }
}

namespace {
// The gamma-function constants of one species (the Fortran repeats these lines for cloud, rain, ice, snow and
// graupel; only rain has the Abel-Shipway b2x terms)
void gamma_initialize_species(mphys_parameters::hydro_params& P, bool l_b2x) {
  // moment gamma functions: gamma function constants (used in Lookup, get_lam_n0_1M and 2M)
  P.gam_1_mu_p1 = Gammafunc(1.0 + P.fix_mu + P.p1);
  P.gam_1_mu_p2 = Gammafunc(1.0 + P.fix_mu + P.p2);
  P.gam_1_mu = Gammafunc(1.0 + P.fix_mu);
  // Moment exponent for lamba
  P.inv_p1_p2 = (1.0) / (P.p1 - P.p2);
  P.inv_p1 = (1.0) / (P.p1);

  // gamma function constants (used in sedimentation)
  P.gam_1_mu_sp1 = Gammafunc(1.0 + P.fix_mu + P.sp1);
  P.gam_1_mu_sp1_bx = Gammafunc(1.0 + P.fix_mu + P.sp1 + P.b_x);
  P.gam_1_mu_sp2 = Gammafunc(1.0 + P.fix_mu + P.sp2);
  P.gam_1_mu_sp2_bx = Gammafunc(1.0 + P.fix_mu + P.sp2 + P.b_x);
  if (l_b2x) {
    // gamma function constants for Abel and shipway (used in sedimentation)
    P.gam_1_mu_sp1_b2x = Gammafunc(1.0 + P.fix_mu + P.sp1 + P.b2_x);
    P.gam_1_mu_sp2_b2x = Gammafunc(1.0 + P.fix_mu + P.sp2 + P.b2_x);
  }
  // exponent of lambda for sedimentation
  P.exp_1_mu_sp1 = 1.0 + P.fix_mu + P.sp1;
  P.exp_1_mu_sp1_bx = 1.0 + P.fix_mu + P.sp1 + P.b_x;
  P.exp_1_mu_sp2 = 1.0 + P.fix_mu + P.sp2;
  P.exp_1_mu_sp2_bx = 1.0 + P.fix_mu + P.sp2 + P.b_x;
  if (l_b2x) {
    // exponent of lambda for Abel and Shipway sedimentation
    P.exp_1_mu_sp1_b2x = 1.0 + P.fix_mu + P.sp1 + P.b2_x;
    P.exp_1_mu_sp2_b2x = 1.0 + P.fix_mu + P.sp2 + P.b2_x;
  }
  // gamma function used in ventilation
  P.gam_0p5bx_mu_2p5 = Gammafunc(.5 * P.b_x + P.fix_mu + 2.5);

  // gamma functions for the ice_accretion using the functions sweepout and binary collection
  // gamma function (used in sweepout)
  P.gam_3_bx_mu = Gammafunc(3.0 + P.b_x + P.fix_mu);
  P.gam_3_bx_mu_dx = Gammafunc(3.0 + P.b_x + P.fix_mu + P.d_x);
  // gamma function constants (used in binary_collection)
  P.gam_2_mu = Gammafunc(2.0 + P.fix_mu);
  P.gam_3_mu = Gammafunc(3.0 + P.fix_mu);
  P.gam_2_mu_dx = Gammafunc(2.0 + P.fix_mu + P.d_x);
  P.gam_3_mu_dx = Gammafunc(3.0 + P.fix_mu + P.d_x);
  // gamma function used in Vx and Vy (binary_collection)
  P.gam_1_mu_dx_bx = Gammafunc(1.0 + P.fix_mu + P.d_x + P.b_x);
  P.gam_1_mu_dx = Gammafunc(1.0 + P.fix_mu + P.d_x);
}
}  // namespace

// Purpose: with a fixed shape parameter, all the gamma functions can be calculated at the beginning of the
// job (gamma_initialize, initialize.f90). The Fortran statements are species-for-species identical (checked
// by script); statement order across species does not matter (no dependences).
void gamma_initialize() {
  using namespace mphys_parameters;
  gamma_initialize_species(cloud_params, false);
  gamma_initialize_species(rain_params, true);
  gamma_initialize_species(ice_params, false);
  gamma_initialize_species(snow_params, false);
  gamma_initialize_species(graupel_params, false);
}

}  // namespace lfric::physics::casim
