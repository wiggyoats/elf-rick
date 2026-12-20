// Port of CASIM ice_accretion.f90.
#include "physics/casim/ice_accretion.hpp"

#include "physics/casim/casim_stph.hpp"
#include "physics/casim/distributions.hpp"
#include "physics/casim/mphys_parameters.hpp"
#include "physics/casim/mphys_switches.hpp"
#include "physics/casim/passive_fields.hpp"
#include "physics/casim/process_routines.hpp"
#include "physics/casim/sweepout_rate.hpp"
#include "physics/casim/thresholds.hpp"

namespace lfric::physics::casim {

// iacc (ice_accretion.f90)
void iacc(int ixy_inner, double dt, int nz, V1<lg> l_Tcold, const hydro_params& params_X, const hydro_params& params_Y,
          const hydro_params& params_Z, V2<double> qfields, V2<double> cffields, V2<process_rate> procs,
          V1<lg> l_sigevap, V1<aerosol_active> /*aeroact*/, V1<aerosol_active> /*dustliq*/,
          V2<process_rate> /*aerosol_procs*/, const hydro_params* params_snow) {
  using casim_stph::l_rp2_casim;
  using mphys_parameters::cloud_params;
  using mphys_parameters::ice_params;
  using mphys_parameters::rain_params;
  using mphys_parameters::snow_params;
  using mphys_switches::i_cfg;
  using mphys_switches::i_cfi;
  using mphys_switches::i_cfl;
  using mphys_switches::i_cfr;
  using mphys_switches::i_cfs;
  using mphys_switches::l_g;
  using mphys_switches::l_prf_cfrac;
  using mphys_switches::l_process;
  using mphys_switches::l_raci_g;
  using mphys_switches::l_srg;
  using mphys_switches::mpof;
  using passive_fields::rho;
  using passive_fields::tdegc;
  using passive_fields::tdegk;
  using process_routines::i_dgacr;
  using process_routines::i_dgacw;
  using process_routines::i_diacw;
  using process_routines::i_draci;
  using process_routines::i_dsacr;
  using process_routines::i_dsacw;
  using process_routines::i_gacr;
  using process_routines::i_gaci;
  using process_routines::i_gacs;
  using process_routines::i_gacw;
  using process_routines::i_iacw;
  using process_routines::i_raci;
  using process_routines::i_sacr;
  using process_routines::i_sacw;
  using process_routines::i_saci;
  using thresholds::cfliq_small;
  using thresholds::thresh_sig;
  using thresholds::thresh_small;

  process_name iproc, iaproc;  // processes selected depending on which species we're depositing on.

  double dmass_Y = uninit_value<double>(), dnumber_Y = uninit_value<double>();
  double dmass_X = uninit_value<double>(), dmass_Z = uninit_value<double>(), dnumber_X = uninit_value<double>(),
         dnumber_Z = uninit_value<double>();

  double number_X = uninit_value<double>(), mass_X = uninit_value<double>();
  double mass_Y = uninit_value<double>(), number_Y = uninit_value<double>();

  double n0_X = uninit_value<double>(), lam_X = uninit_value<double>(), mu_X = uninit_value<double>();
  double n0_Y = uninit_value<double>(), lam_Y = uninit_value<double>(), mu_Y = uninit_value<double>();

  double cf_X = uninit_value<double>(), cf_Y = uninit_value<double>(), overlap_cf = uninit_value<double>();

  double Eff = uninit_value<double>();  // collection efficiency

  bool l_condition = false, l_alternate_Z = false;
  bool l_slow = false;  // fall speed is slow compared to interactive species
  bool l_aero = false;  // If true then this process will modify aerosol

  // indexing of the amalgation hydrometeor of X and Y
  int Zid = uninit_value<int>();
  int Zi_1m = uninit_value<int>();
  bool l_Zi_2m = false;
  int Zi_2m = uninit_value<int>();

  // Initialise increments
  dmass_X = 0.0;
  dnumber_X = 0.0;

  // Apply RP scheme
  if (l_rp2_casim) throw std::runtime_error("iacc: l_rp2_casim not ported");

  // setup cloud fractions
  for (int k = 1; k <= nz; ++k) {
    if (l_Tcold(k)) {
      if (l_prf_cfrac) {
        switch (params_X.id) {
          case 1: cf_X = fmax2(cffields(k, i_cfl), cfliq_small); break;
          case 2: cf_X = fmax2(cffields(k, i_cfr), cfliq_small); break;
          case 3: cf_X = fmax2(cffields(k, i_cfi), cfliq_small); break;
          case 4: cf_X = fmax2(cffields(k, i_cfs), cfliq_small); break;
          case 5: cf_X = fmax2(cffields(k, i_cfg), cfliq_small); break;
          default: break;
        }
        switch (params_Y.id) {
          case 1: cf_Y = fmax2(cffields(k, i_cfl), cfliq_small); break;
          case 2: cf_Y = fmax2(cffields(k, i_cfr), cfliq_small); break;
          case 3: cf_Y = fmax2(cffields(k, i_cfi), cfliq_small); break;
          case 4: cf_Y = fmax2(cffields(k, i_cfs), cfliq_small); break;
          case 5: cf_Y = fmax2(cffields(k, i_cfg), cfliq_small); break;
          default: break;
        }
      } else {
        cf_X = 1.0;
        cf_Y = 1.0;
      }

      mass_Y = qfields(k, params_Y.i_1m) / cf_Y;  // only do cloud species
      mass_X = qfields(k, params_X.i_1m) / cf_X;  // only do cloud species

      l_condition = mass_X * cf_X > thresh_small(params_X.i_1m) && mass_Y * cf_Y > thresh_small(params_Y.i_1m);

      // Check for rain in collector or collected and then check for significant evap
      if ((params_X.id == rain_params.id || params_Y.id == rain_params.id) && l_sigevap(k)) l_condition = false;

      if (l_condition) {
        // initialize variables which may not have been set
        number_X = 0.0;
        dnumber_Y = 0.0;

        Zid = params_Z.id;
        Zi_1m = params_Z.i_1m;
        if (params_Z.l_2m) {
          l_Zi_2m = params_Z.l_2m;
          Zi_2m = params_Z.i_2m;
        }

        // determine resulting hydrometeor type from rain collecting ice
        if (params_X.id == rain_params.id && params_Y.id == ice_params.id) {
          if (mass_X > thresh_sig(params_X.i_1m) && l_g && l_raci_g) {
            // resulting hydrometeor is graupel
            Zid = params_Z.id;
            Zi_1m = params_Z.i_1m;
            if (params_Z.l_2m) {
              l_Zi_2m = params_Z.l_2m;
              Zi_2m = params_Z.i_2m;
            }
          } else {  // resulting hydrometeor is snow
            if (params_snow != nullptr) {
              Zid = params_snow->id;
              Zi_1m = params_snow->i_1m;
              if (params_snow->l_2m) {
                l_Zi_2m = params_snow->l_2m;
                Zi_2m = params_snow->i_2m;
              }
            } else {
              throw std::runtime_error("iacc: Resultant of iacc, praci is snow but snow_params opt arg not passed");
            }
          }
        }
        // determine resulting hydrometeor type from snow collecting rain
        if (params_X.id == snow_params.id && params_Y.id == rain_params.id) {
          if (tdegk(k, ixy_inner) < 268.15 && l_g && l_srg) {
            // resulting hydrometeor is graupel
            Zid = params_Z.id;
            Zi_1m = params_Z.i_1m;
            if (params_Z.l_2m) {
              l_Zi_2m = params_Z.l_2m;
              Zi_2m = params_Z.i_2m;
            }
          } else {  // resulting hydrometeor is snow
            if (params_snow != nullptr) {
              Zid = params_snow->id;
              Zi_1m = params_snow->i_1m;
              if (params_snow->l_2m) {
                l_Zi_2m = params_snow->l_2m;
                Zi_2m = params_snow->i_2m;
              }
            } else {
              throw std::runtime_error("iacc: Resultant of iacc, pracr is snow but snow_params opt arg not passed");
            }
          }
        }

        l_alternate_Z = params_X.id != Zid;
        l_aero = false;

        switch (params_Y.id) {
          case 1:  // cloud liquid is collected
            l_slow = true;  // Y catagory falls slowly compared to X
            switch (params_X.id) {
              case 3:  // ice collects
                iproc = i_iacw;
                Eff = 0.0;  // PRF turn off ice collecting cloud drops - too small
                iaproc = i_diacw;
                l_aero = true;
                break;
              case 4:  // snow collects
                iproc = i_sacw;
                Eff = 0.5;  // collecting area is approx half of circle - similar to operational.
                iaproc = i_dsacw;
                l_aero = true;
                break;
              case 5:  // graupel collects
                iproc = i_gacw;
                Eff = 1.0;
                iaproc = i_dgacw;
                l_aero = true;
                break;
              default: break;
            }
            break;
          case 2:  // rain is collected
            l_slow = false;
            switch (params_X.id) {
              case 4:  // snow collects
                iproc = i_sacr;
                Eff = 1.0;
                iaproc = i_dsacr;
                l_aero = true;
                break;
              case 5:  // graupel collects
                iproc = i_gacr;
                Eff = 1.0;
                iaproc = i_dgacr;
                l_aero = true;
                break;
              default: break;
            }
            break;
          case 3:  // cloud ice is collected
            l_slow = true;
            switch (params_X.id) {
              case 2:  // rain collects
                iproc = i_raci;
                Eff = 1.0;  // Rain collecting ice efficiency to make graupel =~0.5? Lew and Pruppacher 1983
                iaproc = i_draci;
                l_aero = true;
                break;
              case 4:  // snow collects
                iproc = i_saci;
                Eff = fmin2(1.0, 0.2 * std::exp(0.08 * tdegc(k, ixy_inner)));
                break;
              case 5:  // graupel collects
                iproc = i_gaci;
                Eff = fmin2(1.0, 0.2 * std::exp(0.08 * tdegc(k, ixy_inner)));
                break;
              default: break;
            }
            break;
          case 4:  // snow is collected
            l_slow = false;
            switch (params_X.id) {
              case 5:  // graupel collects
                iproc = i_gacs;
                Eff = fmin2(1.0, 0.2 * std::exp(0.08 * tdegc(k, ixy_inner)));
                break;
              default: break;
            }
            break;
          default: break;
        }

        if (params_X.l_2m) number_X = qfields(k, params_X.i_2m) / cf_X;

        n0_X = distributions::dist_n0(k, params_X.id);
        mu_X = distributions::dist_mu(k, params_X.id);
        lam_X = distributions::dist_lambda(k, params_X.id);

        if (l_slow) {  // collected species is approximated to have zero fallspeed
          dmass_Y = -Eff * sweepout(n0_X, lam_X, mu_X, params_X, rho(k, ixy_inner)) * mass_Y;
          dmass_Y = fmax2(dmass_Y, -mass_Y / dt);

          if (params_Y.l_2m) {
            number_Y = qfields(k, params_Y.i_2m) / cf_Y;
            dnumber_Y = dmass_Y * number_Y / mass_Y;
          }

          if (l_alternate_Z) {  // We move resulting collision to another species.
            if (params_Y.l_2m) {
              number_Y = qfields(k, params_Y.i_2m) / cf_Y;
            }

            const bool mw = true;
            dmass_X = -Eff * sweepout(n0_X, lam_X, mu_X, params_X, rho(k, ixy_inner), &mw) * number_Y;

            dmass_X = fmax2(dmass_X, -mass_X / dt);
            dnumber_X = dnumber_Y;
            dmass_Z = -1.0 * (dmass_X + dmass_Y);
            dnumber_Z = -1.0 * dnumber_X;
          }
        } else {  // both species have significant fall velocity
          if (params_Y.l_2m) {
            number_Y = qfields(k, params_Y.i_2m) / cf_Y;
          }

          n0_Y = distributions::dist_n0(k, params_Y.id);
          mu_Y = distributions::dist_mu(k, params_Y.id);
          lam_Y = distributions::dist_lambda(k, params_Y.id);

          const bool mw = true;
          dmass_Y = -Eff * binary_collection(n0_X, lam_X, mu_X, n0_Y, lam_Y, mu_Y, params_X, params_Y,
                                             rho(k, ixy_inner), &mw);
          dmass_Y = fmax2(dmass_Y, -mass_Y / dt);

          if (params_Y.l_2m) {
            dnumber_Y = -Eff * binary_collection(n0_X, lam_X, mu_X, n0_Y, lam_Y, mu_Y, params_X, params_Y,
                                                 rho(k, ixy_inner));
          }

          if (l_alternate_Z) {  // We move resulting collision to another species.
            dmass_X = -Eff * binary_collection(n0_Y, lam_Y, mu_Y, n0_X, lam_X, mu_X, params_Y, params_X,
                                               rho(k, ixy_inner), &mw);
            dmass_X = fmax2(dmass_X, -mass_X / dt);
            dnumber_X = dnumber_Y;
            dmass_Z = -1.0 * (dmass_X + dmass_Y);
            dnumber_Z = -1.0 * dnumber_X;
          }
        }

        // PRAGMATIC HACK - FIX ME (ALTHOUGH I QUITE LIKE IT)
        // If most of the collected particles are to be removed then remove all of them
        if (-dmass_Y * dt > 0.95 * mass_Y || (params_Y.l_2m && -dnumber_Y * dt > 0.95 * number_Y)) {
          dmass_Y = -mass_Y / dt;
          dnumber_Y = -number_Y / dt;
        }
        // If most of the collecting particles are to be removed then remove all of them
        if (l_alternate_Z &&
            (-dmass_X * dt > 0.95 * mass_X || (params_X.l_2m && -dnumber_X * dt > 0.95 * number_X))) {
          dmass_X = -mass_X / dt;
          dnumber_X = -number_X / dt;
          dmass_Z = -1.0 * (dmass_X + dmass_Y);
          dnumber_Z = -1.0 * dnumber_X;
        }

        if (!l_alternate_Z) {
          dmass_X = -dmass_Y;
          dnumber_X = 0.0;
          dnumber_Z = 0.0;
          dmass_Z = 0.0;
        }

        // convert back to grid mean, using mixed-phase overlap function
        if (((params_Y.id == cloud_params.id) || (params_X.id == cloud_params.id)) ||
            ((params_Y.id == rain_params.id) || (params_X.id == rain_params.id))) {
          overlap_cf = fmin2(1.0, fmax2(0.0, mpof * fmin2(cf_X, cf_Y) + fmax2(0.0, (1.0 - mpof) * (cf_X + cf_Y - 1.0))));
        } else {
          overlap_cf = fmin2(cf_Y, cf_X);
        }

        dmass_Y = dmass_Y * overlap_cf;
        dmass_X = dmass_X * overlap_cf;
        if (params_Y.l_2m) dnumber_Y = dnumber_Y * overlap_cf;
        if (params_X.l_2m) dnumber_X = dnumber_X * overlap_cf;
        if (l_alternate_Z) {
          dmass_Z = dmass_Z * overlap_cf;
          if (params_Z.l_2m) dnumber_Z = dnumber_Z * overlap_cf;
        }

        procs(params_Y.i_1m, iproc.id).column_data(k) = dmass_Y;
        if (params_Y.l_2m) {
          procs(params_Y.i_2m, iproc.id).column_data(k) = dnumber_Y;
        }

        procs(params_X.i_1m, iproc.id).column_data(k) = dmass_X;
        if (params_X.l_2m) {
          procs(params_X.i_2m, iproc.id).column_data(k) = dnumber_X;
        }

        if (l_alternate_Z) {
          procs(Zi_1m, iproc.id).column_data(k) = dmass_Z;
          if (l_Zi_2m) {
            procs(Zi_2m, iproc.id).column_data(k) = dnumber_Z;
          }
        }

        // Aerosol processing...
        if (l_process && l_aero) throw std::runtime_error("iacc: l_process (aerosol processing) not ported");
        (void)iaproc;
      }
    }
  }
}

}  // namespace lfric::physics::casim
