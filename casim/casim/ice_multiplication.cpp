// ice_multiplication (ice_multiplication.f90)
#include "physics/casim/ice_multiplication.hpp"

#include "physics/casim/casim_stph.hpp"
#include "physics/casim/mphys_constants.hpp"
#include "physics/casim/mphys_parameters.hpp"
#include "physics/casim/mphys_switches.hpp"
#include "physics/casim/passive_fields.hpp"
#include "physics/casim/process_routines.hpp"
#include "physics/casim/thresholds.hpp"

namespace lfric::physics::casim {

// hallet_mossop (ice_multiplication.f90)
void hallet_mossop(int ixy_inner, double dt, int nz, V2<double> cffields, V2<process_rate> procs) {
  using process_routines::i_gacw;
  using process_routines::i_ihal;
  using process_routines::i_sacw;
  using passive_fields::tdegc;
  using mphys_parameters::dN_hallet_mossop;
  using mphys_parameters::graupel_params;
  using mphys_parameters::ice_params;
  using mphys_parameters::M0_hallet_mossop;
  using mphys_parameters::snow_params;
  using thresholds::cfliq_small;
  using thresholds::thresh_small;
  using mphys_switches::i_cfg;
  using mphys_switches::i_cfl;
  using mphys_switches::i_cfs;
  using mphys_switches::l_prf_cfrac;
  using mphys_switches::mpof;
  using casim_stph::l_rp2_casim;
  using casim_stph::mpof_casim_rp;

  double gacw = uninit_value<double>(), sacw = uninit_value<double>();
  double dnumber_s = uninit_value<double>(), dnumber_g = uninit_value<double>();
  double dmass_s = uninit_value<double>(), dmass_g = uninit_value<double>();
  double Eff = uninit_value<double>();
  double cf_snow = uninit_value<double>(), cf_graupel = uninit_value<double>(), cf_liquid = uninit_value<double>();
  double overlap_cfsnow = uninit_value<double>(), overlap_cfgraupel = uninit_value<double>();
  process_name iproc;

  // Apply RP scheme
  if (l_rp2_casim) {
    mpof = mpof_casim_rp;
  }

  if (!ice_params.l_2m) {
    return;
  }

  for (int k = 1; k <= nz; ++k) {
    if (tdegc(k, ixy_inner) < 0.0) {
      if (l_prf_cfrac) {
        if (cffields(k, i_cfl) > cfliq_small) {
          cf_liquid = cffields(k, i_cfl);
        } else {
          cf_liquid = cfliq_small;
        }
        if (cffields(k, i_cfs) > cfliq_small) {
          cf_snow = cffields(k, i_cfs);
        } else {
          cf_snow = cfliq_small;
        }
        if (cffields(k, i_cfg) > cfliq_small) {
          cf_graupel = cffields(k, i_cfg);
        } else {
          cf_graupel = cfliq_small;
        }
      } else {
        cf_snow = 1.0;
        cf_graupel = 1.0;
        cf_liquid = 1.0;
      }

      // use mixed-phase overlap function
      overlap_cfsnow = fmin2(1.0, fmax2(0.0, mpof * fmin2(cf_liquid, cf_snow) +
                                                 fmax2(0.0, (1.0 - mpof) * ((cf_liquid + cf_snow) - 1.0))));
      overlap_cfgraupel = fmin2(1.0, fmax2(0.0, mpof * fmin2(cf_liquid, cf_graupel) +
                                                   fmax2(0.0, (1.0 - mpof) * ((cf_liquid + cf_graupel) - 1.0))));

      Eff = 1.0 - std::fabs(tdegc(k, ixy_inner) + 5.0) / 2.5;

      if (Eff > 0.0) {
        sacw = 0.0;
        gacw = 0.0;
        if (snow_params.i_1m > 0) sacw = procs(snow_params.i_1m, i_sacw.id).column_data(k) / overlap_cfsnow;
        if (graupel_params.i_1m > 0)
          gacw = procs(graupel_params.i_1m, i_gacw.id).column_data(k) / overlap_cfgraupel;

        if ((sacw * overlap_cfsnow + gacw * overlap_cfgraupel) * dt > thresh_small(snow_params.i_1m)) {
          iproc = i_ihal;

          dnumber_g = (dN_hallet_mossop * Eff) * gacw;
          dnumber_s = (dN_hallet_mossop * Eff) * sacw;

          dnumber_g = fmin2(dnumber_g, (0.5 * gacw) / M0_hallet_mossop);
          dnumber_s = fmin2(dnumber_s, (0.5 * sacw) / M0_hallet_mossop);

          dmass_g = (dnumber_g * M0_hallet_mossop) * overlap_cfgraupel;
          dmass_s = (dnumber_s * M0_hallet_mossop) * overlap_cfsnow;

          dnumber_g = dnumber_g * overlap_cfgraupel;
          dnumber_s = dnumber_s * overlap_cfsnow;

          // Sources for ice
          procs(ice_params.i_1m, iproc.id).column_data(k) = dmass_g + dmass_s;
          procs(ice_params.i_2m, iproc.id).column_data(k) = dnumber_g + dnumber_s;

          // Sinks for snow
          if (sacw > 0.0) {
            procs(snow_params.i_1m, iproc.id).column_data(k) = -dmass_s;
            procs(snow_params.i_2m, iproc.id).column_data(k) = 0.0;
          }

          // Sinks for graupel
          if (gacw > 0.0) {
            procs(graupel_params.i_1m, iproc.id).column_data(k) = -dmass_g;
            procs(graupel_params.i_2m, iproc.id).column_data(k) = 0.0;
          }
        }
      }
    }
  }
}

// droplet_shattering (ice_multiplication.f90)
void droplet_shattering(int ixy_inner, double dt, int nz, V2<double> cffields, V2<double> qfields,
                        V2<process_rate> procs) {
  using process_routines::i_homr;
  using process_routines::i_idps;
  using passive_fields::tdegc;
  using passive_fields::tdegk;
  using mphys_parameters::dN_droplet_shatter;
  using mphys_parameters::graupel_params;
  using mphys_parameters::ice_params;
  using mphys_parameters::M0_hallet_mossop;
  using mphys_parameters::P_droplet_shatter;
  using thresholds::cfliq_small;
  using thresholds::thresh_small;
  using mphys_switches::i_cfg;
  using mphys_switches::i_ng;
  using mphys_switches::i_qg;
  using mphys_switches::l_prf_cfrac;
  using mphys_constants::pi;

  double homr_mass = uninit_value<double>(), homr_number = uninit_value<double>();
  double dnumber_i = uninit_value<double>(), dnumber_g = uninit_value<double>();
  double dmass_i = uninit_value<double>(), dmass_g = uninit_value<double>();
  double prob_DS = uninit_value<double>();
  double cf_graupel = uninit_value<double>(), graupel_mass = uninit_value<double>(),
         graupel_number = uninit_value<double>();
  process_name iproc;

  if (!ice_params.l_2m) {
    return;
  }

  for (int k = 1; k <= nz; ++k) {
    if (tdegc(k, ixy_inner) < 0.0) {
      if (l_prf_cfrac) {
        if (cffields(k, i_cfg) > cfliq_small) {
          cf_graupel = cffields(k, i_cfg);
        } else {
          cf_graupel = cfliq_small;
        }
      } else {
        cf_graupel = 1.0;
      }

      // Shattering Probability (Sullivan 2018)
      prob_DS = (P_droplet_shatter / 0.13298) * (1.0 / (std::sqrt(2.0 * pi) * 3.0)) *
                std::exp((-fipow(tdegk(k, ixy_inner) - 258.0, 2)) / 18.0);

      if (prob_DS > 0.0) {
        homr_mass = 0.0;
        homr_number = 0.0;

        graupel_mass = qfields(k, i_qg);
        graupel_number = qfields(k, i_ng);

        if (graupel_params.i_1m > 0)
          homr_mass = procs(graupel_params.i_1m, i_homr.id).column_data(k) / cf_graupel;

        if (graupel_params.i_2m > 0)
          homr_number = procs(graupel_params.i_2m, i_homr.id).column_data(k) / cf_graupel;

        if ((homr_mass * cf_graupel) * dt > thresh_small(graupel_params.i_1m) &&
            (homr_number * cf_graupel) * dt > thresh_small(graupel_params.i_2m)) {
          dnumber_i = (1.0 + prob_DS * dN_droplet_shatter) * homr_number;
          // No more than 50% of the graupels created from the frozen raindrops
          dmass_i = fmin2(dnumber_i * M0_hallet_mossop, 0.5 * homr_mass);

          dnumber_i = dnumber_i * cf_graupel;
          dmass_i = dmass_i * cf_graupel;

          dmass_g = -dmass_i;
          dnumber_g = (dmass_g * graupel_number) / graupel_mass;

          if (homr_mass > 0.0) {
            iproc = i_idps;
            // Sources for ice
            procs(ice_params.i_1m, iproc.id).column_data(k) = dmass_i;
            procs(ice_params.i_2m, iproc.id).column_data(k) = dnumber_i;

            // Sinks for graupel
            procs(graupel_params.i_1m, iproc.id).column_data(k) = dmass_g;
            procs(graupel_params.i_2m, iproc.id).column_data(k) = dnumber_g;
          }
        }
      }
    }
  }
}

// ice_collision (ice_multiplication.f90)
void ice_collision(int ixy_inner, double dt, int nz, V2<double> cffields, V2<process_rate> procs) {
  using process_routines::i_gaci;
  using process_routines::i_gacs;
  using process_routines::i_iics;
  using passive_fields::tdegc;
  using passive_fields::tdegk;
  using mphys_parameters::coef_ice_breakup;
  using mphys_parameters::ice_params;
  using mphys_parameters::snow_params;
  using mphys_parameters::graupel_params;
  using thresholds::cfliq_small;
  using thresholds::thresh_small;
  using mphys_switches::i_cfg;
  using mphys_switches::i_cfi;
  using mphys_switches::i_cfs;
  using mphys_switches::l_prf_cfrac;

  double gaci = uninit_value<double>(), gacs = uninit_value<double>();
  double dnumber_i = uninit_value<double>(), dnumber_s = uninit_value<double>();
  double BR_fragments = uninit_value<double>();
  double cf_snow = uninit_value<double>(), cf_graupel = uninit_value<double>(), cf_ice = uninit_value<double>();
  double overlap_cfsg = uninit_value<double>(), overlap_cfig = uninit_value<double>();
  process_name iproc;

  if (!ice_params.l_2m) {
    return;
  }

  for (int k = 1; k <= nz; ++k) {
    if (tdegc(k, ixy_inner) < 0.0) {
      if (l_prf_cfrac) {
        if (cffields(k, i_cfs) > cfliq_small) {
          cf_snow = cffields(k, i_cfs);
        } else {
          cf_snow = cfliq_small;
        }
        if (cffields(k, i_cfg) > cfliq_small) {
          cf_graupel = cffields(k, i_cfg);
        } else {
          cf_graupel = cfliq_small;
        }
        if (cffields(k, i_cfi) > cfliq_small) {
          cf_ice = cffields(k, i_cfi);
        } else {
          cf_ice = cfliq_small;
        }
      } else {
        cf_snow = 1.0;
        cf_graupel = 1.0;
        cf_ice = 1.0;
      }

      overlap_cfsg = fmin2(cf_snow, cf_graupel);
      overlap_cfig = fmin2(cf_ice, cf_graupel);

      // Number of fragments generated based on Takahashi et al. (1995)
      BR_fragments = (coef_ice_breakup * frpow(tdegk(k, ixy_inner) - 252.0, 1.2)) *
                     std::exp(-(tdegk(k, ixy_inner) - 252.0) / 5.0);

      if (BR_fragments > 0.0) {
        gacs = 0.0;
        gaci = 0.0;

        if (snow_params.i_2m > 0)
          gacs = -procs(snow_params.i_2m, i_gacs.id).column_data(k) / overlap_cfsg;
        if (graupel_params.i_2m > 0)
          gaci = -procs(ice_params.i_2m, i_gaci.id).column_data(k) / overlap_cfig;

        if ((gacs * cf_snow) * dt > thresh_small(snow_params.i_2m)) {
          iproc = i_iics;

          dnumber_s = (BR_fragments * gacs) * overlap_cfsg;
          // Sources for snow
          procs(snow_params.i_2m, iproc.id).column_data(k) = dnumber_s;
        }

        if ((gaci * cf_ice) * dt > thresh_small(ice_params.i_2m)) {
          iproc = i_iics;

          dnumber_i = (BR_fragments * gaci) * overlap_cfig;
          // Sources for ice
          procs(ice_params.i_2m, iproc.id).column_data(k) = dnumber_i;
        }
      }
    }
  }
}

}  // namespace lfric::physics::casim
