// Port of CASIM accretion.f90 (module accretion).
#include "physics/casim/accretion.hpp"

#include "physics/casim/casim_stph.hpp"
#include "physics/casim/mphys_constants.hpp"
#include "physics/casim/mphys_switches.hpp"
#include "physics/casim/passive_fields.hpp"
#include "physics/casim/process_routines.hpp"
#include "physics/casim/thresholds.hpp"

namespace lfric::physics::casim {

// racw (accretion.f90)
void racw(int ixy_inner, double dt, V2<double> qfields, V2<double> cffields, V2<double> aerofields,
          V2<process_rate> procs, const hydro_params& params, V2<process_rate> aerosol_procs) {
  (void)dt;
  (void)ixy_inner;
  (void)aerofields;
  (void)params;
  (void)aerosol_procs;
  using mphys_switches::i_ql; using mphys_switches::i_qr; using mphys_switches::i_nl; using mphys_switches::l_2mc;
  using mphys_switches::l_aacc; using mphys_switches::l_process; using mphys_switches::l_preventsmall;
  using mphys_switches::l_prf_cfrac; using mphys_switches::i_cfl; using mphys_switches::i_cfr;
  using mphys_switches::l_kk00;
  using mphys_constants::fixed_cloud_number;
  using process_routines::i_pracw;
  using thresholds::ql_small; using thresholds::qr_small; using thresholds::cfliq_small;
  using casim_stph::l_rp2_casim; using casim_stph::fixed_cloud_number_rp;
  using passive_fields::rho;
  (void)rho;

  double dmass = uninit_value<double>(), dnumber = uninit_value<double>();
  double cloud_mass = uninit_value<double>();
  double cloud_number = uninit_value<double>();
  double rain_mass = uninit_value<double>();
  double cf_liquid = uninit_value<double>(), cf_rain = uninit_value<double>();
  constexpr bool l_kk_acw = true;  // saved local initialised to .true., never changed

  // Apply RP scheme
  if (l_rp2_casim) {
    fixed_cloud_number = fixed_cloud_number_rp;
  }

  for (int k = 1; k <= qfields.n1; ++k) {
    if (l_prf_cfrac) {
      if (cffields(k, i_cfl) > cfliq_small) {
        cf_liquid = cffields(k, i_cfl);
      } else {
        cf_liquid = cfliq_small;
      }
      if (cffields(k, i_cfr) > cfliq_small) {
        cf_rain = cffields(k, i_cfr);
      } else {
        cf_rain = cfliq_small;
      }
    } else {
      cf_liquid = 1.0;
      cf_rain = 1.0;
    }

    cloud_mass = qfields(k, i_ql) / cf_liquid;
    rain_mass = qfields(k, i_qr) / cf_rain;

    if (l_2mc) {
      cloud_number = qfields(k, i_nl) / cf_liquid;
    } else {
      cloud_number = fixed_cloud_number / cf_liquid;  // check that fixed_cloud_number is grid mean
    }

    if (cloud_mass * cf_liquid > ql_small && rain_mass * cf_rain > qr_small) {
      if (l_kk_acw) {
        if (l_kk00) {
          // KK accretion parametrisation but limit to 90% of cloud mass removal
          dmass = fmin2(0.9 * cloud_mass, 67.0 * frpow(cloud_mass * rain_mass, 1.15));
        } else {
          // Kogan(2013) accretion parametrisation, limited to 90% of cloud mass removal
          dmass = fmin2(0.9 * cloud_mass, 8.53 * (frpow(cloud_mass, 1.05)) * frpow(rain_mass, 0.98));
        }
      } else {
        throw std::runtime_error("racw: sweepout accretion (l_kk_acw = .false.) not ported (unreachable)");
      }

      if (l_preventsmall && dmass < qr_small) dmass = 0.0;
      if (l_2mc) dnumber = dmass / (cloud_mass / cloud_number);

      if (l_prf_cfrac) {
        // convert back to grid mean
        dmass = dmass * fmin2(cf_liquid, cf_rain);
        dnumber = dnumber * fmin2(cf_liquid, cf_rain);
        cloud_mass = cloud_mass * cf_liquid;
      }

      procs(i_ql, i_pracw.id).column_data(k) = -dmass;
      procs(i_qr, i_pracw.id).column_data(k) = dmass;
      if (l_2mc) {
        procs(i_nl, i_pracw.id).column_data(k) = -dnumber;
      }
    }
  }

  if (l_aacc && l_process) {
    throw std::runtime_error("racw: aerosol accretion (l_aacc .and. l_process) not ported");
  }
}

}  // namespace lfric::physics::casim
