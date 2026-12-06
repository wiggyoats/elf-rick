// Port of CASIM autoconversion.f90 (module autoconversion).
#include "physics/casim/autoconversion.hpp"

#include "physics/casim/casim_stph.hpp"
#include "physics/casim/mphys_constants.hpp"
#include "physics/casim/mphys_parameters.hpp"
#include "physics/casim/mphys_switches.hpp"
#include "physics/casim/passive_fields.hpp"
#include "physics/casim/process_routines.hpp"
#include "physics/casim/thresholds.hpp"

namespace lfric::physics::casim {

// raut (autoconversion.f90)
void raut(int ixy_inner, double dt, V2<double> qfields, V2<double> cffields, V2<double> aerofields,
          V2<process_rate> procs, V2<process_rate> aerosol_procs) {
  (void)aerofields;
  (void)aerosol_procs;
  using mphys_switches::i_ql; using mphys_switches::i_qr; using mphys_switches::i_nl; using mphys_switches::i_nr;
  using mphys_switches::l_2mc; using mphys_switches::l_2mr; using mphys_switches::l_aaut;
  using mphys_switches::l_process; using mphys_switches::l_separate_rain;
  using mphys_switches::l_preventsmall; using mphys_switches::l_prf_cfrac; using mphys_switches::i_cfl;
  using mphys_switches::l_kk00;
  using mphys_parameters::cloud_params; using mphys_parameters::rain_params;
  using mphys_constants::fixed_cloud_number;
  using process_routines::i_praut;
  using thresholds::ql_small; using thresholds::nl_small; using thresholds::qr_small; using thresholds::cfliq_small;
  using casim_stph::l_rp2_casim; using casim_stph::fixed_cloud_number_rp;
  using passive_fields::rho;

  double dmass = uninit_value<double>(), dnumber1 = uninit_value<double>(), dnumber2 = uninit_value<double>();
  double cloud_mass = uninit_value<double>();
  double cloud_number = uninit_value<double>();
  double mu_qc = uninit_value<double>();
  double cf_liquid = uninit_value<double>();

  // Apply RP scheme
  if (l_rp2_casim) {
    fixed_cloud_number = fixed_cloud_number_rp;
  }

  for (int k = 1; k <= qfields.n1; ++k) {
    if (l_prf_cfrac) {
      if (cffields(k, i_cfl) > cfliq_small) {  // only doing liquid cloud fraction at the moment
        cf_liquid = cffields(k, i_cfl);
      } else {
        cf_liquid = cfliq_small;  // nonzero value
      }
    } else {
      cf_liquid = 1.0;
    }

    cloud_mass = qfields(k, i_ql) / cf_liquid;

    if (l_2mc) {
      cloud_number = qfields(k, i_nl) / cf_liquid;
    } else {
      cloud_number = fixed_cloud_number;
    }

    if (cloud_mass * cf_liquid > ql_small && cloud_number * cf_liquid > nl_small) {
      if (l_kk00) {
        dmass = 1350. * frpow(cloud_mass, 2.47) * frpow(cloud_number / 1.e6 * rho(k, ixy_inner), -1.79);
      } else {
        // new method, k13 scheme
        dmass = 7.98e10 * frpow(cloud_mass, 4.22) * frpow(cloud_number / 1.e6 * rho(k, ixy_inner), -3.01);
      }

      dmass = fmin2(.25 * cloud_mass / dt, dmass);
      if (l_preventsmall && dmass < qr_small) dmass = 0.0;
      if (l_2mc) dnumber1 = dmass / (cloud_mass / cloud_number);
      mu_qc = fmin2(15.0, (1000.0E6 / cloud_number + 2.0));
      // (50.0E-6)**3 is folded by gfortran with a correctly rounded power: 0x1.19799812dea12p-43
      if (l_2mr) dnumber2 = dmass / (rain_params.c_x * (mu_qc / 3.0) * 0x1.19799812dea12p-43);

      // rain number produced can not exceed the cloud number removed
      if (dnumber2 > dnumber1) {
        dnumber2 = dnumber1;
      }

      // convert back to grid mean
      dmass = dmass * cf_liquid;
      dnumber1 = dnumber1 * cf_liquid;
      dnumber2 = dnumber2 * cf_liquid;
      cloud_mass = cloud_mass * cf_liquid;  // for aerosol processing below

      procs(i_ql, i_praut.id).column_data(k) = -dmass;
      procs(i_qr, i_praut.id).column_data(k) = dmass;

      if (cloud_params.l_2m) {
        procs(i_nl, i_praut.id).column_data(k) = -dnumber1;
      }
      if (rain_params.l_2m) {
        procs(i_nr, i_praut.id).column_data(k) = dnumber2;
      }

      if (l_separate_rain) {
        if (l_aaut && l_process) {
          throw std::runtime_error("raut: aerosol autoconversion (l_aaut .and. l_process) not ported");
        }
      }
    }
  }
}

}  // namespace lfric::physics::casim
