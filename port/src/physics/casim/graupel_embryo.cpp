// Port of CASIM graupel_embryo.f90.
#include "physics/casim/graupel_embryo.hpp"

#include "physics/casim/casim_stph.hpp"
#include "physics/casim/distributions.hpp"
#include "physics/casim/mphys_constants.hpp"
#include "physics/casim/mphys_parameters.hpp"
#include "physics/casim/mphys_switches.hpp"
#include "physics/casim/passive_fields.hpp"
#include "physics/casim/process_routines.hpp"
#include "physics/casim/special.hpp"
#include "physics/casim/thresholds.hpp"

namespace lfric::physics::casim {

// graupel_embryos (graupel_embryo.f90)
void graupel_embryos(int ixy_inner, double dt, int nz, V1<lg> l_Tcold, V2<double> qfields, V2<double> cffields,
                     V2<process_rate> procs) {
  using casim_stph::l_rp2_casim;
  using mphys_constants::pi;
  using mphys_constants::rho0;
  using mphys_parameters::cloud_params;
  using mphys_parameters::graupel_params;
  using mphys_parameters::snow_params;
  using mphys_switches::i_cfl;
  using mphys_switches::i_cfs;
  using mphys_switches::l_prf_cfrac;
  using mphys_switches::mpof;
  using passive_fields::rho;
  using process_routines::i_sacw;
  using thresholds::cfliq_small;
  using thresholds::thresh_sig;

  double cloud_mass = uninit_value<double>(), snow_mass = uninit_value<double>();
  double snow_number = uninit_value<double>();
  double dmass = uninit_value<double>(), dnumber = uninit_value<double>();
  double snow_n0 = uninit_value<double>(), snow_lam = uninit_value<double>(), snow_mu = uninit_value<double>();
  double dnembryo = uninit_value<double>();
  const double embryo_mass = 1.6e-10;  // mass(kg) of a new graupel embryo
  double pgsacw = uninit_value<double>();
  double Eff = uninit_value<double>();
  const double alpha = 4.0;  // Reisner 1998, Ikawa+Saito 1991
  double rhogms = uninit_value<double>();
  double Garg = uninit_value<double>();
  int pid = uninit_value<int>();
  double cf_snow = uninit_value<double>(), cf_liquid = uninit_value<double>(), overlap_cf = uninit_value<double>();

  // Apply RP scheme
  if (l_rp2_casim) throw std::runtime_error("graupel_embryos: l_rp2_casim not ported");

  for (int k = 1; k <= nz; ++k) {
    if (l_Tcold(k)) {
      if (l_prf_cfrac) {
        if (cffields(k, i_cfs) > cfliq_small) {
          cf_snow = cffields(k, i_cfs);
        } else {
          cf_snow = cfliq_small;
        }
        if (cffields(k, i_cfl) > cfliq_small) {
          cf_liquid = cffields(k, i_cfl);
        } else {
          cf_liquid = cfliq_small;
        }
      } else {
        cf_snow = 1.0;
        cf_liquid = 1.0;
      }

      snow_mass = qfields(k, snow_params.i_1m) / cf_snow;
      cloud_mass = qfields(k, cloud_params.i_1m) / cf_liquid;

      if (snow_mass * cf_snow > thresh_sig(snow_params.i_1m) &&
          cloud_mass * cf_liquid > thresh_sig(cloud_params.i_1m)) {
        if (snow_params.l_2m) snow_number = qfields(k, snow_params.i_2m) / cf_snow;

        snow_n0 = distributions::dist_n0(k, snow_params.id);
        snow_mu = distributions::dist_mu(k, snow_params.id);
        snow_lam = distributions::dist_lambda(k, snow_params.id);
        // convert to reisner N0, based on Reisner et al, QJMRS, 1998
        snow_n0 = snow_n0 * (frpow(snow_lam, snow_mu + 1.0)) / (gammafunc(1.0 + snow_mu));

        Eff = 0.5;
        rhogms = graupel_params.density - snow_params.density;

        Garg = 2.0 + 2 * snow_params.b_x + snow_mu;
        pgsacw = (0.75 * alpha * dt * pi / rhogms) * Eff * Eff * rho(k, ixy_inner) * rho(k, ixy_inner) * cloud_mass *
                 cloud_mass * snow_params.a_x * snow_params.a_x * snow_n0 * gammafunc(Garg) *
                 frpow(2 * snow_params.f_x + 2 * snow_lam, -Garg) *
                 frpow(rho0 / rho(k, ixy_inner), 2 * snow_params.g_x);  // in-graupel rate

        dnembryo = fmax2(snow_params.density * pgsacw / rhogms / embryo_mass / rho(k, ixy_inner), 0.0);
        dnumber = fmin2(dnembryo, 0.95 * snow_number / dt);

        // use mixed-phase overlap function
        overlap_cf = fmin2(1.0, fmax2(0.0, mpof * fmin2(cf_snow, cf_liquid) +
                                               fmax2(0.0, (1.0 - mpof) * (cf_snow + cf_liquid - 1.0))));

        pid = i_sacw.id;
        pgsacw = pgsacw * overlap_cf;  // convert back to grid box mean
        dmass = procs(snow_params.i_1m, pid).column_data(k) - pgsacw;  // grid box mean
        dnumber = dnumber * overlap_cf;  // convert back to grid box mean

        procs(snow_params.i_1m, pid).column_data(k) = dmass;
        procs(graupel_params.i_1m, pid).column_data(k) = pgsacw;
        if (graupel_params.l_2m) {
          procs(graupel_params.i_2m, pid).column_data(k) = dnumber;
        }
        if (snow_params.l_2m) {
          procs(snow_params.i_2m, pid).column_data(k) = -dnumber;
        }
      }
    }
  }
}

}  // namespace lfric::physics::casim
