// Port of CASIM snow_autoconversion.f90.
#include "physics/casim/snow_autoconversion.hpp"

#include "physics/casim/distributions.hpp"
#include "physics/casim/mphys_constants.hpp"
#include "physics/casim/mphys_parameters.hpp"
#include "physics/casim/mphys_switches.hpp"
#include "physics/casim/passive_fields.hpp"
#include "physics/casim/process_routines.hpp"
#include "physics/casim/qsat_casim_func.hpp"
#include "physics/casim/thresholds.hpp"

namespace lfric::physics::casim {

// saut (snow_autoconversion.f90)
void saut(int ixy_inner, double dt, int nz, V1<lg> l_Tcold, V2<double> qfields, V2<process_rate> procs) {
  using mphys_switches::i_ni;
  using mphys_switches::i_ns;
  using mphys_switches::i_qi;
  using mphys_switches::i_qs;
  using mphys_switches::i_qv;
  using mphys_switches::i_th;
  using mphys_switches::l_harrington;
  using mphys_constants::Dv;
  using mphys_constants::fixed_ice_number;
  using mphys_constants::ka;
  using mphys_constants::Lv;
  using mphys_constants::pi;
  using mphys_constants::Rv;
  using mphys_parameters::DI2S;
  using mphys_parameters::DImax;
  using mphys_parameters::ice_params;
  using mphys_parameters::snow_params;
  using mphys_parameters::tau_saut;
  using passive_fields::exner;
  using passive_fields::pressure;
  using passive_fields::rho;
  using passive_fields::tdegk;
  using process_routines::i_saut;
  using thresholds::thresh_small;

  double dmass = uninit_value<double>(), dnumber = uninit_value<double>();
  double ice_lam = uninit_value<double>(), ice_mu = uninit_value<double>();
  double ice_mass = uninit_value<double>();
  double ice_number = uninit_value<double>();
  double th = uninit_value<double>();
  double qv = uninit_value<double>();
  double lami_min = uninit_value<double>(), AB = uninit_value<double>(), qis = uninit_value<double>();
  bool l_condition = false;

  for (int k = 1; k <= nz; ++k) {
    if (l_Tcold(k)) {
      ice_mass = qfields(k, i_qi);
      if (ice_params.l_2m) {
        ice_number = qfields(k, i_ni);
      } else {
        ice_number = fixed_ice_number;
      }

      if (ice_mass >= thresh_small(i_qi) && ice_number >= thresh_small(i_ni)) {
        ice_mu = distributions::dist_mu(k, ice_params.id);
        ice_lam = distributions::dist_lambda(k, ice_params.id);

        lami_min = (1.0 + ice_mu) / DImax;

        if (l_harrington) {
          qv = qfields(k, i_qv);
          th = qfields(k, i_th);
          qis = qisaturation(th * exner(k, ixy_inner), pressure(k, ixy_inner) / 100.0);
          l_condition = qv > qis;
        } else {
          l_condition = ice_lam < lami_min;  // LEM autconversion
        }

        if (l_condition) {
          if (l_harrington) {
            AB = 1.0 / (Lv * Lv / (Rv * ka * tdegk(k, ixy_inner) * tdegk(k, ixy_inner)) * rho(k, ixy_inner) +
                        1.0 / (Dv * qis));
            dnumber = 4.0 / DImax / ice_params.density * (qv - qis) * rho(k, ixy_inner) * ice_number *
                      std::exp(-ice_lam * DImax) * Dv / AB;
            dnumber = fmin2(dnumber, 0.9 * ice_number / dt);
            dmass = pi / 6.0 * ice_params.density * fipow(DImax, 3) * dnumber;
            dmass = fmin2(dmass, 0.7 * ice_mass / dt);
          } else {  // LEM version
            dmass = (frpow(lami_min / ice_lam, ice_params.d_x) - 1.0) * ice_mass / tau_saut;
            if (ice_mass < dmass * dt) {
              dmass = .5 * ice_mass / dt;
            }
            dmass = fmin2(dmass, .5 * ice_mass / dt);
            dnumber = dmass / (ice_params.c_x * frpow(DI2S, ice_params.d_x));
          }

          if (ice_number < dnumber * dt) {
            dnumber = dmass / ice_mass * ice_number;
          }

          if (dmass * dt > thresh_small(i_qs)) {
            procs(i_qi, i_saut.id).column_data(k) = -dmass;
            procs(i_qs, i_saut.id).column_data(k) = dmass;

            if (ice_params.l_2m) {
              procs(i_ni, i_saut.id).column_data(k) = -dnumber;
            }
            if (snow_params.l_2m) {
              procs(i_ns, i_saut.id).column_data(k) = dnumber;
            }
          }
        }
      }
    }
  }
}

}  // namespace lfric::physics::casim
