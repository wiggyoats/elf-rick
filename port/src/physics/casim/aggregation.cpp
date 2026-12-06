// Port of CASIM aggregation.f90 (module aggregation).
#include "physics/casim/aggregation.hpp"

#include "physics/casim/distributions.hpp"
#include "physics/casim/gauss_4A_func.hpp"
#include "physics/casim/mphys_constants.hpp"
#include "physics/casim/mphys_switches.hpp"
#include "physics/casim/passive_fields.hpp"
#include "physics/casim/process_routines.hpp"
#include "physics/casim/special.hpp"
#include "physics/casim/thresholds.hpp"

namespace lfric::physics::casim {

// racr (aggregation.f90)
void racr(int ixy_inner, double dt, V2<double> qfields, V2<process_rate> procs) {
  using mphys_switches::i_qr; using mphys_switches::i_nr; using mphys_switches::l_2mr;
  using process_routines::i_pracr;
  using mphys_parameters::d_r;
  using mphys_constants::rhow;
  using thresholds::qr_small; using thresholds::nr_small;
  using special::pi;
  using passive_fields::rho;

  double dnumber = uninit_value<double>(), Dr = uninit_value<double>(), Eff = uninit_value<double>();
  double rain_mass = uninit_value<double>();
  double rain_number = uninit_value<double>();
  constexpr bool l_beheng = true;  // saved local initialised to .true.

  dnumber = 0.0;
  if (l_2mr) {
    for (int k = 1; k <= qfields.n1; ++k) {
      rain_mass = qfields(k, i_qr);
      rain_number = qfields(k, i_nr);

      if (rain_mass > qr_small && rain_number > nr_small) {
        if (l_beheng) {
          Dr = (.75 / pi) * frpow(rain_mass / rain_number / rhow, 1.0 / d_r);
          if (Dr < 600.0e-6) {
            // Modified from original
            Eff = .5;
          } else {
            Eff = 0.0;
          }
          // Beheng 1994 (equ 10); multiplied by rho to convert cgs to SI
          dnumber = Eff * 8.0 * rain_number * rain_mass * rho(k, ixy_inner);  // #/kg/s
          // CFL limitation
          dnumber = rain_number * fmin2(dnumber * dt / rain_number, 0.5) / dt;
        }
        procs(i_nr, i_pracr.id).column_data(k) = -dnumber;
      }
    }
  }
}

// ice_aggregation (aggregation.f90)
void ice_aggregation(int ixy_inner, double dt, int nz, V1<lg> l_Tcold, const hydro_params& params,
                     V2<double> qfields, V2<process_rate> procs) {
  using mphys_switches::i_ns;
  using process_routines::i_iagg; using process_routines::i_sagg; using process_routines::i_gagg;
  using mphys_constants::rho0;
  using thresholds::thresh_small;
  using special::pi;
  using passive_fields::rho; using passive_fields::tdegc;

  process_name iproc;  // processes selected depending on which species we're modifying
  double dnumber = uninit_value<double>();
  double Eff = uninit_value<double>();  // collection efficiencies
  double mass = uninit_value<double>(), gaussterm = uninit_value<double>();
  double n0 = uninit_value<double>(), lam = uninit_value<double>(), mu = uninit_value<double>();

  for (int k = 1; k <= nz; ++k) {
    if (l_Tcold(k)) {
      Eff = fmin2(1.0, 0.2 * std::exp(0.08 * tdegc(k, ixy_inner)));
      switch (params.id) {
        case 3:  // ice
          iproc = i_iagg;
          break;
        case 4:  // snow
          iproc = i_sagg;
          Eff = fmin2(1.0, 0.1 * std::exp(0.08 * tdegc(k, ixy_inner)));
          break;
        case 5:  // graupel
          iproc = i_gagg;
          break;
        default:
          break;
      }

      mass = qfields(k, params.i_1m);

      if (mass > thresh_small(params.i_1m) && params.l_2m) {  // if no significant ice, we don't bother
        n0 = distributions::dist_n0(k, params.id);
        mu = distributions::dist_mu(k, params.id);
        lam = distributions::dist_lambda(k, params.id);

        n0 = n0 * (frpow(lam, mu + 1.0)) / (gammafunc(1.0 + mu));

        if (params.l_3m) {
          gaussfunclookup_2d(params.id, gaussterm, mu, params.b_x);
        } else {
          gaussfunclookup(params.id, gaussterm);
        }

        dnumber = -1.0 * gaussterm * pi * 0.125 * frpow(rho0 / rho(k, ixy_inner), params.g_x) * params.a_x * n0 * n0 *
                  Eff * frpow(lam, -(4.0 + 2.0 * mu + params.b_x));

        dnumber = -1.0 * qfields(k, i_ns) * fmin2(-dnumber * dt / qfields(k, i_ns), 0.5) / dt;

        procs(params.i_2m, iproc.id).column_data(k) = dnumber;
      }
    }
  }
}

}  // namespace lfric::physics::casim
