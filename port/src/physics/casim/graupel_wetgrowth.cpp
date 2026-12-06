// Port of CASIM graupel_wetgrowth.f90.
#include "physics/casim/graupel_wetgrowth.hpp"

#include "physics/casim/distributions.hpp"
#include "physics/casim/mphys_constants.hpp"
#include "physics/casim/mphys_parameters.hpp"
#include "physics/casim/mphys_switches.hpp"
#include "physics/casim/passive_fields.hpp"
#include "physics/casim/process_routines.hpp"
#include "physics/casim/thresholds.hpp"
#include "physics/casim/ventfac.hpp"

namespace lfric::physics::casim {

// wetgrowth (graupel_wetgrowth.f90)
void wetgrowth(int ixy_inner, int nz, V1<lg> l_Tcold, V2<double> qfields, V2<double> cffields, V2<process_rate> procs,
               V1<lg> l_sigevap) {
  using mphys_constants::Cice;
  using mphys_constants::Cwater;
  using mphys_constants::Dv;
  using mphys_constants::ka;
  using mphys_constants::Lf;
  using mphys_constants::Lv;
  using mphys_parameters::DR_melt;
  using mphys_parameters::graupel_params;
  using mphys_parameters::ice_params;
  using mphys_parameters::rain_params;
  using mphys_parameters::snow_params;
  using mphys_parameters::T_hom_freeze;
  using mphys_switches::i_cfg;
  using mphys_switches::i_qv;
  using mphys_switches::l_gamma_online;
  using mphys_switches::l_kfsm;
  using mphys_switches::l_prf_cfrac;
  using passive_fields::qws0;
  using passive_fields::rho;
  using passive_fields::tdegc;
  using process_routines::i_gacr;
  using process_routines::i_gaci;
  using process_routines::i_gacs;
  using process_routines::i_gacw;
  using process_routines::i_gshd;
  using thresholds::cfliq_small;
  using thresholds::thresh_small;

  process_name iproc;  // processes selected depending on which species we're modifying

  double qv = uninit_value<double>();
  double dmass = uninit_value<double>(), dnumber = uninit_value<double>();
  double mass = uninit_value<double>();

  double n0 = uninit_value<double>(), lam = uninit_value<double>(), mu = uninit_value<double>(),
         V_x = uninit_value<double>();
  double pgacw = uninit_value<double>(), pgacr = uninit_value<double>(), pgaci = uninit_value<double>(),
         pgacs = uninit_value<double>();
  double Eff = uninit_value<double>(), sdryfac = uninit_value<double>(), idryfac = uninit_value<double>();
  double pgaci_dry = uninit_value<double>(), pgacs_dry = uninit_value<double>(), pgdry = uninit_value<double>();
  double pgwet = uninit_value<double>();    // Amount of liquid that graupel can freeze withouth shedding
  double pgacsum = uninit_value<double>();  // Sum of all graupel accretion terms
  double cf_graupel = uninit_value<double>();

  for (int k = 1; k <= nz; ++k) {
    if (!l_sigevap(k) && l_Tcold(k)) {
      if (l_prf_cfrac) {
        if (cffields(k, i_cfg) > cfliq_small) {
          cf_graupel = cffields(k, i_cfg);
        } else {
          cf_graupel = cfliq_small;
        }
      } else {
        cf_graupel = 1.0;
      }

      mass = qfields(k, graupel_params.i_1m) / cf_graupel;

      if (mass > thresh_small(graupel_params.i_1m)) {
        pgacw = procs(graupel_params.i_1m, i_gacw.id).column_data(k) / cf_graupel;  // convert to ingraupel rates
        pgacr = procs(graupel_params.i_1m, i_gacr.id).column_data(k) / cf_graupel;
        pgaci = procs(graupel_params.i_1m, i_gaci.id).column_data(k) / cf_graupel;

        if (l_kfsm) {
          pgacs = 0.0;  // Single ice prognostics. No process gacs.
        } else {
          pgacs = procs(graupel_params.i_1m, i_gacs.id).column_data(k) / cf_graupel;
        }

        // Factors for converting wet collection efficiencies to dry ones
        Eff = 0.001;
        sdryfac = 1.0;  // min(1.0_wp, 0.2*exp(0.08*tdegc(k))/Eff)
        Eff = 0.001;
        idryfac = 1.0;  // min(1.0_wp, 0.2*exp(0.08*tdegc(k))/Eff)

        pgaci_dry = idryfac * pgaci;
        pgacs_dry = sdryfac * pgacs;

        pgdry = pgacw + pgacr + pgaci_dry + pgacs_dry;

        pgacsum = pgacw + pgacr + pgaci + pgacs;

        if (pgacsum > thresh_small(graupel_params.i_1m)) {
          qv = qfields(k, i_qv);
          mass = qfields(k, graupel_params.i_1m) / cf_graupel;

          n0 = distributions::dist_n0(k, graupel_params.id);
          mu = distributions::dist_mu(k, graupel_params.id);
          lam = distributions::dist_lambda(k, graupel_params.id);

          if (l_gamma_online) {
            ventilation_3m(ixy_inner, k, V_x, n0, lam, mu, graupel_params);
          } else {
            ventilation_1m_2m(ixy_inner, k, V_x, n0, lam, mu, graupel_params);
          }

          pgwet = frpow(910.0 / graupel_params.density, 0.625) *
                  (Lv * Dv * (qws0(k, ixy_inner) - qv) - ka * tdegc(k, ixy_inner) / rho(k, ixy_inner)) /
                  (Lf + Cwater * tdegc(k, ixy_inner)) * V_x * cf_graupel;  // grid mean
          pgwet = pgwet + (pgaci + pgacs) * (1.0 - Cice * tdegc(k, ixy_inner) / (Lf + Cwater * tdegc(k, ixy_inner)));

          if (pgdry < pgwet || tdegc(k, ixy_inner) < T_hom_freeze) {  // Dry growth, so use recalculated gaci, gacs
            if (pgaci + pgacs > 0.0) {
              if (!l_kfsm) {
                dmass = pgacs_dry * cf_graupel;  // convert back to gridbox mean
                procs(graupel_params.i_1m, i_gacs.id).column_data(k) = dmass;
                procs(snow_params.i_1m, i_gacs.id).column_data(k) = -dmass;
                if (snow_params.l_2m) {
                  dnumber = procs(snow_params.i_2m, i_gacs.id).column_data(k) * sdryfac;
                  procs(snow_params.i_2m, i_gacs.id).column_data(k) = dnumber;
                }
              }

              dmass = pgaci_dry * cf_graupel;  // convert back to gridbox mean
              procs(graupel_params.i_1m, i_gaci.id).column_data(k) = dmass;
              procs(ice_params.i_1m, i_gaci.id).column_data(k) = -dmass;
              if (ice_params.l_2m) {
                dnumber = procs(ice_params.i_2m, i_gaci.id).column_data(k) * idryfac;
                procs(ice_params.i_2m, i_gaci.id).column_data(k) = dnumber;
              }
            }
          } else {  // Wet growth mode so recalculate gacr, gshd
            if (std::fabs(procs(graupel_params.i_1m, i_gacr.id).column_data(k)) > thresh_small(graupel_params.i_1m)) {
              dmass = (pgacr + pgwet - pgacsum) * cf_graupel;  // convert back to gridbox mean
              if (dmass > 0.0) {
                procs(graupel_params.i_1m, i_gacr.id).column_data(k) = dmass;
                procs(rain_params.i_1m, i_gacr.id).column_data(k) = -dmass;
              } else {
                iproc = i_gshd;
                dmass = fmin2(pgacw * cf_graupel, -1.0 * dmass);
                procs(rain_params.i_1m, iproc.id).column_data(k) = dmass;
                if (rain_params.l_2m) {
                  dnumber = dmass / (rain_params.c_x * fipow(DR_melt, 3));
                  procs(rain_params.i_2m, iproc.id).column_data(k) = dnumber;
                }
              }
            }
          }
        }
      }
    }
  }
  (void)mass;
  (void)Eff;
}

}  // namespace lfric::physics::casim
