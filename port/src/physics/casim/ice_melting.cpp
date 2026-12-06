// ice_melting (ice_melting.f90)
#include "physics/casim/ice_melting.hpp"

#include "physics/casim/distributions.hpp"
#include "physics/casim/mphys_constants.hpp"
#include "physics/casim/mphys_parameters.hpp"
#include "physics/casim/mphys_switches.hpp"
#include "physics/casim/passive_fields.hpp"
#include "physics/casim/process_routines.hpp"
#include "physics/casim/thresholds.hpp"
#include "physics/casim/ventfac.hpp"

namespace lfric::physics::casim {

// melting (ice_melting.f90): rate of melting of ice species
void melting(int ixy_inner, double dt, int nz, const hydro_params& params, V2<double> qfields, V2<double> cffields,
             V2<process_rate> procs, V1<lg> l_sigevap, V1<aerosol_active> aeroice, V1<aerosol_active> dustact,
             V2<process_rate> aerosol_procs) {
  using process_routines::i_dgmlt;
  using process_routines::i_dimlt;
  using process_routines::i_dsmlt;
  using process_routines::i_gacr;
  using process_routines::i_gacw;
  using process_routines::i_gmlt;
  using process_routines::i_gshd;
  using process_routines::i_imlt;
  using process_routines::i_sacr;
  using process_routines::i_sacw;
  using process_routines::i_smlt;
  using passive_fields::qws0;
  using passive_fields::rho;
  using passive_fields::tdegc;
  using mphys_parameters::graupel_params;
  using mphys_parameters::ice_params;
  using mphys_parameters::rain_params;
  using mphys_parameters::snow_params;
  using mphys_parameters::ZERO_REAL_WP;
  using mphys_switches::i_am4;
  using mphys_switches::i_am7;
  using mphys_switches::i_am8;
  using mphys_switches::i_am9;
  using mphys_switches::i_cfg;
  using mphys_switches::i_cfs;
  using mphys_switches::i_qv;
  using mphys_switches::l_gamma_online;
  using mphys_switches::l_process;
  using mphys_constants::Cwater;
  using mphys_constants::Dv;
  using mphys_constants::ka;
  using mphys_constants::Lf;
  using mphys_constants::Lv;
  using thresholds::thresh_tidy;
  using distributions::dist_lambda;
  using distributions::dist_mu;
  using distributions::dist_n0;

  process_name iproc, iaproc;  // processes selected depending on which species we're modifying
  process_name i_acw, i_acr;   // accretion processes
  double qv = uninit_value<double>();
  double dmass = uninit_value<double>(), dnumber = uninit_value<double>();
  double num = uninit_value<double>(), mass = uninit_value<double>(), m1 = uninit_value<double>();
  double n0 = uninit_value<double>(), lam = uninit_value<double>(), mu = uninit_value<double>(),
         V_x = uninit_value<double>();
  double acc_correction = uninit_value<double>();
  bool l_meltall = false;  // do we melt everything?
  double dmac = uninit_value<double>(), dmad = uninit_value<double>();
  double cf = uninit_value<double>();

  // initialise
  dmac = 0.0;
  dmad = 0.0;
  dmass = 0.0;
  dnumber = 0.0;

  for (int k = 1; k <= nz; ++k) {
    if (!l_sigevap(k)) {
      l_meltall = false;
      mass = qfields(k, params.i_1m);
      if (mass > thresh_tidy(params.i_1m) && tdegc(k, ixy_inner) > 0.0) {
        if (params.l_2m) num = qfields(k, params.i_2m);
        if (params.id == ice_params.id) {  // instantaneous removal
          iaproc = i_dimlt;
          iproc = i_imlt;
          dmass = mass / dt;

          if (params.l_2m) {
            dnumber = num / dt;
            procs(ice_params.i_2m, iproc.id).column_data(k) = -dnumber;
            if (rain_params.l_2m) {
              procs(rain_params.i_2m, iproc.id).column_data(k) = dnumber;
            }
          }

          procs(ice_params.i_1m, iproc.id).column_data(k) = -dmass;
          procs(rain_params.i_1m, iproc.id).column_data(k) = dmass;
          // 3-moment code retained (commented) in the Fortran for future implementation
        } else {
          if (params.id == snow_params.id) {
            i_acw = i_sacw;
            i_acr = i_sacr;
            iproc = i_smlt;
            iaproc = i_dsmlt;
            cf = cffields(k, i_cfs);
          } else if (params.id == graupel_params.id) {
            i_acw = i_gacw;
            i_acr = i_gacr;
            iproc = i_gmlt;
            iaproc = i_dgmlt;
            cf = cffields(k, i_cfg);
          }
          acc_correction = 0.0;
          if (i_acw.on) acc_correction = procs(params.i_1m, i_acw.id).column_data(k);
          if (i_acr.on) acc_correction = acc_correction + procs(params.i_1m, i_acr.id).column_data(k);
          if (params.id == graupel_params.id && i_gshd.on) {
            acc_correction = acc_correction + procs(params.i_1m, i_gshd.id).column_data(k);
          }

          qv = qfields(k, i_qv);

          m1 = mass / params.c_x;
          (void)m1;
          if (params.l_2m) num = qfields(k, params.i_2m);

          n0 = dist_n0(k, params.id);
          mu = dist_mu(k, params.id);
          lam = dist_lambda(k, params.id);

          if (l_gamma_online) {
            ventilation_3m(ixy_inner, k, V_x, n0, lam, mu, params);
          } else {
            ventilation_1m_2m(ixy_inner, k, V_x, n0, lam, mu, params);
          }

          dmass = ((1.0 / (rho(k, ixy_inner) * Lf)) *
                   (ka * tdegc(k, ixy_inner) +
                    ((Lv * Dv) * rho(k, ixy_inner)) * (qv - qws0(k, ixy_inner)))) *
                      V_x +
                  ((Cwater * tdegc(k, ixy_inner)) / Lf) * acc_correction;
          dmass = dmass * cf;  // grid mean

          dmass = fmax2(dmass, ZERO_REAL_WP);  // ensure positive

          dmass = fmin2(dmass, mass / dt);  // ensure we don't remove too much
          if (dmass * dt > 0.95 * mass) {   // we're pretty much removing everything
            l_meltall = true;
            dmass = mass / dt;
          }
          (void)l_meltall;

          // RAIN BREAKUP TO BE ADDED

          procs(params.i_1m, iproc.id).column_data(k) = -dmass;
          procs(rain_params.i_1m, iproc.id).column_data(k) = dmass;

          if (params.l_2m) {
            dnumber = (dmass * num) / mass;
            procs(params.i_2m, iproc.id).column_data(k) = -dnumber;
            procs(rain_params.i_2m, iproc.id).column_data(k) = dnumber;
          }
        }
        // Aerosol processing
        if (l_process) {
          if (params.id == ice_params.id) {
            dmac = (dnumber * aeroice(k).nratio1) * aeroice(k).mact1_mean;
            dmac = fmin2(dmac, aeroice(k).mact1 / dt);
            dmad = (dnumber * dustact(k).nratio1) * dustact(k).mact1_mean;
            dmad = fmin2(dmad, dustact(k).mact1 / dt);
          } else if (params.id == snow_params.id) {
            dmac = (dnumber * aeroice(k).nratio2) * aeroice(k).mact2_mean;
            dmac = fmin2(dmac, aeroice(k).mact2 / dt);
            dmad = (dnumber * dustact(k).nratio2) * dustact(k).mact2_mean;
            dmad = fmin2(dmad, dustact(k).mact2 / dt);
          } else if (params.id == graupel_params.id) {
            dmac = (dnumber * aeroice(k).nratio3) * aeroice(k).mact3_mean;
            dmac = fmin2(dmac, aeroice(k).mact3 / dt);
            dmad = (dnumber * dustact(k).nratio3) * dustact(k).mact3_mean;
            dmad = fmin2(dmad, dustact(k).mact3 / dt);
          }

          aerosol_procs(i_am8, iaproc.id).column_data(k) = -dmac;
          aerosol_procs(i_am4, iaproc.id).column_data(k) = dmac;
          aerosol_procs(i_am9, iaproc.id).column_data(k) = dmad;
          aerosol_procs(i_am7, iaproc.id).column_data(k) = -dmad;
        }
      }
    }
  }
}

}  // namespace lfric::physics::casim
