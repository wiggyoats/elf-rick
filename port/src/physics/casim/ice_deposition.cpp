// ice_deposition (ice_deposition.f90)
#include "physics/casim/ice_deposition.hpp"

#include <limits>

#include "physics/casim/distributions.hpp"
#include "physics/casim/mphys_constants.hpp"
#include "physics/casim/mphys_parameters.hpp"
#include "physics/casim/mphys_switches.hpp"
#include "physics/casim/passive_fields.hpp"
#include "physics/casim/process_routines.hpp"
#include "physics/casim/qsat_casim_func.hpp"
#include "physics/casim/special.hpp"
#include "physics/casim/thresholds.hpp"
#include "physics/casim/ventfac.hpp"

namespace lfric::physics::casim {

// idep (ice_deposition.f90): deposition/sublimation onto/from ice, snow and graupel
void idep(int ixy_inner, double dt, int nz, V1<lg> l_Tcold, const hydro_params& params, V2<double> qfields,
          V2<double> cffields, V2<process_rate> procs, V1<aerosol_active> dustact, V1<aerosol_active> aeroice,
          V2<process_rate> aerosol_procs) {
  using passive_fields::exner;
  using passive_fields::pressure;
  using passive_fields::rho;
  using passive_fields::tdegk;
  using mphys_switches::i_am2;
  using mphys_switches::i_am6;
  using mphys_switches::i_am7;
  using mphys_switches::i_am8;
  using mphys_switches::i_an11;
  using mphys_switches::i_an12;
  using mphys_switches::i_an2;
  using mphys_switches::i_an6;
  using mphys_switches::i_cfg;
  using mphys_switches::i_cfi;
  using mphys_switches::i_cfs;
  using mphys_switches::i_qv;
  using mphys_switches::i_th;
  using mphys_switches::l_gamma_online;
  using mphys_switches::l_passivenumbers;
  using mphys_switches::l_passivenumbers_ice;
  using mphys_switches::l_process;
  using process_routines::i_dgsub;
  using process_routines::i_dsub;
  using process_routines::i_dssub;
  using process_routines::i_gacr;
  using process_routines::i_gacw;
  using process_routines::i_gdep;
  using process_routines::i_gsub;
  using process_routines::i_iacw;
  using process_routines::i_idep;
  using process_routines::i_isub;
  using process_routines::i_raci;
  using process_routines::i_sacr;
  using process_routines::i_sacw;
  using process_routines::i_sdep;
  using process_routines::i_ssub;
  using mphys_parameters::cloud_params;
  using mphys_parameters::rain_params;
  using mphys_constants::Dv;
  using mphys_constants::ka;
  using mphys_constants::Lf;
  using mphys_constants::Ls;
  using mphys_constants::Rv;
  using thresholds::thresh_small;
  using distributions::dist_lambda;
  using distributions::dist_mu;
  using distributions::dist_n0;
  using ice_deposition::l_latenteffects;

  process_name iproc, iaproc;
  process_name i_acw, i_acr;  // collection processes with cloud and rain
  double dmass = uninit_value<double>(), dnumber = uninit_value<double>(), dmad = uninit_value<double>(),
         dnumber_a = uninit_value<double>(), dnumber_d = uninit_value<double>(), dmac = uninit_value<double>();
  double th = uninit_value<double>();
  double qv = uninit_value<double>();
  double num = uninit_value<double>(), mass = uninit_value<double>();
  A1<double> qis(1, nz);
  double n0 = uninit_value<double>(), lam = uninit_value<double>(), mu = uninit_value<double>();
  double V_x = uninit_value<double>(), AB = uninit_value<double>();
  double cf = uninit_value<double>();
  bool l_suball = false;

  for (int k = 1; k <= nz; ++k) {
    if (l_Tcold(k)) {
      th = qfields(k, i_th);
      qis(k) = qisaturation(th * exner(k, ixy_inner), pressure(k, ixy_inner) / 100.0);
    }
  }

  for (int k = 1; k <= nz; ++k) {
    if (l_Tcold(k)) {
      l_suball = false;  // do we want to sublimate everything?

      mass = qfields(k, params.i_1m);

      qv = qfields(k, i_qv);

      if (qv > qis(k)) {
        switch (params.id) {
          case 3:  // ice
            iproc = i_idep;
            iaproc = i_dsub;
            i_acw = i_iacw;
            i_acr = i_raci;
            cf = cffields(k, i_cfi);
            break;
          case 4:  // snow
            iproc = i_sdep;
            iaproc = i_dssub;
            i_acw = i_sacw;
            i_acr = i_sacr;
            cf = cffields(k, i_cfs);
            break;
          case 5:  // graupel
            iproc = i_gdep;
            iaproc = i_dgsub;
            i_acw = i_gacw;
            i_acr = i_gacr;
            cf = cffields(k, i_cfg);
            break;
          default:
            break;
        }
      } else {
        switch (params.id) {
          case 3:  // ice
            iproc = i_isub;
            iaproc = i_dsub;
            i_acw = i_iacw;
            i_acr = i_raci;
            cf = cffields(k, i_cfi);
            break;
          case 4:  // snow
            iproc = i_ssub;
            iaproc = i_dssub;
            i_acw = i_sacw;
            i_acr = i_sacr;
            cf = cffields(k, i_cfs);
            break;
          case 5:  // graupel
            iproc = i_gsub;
            iaproc = i_dgsub;
            i_acw = i_gacw;
            i_acr = i_gacr;
            cf = cffields(k, i_cfg);
            break;
          default:
            break;
        }
      }

      if (mass > thresh_small(params.i_1m)) {  // if no existing ice, we don't grow/deplete it.

        if (params.l_2m) num = qfields(k, params.i_2m);

        n0 = dist_n0(k, params.id);
        mu = dist_mu(k, params.id);
        lam = dist_lambda(k, params.id);

        if (l_gamma_online) {
          ventilation_3m(ixy_inner, k, V_x, n0, lam, mu, params);
        } else {
          ventilation_1m_2m(ixy_inner, k, V_x, n0, lam, mu, params);
        }

        AB = 1.0 / (((Ls * Ls) / (((Rv * ka) * tdegk(k, ixy_inner)) * tdegk(k, ixy_inner))) * rho(k, ixy_inner) +
                    1.0 / (Dv * qis(k)));
        dmass = ((((qv / qis(k)) - 1.0) * V_x) * AB) * cf;  // grid mean

        // Include latent heat effects of collection of rain and cloud (Milbrandt & Yau 2005)
        if (l_latenteffects) {
          dmass = dmass - ((Lf * Ls) / (((Rv * ka) * tdegk(k, ixy_inner)) * tdegk(k, ixy_inner))) *
                              (procs(cloud_params.i_1m, i_acw.id).column_data(k) +
                               procs(rain_params.i_1m, i_acr.id).column_data(k));
        }

        // Check we haven't become subsaturated and limit if we have (dep only)
        if (dmass > 0.0) dmass = fmin2((qv - qis(k)) / dt, dmass);
        // Check we don't remove too much (sub only)
        if (dmass < 0.0) dmass = fmax2(-mass / dt, dmass);

        if (params.l_2m) {
          dnumber = 0.0;
          if (dmass < 0.0) dnumber = (dmass * num) / mass;
        }

        if ((-dmass) * dt > 0.98 * mass || (params.l_2m && (-dnumber) * dt > 0.98 * num)) {
          l_suball = true;
          dmass = -mass / dt;
          dnumber = -num / dt;
        }
        (void)l_suball;

        procs(i_qv, iproc.id).column_data(k) = -dmass;
        procs(params.i_1m, iproc.id).column_data(k) = dmass;

        if (params.l_2m) procs(params.i_2m, iproc.id).column_data(k) = dnumber;

        if (dmass < 0.0 && l_process) {  // Only process aerosol if sublimating
          if (iaproc.id == i_dsub.id) {
            dmad = (dnumber * dustact(k).mact1_mean) * dustact(k).nratio1;
            dmad = fmax2(dmad, -dustact(k).mact1 / dt);
            dnumber_d = dnumber * dustact(k).nratio1;
          } else if (iaproc.id == i_dssub.id) {
            dmad = (dnumber * dustact(k).mact2_mean) * dustact(k).nratio2;
            dmad = fmax2(dmad, -dustact(k).mact2 / dt);
            dnumber_d = dnumber * dustact(k).nratio2;
          } else if (iaproc.id == i_dgsub.id) {
            dmad = (dnumber * dustact(k).mact3_mean) * dustact(k).nratio3;
            dmad = fmax2(dmad, -dustact(k).mact3 / dt);
            dnumber_d = dnumber * dustact(k).nratio3;
          }

          // active insol in ice: negative and larger in magnitude than epsilon
          if (dmad < -std::numeric_limits<double>::epsilon()) {
            aerosol_procs(i_am7, iaproc.id).column_data(k) = dmad;
            aerosol_procs(i_am6, iaproc.id).column_data(k) = -dmad;
            if (l_passivenumbers_ice) {
              aerosol_procs(i_an12, iaproc.id).column_data(k) = dnumber_d;
            }
            aerosol_procs(i_an6, iaproc.id).column_data(k) = -dnumber_d;
          }

          if (iaproc.id == i_dsub.id) {
            dmac = (dnumber * aeroice(k).mact1_mean) * aeroice(k).nratio1;
            dmac = fmax2(dmac, -aeroice(k).mact1 / dt);
            dnumber_a = dnumber * aeroice(k).nratio1;
          } else if (iaproc.id == i_dssub.id) {
            dmac = (dnumber * aeroice(k).mact2_mean) * aeroice(k).nratio2;
            dmac = fmax2(dmac, -aeroice(k).mact2 / dt);
            dnumber_a = dnumber * aeroice(k).nratio2;
          } else if (iaproc.id == i_dgsub.id) {
            dmac = (dnumber * aeroice(k).mact3_mean) * aeroice(k).nratio3;
            dmac = fmax2(dmac, -aeroice(k).mact3 / dt);
            dnumber_a = dnumber * aeroice(k).nratio3;
          }

          // active sol in ice: negative and larger in magnitude than epsilon
          if (dmac < -std::numeric_limits<double>::epsilon()) {
            aerosol_procs(i_am8, iaproc.id).column_data(k) = dmac;
            aerosol_procs(i_am2, iaproc.id).column_data(k) = -dmac;
            if (l_passivenumbers) {
              aerosol_procs(i_an11, iaproc.id).column_data(k) = dnumber_a;
            }
            aerosol_procs(i_an2, iaproc.id).column_data(k) = -dnumber_a;
          }
        }
      }
    }
  }
}

}  // namespace lfric::physics::casim
