// Port of CASIM evaporation.f90 (module evaporation).
#include "physics/casim/evaporation.hpp"

#include "physics/casim/distributions.hpp"
#include "physics/casim/mphys_constants.hpp"
#include "physics/casim/mphys_parameters.hpp"
#include "physics/casim/mphys_switches.hpp"
#include "physics/casim/passive_fields.hpp"
#include "physics/casim/process_routines.hpp"
#include "physics/casim/thresholds.hpp"
#include "physics/casim/ventfac.hpp"

namespace lfric::physics::casim {

// revp (evaporation.f90)
void revp(int ixy_inner, double dt, int nz, V2<double> qfields, V2<double> cffields, V1<aerosol_phys> aerophys,
          V1<aerosol_chem> aerochem, V1<aerosol_active> aeroact, V1<aerosol_active> dustliq,
          V2<process_rate> procs, V2<process_rate> aerosol_procs, V1<lg> l_sigevap) {
  (void)aerophys; (void)aerochem; (void)aeroact; (void)dustliq; (void)aerosol_procs;
  using passive_fields::rho; using passive_fields::qws; using passive_fields::tdegk;
  using mphys_switches::i_qr; using mphys_switches::i_nr; using mphys_switches::i_qv; using mphys_switches::i_ql;
  using mphys_switches::l_2mr; using mphys_switches::l_process;
  using mphys_switches::l_inhom_revp; using mphys_switches::l_gamma_online;
  using mphys_switches::i_cfr;
  using mphys_constants::Lv; using mphys_constants::ka; using mphys_constants::Dv; using mphys_constants::Rv;
  using mphys_parameters::c_r; using mphys_parameters::rain_params;
  using process_routines::i_prevp;
  using thresholds::qr_small; using thresholds::ss_small; using thresholds::qr_tidy; using thresholds::ql_tidy;

  double dmass = uninit_value<double>(), dnumber = uninit_value<double>();
  double m1 = uninit_value<double>(), m2 = uninit_value<double>(), dm1 = uninit_value<double>();
  double n0 = uninit_value<double>(), lam = uninit_value<double>(), mu = uninit_value<double>();
  double V_r = uninit_value<double>(), AB = uninit_value<double>();
  double rain_mass = uninit_value<double>();
  double rain_number = uninit_value<double>();
  double qv = uninit_value<double>();
  double cf = uninit_value<double>();
  bool l_rain_test = false;  // conditional test on rain

  for (int k = 1; k <= nz; ++k) {
    l_sigevap(k) = 0;

    qv = qfields(k, i_qv);
    rain_mass = qfields(k, i_qr);
    if (l_2mr) rain_number = qfields(k, i_nr);

    if (qv / qws(k, ixy_inner) < 1.0 - ss_small && qfields(k, i_ql) < ql_tidy && rain_mass > qr_tidy) {
      m1 = rain_mass / c_r;
      if (l_2mr) m2 = rain_number;

      l_rain_test = false;
      if (l_2mr) l_rain_test = rain_number > 0;
      if (rain_mass > qr_small && (!l_2mr || l_rain_test)) {
        n0 = distributions::dist_n0(k, rain_params.id);
        mu = distributions::dist_mu(k, rain_params.id);
        lam = distributions::dist_lambda(k, rain_params.id);
        cf = cffields(k, i_cfr);

        if (l_gamma_online) {
          ventilation_3m(ixy_inner, k, V_r, n0, lam, mu, rain_params);
        } else {
          ventilation_1m_2m(ixy_inner, k, V_r, n0, lam, mu, rain_params);
        }

        AB = 1.0 / (fipow(Lv, 2) / (Rv * ka) * rho(k, ixy_inner) * fipow(tdegk(k, ixy_inner), -2) +
                    1.0 / (Dv * qws(k, ixy_inner)));
        dmass = (1.0 - qv / qws(k, ixy_inner)) * V_r * AB * cf;  // grid mean

        dmass = fmin2(dmass, rain_mass / dt);
      } else {
        dmass = rain_mass / dt;
      }

      dm1 = dmass / c_r;
      if (l_2mr) {
        dnumber = 0.0;
        if (l_inhom_revp) dnumber = dm1 * m2 / m1;
      }

      if (l_2mr) {
        if (dnumber * dt > rain_number || dmass * dt >= rain_mass - qr_tidy) {
          dmass = rain_mass / dt;
          dnumber = rain_number / dt;
        }
      }

      procs(i_qr, i_prevp.id).column_data(k) = -dmass;
      procs(i_qv, i_prevp.id).column_data(k) = dmass;

      if (dmass * dt / rain_mass > .8) l_sigevap(k) = 1;

      if (l_2mr) {
        procs(i_nr, i_prevp.id).column_data(k) = -dnumber;
      }

      //============================
      // aerosol processing
      //============================
      if (l_process && std::fabs(dnumber) > 0) {
        throw std::runtime_error("revp: aerosol processing (l_process) not ported");
      }
    }
  }
}

}  // namespace lfric::physics::casim
