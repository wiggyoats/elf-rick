// Port of CASIM ice_nucleation.f90.
#include "physics/casim/ice_nucleation.hpp"

#include "physics/casim/mphys_constants.hpp"
#include "physics/casim/mphys_parameters.hpp"
#include "physics/casim/mphys_switches.hpp"
#include "physics/casim/passive_fields.hpp"
#include "physics/casim/process_routines.hpp"
#include "physics/casim/qsat_casim_func.hpp"
#include "physics/casim/thresholds.hpp"

namespace lfric::physics::casim {

// inuc (ice_nucleation.f90)
void inuc(int ixy_inner, double dt, int nz, V1<lg> l_Tcold, V2<double> qfields, V2<double> cffields,
          V2<process_rate> procs, V1<aerosol_phys> /*dustphys*/, V1<aerosol_active> /*aeroact*/,
          V1<aerosol_active> /*dustliq*/, const V2<process_rate>* /*aerosol_procs*/) {
  using mphys_switches::i_cfi;
  using mphys_switches::i_cfl;
  using mphys_switches::i_ni;
  using mphys_switches::i_nl;
  using mphys_switches::i_qi;
  using mphys_switches::i_ql;
  using mphys_switches::i_qv;
  using mphys_switches::i_th;
  using mphys_switches::iopt_act;
  using mphys_switches::iopt_inuc;
  using mphys_switches::l_2mi;
  using mphys_switches::l_nudge_to_cooper;
  using mphys_switches::l_prf_cfrac;
  using mphys_switches::l_process;
  using mphys_parameters::cloud_params;
  using mphys_parameters::ice_params;
  using passive_fields::exner;
  using passive_fields::pressure;
  using passive_fields::rho;
  using process_routines::i_inuc;
  using thresholds::cfliq_small;
  using thresholds::ni_tidy;
  using thresholds::nl_tidy;
  using thresholds::ql_small;

  if (iopt_inuc >= 4) throw std::runtime_error("inuc: dust-based iopt_inuc (4-10) not ported");
  if (l_process) throw std::runtime_error("inuc: l_process not ported");

  double dmass = uninit_value<double>(), dnumber = uninit_value<double>();

  // Liquid water and ice saturation for Meyers equation
  double lws_meyers = uninit_value<double>(), is_meyers = uninit_value<double>();

  double Tc = uninit_value<double>();  // local temperature in C
  double Tk = uninit_value<double>();  // local temperature in K
  double th = uninit_value<double>();
  double qv = uninit_value<double>();
  double ice_number = uninit_value<double>();
  double cloud_number = uninit_value<double>(), cloud_mass = uninit_value<double>();
  double qs = uninit_value<double>(), qis = uninit_value<double>(), dN_imm = uninit_value<double>(),
         dN_contact = uninit_value<double>(), ql = uninit_value<double>();
  A1<double> Si(1, nz), Sw(1, nz);

  double cf_liquid = uninit_value<double>(), cf_ice = uninit_value<double>();

  // parameters for Meyers et al (1992)
  const double meyers_a = -0.639;  // Meyers eq 2.4 coeff a
  const double meyers_b = 0.1296;  // Meyers eq 2.4 coeff b

  bool l_condition = false;

  for (int k = 1; k <= nz; ++k) {
    if (l_Tcold(k)) {
      th = qfields(k, i_th);
      Tk = th * exner(k, ixy_inner);
      qs = qsaturation(Tk, pressure(k, ixy_inner) / 100.0);
      qis = qisaturation(Tk, pressure(k, ixy_inner) / 100.0);
      qv = qfields(k, i_qv);

      if (qs > 0.0) {
        Sw(k) = qv / qs - 1.0;
      } else {
        Sw(k) = -999.0;
      }
      if (qis > 0.0) {
        Si(k) = qv / qis - 1.0;
      } else {
        Si(k) = -999.0;
      }
    }
  }

  for (int k = 1; k <= nz; ++k) {
    if (l_Tcold(k)) {
      if (l_prf_cfrac) {
        if (cffields(k, i_cfl) > cfliq_small) {
          cf_liquid = cffields(k, i_cfl);
        } else {
          cf_liquid = cfliq_small;
        }
        if (cffields(k, i_cfi) > cfliq_small) {
          cf_ice = cffields(k, i_cfi);
        } else {
          cf_ice = cfliq_small;
        }
      } else {
        cf_liquid = 1.0;
        cf_ice = 1.0;
      }

      qv = qfields(k, i_qv);
      th = qfields(k, i_th);

      ql = qfields(k, i_ql);
      Tk = th * exner(k, ixy_inner);
      cloud_mass = qfields(k, i_ql) / cf_liquid;
      if (cloud_params.l_2m) {
        cloud_number = qfields(k, i_nl) / cf_liquid;
      } else {
        cloud_number = cloud_params.fix_n0;
      }

      Tc = Tk - 273.15;

      switch (iopt_inuc) {
        case 2:
          // Meyers, same condition as DeMott
          l_condition = (cloud_number >= nl_tidy && Tc < 0);
          break;
        default:
          l_condition = ((Sw(k) >= -0.001 && Tc < -8 && Tc > -38) || Si(k) >= 0.08);
          break;
      }

      if (l_condition) {
        if (ice_params.l_2m) {
          ice_number = qfields(k, i_ni) / cf_ice;
        } else {
          ice_number = 1.e3;  // PRAGMATIC SM HACK
        }

        dN_contact = 0.0;
        dN_imm = 0.0;
        switch (iopt_inuc) {
          case 2:
            // Meyers MP, DeMott PJ, Cotton WR (1992) J Appl Meteorol 31:708-721
            lws_meyers = 6.112 * std::exp(17.62 * Tc / (243.12 + Tc));
            is_meyers = 6.112 * std::exp(22.46 * Tc / (272.62 + Tc));
            dN_imm = 1.0e3 * std::exp(meyers_a + meyers_b * (100.0 * (lws_meyers / is_meyers - 1.0))) / rho(k, ixy_inner);
            dN_imm = fmax2(dN_imm - ice_number, 0.0);
            // Applied just for water saturation, deposition freezing ignored
            break;
          case 3:
            // Fletcher NH (1962) The Physics of Rain Clouds
            dN_imm = 0.01 * std::exp(-0.6 * Tc) / rho(k, ixy_inner);
            break;
          default:
            // Cooper WA (1986)
            if (ql * cf_liquid > ql_small) {  // only make ice when liquid present
              dN_imm = 5.0 * std::exp(-0.304 * Tc) / rho(k, ixy_inner);
              if (iopt_act == 0) {  // for fixed number concs adjust the rate to nudge back to climatology
                if (l_nudge_to_cooper) {
                  dN_imm = (dN_imm - ice_number) * 0.8;
                } else {
                  dN_imm = fmax2(dN_imm - ice_number, 0.0);
                }
              }
            }
            break;
        }

        if (cloud_params.l_2m) dN_imm = fmin2(dN_imm, cloud_number);

        dN_imm = dN_imm / dt;
        dN_contact = dN_contact / dt;
        dnumber = dN_imm + dN_contact;
        dnumber = fmin2(dnumber, cloud_number / dt);  // this is limit for condensation/imm fzg

        // convert back to gridbox mean
        dnumber = dnumber * cf_liquid;
        cloud_number = cloud_number * cf_liquid;
        cloud_mass = cloud_mass * cf_liquid;

        if (dnumber > ni_tidy) {
          dmass = cloud_mass * dnumber / cloud_number;
          procs(i_qi, i_inuc.id).column_data(k) = dmass;

          if (l_2mi) {
            procs(i_ni, i_inuc.id).column_data(k) = dnumber;
          }
          if (cloud_params.l_2m) {
            procs(i_nl, i_inuc.id).column_data(k) = -dnumber;
          }
          procs(i_ql, i_inuc.id).column_data(k) = -dmass;
        }
      }
    }
  }
}

}  // namespace lfric::physics::casim
