// Port of CASIM condensation.f90 (module condensation).
#include "physics/casim/condensation.hpp"

#include <limits>

#include "physics/casim/activation.hpp"
#include "physics/casim/casim_parent.hpp"
#include "physics/casim/cloud_fraction_dummy.hpp"
#include "physics/casim/mphys_constants.hpp"
#include "physics/casim/mphys_parameters.hpp"
#include "physics/casim/mphys_switches.hpp"
#include "physics/casim/passive_fields.hpp"
#include "physics/casim/process_routines.hpp"
#include "physics/casim/qsat_casim_func.hpp"
#include "physics/casim/thresholds.hpp"

namespace lfric::physics::casim {

// condevp_initialise (condensation.f90)
void condevp_initialise() {
  using mphys_switches::aero_index;
  condensation::dnccn_all = A1<double>(1, aero_index.nccn);
  condensation::dmac_all = A1<double>(1, aero_index.nccn);
  condensation::dnccnd_all = A1<double>(1, aero_index.nin);
  condensation::dmad_all = A1<double>(1, aero_index.nin);
}

// condevp_finalise (condensation.f90)
void condevp_finalise() {
  condensation::dnccn_all = A1<double>();
  condensation::dmac_all = A1<double>();
  condensation::dnccnd_all = A1<double>();
  condensation::dmad_all = A1<double>();
}

// condevp (condensation.f90)
void condevp(int ixy_inner, double dt, int nz, V2<double> qfields, V2<process_rate> procs,
             V1<aerosol_phys> aerophys, V1<aerosol_chem> aerochem, V1<aerosol_active> aeroact,
             V1<aerosol_phys> dustphys, V1<aerosol_chem> dustchem, V1<aerosol_active> dustliq,
             V2<process_rate>* aerosol_procs, V1<double> rhcrit_lev) {
  (void)aerosol_procs;
  using passive_fields::rho; using passive_fields::pressure; using passive_fields::w; using passive_fields::exner;
  using mphys_switches::i_qv; using mphys_switches::i_ql; using mphys_switches::i_nl; using mphys_switches::i_th;
  using mphys_switches::i_qr; using mphys_switches::l_process;
  using mphys_switches::l_cfrac_casim_diag_scheme;
  using mphys_parameters::cloud_params;
  using process_routines::i_cond;
  using mphys_constants::Lv; using mphys_constants::cp;
  using thresholds::ql_small; using thresholds::ss_small; using thresholds::thresh_tidy;
  using casim_parent_mod::casim_parent; using casim_parent_mod::parent_um; using casim_parent_mod::parent_kid;
  using condensation::dnccn_all; using condensation::dmac_all;
  using condensation::dnccnd_all; using condensation::dmad_all;

  double dmass = uninit_value<double>(), dnumber = uninit_value<double>(), dmac = uninit_value<double>(),
         dmad = uninit_value<double>(), dnumber_a = uninit_value<double>(), dnumber_d = uninit_value<double>();
  double th = uninit_value<double>();
  double qv = uninit_value<double>();
  double cloud_mass = uninit_value<double>();
  double cloud_number = uninit_value<double>();
  double qs = uninit_value<double>(), dqsdt = uninit_value<double>(), qsatfac = uninit_value<double>();
  double tau = uninit_value<double>();    // timescale for adjustment of condensate
  double w_act = uninit_value<double>();  // vertical velocity to use for activation
  double smax = uninit_value<double>(), ait_ccn = uninit_value<double>(), acc_ccn = uninit_value<double>(),
         tot_ccn = uninit_value<double>(), activated_arg = uninit_value<double>(),
         activated_cloud = uninit_value<double>();
  double cloud_mass_new = uninit_value<double>(), abs_liquid_T = uninit_value<double>();
  double cfrac = uninit_value<double>(), cfrac_old = uninit_value<double>();
  bool l_docloud = false;  // do we want to do the calculation of cond/evap

  auto zero = [](A1<double>& a) { for (double& x : a.v) x = 0.0; };

  tau = dt;  // adjust instantaneously

  // Initializations
  dmac = 0.0;
  dmad = 0.0;
  dnumber = 0.0;
  dnumber_a = 0.0;
  dnumber_d = 0.0;

  zero(dnccn_all);
  zero(dmac_all);

  for (int k = 1; k <= nz; ++k) {
    cfrac = 1.0;
    cfrac_old = 1.0;

    // Set pointers for convenience
    cloud_mass = qfields(k, i_ql);
    if (cloud_params.l_2m) cloud_number = qfields(k, i_nl);

    th = qfields(k, i_th);

    if (casim_parent == parent_um) {
      if (l_cfrac_casim_diag_scheme) {
        qv = qfields(k, i_qv) + cloud_mass;
      } else {
        qv = qfields(k, i_qv);
      }

      if (l_cfrac_casim_diag_scheme) {
        // work out saturation vapour pressure/mixing ratio based on liquid water temperature
        abs_liquid_T = (th * exner(k, ixy_inner)) - ((Lv * cloud_mass) / cp);
        qs = qsaturation(abs_liquid_T, pressure(k, ixy_inner) / 100.0);
      } else {
        qs = qsaturation(th * exner(k, ixy_inner), pressure(k, ixy_inner) / 100.0);
      }
    } else {  // casim_parent /= parent_um
      qv = qfields(k, i_qv);
      qs = qsaturation(th * exner(k, ixy_inner), pressure(k, ixy_inner) / 100.0);
    }  // casim_parent == parent_um

    l_docloud = true;
    if (qs == 0.0) l_docloud = false;

    if (casim_parent == parent_kid) {
      // KiD maximum supersaturation limit (casim_smax) is not ported
      if ((qv / qs > 1.0 - ss_small || cloud_mass > 0.0) && l_docloud) {
        throw std::runtime_error("condevp: casim_parent = parent_kid (casim_smax limit) not ported");
      }
    }
    // set the cloud fraction for new calc of activation
    if (cloud_mass > std::numeric_limits<double>::epsilon()) {
      cfrac_old = 1.0;
    } else {
      cfrac_old = 0.0;
    }

    if ((qv / qs > 1.0 - ss_small || cloud_mass > 0.0 || l_cfrac_casim_diag_scheme) && l_docloud) {
      // allow the cloud scheme to operate even if we are sub-saturated (since this is it's purpose!)
      if (l_cfrac_casim_diag_scheme && casim_parent == parent_um) {
        // Call Smith scheme before setting up microphysics vars, to work out cloud fraction
        // IMPORTANT - qv is total water at this stage!
        cloud_frac_casim_mphys(k, pressure(k, ixy_inner), th * exner(k, ixy_inner), abs_liquid_T, rhcrit_lev(k), qs,
                               qv, cloud_mass, qfields(k, i_qr), cloud_mass_new);

        dmass = fmax2(-cloud_mass, (cloud_mass_new - cloud_mass)) / dt;
      } else {
        dqsdt = dqwsatdt(qs, th * exner(k, ixy_inner));
        qsatfac = 1.0 / (1.0 + Lv / cp * dqsdt);
        dmass = fmax2(-cloud_mass, (qv - qs) * qsatfac) / dt;
      }  // l_cfrac_casim_diag_scheme

      if (dmass > 0.0) {  // condensation
        if (dmass * dt + cloud_mass > ql_small) {  // is it worth bothering with?
          // if dmass > 0.0 there is a change in mass, so assume cloud fraction is 1.0
          cfrac = 1.0;
          if (cloud_params.l_2m) {
            // If significant cloud formed then assume minimum velocity of 0.01m/s
            w_act = fmax2(w(k, ixy_inner), 0.01);

            activate(tau, cloud_mass, cloud_number, w_act, rho(k, ixy_inner), dnumber, dmac,
                     th * exner(k, ixy_inner), pressure(k, ixy_inner), cfrac, cfrac_old, aerophys(k), aerochem(k),
                     aeroact(k), dustphys(k), dustchem(k), dustliq(k), dnccn_all, dmac_all, dnumber_d, dmad,
                     dnccnd_all, dmad_all, smax, ait_ccn, acc_ccn, tot_ccn, activated_arg, activated_cloud);

            dnumber_a = dnumber;
          }
        } else {
          dmass = 0.0;  // not worth doing anything
        }
      } else {  // evaporation
        if (cloud_mass > thresh_tidy(i_ql)) {  // anything significant to remove or just noise?
          if (dmass * dt + cloud_mass < ql_small) {  // Remove all cloud
            // Remove small quantities.
            dmass = -cloud_mass / dt;
            // liberate all number and aerosol
            if (cloud_params.l_2m) {
              dnumber = -cloud_number / dt;

              //============================
              // aerosol processing
              //============================
              if (l_process) {
                throw std::runtime_error("condevp: aerosol processing (l_process) not ported");
              }
            }
          } else {  // Still some cloud will be left behind
            dnumber = 0.0;  // we assume no change in number during evap
            zero(dnccn_all);
            dmac = 0.0;
            zero(dmac_all);
            dnumber_a = 0.0;
            dnumber_d = 0.0;
            zero(dnccnd_all);
            zero(dmad_all);
          }
        } else {  // Nothing significant here to remove - the tidying routines will deal with this
          dmass = 0.0;  // no need to do anything since this is now just numerical noise
          dnumber = 0.0;
          zero(dnccn_all);
          dmac = 0.0;
          zero(dmac_all);
          dnumber_a = 0.0;
          dnumber_d = 0.0;
          zero(dnccnd_all);
          zero(dmad_all);
        }
      }

      if (dmass != 0.0) {
        procs(i_qv, i_cond.id).column_data(k) = -dmass;
        procs(i_ql, i_cond.id).column_data(k) = dmass;

        if (cloud_params.l_2m) {
          procs(i_nl, i_cond.id).column_data(k) = dnumber;
        }

        //============================
        // aerosol processing
        //============================
        if (l_process) {
          throw std::runtime_error("condevp: aerosol processing (l_process) not ported");
        }
      }
    }
  }
  (void)dmad;
  (void)dnumber_a;
  (void)dnumber_d;
  (void)smax; (void)ait_ccn; (void)acc_ccn; (void)tot_ccn; (void)activated_arg; (void)activated_cloud;
}

}  // namespace lfric::physics::casim
