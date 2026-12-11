// Port of CASIM activation.f90 (module activation).
#include "physics/casim/activation.hpp"

#include <cfloat>
#include <string>

#include "physics/casim/aerosol_routines.hpp"

#include "physics/casim/casim_stph.hpp"
#include "physics/casim/mphys_constants.hpp"
#include "physics/casim/mphys_parameters.hpp"
#include "physics/casim/mphys_switches.hpp"
#include "physics/casim/qsat_casim_func.hpp"
#include "physics/casim/shipway_constants.hpp"
#include "physics/casim/special.hpp"
#include "physics/casim/thresholds.hpp"

namespace lfric::physics::casim {

// activate (activation.f90)
void activate(double dt, double cloud_mass, double cloud_number, double w, double rho, double& dnumber,
              double& dmac, double T, double p, double cfliq, double cfliq_old, const aerosol_phys& aerophys,
              const aerosol_chem& aerochem, const aerosol_active& aeroact, const aerosol_phys& dustphys,
              const aerosol_chem& dustchem, const aerosol_active& dustliq, V1<double> dnccn_all,
              V1<double> dmac_all, double& dnumber_d, double& dmass_d, V1<double> dnccnd_all,
              V1<double> dmad_all, double& smax, double& ait_cdnc, double& accum_cdnc, double& tot_cdnc,
              double& activated_arg, double& activated_cloud) {
  (void)aeroact; (void)dustphys; (void)aerochem; (void)dustchem; (void)dustliq;
  using mphys_constants::fixed_cloud_number;
  using mphys_parameters::cloud_params;
  using mphys_switches::iopt_act; using mphys_switches::aero_index; using mphys_switches::activate_in_cloud;
  using special::pi;
  using thresholds::ql_small; using thresholds::cfliq_small;
  using casim_stph::l_rp2_casim; using casim_stph::fixed_cloud_number_rp;
  using shipway_constants::Mw; using shipway_constants::rhow; using shipway_constants::eps;
  using shipway_constants::Rd; using shipway_constants::Dv; using shipway_constants::Lv;
  using shipway_constants::cp; using shipway_constants::alpha_c; using shipway_constants::Ru;
  (void)Mw; (void)Dv; (void)alpha_c;

  // Module variables of activation.f90 that are never modified
  constexpr double ent_fraction = 0.;

  double cloud_number_work = uninit_value<double>(), cloud_number_work_old = uninit_value<double>();
  double cloud_mass_work = uninit_value<double>();
  double cloud_radius_work = uninit_value<double>(), smax_cloud = uninit_value<double>();
  double active = uninit_value<double>();
  double cf_liquid = uninit_value<double>(), cf_thresh = uninit_value<double>(),
         cf_liquid_old = uninit_value<double>();
  double LvT = uninit_value<double>(), alpha = uninit_value<double>(), lam = uninit_value<double>(),
         tau = uninit_value<double>(), qs = uninit_value<double>(), Dv_here = uninit_value<double>();
  double bigGthermal = uninit_value<double>(), bigGdiffusion = uninit_value<double>(),
         gammaL = uninit_value<double>(), gammaR = uninit_value<double>(), gammastar = uninit_value<double>(),
         bigG = uninit_value<double>();
  double m1 = uninit_value<double>(), m2 = uninit_value<double>(), j1 = uninit_value<double>();
  double kwdqsdz = uninit_value<double>(), dqsdt = uninit_value<double>();
  constexpr double dv_flag = 0;  // saved local initialised to 0, never changed
  (void)kwdqsdz;

  // Apply RP scheme
  if (l_rp2_casim) {
    fixed_cloud_number = fixed_cloud_number_rp;
  }

  cf_thresh = cfliq_small;  // should be a small number, shouldn't matter too much
  if (cfliq > cfliq_small) {  // only doing liquid cloud fraction at the moment
    cf_liquid = cfliq;
  } else {
    cf_liquid = cfliq_small;  // nonzero value
  }
  if (cfliq_old > cfliq_small) {
    cf_liquid_old = cfliq_old;
  } else {
    cf_liquid_old = cfliq_small;
  }

  // make in-cloud number conc
  cloud_number_work_old = cloud_number / cf_liquid_old;
  cloud_number_work = cloud_number / cf_liquid;
  // threshold cloud number conc, so that cloud number is larger 1 droplet per m^3
  if (cloud_number < 1.0e-6) {
    cloud_number_work_old = 1.0e-6 / cf_liquid_old;
    cloud_number_work = 1.0e-6 / cf_liquid;
  }

  // This is cloud_mass_preap2 which is the OLD cloud mass.
  cloud_mass_work = cloud_mass / cf_liquid_old;
  dmac = 0.0;
  dnumber_d = 0.0;
  dmass_d = 0.0;
  dnumber = 0.0;
  for (int i = 1; i <= aero_index.nccn; ++i) dmac_all(i) = 0.0;
  for (int i = 1; i <= aero_index.nccn; ++i) dnccn_all(i) = 0.0;
  for (int i = 1; i <= aero_index.nin; ++i) dmad_all(i) = 0.0;
  for (int i = 1; i <= aero_index.nin; ++i) dnccnd_all(i) = 0.0;
  // dnccn_cloud(:) = 0.0 (local array, only used by the aerosol-based options)
  smax = 0.0;
  ait_cdnc = 0.0;
  accum_cdnc = 0.0;
  tot_cdnc = 0.0;
  activated_arg = 0.0;
  activated_cloud = 0.0;
  gammastar = 0.0;
  bigG = 0;
  if (int(dv_flag) == 1) {
    Dv_here = shipway_constants::Dv;
  } else if (dv_flag <= 0) {
    Dv_here = dv_mean(T, 1.0);
  } else {
    Dv_here = dv_flag;
  }
  m2 = cloud_number_work_old;
  m1 = cloud_mass_work / cloud_params.c_x;
  j1 = 1.0 / (cloud_params.p1 - cloud_params.p2);
  qs = (0.029 / 0.018) * qsaturation(T, p / 100.0);
  dqsdt = dqwsatdt(qs, T);

  LvT = Lv - (4217.4 - 1870.0) * (T - 273.15);
  if (cloud_mass_work > ql_small && cf_liquid > cf_thresh) {
    // Gordon et al, 2020, ACP 20, 10997-11024
    lam = frpow((gammafunc(1.0 + cloud_params.fix_mu + cloud_params.p1) /
                 gammafunc(1.0 + cloud_params.fix_mu + cloud_params.p2)) * (m2 / m1), j1);
    cloud_radius_work = 0.5 * gammafunc(2.0 + cloud_params.fix_mu) / (lam * gammafunc(1.0 + cloud_params.fix_mu));
    bigGdiffusion = rhow * Ru * T / (p * qs * Dv_here * 0.018);
    bigGthermal = (LvT * rhow / (0.024 * T)) * (LvT * 0.018 / (Ru * T) - 1);
    bigG = 1.0 / (bigGdiffusion + bigGthermal);
    gammaR = 0.018 * LvT * LvT / (cp * Ru * T * T);
    gammaL = 0.029 / (qs * 0.018);
    gammastar = 4 * pi * rhow * (gammaL + gammaR) / rho;
    tau = 1.0 / (gammastar * bigG * cloud_number_work_old * rho * cloud_radius_work);
  } else {
    tau = 1000.0;  // This ensures activation will always happen. Activation is only called when water is condensing
  }
  if (tau >= 1000.0 || tau <= 0.0) {
    tau = 1000.0;
  }

  // This agrees well with the version in Ghan et al
  alpha = 9.8 * (LvT / (eps * cp * T) - 1.0) / (T * Rd) * (1 - ent_fraction);

  smax_cloud = fmin2(0.10, alpha * w * tau);  // limit to 10%

  kwdqsdz = w * 5.3e5 * 15 * dqsdt * 0.006;  // constant*w*time-threshold*dqsat/dT*dT/dz

  double dactive = 0.0;
  bool l_useactive = false;
  if (iopt_act == 3) {
    // Abdul-Razzak and Ghan (2000). (The Fortran also fills shipway_parameters' bi, Ndi, rdi, sigmad, betai and
    // use_mode, and the s0i and sigmas used only with activate_in_cloud = 2: not ported.)
    if (activate_in_cloud == 2) throw std::runtime_error("activate: activate_in_cloud = 2 not ported");
    double smax_act = 0.0, nccn_active = 0.0;
    double sumN = 0.0;
    for (int i = 1; i <= aerophys.N.size(); ++i) sumN = sumN + aerophys.N(i);
    if (w > thresholds::w_small && sumN > thresholds::ccn_tidy) {
      abdulrazzakghan2000(w, p, T, aerophys, aerochem, dnccn_all, smax_act, &aeroact, nccn_active, l_useactive);
      activated_arg = 0.0;
      for (int i = 1; i <= aero_index.nccn; ++i) activated_arg = activated_arg + dnccn_all(i);
      dactive = 0.0;
      dmass_d = 0.0;
      constexpr double smax_act_min = 0.02;
      if (smax_act > smax_act_min && !mphys_switches::l_warm) {
        if (mphys_switches::iopt_inuc > 3) {
          dactive = 0.01 * dustphys.N(1);
          if (dustphys.N(1) > thresholds::ni_tidy) dmass_d = dactive * dustphys.M(1) / dustphys.N(1);
        }
      }
      if (activate_in_cloud == 1 || cf_liquid <= cf_thresh || smax_cloud > smax_act) {
        smax = smax_act;
        active = 0.0;
        for (int i = 1; i <= aero_index.nccn; ++i) active = active + dnccn_all(i);
      } else {
        for (int i = 1; i <= aero_index.nccn; ++i) dnccn_all(i) = 0.0;
        active = 0.0;
      }
    } else {
      active = 0.0;
      dactive = 0.0;
    }
  } else if (iopt_act >= 1 && iopt_act <= 5) {
    // 1: 100% aerosol, 2: Twomey, 4: ARG with dust, 5: Shipway (2015)
    throw std::runtime_error("activate: iopt_act " + std::to_string(iopt_act) + " not ported");
  } else {
    // fixed number
    active = fixed_cloud_number;
  }

  // The values below are diagnostics only (not used by condevp). Where the Fortran reads past the end of an
  // aerosol array (aero_index%nccn = 0 gives dnccn_all of size 0, aerophys%N of size 1) the read is skipped.
  if (activate_in_cloud == 2) {
    smax = uninit_value<double>();  // smax = smax_act (smax_act is only set by the aerosol-based options)
    ait_cdnc = tau;
    accum_cdnc = smax_cloud;
  } else if (activate_in_cloud == 0) {
    ait_cdnc = tau;
    if (aero_index.nccn >= 2) accum_cdnc = dnccn_all(2);
  } else {
    if (aerophys.N.size() >= 1) ait_cdnc = aerophys.N(1);
    if (aerophys.N.size() >= 2) accum_cdnc = aerophys.N(2);
  }
  tot_cdnc = active;

  if (iopt_act >= 1 && iopt_act <= 5) {
    if (active > thresholds::nl_tidy) {
      if (l_useactive) {
        dnumber = active;
        dnumber_d = dactive;
      } else {
        dnumber = fmax2(0.0, (active + dactive - cloud_number_work));
        // (each sum in the Fortran's array expressions is evaluated before the arrays change)
        double sa = 0.0, sd = 0.0;
        for (int i = 1; i <= aero_index.nccn; ++i) sa = sa + dnccn_all(i);
        for (int i = 1; i <= aero_index.nin; ++i) sd = sd + dnccnd_all(i);
        const double fa = dnumber / (sa + sd + DBL_MIN);
        for (int i = 1; i <= aero_index.nccn; ++i) dnccn_all(i) = dnccn_all(i) * fa;
        sa = 0.0;
        for (int i = 1; i <= aero_index.nccn; ++i) sa = sa + dnccn_all(i);
        const double fd = dnumber / (sa + sd + DBL_MIN);
        for (int i = 1; i <= aero_index.nin; ++i) dnccnd_all(i) = dnccnd_all(i) * fd;
        dnumber = 0.0;
        for (int i = 1; i <= aero_index.nccn; ++i) dnumber = dnumber + dnccn_all(i);
        dnumber_d = 0.0;
        for (int i = 1; i <= aero_index.nin; ++i) dnumber_d = dnumber_d + dnccnd_all(i);
      }
      for (int imode = 1; imode <= aero_index.nccn; ++imode) {
        const double Nd = aerophys.N(imode);
        if (Nd > thresholds::ccn_tidy) {
          const double rm = aerophys.rd(imode);
          const double sigma = aerophys.sigma(imode);
          const double density = aerochem.density(imode);
          const double rcrit = invert_partial_moment_betterapprox(dnccn_all(imode), 0.0, Nd, rm, sigma);
          dmac_all(imode) = (4.0 * pi * density / 3.0) * (upperpartial_moment_logn(Nd, rm, sigma, 3.0, rcrit));
          dmac_all(imode) = fmin2(dmac_all(imode), 0.999 * aerophys.M(imode));  // Don't remove more than 99.9%
          dmac = dmac + dmac_all(imode);
        }
      }
      if (iopt_act == 4) throw std::runtime_error("activate: iopt_act 4 (dust) not ported");
    }
  } else {
    // fixed number, so no need to calculate aerosol changes
    dnumber = fmax2(0.0, (active - cloud_number_work));
  }

  // Convert to rates rather than increments .... and back to gridbox means
  dmac = dmac / dt * cf_liquid;
  for (int i = 1; i <= aero_index.nccn; ++i) dmac_all(i) = dmac_all(i) / dt * cf_liquid;
  for (int i = 1; i <= aero_index.nccn; ++i) dnccn_all(i) = dnccn_all(i) / dt * cf_liquid;
  dnumber = dnumber / dt * cf_liquid;
  dmass_d = dmass_d / dt * cf_liquid;
  for (int i = 1; i <= aero_index.nin; ++i) dmad_all(i) = dmad_all(i) / dt * cf_liquid;
  for (int i = 1; i <= aero_index.nin; ++i) dnccnd_all(i) = dnccnd_all(i) / dt * cf_liquid;
  dnumber_d = dnumber_d / dt * cf_liquid;
}

}  // namespace lfric::physics::casim
