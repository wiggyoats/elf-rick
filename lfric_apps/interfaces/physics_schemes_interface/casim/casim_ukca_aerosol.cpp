// See casim_ukca_aerosol.hpp.
#include "interfaces/physics_schemes_interface/casim/casim_ukca_aerosol.hpp"

#include <algorithm>
#include <cfloat>
#include <string>

#include "casim/activation.hpp"
#include "science/physics_schemes/casim/casim_switches.hpp"
#include "casim/condensation.hpp"
#include "casim/lognormal_funcs.hpp"
#include "casim/micro_main.hpp"
#include "casim/mphys_parameters.hpp"
#include "casim/mphys_switches.hpp"
#include "casim/thresholds.hpp"
#include "ukca/modules/chemistry_constants_mod.hpp"
#include "ukca/modules/ukca_config_specification_mod.hpp"
#include "ukca/modules/ukca_constants.hpp"
#include "ukca/modules/ukca_mode_setup.hpp"
#include "interfaces/physics_schemes_interface/ukca/modules/ukca_scavenging_mod.hpp"
#include "interfaces/physics_schemes_interface/ukca/modules/um_ukca_init_mod.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"
#include "science/physics_schemes/um/modules/timestep_mod.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"

namespace lfric::physics::casim {

// casim_ukca_tracer_column (casim_ukca_tracer_mod.f90)
A2<double> casim_ukca_tracer_column(int nlayers, int wb, const double* const tr[21]) {
  namespace um = uk::um_ukca_init_mod;
  const std::string* fld[21] = {
      &um::fldname_n_ait_sol, &um::fldname_ait_sol_su, &um::fldname_ait_sol_bc, &um::fldname_ait_sol_om,
      &um::fldname_n_acc_sol, &um::fldname_acc_sol_su, &um::fldname_acc_sol_bc, &um::fldname_acc_sol_om,
      &um::fldname_acc_sol_ss, &um::fldname_n_cor_sol, &um::fldname_cor_sol_su, &um::fldname_cor_sol_bc,
      &um::fldname_cor_sol_om, &um::fldname_cor_sol_ss, &um::fldname_n_ait_ins, &um::fldname_ait_ins_bc,
      &um::fldname_ait_ins_om, &um::fldname_n_acc_ins, &um::fldname_acc_ins_du, &um::fldname_n_cor_ins,
      &um::fldname_cor_ins_du};
  const int tr_ukca = nlsizes_namelist_mod::tr_ukca;
  A2<double> t(0, nlayers, 1, tr_ukca, 0.0);
  for (int n = 1; n <= tr_ukca; ++n) {
    std::string tn = um::tracer_names(n);
    while (!tn.empty() && tn.back() == ' ') tn.pop_back();
    for (int i = 0; i < 21; ++i) {
      if (tn == *fld[i]) {
        for (int k = 0; k <= nlayers; ++k) t(k, n) = tr[i][wb + k];
        break;
      }
    }
  }
  return t;
}

// examine_ukca_aerosol_column (casim_activation_in_um_mod.f90)
void examine_ukca_aerosol_column(A2<double>& tracer_ukca, const A1<double>& t_col, const A1<double>& p_col,
                                 const A1<double>& rho_col) {
  namespace ms = uk::ukca_mode_setup;
  using mphys_parameters::nz;
  using mphys_switches::aero_index;
  using uk::ukca_scavenging_mod::mmr_index_um;
  using uk::ukca_scavenging_mod::nmr_index_um;
  auto& gv = uk::ukca_config_specification_mod::glomap_variables;
  constexpr double mmw = uk::ukca_constants::mmw;
  constexpr double rho_water = water_constants_mod::rho_water;
  const double boltzmann = uk::chemistry_constants_mod::boltzmann;
  constexpr double zero = 0.0, rcrit_high = 999.0;
  const double eps_1 = DBL_EPSILON;
  const int k_end = t_col.ub(1);
  const int top_level = std::min(k_end, nz);
  A1<double> aird(1, nz);
  int jmode = 0;
  for (int k = 1; k <= top_level; ++k) {
    const double density = micro_main::aerochem(k).density(1);
    aird(k) = p_col(k) / (t_col(k) * boltzmann);
    for (int imode = 1; imode <= aero_index.nccn; ++imode) {
      double mode_N = zero, mode_M = zero, bk_numerator = zero, volume = zero, mode_Bk = zero;
      if (imode == aero_index.i_aitken)
        jmode = ms::mode_ait_sol;
      else if (imode == aero_index.i_accum)
        jmode = ms::mode_acc_sol;
      else if (imode == aero_index.i_coarse)
        jmode = ms::mode_cor_sol;
      if (gv.mode(jmode)) {
        int i_cpt = nmr_index_um(jmode);
        mode_N = tracer_ukca(k, i_cpt) * aird(k) / rho_col(k);
        for (int icp = 1; icp <= gv.ncp; ++icp) {
          if (gv.component(jmode, icp)) {
            i_cpt = mmr_index_um(jmode, icp);
            mode_M = mode_M + tracer_ukca(k, i_cpt);
            bk_numerator = bk_numerator + gv.no_ions(icp) * mmw * tracer_ukca(k, i_cpt) / (rho_water * gv.mm(icp));
            volume = volume + tracer_ukca(k, i_cpt) / gv.rhocomp(icp);
          }
        }
        mode_Bk = volume > zero ? bk_numerator / volume : zero;
      }
      aerosol_phys& ap = micro_main::aerophys(k);
      aerosol_chem& ac = micro_main::aerochem(k);
      if (mode_N > thresholds::ccn_tidy && mode_M > thresholds::ccn_tidy * eps_1 && mode_Bk > zero) {
        ap.N(imode) = mode_N;
        ap.M(imode) = mode_M;
        ap.rd(imode) = MNtoRm(mode_M, mode_N, density, ap.sigma(imode));
        ac.bk(imode) = mode_Bk;
      } else {
        ap.N(imode) = zero;
        ap.M(imode) = zero;
        ap.rd(imode) = zero;
        ac.bk(imode) = zero;
      }
    }
    aerosol_active& a = micro_main::aeroact(k);
    a.nact = zero;
    a.mact = zero;
    a.rcrit = rcrit_high;
    a.mact_mean = zero;
    a.nact2 = zero;
    a.nact1 = zero;
    a.mact1 = zero;
    a.rcrit1 = rcrit_high;
    a.rcrit2 = rcrit_high;
    a.mact2 = zero;
    a.mact2_mean = zero;
    a.mact1_mean = zero;
    a.nratio1 = zero;
    a.nratio2 = zero;
  }
  if (!casim_switches::l_casim_warm_only) {
    for (int k = 1; k <= nz; ++k) {
      const double density = micro_main::dustchem(k).density(1);
      for (int imode = 1; imode <= aero_index.nin; ++imode) {
        double mode_N = zero, mode_M = zero;
        if (imode == aero_index.i_coarse_dust) jmode = ms::mode_cor_insol;
        if (imode == aero_index.i_accum_dust) jmode = ms::mode_acc_insol;
        if (gv.mode(jmode)) {
          int i_cpt = nmr_index_um(jmode);
          mode_N = tracer_ukca(k, i_cpt) * aird(k) / rho_col(k);
          for (int icp = 1; icp <= gv.ncp; ++icp) {
            if (gv.component(jmode, icp)) {
              i_cpt = mmr_index_um(jmode, icp);
              mode_M = mode_M + tracer_ukca(k, i_cpt);
            }
          }
        }
        if (mode_M < zero || mode_N < zero) {
          if (mode_M < zero) mode_M = thresholds::aeromass_small;
          if (mode_N < zero) mode_N = thresholds::aeronumber_small;
        }
        aerosol_phys& dp = micro_main::dustphys(k);
        dp.N(imode) = mode_N;
        dp.M(imode) = mode_M;
        dp.rd(imode) = MNtoRm(mode_M, mode_N, density, dp.sigma(imode));
      }
      aerosol_active& d = micro_main::dustact(k);
      d.nact = zero;
      d.mact = zero;
      d.rcrit = rcrit_high;
      d.mact_mean = zero;
      d.nact1 = zero;
      d.nratio1 = zero;
      d.mact1 = zero;
      d.rcrit1 = rcrit_high;
      d.mact1_mean = zero;
      d.mact2 = zero;
      d.nact2 = zero;
      d.nratio2 = zero;
      d.rcrit2 = rcrit_high;
      d.mact2_mean = zero;
      d.mact3 = zero;
      d.nact3 = zero;
      d.nratio3 = zero;
      d.rcrit3 = rcrit_high;
      d.mact3_mean = zero;
    }
  }
}

// activate_column_ukca (casim_activation_in_um_mod.f90)
void activate_column_ukca(const A1<double>& cloud_mass_post_qtbal, const A1<double>& cloud_mass_pre_ap2,
                          const A1<double>& rho_col, const A1<double>& t_col, const A1<double>& p_col,
                          const A1<double>& cf_liquid, const A1<double>& cf_liquid_pre_ap2, const A1<double>& w_tke,
                          A1<double>& cloudnumber_col, A2<double>& tracer_ukca_col) {
  using condensation::dmac_all;
  using condensation::dmad_all;
  using condensation::dnccn_all;
  using condensation::dnccnd_all;
  using mphys_switches::aero_index;
  const double timestep = timestep_mod::timestep, recip_timestep = timestep_mod::recip_timestep;
  constexpr double zero = 0.0;
  const int top_level = std::min(mphys_parameters::nz, t_col.ub(1));
  examine_ukca_aerosol_column(tracer_ukca_col, t_col, p_col, rho_col);
  double dnumber = uninit_value<double>(), dnumber_d = uninit_value<double>(), dnumber_a = uninit_value<double>();
  double dmac = uninit_value<double>(), dmad = uninit_value<double>();
  double smax, ait_cdnc, accum_cdnc, tot_cdnc, activated_cloud, activated_arg;
  for (int k = 1; k <= top_level; ++k) {
    const double delta_mass = cloud_mass_post_qtbal(k) - cloud_mass_pre_ap2(k);
    const double delta_cfliq = cf_liquid(k) - cf_liquid_pre_ap2(k);
    double w_cloud_number = cloudnumber_col(k);
    if (delta_mass > zero && cloud_mass_post_qtbal(k) > thresholds::ql_tidy && cf_liquid(k) > thresholds::cfliq_small) {
      activate(timestep, cloud_mass_post_qtbal(k), w_cloud_number, w_tke(k), rho_col(k), dnumber, dmac, t_col(k),
               p_col(k), cf_liquid(k), cf_liquid_pre_ap2(k), micro_main::aerophys(k), micro_main::aerochem(k),
               micro_main::aeroact(k), micro_main::dustphys(k), micro_main::dustchem(k), micro_main::dustliq(k),
               dnccn_all, dmac_all, dnumber_d, dmad, dnccnd_all, dmad_all, smax, ait_cdnc, accum_cdnc, tot_cdnc,
               activated_arg, activated_cloud);
      dnumber_a = dnumber;
    } else if (cloud_mass_post_qtbal(k) < thresholds::ql_tidy || cf_liquid(k) < thresholds::cfliq_small) {
      dnumber = -w_cloud_number * recip_timestep;
      w_cloud_number = zero;
    } else {
      if (delta_cfliq < zero) {
        dnumber = w_cloud_number * delta_cfliq / cf_liquid_pre_ap2(k) * recip_timestep;
        dmac = zero;
        dnumber_a = dnumber;
        dmac_all(aero_index.i_accum) = dmac;
        dnccn_all(aero_index.i_accum) = dnumber_a;
        dnumber_d = zero;
        for (int i = dnccnd_all.lb(1); i <= dnccnd_all.ub(1); ++i) dnccnd_all(i) = zero;
        for (int i = dmad_all.lb(1); i <= dmad_all.ub(1); ++i) dmad_all(i) = zero;
      } else {
        dnumber = zero;
        dnumber_a = zero;
        for (int i = dnccn_all.lb(1); i <= dnccn_all.ub(1); ++i) dnccn_all(i) = zero;
        dmac = zero;
        for (int i = dmac_all.lb(1); i <= dmac_all.ub(1); ++i) dmac_all(i) = zero;
        dnumber_d = zero;
        for (int i = dnccnd_all.lb(1); i <= dnccnd_all.ub(1); ++i) dnccnd_all(i) = zero;
        for (int i = dmad_all.lb(1); i <= dmad_all.ub(1); ++i) dmad_all(i) = zero;
      }
    }
    w_cloud_number = fmax2(w_cloud_number + (dnumber * timestep), zero);
    cloudnumber_col(k) = w_cloud_number;
  }
  (void)dnumber_a; (void)dmac; (void)dmad; (void)dnumber_d;
}

}  // namespace lfric::physics::casim
