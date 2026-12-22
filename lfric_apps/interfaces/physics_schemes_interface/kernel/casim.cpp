// casim_kernel_mod: interface to the CASIM microphysics (per column), ported from the Fortran kernel.
#include "interfaces/physics_schemes_interface/kernel/casim.hpp"

#include <cfloat>
#include <cmath>
#include <string>
#include <stdexcept>

#include "interfaces/physics_schemes_interface/casim/casim_init.hpp"
#include "science/physics_schemes/casim/casim_switches.hpp"
#include "interfaces/physics_schemes_interface/casim/casim_ukca_aerosol.hpp"
#include "casim/casim_reflec_mod.hpp"
#include "casim/generic_diagnostic_variables.hpp"
#include "interfaces/physics_schemes_interface/casim/casim_diagnostics_mod.hpp"
#include "casim/micro_main.hpp"
#include "casim/thresholds.hpp"
#include "support/fortran.hpp"
#include "support/kcap.hpp"
#include "support/farray.hpp"
#include "science/physics_schemes/um/mphys_air_density_mod.hpp"
#include "science/physics_schemes/um/modules/cderived_mod.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/extrusion_config_mod.hpp"
#include "science/physics_schemes/um/modules/microphysics_config_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/pc2_constants_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/timestep_mod.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "ukca/modules/chemistry_constants_mod.hpp"
#include "ukca/modules/ukca_config_specification_mod.hpp"
#include "ukca/modules/ukca_constants.hpp"
#include "ukca/modules/ukca_mode_setup.hpp"
#include "interfaces/physics_schemes_interface/ukca/modules/ukca_scavenging_mod.hpp"
#include "interfaces/physics_schemes_interface/ukca/modules/um_ukca_init_mod.hpp"
#include "interfaces/physics_schemes_interface/ukca/um_ukca_init.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"

namespace lfric::physics {

namespace {

using namespace casim;
using casim::generic_diagnostic_variables::casdiags;

constexpr double min_cdnc_sea_ice = 5.0e+06;

// casim_ukca_tracer_column (support/casim_ukca_tracer_mod.f90) and aerosol_extract_convert
// (large_scale_precipitation/CASIM/aerosol_extract_convert_mod.f90) for one column: the CASIM aerosol modes
// (aer[0..5] soluble Aitken/accumulation/coarse mass and number, aer[8..9] coarse dust, aer[13..14] accumulation
// dust, aer[17..19] the soluble modes' hygroscopicity) from the GLOMAP mode tracers.
void casim_glomap_aerosol(int nl, int wb, const double* const tr[21], const char* const names[21][2],
                          const double* exner, const double* theta, double p_zero, double kappa, A3<double>& rho,
                          A3<double>* aer) {
  namespace ms = uk::ukca_mode_setup;
  (void)names;
  A2<double> tracer = casim_ukca_tracer_column(nl, wb, tr);
  A1<double> p_layer(0, nl), t_work(1, nl);
  for (int k = 0; k <= nl; ++k) p_layer(k) = p_zero * frpow(exner[wb + k], 1.0 / kappa);
  for (int k = 1; k <= nl; ++k) t_work(k) = exner[wb + k] * theta[wb + k];

  // aerosol_extract_convert
  auto& gv = uk::ukca_config_specification_mod::glomap_variables;
  using uk::ukca_scavenging_mod::mmr_index_um;
  using uk::ukca_scavenging_mod::nmr_index_um;
  constexpr double mmw = uk::ukca_constants::mmw;
  constexpr double rho_water = water_constants_mod::rho_water;
  const double boltzmann = uk::chemistry_constants_mod::boltzmann;
  constexpr double rmdi = -32768.0 * 32768.0;
  constexpr double real_eps = DBL_EPSILON;
  A3<double>& ait_m = aer[0]; A3<double>& ait_n = aer[1];
  A3<double>& acc_m = aer[2]; A3<double>& acc_n = aer[3];
  A3<double>& cor_m = aer[4]; A3<double>& cor_n = aer[5];
  A3<double>& cdu_m = aer[8]; A3<double>& cdu_n = aer[9];
  A3<double>& adu_m = aer[13]; A3<double>& adu_n = aer[14];
  A3<double>& ait_bk = aer[17]; A3<double>& acc_bk = aer[18]; A3<double>& cor_bk = aer[19];
  A1<double> ait_v(1, nl, 0.0), acc_v(1, nl, 0.0), cor_v(1, nl, 0.0);
  for (int k = 1; k <= nl; ++k) {
    ait_m(k, 1, 1) = 0.0; acc_m(k, 1, 1) = 0.0; cor_m(k, 1, 1) = 0.0;
    adu_m(k, 1, 1) = 0.0; cdu_m(k, 1, 1) = 0.0;
    ait_bk(k, 1, 1) = 0.0; acc_bk(k, 1, 1) = 0.0; cor_bk(k, 1, 1) = 0.0;
  }
  for (int imode = ms::mode_ait_sol; imode <= ms::mode_cor_insol; ++imode) {
    if (!gv.mode(imode)) continue;
    for (int icp = 1; icp <= gv.ncp; ++icp) {
      if (!gv.component(imode, icp)) continue;
      const int i_cpt = mmr_index_um(imode, icp);
      auto sol = [&](A3<double>& m, A3<double>& bk, A1<double>& v) {
        for (int k = 1; k <= nl; ++k) {
          m(k, 1, 1) = m(k, 1, 1) + tracer(k, i_cpt);
          bk(k, 1, 1) = bk(k, 1, 1) + gv.no_ions(icp) * mmw * tracer(k, i_cpt) / (rho_water * gv.mm(icp));
          v(k) = v(k) + tracer(k, i_cpt) / gv.rhocomp(icp);
        }
      };
      switch (imode) {
        case ms::mode_ait_sol: sol(ait_m, ait_bk, ait_v); break;
        case ms::mode_acc_sol: sol(acc_m, acc_bk, acc_v); break;
        case ms::mode_cor_sol: sol(cor_m, cor_bk, cor_v); break;
        case ms::mode_acc_insol:
          for (int k = 1; k <= nl; ++k) adu_m(k, 1, 1) = adu_m(k, 1, 1) + tracer(k, i_cpt);
          break;
        case ms::mode_cor_insol:
          for (int k = 1; k <= nl; ++k) cdu_m(k, 1, 1) = cdu_m(k, 1, 1) + tracer(k, i_cpt);
          break;
        default: break;
      }
    }
    const int i_cpt = nmr_index_um(imode);
    A3<double>* num = nullptr;
    switch (imode) {
      case ms::mode_ait_sol: num = &ait_n; break;
      case ms::mode_acc_sol: num = &acc_n; break;
      case ms::mode_cor_sol: num = &cor_n; break;
      case ms::mode_acc_insol: num = &adu_n; break;
      case ms::mode_cor_insol: num = &cdu_n; break;
      default: break;
    }
    if (num) {
      for (int k = 1; k <= nl; ++k) {
        const double aird = p_layer(k) / (t_work(k) * boltzmann);
        (*num)(k, 1, 1) = tracer(k, i_cpt) * aird / rho(k, 1, 1);
      }
    }
  }
  // (the Aitken test is on the volume; the accumulation and coarse tests are on the hygroscopicity itself)
  for (int k = 1; k <= nl; ++k)
    ait_bk(k, 1, 1) = std::fabs(ait_v(k)) < real_eps ? rmdi : ait_bk(k, 1, 1) / ait_v(k);
  for (int k = 1; k <= nl; ++k)
    acc_bk(k, 1, 1) = std::fabs(acc_bk(k, 1, 1)) < real_eps ? rmdi : acc_bk(k, 1, 1) / acc_v(k);
  for (int k = 1; k <= nl; ++k)
    cor_bk(k, 1, 1) = std::fabs(cor_bk(k, 1, 1)) < real_eps ? rmdi : cor_bk(k, 1, 1) / cor_v(k);
}

void run(kcap::Record& r, const kcap::Context& ctx) {
  const auto& nml = ctx.config;
  timestep_mod::init(nml);
  planet_constants_mod::init(nml);
  extrusion_config_mod::init_planet_radius(nml);
  mphys_inputs_mod::init(nml);
  cloud_inputs_mod::init_precip_cloud(nml);
  microphysics_config_mod::init_casim(nml);
  casim_init(nml);
  static bool dl = false;
  if (!dl) { cderived_mod::init(nml, r.i4s("undf_wtheta")); dl = true; }

  using planet_constants_mod::kappa;
  using planet_constants_mod::p_zero;
  using extrusion_config_mod::planet_radius;
  using water_constants_mod::tm;
  const double timestep = timestep_mod::timestep;
  const double recip_timestep = timestep_mod::recip_timestep;
  const double ql_tidy = casim::thresholds::ql_tidy, qi_tidy = casim::thresholds::qi_tidy;
  const double cfliq_small = casim::thresholds::cfliq_small;
  const int nlayers = r.i4s("nlayers_mr_n");
  const int ndf_wth = r.i4s("ndf_wtheta"), undf_wth = r.i4s("undf_wtheta");
  const int ndf_w3 = r.i4s("ndf_w3"), ndf_2d = r.i4s("ndf_ads1_ls_rain");
  const int32_t* map_wth = r.i4("map_wtheta");
  const int32_t* map_w3 = r.i4("map_w3");
  const int32_t* map_2d = r.i4("map_ads1_ls_rain");

  const double* mv_wth = r.r8("mr_n_data");
  const double* ml_wth = r.r8("mr_n_1_data");
  const double* mi_wth = r.r8("mr_n_2_data");
  const double* mr_wth = r.r8("mr_n_3_data");
  const double* mg_wth = r.r8("mr_n_4_data");
  const double* ms_wth = r.r8("mr_n_5_data");
  const double* cfl_wth = r.r8("cfl_in_data");
  const double* cff_wth = r.r8("cff_in_data");
  const double* bcf_wth = r.r8("bcf_in_data");
  double* nl_mphys = r.r8("nl_mphys_data");
  double* nr_mphys = r.r8("nr_mphys_data");
  double* ni_mphys = r.r8("ni_mphys_data");
  double* ns_mphys = r.r8("ns_mphys_data");
  double* ng_mphys = r.r8("ng_mphys_data");
  const double* w_phys = r.r8("w_in_wth_data");
  const double* theta_in_wth = r.r8("theta_data");
  const double* exner_in_wth = r.r8("exner_in_wth_data");
  const double* wetrho_in_w3 = r.r8("wetrho_in_w3_data");
  const double* dry_rho_in_w3 = r.r8("dry_rho_in_w3_data");
  const double* dry_rho_in_wth = r.r8("rho_in_wth_data");
  const double* u_in_w3 = r.r8("u_in_w3_data");
  const double* v_in_w3 = r.r8("v_in_w3_data");
  const double* height_w3 = r.r8("height_w3_data");
  const double* height_wth = r.r8("height_wth_data");
  double* dmv_wth = r.r8("dmr_mphys_data");
  double* dml_wth = r.r8("dmr_mphys_1_data");
  double* dmi_wth = r.r8("dmr_mphys_2_data");
  double* dmr_wth = r.r8("dmr_mphys_3_data");
  double* dmg_wth = r.r8("dmr_mphys_4_data");
  double* dms_wth = r.r8("dmr_mphys_5_data");
  double* dcfl_wth = r.r8("dcfl_data");
  double* dcff_wth = r.r8("dcff_data");
  double* dbcf_wth = r.r8("dbcf_data");
  double* ls_rain_2d = r.r8("ls_rain_data");
  double* ls_snow_2d = r.r8("ls_snow_data");
  double* ls_graup_2d = r.r8("ls_graup_data");
  double* lsca_2d = r.r8("lsca_2d_data");
  double* ls_rain_3d = r.r8("ls_rain_3d_data");
  double* ls_snow_3d = r.r8("ls_snow_3d_data");
  double* ls_graup_3d = r.r8("ls_graup_3d_data");
  double* theta_inc = r.r8("theta_inc_data");
  double* cloud_drop_no_conc = r.r8("cloud_drop_no_conc_data");
  // murk_prognostic: the washout of the murk by the rain and snow falling (the murk field is allocated with the prognostic one)
  const bool murk_prognostic = nml.get_logical("aerosol", "murk_prognostic", false);
  if (murk_prognostic && r.get("murk_data").count() <= 1) throw std::runtime_error("casim: murk_prognostic without a murk field");
  double* murk = murk_prognostic ? r.r8("murk_data") : nullptr;
  double* refl_tot = r.get("refl_tot_data").count() > 1 ? r.r8("refl_tot_data") : nullptr;
  double* refl_1km = r.get("refl_1km_data").count() > 1 ? r.r8("refl_1km_data") : nullptr;
  const bool l_superc_liq = r.get("superc_liq_data").count() > 1;
  const bool l_superc_rain = r.get("superc_rain_data").count() > 1;
  double* superc_liq = r.r8("superc_liq_data");
  double* superc_rain = r.r8("superc_rain_data");
  double* conv_ppn_frac = r.r8("conv_ppn_frac_data");
  const bool l_conv_ppn = r.get("conv_ppn_frac_data").count() > 1;
  const bool ls_graup_3d_flag = casim_diagnostics_mod::ls_graup_3d_flag;
  // the owned cells (undf_wtheta also counts the halo columns of a multi-rank run; a capture of one rank has none)
  const int np = r.has("kcap_loop_stop") ? r.i4s("kcap_loop_stop") : undf_wth / (nlayers + 1);
  const bool l_glomap = casim::casim_switches::l_ukca_aerosol && mphys_inputs_mod::casim_aerosol_option > 0;
  // the GLOMAP mode tracers (casim_ukca_tracer_column), in the Fortran's argument order
  static const char* const ukca_tracer_args[21][2] = {
      {"n_ait_sol_data", "n_ait_sol"}, {"ait_sol_su_data", "ait_sol_su"}, {"ait_sol_bc_data", "ait_sol_bc"},
      {"ait_sol_om_data", "ait_sol_om"}, {"n_acc_sol_data", "n_acc_sol"}, {"acc_sol_su_data", "acc_sol_su"},
      {"acc_sol_bc_data", "acc_sol_bc"}, {"acc_sol_om_data", "acc_sol_om"}, {"acc_sol_ss_data", "acc_sol_ss"},
      {"n_cor_sol_data", "n_cor_sol"}, {"cor_sol_su_data", "cor_sol_su"}, {"cor_sol_bc_data", "cor_sol_bc"},
      {"cor_sol_om_data", "cor_sol_om"}, {"cor_sol_ss_data", "cor_sol_ss"}, {"n_ait_ins_data", "n_ait_ins"},
      {"ait_ins_bc_data", "ait_ins_bc"}, {"ait_ins_om_data", "ait_ins_om"}, {"n_acc_ins_data", "n_acc_ins"},
      {"acc_ins_du_data", "acc_ins_du"}, {"n_cor_ins_data", "n_cor_ins"}, {"cor_ins_du_data", "cor_ins_du"}};
  const double* ukca_tr[21] = {};
  if (l_glomap) {
    // the model runs um_ukca_init at start-up
    uk::um_ukca_init(nml, np, nml.get_real("timestepping", "dt"));
    for (int i = 0; i < 21; ++i) ukca_tr[i] = r.r8(ukca_tracer_args[i][0]);
  }

  const int nl = nlayers;
  for (int cell = 1; cell <= np; ++cell) {
    const int wb = map_wth[(cell - 1) * ndf_wth] - 1;  // 0-based index of level 0
    const int w3b = map_w3[(cell - 1) * ndf_w3] - 1;   // 0-based index of w3 level 1 (k = 1)
    const int b2 = map_2d[(cell - 1) * ndf_2d] - 1;
    auto WTH = [&](const double* a, int k) -> double { return a[wb + k]; };
    auto W3 = [&](const double* a, int k) -> double { return a[w3b + k - 1]; };

    if (mphys_inputs_mod::casim_iopt_act > mphys_inputs_mod::fixed_number ||
        microphysics_config_mod::casim_cdnc_opt == microphysics_config_mod::casim_cdnc_opt_fixed) {
      for (int k = 0; k <= nlayers; ++k) {
        if (cfl_wth[wb + k] > 0.001)
          cloud_drop_no_conc[wb + k] = fmax2(nl_mphys[wb + k] * dry_rho_in_wth[wb + k] / cfl_wth[wb + k], min_cdnc_sea_ice);
        else
          cloud_drop_no_conc[wb + k] = min_cdnc_sea_ice;
      }
    } else if (microphysics_config_mod::casim_cdnc_opt == microphysics_config_mod::casim_cdnc_opt_external) {
      for (int k = 1; k <= nlayers; ++k) {
        if (ml_wth[wb + k] > ql_tidy)
          nl_mphys[wb + k] = cloud_drop_no_conc[wb + k] * cfl_wth[wb + k] / dry_rho_in_wth[wb + k];
        else
          nl_mphys[wb + k] = 0.0;
      }
    }

    // initialisation of non-prognostic variables
    A1<double> r_theta_levels(0, nl), r_rho_levels(1, nl), rho_r2(1, nl), dry_rho(1, nl);
    A1<double> q_work(1, nl), rhodz_dry(1, nl), rhodz_moist(1, nl), deltaz(1, nl);
    r_theta_levels(0) = height_wth[wb] + planet_radius;
    for (int k = 1; k <= nl; ++k) {
      r_rho_levels(k) = W3(height_w3, k) + planet_radius;
      r_theta_levels(k) = WTH(height_wth, k) + planet_radius;
      rho_r2(k) = W3(wetrho_in_w3, k) * fipow(r_rho_levels(k), 2);
      dry_rho(k) = W3(dry_rho_in_w3, k);
    }
    mphys_air_density(1, nl, &r_theta_levels(0), &r_rho_levels(1), &dry_rho(1), &rho_r2(1), &rhodz_dry(1),
                      &rhodz_moist(1), &deltaz(1));

    auto mk = [&]() { return A3<double>(1, nl, 1, 1, 1, 1, 0.0); };
    A3<double> qv = mk(), qc = mk(), qr = mk(), nc = mk(), nr = mk(), m3r = mk(), qi = mk(), qs = mk(), qg = mk(),
               ni = mk(), ns = mk(), ng = mk(), m3s = mk(), m3g = mk(), th = mk();
    A3<double> aer[20];
    for (auto& a : aer) a = mk();
    A3<double> pii = mk(), p = mk(), rho = mk(), w = mk(), tke = mk(), dz = mk(), cfliq = mk(), cfice = mk(),
               cfsnow = mk(), cfrain = mk(), cfgr = mk();
    A3<double> dqv = mk(), dqc = mk(), dqr = mk(), dnc = mk(), dnr = mk(), dm3r = mk(), dqi = mk(), dqs = mk(),
               dqg = mk(), dni = mk(), dns = mk(), dng = mk(), dm3s = mk(), dm3g = mk(), dth = mk();
    A3<double> daer[17];
    for (auto& a : daer) a = mk();

    for (int k = 1; k <= nl; ++k) {
      qv(k, 1, 1) = mv_wth[wb + k];
      qc(k, 1, 1) = ml_wth[wb + k];
      qr(k, 1, 1) = mr_wth[wb + k];
      nc(k, 1, 1) = nl_mphys[wb + k];
      nr(k, 1, 1) = nr_mphys[wb + k];
      m3r(k, 1, 1) = 0.0;
      qi(k, 1, 1) = mi_wth[wb + k];
      qs(k, 1, 1) = ms_wth[wb + k];
      qg(k, 1, 1) = mg_wth[wb + k];
      ni(k, 1, 1) = ni_mphys[wb + k];
      ns(k, 1, 1) = ns_mphys[wb + k];
      ng(k, 1, 1) = ng_mphys[wb + k];
      th(k, 1, 1) = theta_in_wth[wb + k];
      pii(k, 1, 1) = exner_in_wth[wb + k];
      p(k, 1, 1) = p_zero * frpow(exner_in_wth[wb + k], 1.0 / kappa);
      dz(k, 1, 1) = deltaz(k);
      rho(k, 1, 1) = rhodz_dry(k) / dz(k, 1, 1);
      w(k, 1, 1) = w_phys[wb + k];
      tke(k, 1, 1) = 0.1;
      cfliq(k, 1, 1) = cfl_wth[wb + k];
      cfsnow(k, 1, 1) = cff_wth[wb + k];
      cfice(k, 1, 1) = cfsnow(k, 1, 1);
    }
    // Overwrite the zeroed aerosol above with the GLOMAP modal aerosol
    if (l_glomap) casim_glomap_aerosol(nl, wb, ukca_tr, ukca_tracer_args, exner_in_wth, theta_in_wth, p_zero, kappa,
                                       rho, aer);

    cfrain(nl, 1, 1) = 0.0;
    cfgr(nl, 1, 1) = 0.0;
    for (int k = nl - 1; k >= 1; --k) {
      cfrain(k, 1, 1) = fmax2(fmax2(cfrain(k + 1, 1, 1), cfliq(k, 1, 1)), cfsnow(k, 1, 1));
      cfgr(k, 1, 1) = cfrain(k, 1, 1);
    }

    casdiags.l_graupfall_3d = ls_graup_3d_flag;
    casdiags.l_radar = refl_tot || refl_1km;
    if (murk_prognostic) casdiags.l_snowfall_3d = true;
    allocate_diagnostic_space(casim_switches::its, casim_switches::ite,
                                                            casim_switches::jts, casim_switches::jte,
                                                            casim_switches::kts, casim_switches::kte);

    // aerosol arrays in the Fortran argument order: sol mass, sol number, accum..., all zero
    shipway_microphysics(
        casim_switches::its, casim_switches::ite, casim_switches::jts, casim_switches::jte, casim_switches::kts,
        casim_switches::kte, timestep, qv, qc, qr, nc, nr, m3r, qi, qs, qg, ni, ns, ng, m3s, m3g, th, aer[0],
        aer[1], aer[2], aer[3], aer[4], aer[5], aer[6], aer[7], aer[8], aer[9], aer[10], aer[11], aer[12], aer[13],
        aer[14], aer[15], aer[16], aer[17], aer[18], aer[19], pii, p, rho, w, tke, dz, cfliq, cfice, cfsnow, cfrain,
        cfgr, dqv, dqc, dqr, dnc, dnr, dm3r, dqi, dqs, dqg, dni, dns, dng, dm3s, dm3g, dth, daer[0], daer[1],
        daer[2], daer[3], daer[4], daer[5], daer[6], daer[7], daer[8], daer[9], daer[10], daer[11], daer[12],
        daer[13], daer[14], daer[15], daer[16], casim_switches::ils, casim_switches::ile, casim_switches::jls,
        casim_switches::jle);

    // Update murk for scavenging washout (scavenging rates in hr/mm, times the time step in s and 3600: s/mm)
    if (murk_prognostic) {
      constexpr double krain = 2.0e-5, ksnow = 2.0e-5;
      const double rrain = krain * timestep * 3600.0;
      const double rsnow = ksnow * timestep * 3600.0;
      for (int k = 1; k <= nl; ++k)
        murk[wb + k] = murk[wb + k] / (1.0 + rrain * casdiags.rainfall_3d(1, 1, k) + rsnow * casdiags.snowfall_3d(1, 1, k));
      murk[wb] = murk[wb + 1];
    }

    for (int k = 1; k <= nl; ++k) {
      theta_inc[wb + k] = dth(k, 1, 1);
      dmv_wth[wb + k] = dqv(k, 1, 1);
      dml_wth[wb + k] = dqc(k, 1, 1);
      dmi_wth[wb + k] = dqi(k, 1, 1);
      dms_wth[wb + k] = dqs(k, 1, 1);
      dmr_wth[wb + k] = dqr(k, 1, 1);
      dmg_wth[wb + k] = dqg(k, 1, 1);
      nl_mphys[wb + k] = nc(k, 1, 1) + dnc(k, 1, 1);
      nr_mphys[wb + k] = nr(k, 1, 1) + dnr(k, 1, 1);
      ni_mphys[wb + k] = ni(k, 1, 1) + dni(k, 1, 1);
      ns_mphys[wb + k] = ns(k, 1, 1) + dns(k, 1, 1);
      ng_mphys[wb + k] = ng(k, 1, 1) + dng(k, 1, 1);
    }
    theta_inc[wb] = theta_inc[wb + 1];
    dmv_wth[wb] = dmv_wth[wb + 1];
    dml_wth[wb] = dml_wth[wb + 1];
    dmi_wth[wb] = dmi_wth[wb + 1];
    dms_wth[wb] = dms_wth[wb + 1];
    dmr_wth[wb] = dmr_wth[wb + 1];
    dmg_wth[wb] = dmg_wth[wb + 1];
    nl_mphys[wb] = nl_mphys[wb + 1];
    nr_mphys[wb] = nr_mphys[wb + 1];
    ni_mphys[wb] = ni_mphys[wb + 1];
    ns_mphys[wb] = ns_mphys[wb + 1];
    ng_mphys[wb] = ng_mphys[wb + 1];

    if (cloud_inputs_mod::i_cld_vn == pc2_constants_mod::i_cld_pc2) {
      constexpr double rh_cfrac_upper = 1.15, rh_cfrac_lower = 0.95;
      constexpr double rcp_rhcfrac_upper_lower = 1.0 / (rh_cfrac_upper - rh_cfrac_lower);
      constexpr double fv_cos_theta_latitude = 1.0;
      using cderived_mod::delta_lambda;
      using cderived_mod::delta_phi;
      using cloud_inputs_mod::cff_spread_rate;
      for (int k = nl - 1; k >= 1; --k) {
        const double ice_above = ms_wth[wb + k + 1] + mi_wth[wb + k + 1] + dms_wth[wb + k + 1] + dmi_wth[wb + k + 1];
        double mwfv;
        if (ice_above > qi_tidy)
          mwfv = casdiags.snowonly_3d(1, 1, k + 1) / ice_above;
        else
          mwfv = 0.0;
        double frac_dep = mwfv * timestep / deltaz(k);
        frac_dep = fmin2(fmax2(frac_dep, 0.0), 1.0);
        double overhang = fmax2(cff_wth[wb + k + 1] + dcff_wth[wb + k + 1] - cff_wth[wb + k], 0.0);
        // u_in_w3(map_w3(1) + k) - u_in_w3(map_w3(1) + k-1): 0-based index w3b + k and w3b + k - 1
        const double dudz2 = (u_in_w3[w3b + k] - u_in_w3[w3b + k - 1]);
        const double dvdz = (v_in_w3[w3b + k] - v_in_w3[w3b + k - 1]);
        const double shear = std::sqrt((dudz2 * dudz2) + (dvdz * dvdz));
        const double horiz_scale = std::sqrt(r_theta_levels(k) * delta_lambda * r_theta_levels(k) * delta_phi *
                                             fv_cos_theta_latitude);
        const double lateral_disp = shear * timestep;
        overhang = overhang + (lateral_disp / horiz_scale);
        double deltacff = fmin2(frac_dep * overhang, 1.0 - cff_wth[wb + k]);
        const double cff_perimeter =
            (2.0 * cff_wth[wb + k]) - (2.0 * cff_wth[wb + k] * cff_wth[wb + k]);
        deltacff = deltacff + (cff_spread_rate * cff_perimeter * timestep);
        deltacff = fmin2(deltacff, 1.0 - cff_wth[wb + k]);
        double deltacf;
        if (cff_wth[wb + k] < 1.0)
          deltacf = fmin2(deltacff, 1.0 - bcf_wth[wb + k]);
        else
          deltacf = 0.0;
        dcff_wth[wb + k] = dcff_wth[wb + k] + deltacff;
        dbcf_wth[wb + k] = dbcf_wth[wb + k] + deltacf;
      }

      A1<double> cff_work(1, nl), cfl_work(1, nl), cf_work(1, nl);
      for (int k = 1; k <= nl; ++k) {
        const double t_pc2 = exner_in_wth[wb + k] * (theta_in_wth[wb + k] + theta_inc[wb + k]);
        double qsi = 0.0;
        const double pk = p(k, 1, 1);
        qsat_mix(&qsi, &t_pc2, &pk, 1);
        cff_work(k) = cff_wth[wb + k] + dcff_wth[wb + k];
        cfl_work(k) = cfl_wth[wb + k] + dcfl_wth[wb + k];
        cf_work(k) = bcf_wth[wb + k] + dbcf_wth[wb + k];
        if (ms_wth[wb + k] + mi_wth[wb + k] + dms_wth[wb + k] + dmi_wth[wb + k] > qi_tidy) {
          if (cff_work(k) < cfliq_small) {
            const double x_cff = (ms_wth[wb + k] + mi_wth[wb + k] + dms_wth[wb + k] + dmi_wth[wb + k] +
                                  mv_wth[wb + k] + dmv_wth[wb + k]) / qsi;
            if (x_cff <= rh_cfrac_lower) cff_work(k) = 0.0;
            if ((x_cff > rh_cfrac_lower) && (x_cff < rh_cfrac_upper))
              cff_work(k) = (x_cff - rh_cfrac_lower) * rcp_rhcfrac_upper_lower;
            if (x_cff >= rh_cfrac_upper) cff_work(k) = 1.0;
          }
        } else {
          cff_work(k) = 0.0;
        }
        cf_work(k) = fmin2(1.0, cfl_work(k) + cff_work(k));
        dcff_wth[wb + k] = cff_work(k) - cff_wth[wb + k];
        dcfl_wth[wb + k] = cfl_work(k) - cfl_wth[wb + k];
        dbcf_wth[wb + k] = cf_work(k) - bcf_wth[wb + k];
      }
      dcfl_wth[wb] = dcfl_wth[wb + 1];
      dcff_wth[wb] = dcff_wth[wb + 1];
      dbcf_wth[wb] = dbcf_wth[wb + 1];
    }

    ls_rain_2d[b2] = casdiags.surfacerainr(1, 1);
    ls_snow_2d[b2] = casdiags.surfacesnowr(1, 1);
    ls_graup_2d[b2] = casdiags.surfacegraupr(1, 1);
    for (int k = 1; k <= nl; ++k) {
      ls_rain_3d[wb + k] = casdiags.rainfall_3d(1, 1, k);
      ls_snow_3d[wb + k] = casdiags.snowonly_3d(1, 1, k);
      if (ls_graup_3d_flag) ls_graup_3d[wb + k] = casdiags.graupfall_3d(1, 1, k);
    }
    lsca_2d[b2] = cfrain(1, 1, 1);

    if (refl_1km)
      for (int k = 1; k <= nl; ++k)
        if (height_wth[wb + k] >= 1000.0) {  // the first level above 1 km
          refl_1km[b2] = casdiags.dbz_tot(1, 1, k);
          break;
        }
    if (refl_tot) {
      refl_tot[wb] = casim::casim_reflec_mod::ref_lim;
      for (int k = 1; k <= nl; ++k) refl_tot[wb + k] = casdiags.dbz_tot(1, 1, k);
    }

    if (l_superc_liq || l_superc_rain) {
      for (int k = 1; k <= nl; ++k) {
        const double t_work = exner_in_wth[wb + k] * theta_in_wth[wb + k];
        const bool sc = t_work < tm;
        if (l_superc_liq) superc_liq[wb + k] = sc ? ml_wth[wb + k] : 0.0;
        if (l_superc_rain) superc_rain[wb + k] = sc ? mr_wth[wb + k] : 0.0;
      }
    }
    if (l_conv_ppn) {
      conv_ppn_frac[b2] = 0.0;
      for (int k = 1; k <= nl; ++k) {
        const double dqw = (dmv_wth[wb + k] + dml_wth[wb + k]) * rhodz_dry(k);
        conv_ppn_frac[b2] = conv_ppn_frac[b2] + fmax2(-dqw, 0.0);
      }
      conv_ppn_frac[b2] = conv_ppn_frac[b2] * recip_timestep;
    }
    deallocate_diagnostic_space();
  }
}

}  // namespace

LFRIC_KCAP_KERNEL("casim", run);

}  // namespace lfric::physics
