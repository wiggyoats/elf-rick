// casim_kernel_mod: interface to the CASIM microphysics (per column), ported from the Fortran kernel.
#include "physics/kernels/casim.hpp"

#include <cmath>
#include <stdexcept>

#include "physics/casim/casim_init.hpp"
#include "physics/casim/casim_switches.hpp"
#include "physics/casim/generic_diagnostic_variables.hpp"
#include "physics/casim/casim_diagnostics_mod.hpp"
#include "physics/casim/micro_main.hpp"
#include "physics/casim/thresholds.hpp"
#include "physics/fortran.hpp"
#include "physics/kcap.hpp"
#include "physics/um/farray.hpp"
#include "physics/um/mphys_air_density_mod.hpp"
#include "physics/um/modules/cderived_mod.hpp"
#include "physics/um/modules/cloud_inputs_mod.hpp"
#include "physics/um/modules/extrusion_config_mod.hpp"
#include "physics/um/modules/microphysics_config_mod.hpp"
#include "physics/um/modules/mphys_inputs_mod.hpp"
#include "physics/um/modules/pc2_constants_mod.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"
#include "physics/um/modules/timestep_mod.hpp"
#include "physics/um/modules/water_constants_mod.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics {

namespace {

using namespace casim;
using casim::generic_diagnostic_variables::casdiags;

constexpr double min_cdnc_sea_ice = 5.0e+06;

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
  if (r.get("murk_data").count() > 1) throw std::runtime_error("casim: murk_prognostic not ported");
  if (r.get("refl_tot_data").count() > 1 || r.get("refl_1km_data").count() > 1)
    throw std::runtime_error("casim: radar reflectivity diagnostics not ported");
  const bool l_superc_liq = r.get("superc_liq_data").count() > 1;
  const bool l_superc_rain = r.get("superc_rain_data").count() > 1;
  double* superc_liq = r.r8("superc_liq_data");
  double* superc_rain = r.r8("superc_rain_data");
  double* conv_ppn_frac = r.r8("conv_ppn_frac_data");
  const bool l_conv_ppn = r.get("conv_ppn_frac_data").count() > 1;
  const bool ls_graup_3d_flag = casim_diagnostics_mod::ls_graup_3d_flag;
  if (casim::casim_switches::l_ukca_aerosol) throw std::runtime_error("casim: UKCA aerosol not ported");

  const int np = undf_wth / (nlayers + 1);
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
    cfrain(nl, 1, 1) = 0.0;
    cfgr(nl, 1, 1) = 0.0;
    for (int k = nl - 1; k >= 1; --k) {
      cfrain(k, 1, 1) = fmax2(fmax2(cfrain(k + 1, 1, 1), cfliq(k, 1, 1)), cfsnow(k, 1, 1));
      cfgr(k, 1, 1) = cfrain(k, 1, 1);
    }

    casdiags.l_graupfall_3d = ls_graup_3d_flag;
    casdiags.l_radar = false;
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
