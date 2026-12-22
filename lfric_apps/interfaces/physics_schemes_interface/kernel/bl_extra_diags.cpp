// bl_extra_diags_kernel_mod (lfric_atm interfaces/physics_schemes_interface/source/kernel/bl_extra_diags_kernel_mod.F90):
// the boundary-layer diagnostics thermal speed, wind gusts, visibility (with and without precipitation and dust), fog fraction,
// the probability of visibility below 5 km, and the dew point, over all of the surface, the sea and sea ice, and land.
// The Fortran's per-column arrays are one element (row_length x rows, element (1,1)), and a diagnostic that was not requested is
// an empty field: nullptr here.
#include "interfaces/physics_schemes_interface/kernel/bl_extra_diags.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

#include "support/fortran.hpp"
#include "jules/dewpnt_jls.hpp"
#include "jules/modules/jules_surface_mod.hpp"
#include "support/kcap.hpp"
#include "science/physics_schemes/um/beta_precip.hpp"
#include "science/physics_schemes/um/fog_fr.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_constants_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/visbty_constants_mod.hpp"
#include "science/physics_schemes/um/vis_precip.hpp"
#include "science/physics_schemes/um/visbty.hpp"

namespace lfric::physics {

namespace {
constexpr double rmdi = -32768.0 * 32768.0;
constexpr double nan_value = std::numeric_limits<double>::signaling_NaN();
}  // namespace

void bl_extra_diags_code(int32_t /*nlayers*/, const BlExtraDiagsArgs& a, const int32_t* map_w3, const int32_t* map_wth,
                         const int32_t* map_2d) {
  using namespace visbty_constants_mod;
  const double one_third = 1.0 / 3.0;
  const double c_ws = 1.0 / 24.0, gust_const = 2.29, a_stab = 1.5;
  const bool pct = false, avg = true;
  const int fog_thres = 0, vis5km_thres = 1;  // (0-based)
  const double calc_prob_of_vis = 0.5;
  const double vkman = planet_constants_mod::vkman, c_virtual = planet_constants_mod::c_virtual;
  const double min_ustar = jules_surface_mod::min_ustar;
  const double mprog_min = mphys_constants_mod::mprog_min;
  const double rhcrit1 = cloud_inputs_mod::rhcrit[1];
  const bool l_murk = a.murk_visibility;
  const int32_t w3 = map_w3[0] - 1, wth = map_wth[0] - 1, d2 = map_2d[0] - 1;

  // the single-level fields (the Fortran's (row_length, rows) arrays, element (1,1))
  double ls_rain = nan_value, ls_snow = nan_value, conv_rain = nan_value, conv_snow = nan_value, cca_2d = nan_value,
         p_star = nan_value, rho1 = nan_value, qcf1 = nan_value, qrain1 = nan_value, rain_number = nan_value, snow_number = nan_value, aerosol1 = nan_value, plsp = nan_value,
         t1p5m_loc = nan_value, q1p5m_loc = nan_value, qcl1p5m_loc = nan_value;
  double beta_ls_rain = nan_value, beta_ls_snow = nan_value, beta_c_rain = nan_value, beta_c_snow = nan_value, vis = nan_value,
         vis_ls_precip = nan_value, vis_c_precip = nan_value, vis_no_precip = nan_value, dew_pnt = nan_value,
         vis_with_dust = nan_value, vis_with_precip_dust = nan_value;
  double vis_threshold[n_vis_thresh], pvis[n_vis_thresh];
  double ftl_surf, fqw_surf, wstar3_imp = nan_value, std_dev, gust_contribution, z_on_l, f_stab;
  int icode = 0;

  if (a.wind_gust || a.scale_dep_wind_gust || a.thermal_speed) {
    ftl_surf = a.heat_flux_bl[w3] / a.cp;
    fqw_surf = a.moist_flux_bl[w3];
    wstar3_imp = a.zh[d2] * a.gravity * (ftl_surf / a.t1p5m[d2] + fqw_surf * c_virtual) / a.rho_in_w3[w3];
  }

  if (a.thermal_speed) {
    if (wstar3_imp > std::numeric_limits<double>::min()) {
      if (a.ustar_implicit[d2] > min_ustar) {
        z_on_l = vkman * wstar3_imp / frpow(a.ustar_implicit[d2], 3.0);
        f_stab = a_stab * z_on_l / (1.0 + a_stab * z_on_l);
      } else {
        f_stab = 1.0;
      }
      a.thermal_speed[d2] = f_stab * frpow(wstar3_imp, one_third);
    } else {
      a.thermal_speed[d2] = 0.0;
    }
  }

  if (a.wind_gust || a.scale_dep_wind_gust) {
    if (wstar3_imp > 0.0) {
      std_dev = gust_const * frpow(frpow(a.ustar_implicit[d2], 3.0) + vkman * c_ws * wstar3_imp, one_third);
    } else {
      std_dev = gust_const * a.ustar_implicit[d2];
    }
    gust_contribution =
        std_dev * (1.0 / vkman) *
        std::log((5.0 * std::exp(vkman * a.c_gust) + a.z0m_eff[d2]) / (5.0 + a.z0m_eff[d2]));
    if (a.wind_gust) a.wind_gust[d2] = a.wspd10m[d2] + gust_contribution;
    if (a.scale_dep_wind_gust) a.scale_dep_wind_gust[d2] = a.wspd10m[d2] + a.bl_weight_1dbl[d2] * gust_contribution;
  }

  // map main input fields
  if (a.visibility_no_precip || a.visibility_with_precip || a.vis_with_precip_land || a.vis_with_precip_ssi ||
      a.visibility_with_dust || a.visibility_with_precip_dust || a.fog_fraction || a.fog_fraction_ssi || a.fog_fraction_land ||
      a.vis_prob_5km || a.dew_point || a.dew_point_ssi || a.dew_point_land) {
    p_star = a.p_zero * frpow(a.exner_in_wth[wth + 0], 1.0 / a.kappa);
    if (l_murk) aerosol1 = a.murk[wth + 0];
    t1p5m_loc = a.t1p5m[d2];
    q1p5m_loc = a.q1p5m[d2];
    qcl1p5m_loc = a.qcl1p5m[d2];
  }

  if (a.visibility_with_precip || a.visibility_with_dust || a.visibility_with_precip_dust || a.vis_with_precip_land ||
      a.vis_with_precip_ssi) {
    rho1 = a.wetrho_in_w3[w3];
    qcf1 = a.mci[wth + 1];
    qrain1 = a.mr[wth + 1];
    // (the number prognostics of the visibility calculation: only with CASIM, otherwise they are not used)
    if (a.microphysics_casim) {
      rain_number = a.nr_mphys[wth + 1];
      snow_number = a.ns_mphys[wth + 1];
    }
    ls_rain = a.ls_rain_2d[d2];
    ls_snow = a.ls_snow_2d[d2];
    conv_rain = a.conv_rain_2d[d2];
    conv_snow = a.conv_snow_2d[d2];
    cca_2d = a.cca_2d_in[d2];
    plsp = a.lsca_2d[d2];
  }

  // Visibility
  if (a.visibility_no_precip || a.visibility_with_precip || a.visibility_with_dust || a.visibility_with_precip_dust)
    visbty(&p_star, &t1p5m_loc, &q1p5m_loc, &qcl1p5m_loc, &aerosol1, calc_prob_of_vis, rhcrit1, l_murk, 1, &vis_no_precip);
  if (a.visibility_no_precip) a.visibility_no_precip[d2] = vis_no_precip;

  // Visibility at 1.5 m including precipitation
  if (a.visibility_with_precip || a.visibility_with_dust || a.visibility_with_precip_dust) {
    beta_precip(&ls_rain, &ls_snow, &conv_rain, &conv_snow, &qcf1, &rho1, &t1p5m_loc, &p_star, &plsp, &cca_2d, pct, avg, 1, 1, 1,
                &beta_ls_rain, &beta_ls_snow, &beta_c_rain, &beta_c_snow, &qrain1, &rain_number, &snow_number);
    vis_precip(&vis_no_precip, &plsp, &cca_2d, pct, &beta_ls_rain, &beta_ls_snow, &beta_c_rain, &beta_c_snow, 1, 1, 1, &vis,
               &vis_ls_precip, &vis_c_precip, icode);
  }
  if (a.visibility_with_precip) a.visibility_with_precip[d2] = vis;

  // Visibility at 1.5m with dust: vis_dust's arrays are explicit-shape (1), so t1p5m, acc_ins_du and cor_ins_du are read at
  // their first element (not the column's): UPSTREAM_ISSUES N47.
  if (a.visibility_with_dust || a.visibility_with_precip_dust)
    vis_dust(&vis, a.t1p5m, &p_star, a.acc_ins_du, a.cor_ins_du, &vis_with_dust, &vis_with_precip_dust);
  if (a.visibility_with_dust) a.visibility_with_dust[d2] = vis_with_dust;
  if (a.visibility_with_precip_dust) a.visibility_with_precip_dust[d2] = vis_with_precip_dust;

  // fog fraction
  if (a.fog_fraction || a.vis_prob_5km) {
    for (int k = 0; k < n_vis_thresh; ++k) vis_threshold[k] = vis_thresh[k];
    fog_fr(&p_star, &rhcrit1, 1, 1, &t1p5m_loc, &aerosol1, l_murk, &q1p5m_loc, &qcl1p5m_loc, vis_threshold, pvis, n_vis_thresh);
    if (a.fog_fraction) a.fog_fraction[d2] = pvis[fog_thres];
    if (a.vis_prob_5km) a.vis_prob_5km[d2] = pvis[vis5km_thres];
  }

  // dew point
  if (a.dew_point) {
    if (q1p5m_loc > mprog_min) {
      dewpnt(&q1p5m_loc, &p_star, &t1p5m_loc, 1, &dew_pnt);
    } else {
      dew_pnt = 0.0;
    }
    a.dew_point[d2] = dew_pnt;
  }

  // sea and sea-ice diagnostics. (The Fortran's first test, `.not. associated(vis_with_precip_ssi)`, has no target and is
  // always false, so the screen variables of the sea and sea ice are copied only for the fog fraction or the dew point.)
  if (a.fog_fraction_ssi || a.dew_point_ssi) {
    t1p5m_loc = a.t1p5m_ssi[d2];
    q1p5m_loc = a.q1p5m_ssi[d2];
    qcl1p5m_loc = a.qcl1p5m_ssi[d2];
  }

  if (a.vis_with_precip_ssi) {
    if (t1p5m_loc == 0.0) {
      a.vis_with_precip_ssi[d2] = rmdi;
    } else {
      visbty(&p_star, &t1p5m_loc, &q1p5m_loc, &qcl1p5m_loc, &aerosol1, calc_prob_of_vis, rhcrit1, l_murk, 1, &vis_no_precip);
      beta_precip(&ls_rain, &ls_snow, &conv_rain, &conv_snow, &qcf1, &rho1, &t1p5m_loc, &p_star, &plsp, &cca_2d, pct, avg, 1, 1, 1,
                  &beta_ls_rain, &beta_ls_snow, &beta_c_rain, &beta_c_snow, &qrain1, &rain_number, &snow_number);
      vis_precip(&vis_no_precip, &plsp, &cca_2d, pct, &beta_ls_rain, &beta_ls_snow, &beta_c_rain, &beta_c_snow, 1, 1, 1, &vis,
                 &vis_ls_precip, &vis_c_precip, icode);
      a.vis_with_precip_ssi[d2] = vis;
    }
  }

  if (a.fog_fraction_ssi) {
    vis_threshold[0] = vis_thresh[0];
    fog_fr(&p_star, &rhcrit1, 1, 1, &t1p5m_loc, &aerosol1, l_murk, &q1p5m_loc, &qcl1p5m_loc, vis_threshold, pvis, 1);
    a.fog_fraction_ssi[d2] = pvis[fog_thres];
  }

  if (a.dew_point_ssi) {
    if (q1p5m_loc > mprog_min) {
      dewpnt(&q1p5m_loc, &p_star, &t1p5m_loc, 1, &dew_pnt);
    } else {
      dew_pnt = 0.0;
    }
    a.dew_point_ssi[d2] = dew_pnt;
  }

  // land diagnostics
  if (a.vis_with_precip_land || a.fog_fraction_land || a.dew_point_land) {
    t1p5m_loc = a.t1p5m_land[d2];
    q1p5m_loc = a.q1p5m_land[d2];
    qcl1p5m_loc = a.qcl1p5m_land[d2];
  }

  if (a.vis_with_precip_land) {
    if (t1p5m_loc == 0.0) {
      a.vis_with_precip_land[d2] = rmdi;
    } else {
      visbty(&p_star, &t1p5m_loc, &q1p5m_loc, &qcl1p5m_loc, &aerosol1, calc_prob_of_vis, rhcrit1, l_murk, 1, &vis_no_precip);
      beta_precip(&ls_rain, &ls_snow, &conv_rain, &conv_snow, &qcf1, &rho1, &t1p5m_loc, &p_star, &plsp, &cca_2d, pct, avg, 1, 1, 1,
                  &beta_ls_rain, &beta_ls_snow, &beta_c_rain, &beta_c_snow, &qrain1, &rain_number, &snow_number);
      vis_precip(&vis_no_precip, &plsp, &cca_2d, pct, &beta_ls_rain, &beta_ls_snow, &beta_c_rain, &beta_c_snow, 1, 1, 1, &vis,
                 &vis_ls_precip, &vis_c_precip, icode);
      a.vis_with_precip_land[d2] = vis;
    }
  }

  if (a.fog_fraction_land) {
    vis_threshold[0] = vis_thresh[0];
    fog_fr(&p_star, &rhcrit1, 1, 1, &t1p5m_loc, &aerosol1, l_murk, &q1p5m_loc, &qcl1p5m_loc, vis_threshold, pvis, 1);
    a.fog_fraction_land[d2] = pvis[fog_thres];
  }

  if (a.dew_point_land) {
    if (q1p5m_loc > mprog_min) {
      dewpnt(&q1p5m_loc, &p_star, &t1p5m_loc, 1, &dew_pnt);
    } else {
      dew_pnt = 0.0;
    }
    a.dew_point_land[d2] = dew_pnt;
  }
}

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  const NamelistFile& nml = ctx.config;
  planet_constants_mod::init(nml);
  cloud_inputs_mod::init_precip_cloud(nml);
  if (nml.get_logical("microphysics", "microphysics_casim", false)) {
    // (um_physics_init_mod with CASIM: beta_precip reads x1r, x2r, l_casim and l_psd, which CASIM clears)
    mphys_inputs_mod::init(nml);
    mphys_inputs_mod::x1r = 2.2000e-1;
    mphys_inputs_mod::x2r = 2.2000;
    mphys_inputs_mod::l_psd = false;
  } else {
    mphys_inputs_mod::init_precip(nml);
  }
  const int32_t undf_2d = r.i4s("undf_ads1_zh");
  // a diagnostic that was not requested is the empty field (one value; the others have a value per dof)
  const auto out = [&](const char* n) -> double* { return (r.get(n).count() == 1 && undf_2d > 1) ? nullptr : r.r8(n); };
  BlExtraDiagsArgs a{};
  a.rho_in_w3 = r.r8("rho_in_w3_data");
  a.wetrho_in_w3 = r.r8("wetrho_in_w3_data");
  a.heat_flux_bl = r.r8("heat_flux_bl_data");
  a.moist_flux_bl = r.r8("moist_flux_bl_data");
  a.exner_in_wth = r.r8("exner_in_wth_data");
  a.mci = r.r8("ms_data");
  a.mr = r.r8("mr_data");
  a.nr_mphys = r.r8("nr_mphys_data");
  a.ns_mphys = r.r8("ns_mphys_data");
  a.murk = r.r8("murk_data");
  a.acc_ins_du = r.r8("acc_ins_du_data");
  a.cor_ins_du = r.r8("cor_ins_du_data");
  a.zh = r.r8("zh_data");
  a.t1p5m = r.r8("t1p5m_data");
  a.q1p5m = r.r8("q1p5m_data");
  a.qcl1p5m = r.r8("qcl1p5m_data");
  a.t1p5m_ssi = r.r8("t1p5m_ssi_data");
  a.q1p5m_ssi = r.r8("q1p5m_ssi_data");
  a.qcl1p5m_ssi = r.r8("qcl1p5m_ssi_data");
  a.t1p5m_land = r.r8("t1p5m_land_data");
  a.q1p5m_land = r.r8("q1p5m_land_data");
  a.qcl1p5m_land = r.r8("qcl1p5m_land_data");
  a.wspd10m = r.r8("wspd10m_data");
  a.z0m_eff = r.r8("z0m_eff_data");
  a.bl_weight_1dbl = r.r8("bl_weight_1dbl_data");
  a.ls_rain_2d = r.r8("ls_rain_data");
  a.ls_snow_2d = r.r8("ls_snow_data");
  a.lsca_2d = r.r8("lsca_2d_data");
  a.conv_rain_2d = r.r8("conv_rain_data");
  a.conv_snow_2d = r.r8("conv_snow_data");
  a.cca_2d_in = r.r8("cca_2d_data");
  a.ustar_implicit = r.r8("ustar_implicit_data");
  a.thermal_speed = out("thermal_speed_data");
  a.wind_gust = out("wind_gust_data");
  a.scale_dep_wind_gust = out("scale_dep_wind_gust_data");
  a.fog_fraction = out("fog_fraction_data");
  a.fog_fraction_ssi = out("fog_fraction_ssi_data");
  a.fog_fraction_land = out("fog_fraction_land_data");
  a.vis_prob_5km = out("vis_prob_5km_data");
  a.dew_point = out("dew_point_data");
  a.dew_point_ssi = out("dew_point_ssi_data");
  a.dew_point_land = out("dew_point_land_data");
  a.visibility_with_precip = out("visibility_with_precip_data");
  a.visibility_no_precip = out("visibility_no_precip_data");
  a.vis_with_precip_land = out("vis_with_precip_land_data");
  a.vis_with_precip_ssi = out("vis_with_precip_ssi_data");
  a.visibility_with_dust = out("visibility_with_dust_data");
  a.visibility_with_precip_dust = out("visibility_with_precip_dust_data");
  a.murk_visibility = nml.get_logical("aerosol", "murk_visibility", false);
  a.microphysics_casim = nml.get_logical("microphysics", "microphysics_casim", false);
  a.c_gust = nml.get_real("blayer", "c_gust");
  a.cp = nml.get_real("planet", "cp");
  a.gravity = nml.get_real("planet", "gravity");
  a.p_zero = planet_constants_mod::p_zero;
  a.kappa = planet_constants_mod::kappa;
  const int32_t ndf_w3 = r.i4s("ndf_w3"), ndf_wth = r.i4s("ndf_wtheta"), ndf_2d = r.i4s("ndf_ads1_zh");
  const int32_t *map_w3 = r.i4("map_w3"), *map_wth = r.i4("map_wtheta"), *map_2d = r.i4("map_ads1_zh");
  for (int32_t cell = r.i4s("kcap_loop_start"); cell <= r.i4s("kcap_loop_stop"); ++cell)
    bl_extra_diags_code(r.i4s("nlayers_rho_in_w3"), a, map_w3 + std::size_t(cell - 1) * ndf_w3,
                        map_wth + std::size_t(cell - 1) * ndf_wth, map_2d + std::size_t(cell - 1) * ndf_2d);
}

}  // namespace

LFRIC_KCAP_KERNEL("bl_extra_diags", run);

}  // namespace lfric::physics
