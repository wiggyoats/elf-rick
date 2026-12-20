// tracer_mix_kernel_mod (lfric_atm): the boundary-layer mixing of a passive tracer (the murk aerosol) with UKCA's
// tr_mix, over the bl_levels. A DOMAIN kernel: murk_alg wraps it in um_sizes_init(ncells), so the UM routines see
// pdims%i_end = seg_len. The tracer's surface emission and deposition are zero here (the emission is added by
// tracer_emission_alg before), and the exchange coefficient is 1 on every level.
#include <algorithm>
#include <cstdint>
#include <vector>

#include "support/kcap.hpp"
#include "science/physics_schemes/ukca/gen/tr_mix.hpp"
#include "support/farray.hpp"
#include "science/physics_schemes/um/modules/atm_fields_bounds_mod.hpp"
#include "science/physics_schemes/um/modules/extrusion_config_mod.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"

namespace lfric::physics {

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  const NamelistFile& nml = ctx.config;
  extrusion_config_mod::init_planet_radius(nml);
  nlsizes_namelist_mod::init_bl_levels(nml);
  nlsizes_namelist_mod::init_model_levels(nml);
  const int bl_levels = nlsizes_namelist_mod::bl_levels;
  const int nlayers = r.i4s("nlayers_murk"), seg_len = r.i4s("ncell_2d_no_halos");
  const double planet_radius = extrusion_config_mod::planet_radius;
  atm_fields_bounds_mod::set_bounds_all(seg_len, 1, nlsizes_namelist_mod::model_levels);

  double* tracer = r.r8("murk_data");
  const double *height_w3 = r.r8("height_w3_data"), *height_wth = r.r8("height_wth_data"), *rdz_w3 = r.r8("rdz_w3_data"),
               *rhokh_bl = r.r8("rhokh_bl_data"), *dtrdz_tq_bl = r.r8("dtrdz_tq_bl_data"),
               *zh_nonloc = r.r8("zh_nonloc_data"), *zhsc_2d = r.r8("zhsc_data");
  const int32_t *level_ent = r.i4("level_ent_data"), *level_ent_dsc = r.i4("level_ent_dsc_data");
  const double *ent_we_lim = r.r8("ent_we_lim_data"), *ent_t_frac = r.r8("ent_t_frac_data"),
               *ent_zrzi = r.r8("ent_zrzi_data"), *ent_we_lim_dsc = r.r8("ent_we_lim_dsc_data"),
               *ent_t_frac_dsc = r.r8("ent_t_frac_dsc_data"), *ent_zrzi_dsc = r.r8("ent_zrzi_dsc_data");
  const int ndf_wth = r.i4s("ndf_wtheta"), ndf_w3 = r.i4s("ndf_w3"), ndf_2d = r.i4s("ndf_ads1_zh_nonloc"),
            ndf_ent = r.i4s("ndf_ads2_ent_we_lim");
  const int32_t *map_wth = r.i4("map_wtheta"), *map_w3 = r.i4("map_w3"), *map_2d = r.i4("map_ads1_zh_nonloc"),
                *map_ent = r.i4("map_ads2_ent_we_lim");
  // (a Fortran element x(map(1,i) + k) is x[map - 1 + k])
  const auto Mw = [&](int i) { return map_wth[std::size_t(i - 1) * ndf_wth] - 1; };
  const auto M3 = [&](int i) { return map_w3[std::size_t(i - 1) * ndf_w3] - 1; };
  const auto M2 = [&](int i) { return map_2d[std::size_t(i - 1) * ndf_2d] - 1; };
  const auto Me = [&](int i) { return map_ent[std::size_t(i - 1) * ndf_ent] - 1; };

  A2<double> z_rho(1, seg_len, 1, nlayers), r_rho_levels(1, seg_len, 1, nlayers), r_theta_levels(1, seg_len, 0, nlayers);
  A2<double> dtrdz_charney_grid(1, seg_len, 1, bl_levels), tracer_mixed(1, seg_len, 1, bl_levels),
      tracer_flux(1, seg_len, 1, bl_levels), rhokh_mix_bl(1, seg_len, 2, bl_levels);
  A1<double> zhnl(1, seg_len), zhsc(1, seg_len), surf_dep_flux(1, seg_len), zeroes(1, seg_len, 0.0),
      rhokh_mix_surf(1, seg_len);
  A2<double> t_frac(1, seg_len, 1, 3), t_frac_dsc(1, seg_len, 1, 3), we_lim(1, seg_len, 1, 3),
      we_lim_dsc(1, seg_len, 1, 3), zrzi(1, seg_len, 1, 3), zrzi_dsc(1, seg_len, 1, 3);
  A1<int> kent(1, seg_len), kent_dsc(1, seg_len);
  std::vector<double> alpha_tr(std::size_t(bl_levels), 1.0);

  for (int i = 1; i <= seg_len; ++i) {
    for (int k = 0; k <= nlayers; ++k) r_theta_levels(i, k) = height_wth[Mw(i) + k] + planet_radius;
    for (int k = 1; k <= nlayers; ++k) {
      r_rho_levels(i, k) = height_w3[M3(i) + k - 1] + planet_radius;
      z_rho(i, k) = r_rho_levels(i, k) - r_theta_levels(i, 0);
    }
  }
  for (int i = 1; i <= seg_len; ++i) {
    rhokh_mix_surf(i) = rhokh_bl[M3(i)];
    for (int k = 2; k <= bl_levels; ++k) rhokh_mix_bl(i, k) = rhokh_bl[M3(i) + k - 1] * rdz_w3[M3(i) + k - 1];
  }
  for (int i = 1; i <= seg_len; ++i) {
    zhnl(i) = zh_nonloc[M2(i)];
    zhsc(i) = zhsc_2d[M2(i)];
  }
  for (int i = 1; i <= seg_len; ++i)
    for (int k = 1; k <= bl_levels; ++k) {
      dtrdz_charney_grid(i, k) = dtrdz_tq_bl[Mw(i) + k];
      tracer_mixed(i, k) = tracer[Mw(i) + k];
    }
  for (int i = 1; i <= seg_len; ++i) {
    kent(i) = level_ent[M2(i)];
    kent_dsc(i) = level_ent_dsc[M2(i)];
    for (int k = 1; k <= 3; ++k) {
      we_lim(i, k) = ent_we_lim[Me(i) + k - 1];
      t_frac(i, k) = ent_t_frac[Me(i) + k - 1];
      zrzi(i, k) = ent_zrzi[Me(i) + k - 1];
      we_lim_dsc(i, k) = ent_we_lim_dsc[Me(i) + k - 1];
      t_frac_dsc(i, k) = ent_t_frac_dsc[Me(i) + k - 1];
      zrzi_dsc(i, k) = ent_zrzi_dsc[Me(i) + k - 1];
    }
  }

  uk::tr_mix(&r_theta_levels(1, 0), &r_rho_levels(1, 1), atm_fields_bounds_mod::pdims, bl_levels, alpha_tr.data(),
             rhokh_mix_bl.view(), rhokh_mix_surf.view(), dtrdz_charney_grid.view(), zeroes.view(), zeroes.view(),
             kent.view(), we_lim.view(), t_frac.view(), zrzi.view(), kent_dsc.view(), we_lim_dsc.view(),
             t_frac_dsc.view(), zrzi_dsc.view(), zhnl.view(), zhsc.view(), z_rho.view(), tracer_mixed.view(),
             tracer_flux.view(), surf_dep_flux.view());

  for (int k = 1; k <= bl_levels; ++k)
    for (int i = 1; i <= seg_len; ++i) tracer[Mw(i) + k] = tracer_mixed(i, k);
  for (int i = 1; i <= seg_len; ++i) tracer[Mw(i)] = tracer[Mw(i) + 1];
}

}  // namespace

LFRIC_KCAP_KERNEL("tracer_mix", run);

}  // namespace lfric::physics
