// jules_land_albedo_mod (JULES), ported from jules_land_albedo.f90 for l_spec_albedo with l_embedded_snow
// (the configuration LFRic uses); the other branches throw.
#include "physics/jules/jules_land_albedo_jls_mod.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

#include "physics/fortran.hpp"
#include "physics/jules/albpft_jls_mod.hpp"
#include "physics/jules/albsnow_ts_jls_mod.hpp"
#include "physics/jules/calc_direct_albsoil_mod.hpp"
#include "physics/jules/canyonalb_mod.hpp"
#include "physics/jules/modules/jules_albedo_mod.hpp"
#include "physics/jules/modules/jules_radiation_mod.hpp"
#include "physics/jules/modules/jules_snow_mod.hpp"
#include "physics/jules/modules/jules_surface_mod.hpp"
#include "physics/jules/modules/jules_surface_types_mod.hpp"
#include "physics/jules/modules/jules_vegetation_mod.hpp"
#include "physics/jules/modules/nvegparm_mod.hpp"
#include "physics/jules/modules/pftparm_mod.hpp"
#include "physics/jules/set_soil_alb_components.hpp"
#include "physics/um/modules/water_constants_mod.hpp"

namespace lfric::physics {

void jules_land_albedo(int pfield, int land_pts, int nsurft, V1<int> land_index, V1<int> surft_pts,
                       V2<int> surft_index, V2<double> albsoil_soilt, V1<double> cosz_gb, V1<double> soot_gb,
                       V1<double> ho2r2_orog_gb, V2<double> lai_pft, V2<double> canht_pft, V2<double> rgrain_surft,
                       V2<double> snow_surft, V2<double> frac_surft, V3<double> alb_surft, V2<double> land_albedo_ij,
                       V2<double> snowdep_surft, V1<double> albwl_gb, V1<double> albrd_gb, V1<double> hwr_gb,
                       V1<bool> l_lice_point, V2<double> snowdepth_surft, V2<double> rho_snow_grnd_surft,
                       V1<double> albobs_vis_gb, V1<double> albobs_nir_gb, V3<double> albobs_scaling_surft) {
  using namespace jules_radiation_mod;
  using jules_snow_mod::can_clump;
  using jules_snow_mod::cansnowtile;
  using jules_snow_mod::lai_alb_lim_sn;
  using jules_snow_mod::n_lai_exposed;
  using jules_snow_mod::rho_snow_fresh;
  using jules_surface_types_mod::npft;
  using jules_surface_types_mod::ntype;
  using jules_surface_types_mod::urban_canyon;
  using jules_vegetation_mod::can_model;
  using water_constants_mod::rho_ice;
  namespace nv = nvegparm;
  const double eps = std::numeric_limits<double>::epsilon();
  const bool l_aggregate = jules_surface_mod::l_aggregate;
  const int nsoilt = 1;
  const int ilayers_dummy = 1;
  const int rad_nband_obs = 2;  // l_spec_albedo
  (void)pfield;

  if (!l_spec_albedo) throw std::runtime_error("jules_land_albedo: non-spectral albedo not ported");
  if (!l_embedded_snow) throw std::runtime_error("jules_land_albedo: l_embedded_snow false not ported");
  if (jules_surface_mod::l_flake_model) throw std::runtime_error("jules_land_albedo: flake lake albedo not ported");
  if (jules_surface_mod::l_elev_land_ice) throw std::runtime_error("jules_land_albedo: l_elev_land_ice not ported");

  const bool l_getprofile = false;
  double disaggregate_albsoil[2];
  if (l_partition_albsoil) {
    disaggregate_albsoil[0] = 1.0 / (1.0 + swdn_frac_albsoil * (ratio_albsoil - 1.0));
    disaggregate_albsoil[1] = ratio_albsoil / (1.0 + swdn_frac_albsoil * (ratio_albsoil - 1.0));
  } else {
    disaggregate_albsoil[0] = 1.0;
    disaggregate_albsoil[1] = 1.0;
  }

  A2<int> snow_index(1, land_pts, 1, ntype);
  std::vector<int> snow_pts(ntype + 1, 0);
  A3<double> alb_type(1, land_pts, 1, ntype, 1, 4);
  A1<double> snow_mass_alb(1, land_pts);
  A2<double> alb_snow_surft(1, land_pts, 1, 4);
  A2<double> lai(1, land_pts, 1, npft);
  A3<double> fapar_dir_dummy(1, land_pts, 1, npft, 1, ilayers_dummy), fapar_dif_dummy(1, land_pts, 1, npft, 1, ilayers_dummy),
      fapar_dir2dif_dummy(1, land_pts, 1, npft, 1, ilayers_dummy),
      fapar_dif2dif_dummy(1, land_pts, 1, npft, 1, ilayers_dummy),
      fapar_dir2dir_dummy(1, land_pts, 1, npft, 1, ilayers_dummy), fsun_dummy(1, land_pts, 1, npft, 1, ilayers_dummy);
  A3<double> albudir(1, land_pts, 1, 2, 1, ntype), albudif(1, land_pts, 1, 2, 1, ntype);

  // scaling factor to get the model albedo to agree with the obs (initialised as it goes into the module for use elsewhere)
  if (l_albedo_obs)
    for (int k = 1; k <= rad_nband_obs; ++k)
      for (int j = 1; j <= ntype; ++j)
        for (int l = 1; l <= land_pts; ++l) albobs_scaling_surft(l, j, k) = 1.0;
  for (int band = 1; band <= 4; ++band)
    for (int n = 1; n <= nsurft; ++n)
      for (int l = 1; l <= land_pts; ++l) alb_surft(l, n, band) = 0.0;
  for (int band = 1; band <= 4; ++band)
    for (int n = 1; n <= ntype; ++n)
      for (int l = 1; l <= land_pts; ++l) alb_type(l, n, band) = 0.0;
  for (int n = 1; n <= nsurft; ++n)
    for (int l = 1; l <= land_pts; ++l) snowdep_surft(l, n) = snowdepth_surft(l, n);
  for (int n = 1; n <= nsurft; ++n) {
    if (can_model == 4 && n <= int(cansnowtile.size()) && cansnowtile[n - 1] && jules_snow_mod::l_snowdep_surf)
      for (int l = 1; l <= land_pts; ++l) snowdep_surft(l, n) = snow_surft(l, n) / jules_snow_mod::rho_snow_const;
  }
  int n_surft_pft, n_surft_nvg;
  for (int n = 1; n <= npft; ++n) {
    n_surft_pft = l_aggregate ? 1 : n;
    for (int j = 1; j <= surft_pts(n); ++j) {
      const int l = surft_index(j, n);
      if (snowdep_surft(l, n_surft_pft) > eps)
        lai(l, n) = std::max(lai_pft(l, n), lai_alb_lim_sn[n - 1]);
      else
        lai(l, n) = std::max(lai_pft(l, n), pftparm::lai_alb_lim[n - 1]);
    }
  }

  for (int n = 1; n <= npft; ++n) {
    const int m = (nsoilt == 1) ? 1 : n;
    set_soil_alb_components(land_pts, V1<double>{&albsoil_soilt(1, m), 1}, cosz_gb,
                            V2<double>{&albudir.v[std::size_t(n - 1) * land_pts * 2], 1, land_pts, 1},
                            V2<double>{&albudif.v[std::size_t(n - 1) * land_pts * 2], 1, land_pts, 1});
  }
  int albpft_call = 0;
  albpft(l_getprofile, land_pts, ilayers_dummy, albpft_call, &surft_pts(1), &surft_index(1, 1), &cosz_gb(1), lai.v.data(),
         albudir.v.data(), albudif.v.data(), alb_type.v.data(), fapar_dir_dummy.v.data(), fapar_dif_dummy.v.data(),
         fapar_dir2dif_dummy.v.data(), fapar_dif2dif_dummy.v.data(), fapar_dir2dir_dummy.v.data(), fsun_dummy.v.data(),
         &albobs_scaling_surft(1, 1, 1));

  for (int band = 1; band <= 4; ++band) {
    const bool l_infer_direct = l_hapke_soil && ((band % 2) > 0);
    for (int n = npft + 1; n <= ntype; ++n) {
      if (!jules_urban_mod::l_moruses_albedo_surft[n - 1]) {
        const int m = (nsoilt == 1) ? 1 : n;
        for (int j = 1; j <= surft_pts(n); ++j) {
          const int l = surft_index(j, n);
          alb_type(l, n, band) = nv::albsnf_nvg[n - npft - 1];
          if (nv::albsnf_nvg[n - npft - 1] < 0.0) {
            if (albsoil_soilt(l, m) < 0.6)
              alb_type(l, n, band) = albsoil_soilt(l, m) * disaggregate_albsoil[(band + 1) / 2 - 1];
            else
              alb_type(l, n, band) = albsoil_soilt(l, m);
            if (l_infer_direct)
              if (cosz_gb(l) > eps) alb_type(l, n, band) = calc_direct_albsoil(alb_type(l, n, band), cosz_gb(l));
          }
        }
      }
    }
  }
  bool any_moruses = false;
  for (bool b : jules_urban_mod::l_moruses_albedo_surft) any_moruses = any_moruses || b;
  if (any_moruses) {
    const int n = urban_canyon;
    for (int j = 1; j <= surft_pts(n); ++j) {
      const int l = surft_index(j, n);
      canyonalb(cosz_gb(l), hwr_gb(l), albwl_gb(l), albrd_gb(l), alb_type(l, n, 1));
      alb_type(l, n, 2) = alb_type(l, n, 1);
      alb_type(l, n, 3) = alb_type(l, n, 1);
      alb_type(l, n, 4) = alb_type(l, n, 1);
    }
  }

  if (l_albedo_obs) {
    // Average the model snow-free diffuse albedos (2 for VIS and 4 for NIR) over the grid box, by the tile fraction
    A1<double> albsfm_vis(1, land_pts, 0.0), albsfm_nir(1, land_pts, 0.0);
    A2<double> albsfsc(1, land_pts, 1, 2, 0.0);
    for (int n = 1; n <= ntype; ++n)
      for (int j = 1; j <= surft_pts(n); ++j) {
        const int l = surft_index(j, n);
        albsfm_vis(l) = albsfm_vis(l) + (alb_type(l, n, 2) * frac_surft(l, n));
        albsfm_nir(l) = albsfm_nir(l) + (alb_type(l, n, 4) * frac_surft(l, n));
      }
    // the scaling factor that makes the model snow-free albedo agree with the obs
    for (int l = 1; l <= land_pts; ++l) {
      albsfsc(l, 1) = albobs_vis_gb(l) / albsfm_vis(l);
      albsfsc(l, 2) = albobs_nir_gb(l) / albsfm_nir(l);
      if (l_lice_point(l)) {
        albsfsc(l, 1) = 1.0;
        albsfsc(l, 2) = 1.0;
      }
    }
    // the albedos again with scaled input albedos, within limits, and the scaling: first the non-veg (the diffuse and
    // direct albedos are the same)
    const int soil = jules_surface_types_mod::soil;
    for (int band = 1; band <= 2; ++band) {
      for (int n = npft + 1; n <= ntype; ++n) {
        if (!jules_urban_mod::l_moruses_albedo_surft[n - 1]) {
          const int m = (nsoilt == 1) ? 1 : n;
          for (int j = 1; j <= surft_pts(n); ++j) {
            const int l = surft_index(j, n);
            const double lo = nv::albsnf_nvgl[n - npft - 1], hi = nv::albsnf_nvgu[n - npft - 1];
            if (n == soil) {
              if (albsoil_soilt(l, m) < 0.6) {
                alb_type(l, n, 2 * band) =
                    std::min(std::max(albsoil_soilt(l, m) * disaggregate_albsoil[band - 1] * albsfsc(l, band), lo), hi);
                albobs_scaling_surft(l, n, band) =
                    alb_type(l, n, 2 * band) / (disaggregate_albsoil[band - 1] * albsoil_soilt(l, m));
              } else {
                alb_type(l, n, 2 * band) = std::min(std::max(albsoil_soilt(l, m) * albsfsc(l, band), lo), hi);
                albobs_scaling_surft(l, n, band) = alb_type(l, n, 2 * band) / albsoil_soilt(l, m);
              }
            } else {
              alb_type(l, n, 2 * band) =
                  std::min(std::max(nv::albsnf_nvg[n - npft - 1] * albsfsc(l, band), lo), hi);
              albobs_scaling_surft(l, n, band) = alb_type(l, n, 2 * band) / nv::albsnf_nvg[n - npft - 1];
            }
          }
        }
      }
    }
    // the direct albedo from the diffuse value
    for (int band = 1; band <= 2; ++band)
      for (int n = npft + 1; n <= ntype; ++n)
        for (int j = 1; j <= surft_pts(n); ++j) {
          const int l = surft_index(j, n);
          alb_type(l, n, 2 * band - 1) = alb_type(l, n, 2 * band);
          if (l_hapke_soil && (cosz_gb(l) > eps))
            alb_type(l, n, 2 * band - 1) = calc_direct_albsoil(alb_type(l, n, 2 * band), cosz_gb(l));
        }
    // the veg tiles, by calling albpft again and telling it to scale the vegetation scattering and reflectivity
    // parameters: the intended scaling goes into albobs_scaling_surft for each PFT and albpft corrects it for the
    // non-linearity (the 1)
    for (int band = 1; band <= 2; ++band)
      for (int n = 1; n <= npft; ++n)
        for (int l = 1; l <= land_pts; ++l) albobs_scaling_surft(l, n, band) = albsfsc(l, band);
    // the soil albedo scaled with the provisional scaling
    for (int n = 1; n <= npft; ++n) {
      const int m = (nsoilt == 1) ? 1 : n;
      set_soil_alb_components(land_pts, V1<double>{&albsoil_soilt(1, m), 1}, cosz_gb,
                              V2<double>{&albudir.v[std::size_t(n - 1) * land_pts * 2], 1, land_pts, 1},
                              V2<double>{&albudif.v[std::size_t(n - 1) * land_pts * 2], 1, land_pts, 1},
                              &albobs_scaling_surft(1, soil, 1), &albobs_scaling_surft(1, soil, 2));
    }
    albpft_call = 1;
    albpft(l_getprofile, land_pts, ilayers_dummy, albpft_call, &surft_pts(1), &surft_index(1, 1), &cosz_gb(1), lai.v.data(),
           albudir.v.data(), albudif.v.data(), alb_type.v.data(), fapar_dir_dummy.v.data(), fapar_dif_dummy.v.data(),
           fapar_dir2dif_dummy.v.data(), fapar_dif2dif_dummy.v.data(), fapar_dir2dir_dummy.v.data(),
           fsun_dummy.v.data(), &albobs_scaling_surft(1, 1, 1));
  }

  // l_embedded_snow
  for (int n = 1; n <= npft; ++n) {
    n_surft_pft = l_aggregate ? 1 : n;
    snow_pts[n] = 0;
    for (int j = 1; j <= surft_pts(n); ++j) {
      const int l = surft_index(j, n);
      if (snowdepth_surft(l, n_surft_pft) > 128 * eps) {
        snow_pts[n] = snow_pts[n] + 1;
        snow_index(snow_pts[n], n) = l;
      }
    }
    const bool canopy = can_model == 4 && cansnowtile[n - 1];
    if (canopy) {
      for (int j = 1; j <= snow_pts[n]; ++j) {
        const int l = snow_index(j, n);
        snow_mass_alb(l) = std::min(rho_ice, std::max(rho_snow_grnd_surft(l, n_surft_pft), rho_snow_fresh)) *
                           snowdepth_surft(l, n_surft_pft);
      }
    } else {
      for (int j = 1; j <= snow_pts[n]; ++j) {
        const int l = snow_index(j, n);
        snow_mass_alb(l) = snow_surft(l, n_surft_pft);
      }
    }
    albsnow_ts(land_pts, snow_pts[n], &snow_index(1, n), &cosz_gb(1), &albudir(1, 1, n), &albudif(1, 1, n),
               &rgrain_surft(1, n_surft_pft), snow_mass_alb.v.data(), &soot_gb(1), alb_snow_surft.v.data());
    for (int j = 1; j <= snow_pts[n]; ++j) {
      const int l = snow_index(j, n);
      double snowdepth_eff = std::max(0.0, snowdepth_surft(l, n_surft_pft));
      if (l_mask_snow_orog)
        snowdepth_eff = snowdepth_eff * (snowdepth_eff / (snowdepth_eff + 1.0 * eps + 0.00075 * ho2r2_orog_gb(l)));
      if (snowdepth_eff < canht_pft(l, n))
        lai(l, n) = lai(l, n) * frpow(1.0 - snowdepth_eff / canht_pft(l, n), n_lai_exposed[n - 1]);
      else
        lai(l, n) = 0.0;
      albudir(l, 1, n) = alb_snow_surft(l, 1);
      albudif(l, 1, n) = alb_snow_surft(l, 2);
      albudir(l, 2, n) = alb_snow_surft(l, 3);
      albudif(l, 2, n) = alb_snow_surft(l, 4);
    }
  }
  // with l_albedo_obs the scaling without snow is already known (iterating again would scale the transmission and
  // reflection coefficients by a snow albedo): albpft_call 2
  albpft_call = l_albedo_obs ? 2 : 0;
  albpft(l_getprofile, land_pts, ilayers_dummy, albpft_call, &surft_pts(1), &surft_index(1, 1), &cosz_gb(1), lai.v.data(),
         albudir.v.data(), albudif.v.data(), alb_type.v.data(), fapar_dir_dummy.v.data(), fapar_dif_dummy.v.data(),
         fapar_dir2dif_dummy.v.data(), fapar_dif2dif_dummy.v.data(), fapar_dir2dir_dummy.v.data(), fsun_dummy.v.data(),
         &albobs_scaling_surft(1, 1, 1));
  for (int n = 1; n <= npft; ++n) {
    n_surft_pft = l_aggregate ? 1 : n;
    if (can_model == 4 && cansnowtile[n - 1]) {
      for (int j = 1; j <= snow_pts[n]; ++j) {
        const int l = snow_index(j, n);
        albudir(l, 1, n) = alb_type(l, n, 1);
        albudif(l, 1, n) = alb_type(l, n, 2);
        albudir(l, 2, n) = alb_type(l, n, 3);
        albudif(l, 2, n) = alb_type(l, n, 4);
        snow_mass_alb(l) = snow_surft(l, n_surft_pft) * can_clump[n - 1];
      }
      albsnow_ts(land_pts, snow_pts[n], &snow_index(1, n), &cosz_gb(1), &albudir(1, 1, n), &albudif(1, 1, n),
                 &rgrain_surft(1, n_surft_pft), snow_mass_alb.v.data(), &soot_gb(1), alb_snow_surft.v.data());
      for (int band = 1; band <= 4; ++band)
        for (int j = 1; j <= snow_pts[n]; ++j) {
          const int l = snow_index(j, n);
          alb_type(l, n, band) =
              (alb_snow_surft(l, band) + (can_clump[n - 1] - 1.0) * alb_type(l, n, band)) / can_clump[n - 1];
        }
    }
  }
  for (int n = npft + 1; n <= ntype; ++n) {
    n_surft_nvg = l_aggregate ? 1 : n;
    snow_pts[n] = 0;
    for (int j = 1; j <= surft_pts(n); ++j) {
      const int l = surft_index(j, n);
      if (snowdepth_surft(l, n_surft_nvg) > 128 * eps) {
        snow_pts[n] = snow_pts[n] + 1;
        snow_index(snow_pts[n], n) = l;
      }
    }
    for (int j = 1; j <= snow_pts[n]; ++j) {
      const int l = snow_index(j, n);
      albudir(l, 1, n) = alb_type(l, n, 1);
      albudif(l, 1, n) = alb_type(l, n, 2);
      albudir(l, 2, n) = alb_type(l, n, 3);
      albudif(l, 2, n) = alb_type(l, n, 4);
    }
    albsnow_ts(land_pts, snow_pts[n], &snow_index(1, n), &cosz_gb(1), &albudir(1, 1, n), &albudif(1, 1, n),
               &rgrain_surft(1, n_surft_nvg), &snow_surft(1, n_surft_nvg), &soot_gb(1), alb_snow_surft.v.data());
    if (l_mask_snow_orog) {
      for (int j = 1; j <= snow_pts[n]; ++j) {
        const int l = snow_index(j, n);
        const double snowdepth_eff = std::max(0.0, snowdepth_surft(l, n_surft_nvg));
        const double mask_orog = snowdepth_eff / (snowdepth_eff + 1.0 * eps + 0.00075 * ho2r2_orog_gb(l));
        for (int band = 1; band <= 4; ++band)
          alb_type(l, n, band) = alb_type(l, n, band) + mask_orog * (alb_snow_surft(l, band) - alb_type(l, n, band));
      }
    } else {
      for (int band = 1; band <= 4; ++band)
        for (int j = 1; j <= snow_pts[n]; ++j) {
          const int l = snow_index(j, n);
          alb_type(l, n, band) = alb_snow_surft(l, band);
        }
    }
  }
  if (l_spec_alb_bs) {
    for (int band = 1; band <= 2; ++band)
      for (int n = 1; n <= npft; ++n)
        for (int j = 1; j <= surft_pts(n); ++j) {
          const int l = surft_index(j, n);
          alb_type(l, n, 2 * band - 1) = alb_type(l, n, 2 * band);
        }
  }

  for (int band = 1; band <= 4; ++band) {
    for (int i = 1; i <= pfield; ++i) land_albedo_ij(i, band) = 0.0;
    for (int n = 1; n <= ntype; ++n)
      for (int j = 1; j <= surft_pts(n); ++j) {
        const int l = surft_index(j, n);
        const int i = land_index(l);
        land_albedo_ij(i, band) = land_albedo_ij(i, band) + frac_surft(l, n) * alb_type(l, n, band);
      }
  }
  if (l_aggregate) {
    for (int band = 1; band <= 4; ++band)
      for (int l = 1; l <= land_pts; ++l) alb_surft(l, 1, band) = land_albedo_ij(land_index(l), band);
  } else {
    for (int band = 1; band <= 4; ++band)
      for (int n = 1; n <= ntype; ++n)
        for (int j = 1; j <= surft_pts(n); ++j) {
          const int l = surft_index(j, n);
          alb_surft(l, n, band) = alb_type(l, n, band);
        }
  }
  (void)l_lice_point;
  (void)albsoil_soilt;
}

}  // namespace lfric::physics
