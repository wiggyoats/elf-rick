// physiol (JULES jules/science/surface/physiol_jls_mod.f90).
#include "physics/jules/physiol_jls.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "physics/fortran.hpp"
#include "physics/jules/albpft.hpp"
#include "physics/jules/albpft_jls_mod.hpp"
#include "physics/jules/cancap.hpp"
#include "physics/jules/leaf_lit.hpp"
#include "physics/jules/microbe.hpp"
#include "physics/jules/modules/jules_albedo_mod.hpp"
#include "physics/jules/modules/jules_hydrology_mod.hpp"
#include "physics/jules/modules/jules_irrig_mod.hpp"
#include "physics/jules/modules/jules_radiation_mod.hpp"
#include "physics/jules/modules/jules_soil_biogeochem_mod.hpp"
#include "physics/jules/modules/jules_soil_mod.hpp"
#include "physics/jules/modules/jules_surface_mod.hpp"
#include "physics/jules/modules/jules_surface_types_mod.hpp"
#include "physics/jules/modules/jules_urban_mod.hpp"
#include "physics/jules/modules/jules_vegetation_mod.hpp"
#include "physics/jules/modules/nvegparm_mod.hpp"
#include "physics/jules/modules/pftparm_mod.hpp"
#include "physics/jules/modules/theta_field_sizes_mod.hpp"
#include "physics/jules/physiol_util.hpp"
#include "physics/jules/raero.hpp"
#include "physics/jules/root_frac.hpp"
#include "physics/jules/set_soil_alb_components.hpp"
#include "physics/jules/sf_stom.hpp"
#include "physics/jules/smc_ext.hpp"
#include "physics/jules/soil_evap.hpp"
#include "physics/um/modules/stochastic_physics_run_mod.hpp"
#include "physics/um/modules/water_constants_mod.hpp"

namespace lfric::physics {

void physiol_init(const lfric::NamelistFile& nml) {
  pftparm::init(nml);
  nvegparm::init(nml);
  jules_vegetation_mod::init(nml);
  jules_surface_mod::init_veg(nml);
  jules_radiation_mod::init(nml);
  jules_urban_mod::init(nml);
  pftparm::init_albedo(nml);  // (the observed-albedo limits of albpft)
}

void physiol(int land_pts, V1<int> land_index, int sm_levels, int nsurft, int nsoilt, int dim_cslayer,
             V1<int> surft_pts, V2<int> surft_index, int dim_cs1, double co2_mmr, bool l_co2_interactive,
             int can_model, V4<double> cs_pool_soilt, V2<double> frac, V1<double> non_irrig_frac,
             V2<double> canht_pft, V2<double> photosynth_act_rad, V2<double> lai_pft, V2<double> pstar,
             V2<double> qw_1, V3<double> sthu_soilt, V3<double> sthf_soilt, V3<double> t_soil_soilt,
             V2<double> tstar_surft, V3<double> smvccl_soilt, V3<double> smvcst_soilt, V3<double> smvcwt_soilt,
             V2<double> vshr, V2<double> z0_surft, V2<double> z1_uv_ij, V1<double> o3, V2<double> canhc_surft,
             V2<double> vfrac_surft, V2<double> emis_surft, V1<bool> l_emis_surft_set, V1<double> emis_soil,
             V2<double> flake, V2<double> g_leaf, V1<double> gs, V2<double> gc_surft, V2<double> gc_stom_surft,
             V2<double> gc_corr, V1<double> gpp, V2<double> gpp_pft, V1<double> npp, V2<double> npp_pft,
             V1<double> resp_p, V2<double> resp_p_pft, V4<double> resp_s_soilt, V2<double> resp_l_pft,
             V2<double> resp_r_pft, V2<double> resp_w_pft, V2<double> n_leaf, V2<double> n_root,
             V2<double> n_stem, V2<double> lai_bal, V2<double> smc_soilt, V3<double> wt_ext_surft,
             V2<double> fsmc_pft, V2<double> albsoil_soilt, V2<double> cos_zenith_angle, int can_rad_mod,
             int ilayers, V2<double> flux_o3_pft, V2<double> fo3_pft, strnewsfdiag& sf_diag,
             V1<double> non_lake_frac, V2<double> f_nsc_pft, V1<double> growth_sug_gb, V2<double> growth_sug_pft,
             V2<double> psi_root_zone_pft, V2<double> lwp_c_pft, V1<double> emisr_gb, V1<double> emisw_gb,
             V1<double> hwr_gb, V1<double> isoprene_gb, V2<double> isoprene_pft, V1<double> terpene_gb,
             V2<double> terpene_pft, V1<double> methanol_gb, V2<double> methanol_pft, V1<double> acetone_gb,
             V2<double> acetone_pft, V2<double> fapar_diag_pft, V2<double> apar_diag_pft, V1<double> apar_diag_gb,
             V2<double> smc_irr_soilt, V3<double> bexp_soilt, V3<double> sathh_soilt, V1<bool> l_soil_point,
             V1<double> diff_frac, V3<double> albobs_scaling_surft) {
  using namespace jules_vegetation_mod;
  using jules_surface_types_mod::lake;
  using jules_surface_types_mod::soil;
  namespace pp = pftparm;
  const int npft = jules_surface_types_mod::npft;
  const int ntype = jules_surface_types_mod::ntype;
  const int t_i_length = theta_field_sizes::t_i_length;
  const int t_j_length = theta_field_sizes::t_j_length;  // tdims%i_start:i_end = 1:t_i_length, j likewise
  constexpr double eps = std::numeric_limits<double>::epsilon();  // EPSILON(0.0)
  constexpr double rho_water = water_constants_mod::rho_water;
  const int irrig_tile = jules_irrig_mod::irrig_tile_value;  // irrig_tile(n): imdi in LFRic, never 1

  // ---- options that are not ported ----
  if (nsoilt != 1) throw std::runtime_error("physiol: nsoilt /= 1 not ported");
  if (sm_levels != jules_soil_mod::sm_levels) throw std::runtime_error("physiol: sm_levels /= 4 not ported");
  if (l_triffid) throw std::runtime_error("physiol: l_triffid not ported");
  if (l_crop) throw std::runtime_error("physiol: l_crop not ported");
  if (l_use_pft_psi) throw std::runtime_error("physiol: l_use_pft_psi not ported");
  if (l_co2_interactive) throw std::runtime_error("physiol: l_co2_interactive not ported");
  if (can_rad_mod != 5 && can_rad_mod != 6) throw std::runtime_error("physiol: can_rad_mod 1 and 4 not ported");
  // l_moruses_emissivity only acts where l_emis_surft_set(urban_canyon) is false (checked at the emissivity block)
  if (jules_surface_mod::l_aggregate) throw std::runtime_error("physiol: l_aggregate not ported");

  const bool l_flake_model = jules_surface_mod::l_flake_model;
  const int m = 1;  // nsoilt == 1: the soil tile index of every surface type

  // ---- local arrays (uninitialised = signalling NaN, as in the reference build) ----
  A3<double> alb_type_dummy(1, land_pts, 1, ntype, 1, 4);
  A3<double> fapar_dir(1, land_pts, 1, npft, 1, ilayers), fapar_dif(1, land_pts, 1, npft, 1, ilayers),
      fapar_dif2dif(1, land_pts, 1, npft, 1, ilayers), fapar_dir2dif(1, land_pts, 1, npft, 1, ilayers),
      fapar_dir2dir(1, land_pts, 1, npft, 1, ilayers), fsun(1, land_pts, 1, npft, 1, ilayers);
  A2<double> faparv(1, land_pts, 1, ilayers), fapar_shd(1, land_pts, 1, ilayers),
      fapar_sun(1, land_pts, 1, ilayers), fsun_tmp(1, land_pts, 1, ilayers);
  A1<double> veg_frac(1, land_pts);
  A2<double> v_open(1, land_pts, 1, sm_levels), v_close(1, land_pts, 1, sm_levels);
  A3<double> sthu_surft(1, land_pts, 1, nsoilt, 1, sm_levels);
  A3<double> wt_ext_soilt(1, land_pts, 1, nsoilt, 1, sm_levels);
  A3<double> wt_ext_type(1, land_pts, 1, sm_levels, 1, ntype);
  A1<int> open_index(1, land_pts);
  int open_pts = 0;
  A1<double> canhc(1, land_pts), cosz_gb(1, land_pts), gsoil_under_canopy(1, land_pts), pstar_land(1, land_pts),
      ipar_land(1, land_pts), q1_land(1, land_pts), ra(1, land_pts), tstar(1, land_pts), vfrac(1, land_pts),
      fsoil_tot(1, land_pts), z0(1, land_pts);
  A2<double> ch_type(1, land_pts, 1, ntype), vf_type(1, land_pts, 1, ntype), gs_type(1, land_pts, 1, ntype),
      root_param(1, land_pts, 1, npft), f_root(1, land_pts, 1, sm_levels), gsoil_soilt(1, land_pts, 1, nsoilt),
      fsoil(1, land_pts, 1, npft), lai_pft_soil_evap(1, land_pts, 1, npft),
      rib(1, t_i_length, 1, t_j_length);
  A1<double> f_root_tmp(1, sm_levels);
  A3<double> albudir(1, land_pts, 1, 2, 1, npft), albudif(1, land_pts, 1, 2, 1, npft);
  A1<double> emisc(1, land_pts);

  V1<double> dzsoil{jules_soil_mod::dzsoil, 1};

  //-----------------------------------------------------------------------
  // Initialisations
  //-----------------------------------------------------------------------
  for (int l = 1; l <= land_pts; ++l) veg_frac(l) = 0.0;

  for (int n = 1; n <= npft; ++n) {
    for (int l = 1; l <= land_pts; ++l) {
      gpp_pft(l, n) = 0.0;
      npp_pft(l, n) = 0.0;
      resp_p_pft(l, n) = 0.0;
      resp_w_pft(l, n) = 0.0;
      resp_l_pft(l, n) = 0.0;
      resp_r_pft(l, n) = 0.0;
      growth_sug_pft(l, n) = 0.0;
      apar_diag_pft(l, n) = 0.0;
      isoprene_pft(l, n) = 0.0;
      terpene_pft(l, n) = 0.0;
      methanol_pft(l, n) = 0.0;
      acetone_pft(l, n) = 0.0;
      g_leaf(l, n) = 0.0;
      root_param(l, n) = 0.0;
      gc_corr(l, n) = 0.0;
      lwp_c_pft(l, n) = 0.0;
      fsmc_pft(l, n) = 1.0;
    }
  }

  for (int l = 1; l <= land_pts; ++l) {
    gpp(l) = 0.0;
    npp(l) = 0.0;
    resp_p(l) = 0.0;
    growth_sug_gb(l) = 0.0;
    ra(l) = 0.0;
    canhc(l) = 0.0;
    vfrac(l) = 0.0;
    apar_diag_gb(l) = 0.0;
    isoprene_gb(l) = 0.0;
    terpene_gb(l) = 0.0;
    methanol_gb(l) = 0.0;
    acetone_gb(l) = 0.0;
  }

  for (int mm = 1; mm <= nsoilt; ++mm) {
    for (int l = 1; l <= land_pts; ++l) {
      smc_soilt(l, mm) = 0.0;
      smc_irr_soilt(l, mm) = 0.0;
    }
  }

  for (int k = 1; k <= sm_levels; ++k)
    for (int l = 1; l <= land_pts; ++l) f_root(l, k) = 0.0;

  for (int j = 1; j <= t_j_length; ++j)
    for (int i = 1; i <= t_i_length; ++i) rib(i, j) = 0.0;

  for (int il = 1; il <= ilayers; ++il)
    for (int l = 1; l <= land_pts; ++l) faparv(l, il) = 0.0;

  for (int n = 1; n <= nsurft; ++n)
    for (int l = 1; l <= land_pts; ++l) gc_stom_surft(l, n) = 0.0;

  for (int k = 1; k <= 4; ++k)
    for (int n = 1; n <= ntype; ++n)
      for (int l = 1; l <= land_pts; ++l) alb_type_dummy(l, n, k) = 0.0;

  for (int il = 1; il <= ilayers; ++il) {
    for (int n = 1; n <= npft; ++n) {
      for (int l = 1; l <= land_pts; ++l) {
        fapar_dir(l, n, il) = 0.0;
        fapar_dif(l, n, il) = 0.0;
      }
    }
  }

  for (int k = 1; k <= sm_levels; ++k)
    for (int mm = 1; mm <= nsoilt; ++mm)
      for (int l = 1; l <= land_pts; ++l) wt_ext_soilt(l, mm, k) = 0.0;

  for (int n = 1; n <= ntype; ++n)
    for (int k = 1; k <= sm_levels; ++k)
      for (int l = 1; l <= land_pts; ++l) wt_ext_type(l, k, n) = 0.0;

  for (int n = 1; n <= dim_cs1; ++n)
    for (int k = 1; k <= dim_cslayer; ++k)
      for (int mm = 1; mm <= nsoilt; ++mm)
        for (int l = 1; l <= land_pts; ++l) resp_s_soilt(l, mm, k, n) = 0.0;

  // sthu_nir_soilt = sthu_soilt (no irrigation): sthu_surft takes sthu_soilt below

  // gs_type: the incoming gs
  for (int n = 1; n <= ntype; ++n)
    for (int l = 1; l <= land_pts; ++l) gs_type(l, n) = gs(l);

  // Soil conductance
  for (int mm = 1; mm <= nsoilt; ++mm) {
    for (int l = 1; l <= land_pts; ++l) {
      if (smvccl_soilt(l, mm, 1) > 0.0 && jules_hydrology_mod::l_limit_gsoil) {
        gsoil_soilt(l, mm) = nvegparm::gs_nvg[soil - npft - 1] *
                             fmin2(1.0, fipow(sthu_soilt(l, mm, 1) * smvcst_soilt(l, mm, 1) / smvccl_soilt(l, mm, 1), 2));
      } else if (smvccl_soilt(l, mm, 1) > 0.0) {
        gsoil_soilt(l, mm) = nvegparm::gs_nvg[soil - npft - 1] *
                             fipow(sthu_soilt(l, mm, 1) * smvcst_soilt(l, mm, 1) / smvccl_soilt(l, mm, 1), 2);
      } else {
        gsoil_soilt(l, mm) = 0.0;
      }
    }
  }

  // Land-point fields from the 2-D fields
  for (int l = 1; l <= land_pts; ++l) {
    const int j = (land_index(l) - 1) / t_i_length + 1;
    const int i = land_index(l) - (j - 1) * t_i_length;
    pstar_land(l) = pstar(i, j);
    ipar_land(l) = photosynth_act_rad(i, j);
    q1_land(l) = qw_1(i, j);
    cosz_gb(l) = cos_zenith_angle(i, j);
    fsoil_tot(l) = frac(l, soil);
    gs(l) = 0.0;
  }

  //-----------------------------------------------------------------------
  // Canopy radiation profiles (can_rad_mod /= 1)
  //-----------------------------------------------------------------------
  {
    // l_albedo_obs: scale the input PFT scattering and reflectivity parameters to match the albedo obs, using the
    // pre-corrected scalings (albpft_call 2); else do not
    const int albpft_call =
        (jules_radiation_mod::l_albedo_obs && jules_radiation_mod::l_spec_albedo && !jules_radiation_mod::l_spec_alb_bs) ? 2 : 0;
    const bool l_getprofile = true;
    if (albpft_call > 0) {
      // all underlying albedos are that of bare soil, scaled (albobs scaling is not soil tile-aware)
      for (int n = 1; n <= npft; ++n) {
        set_soil_alb_components(land_pts, col(albsoil_soilt, m), cosz_gb.view(), slab(albudir.view(), n),
                                slab(albudif.view(), n), &albobs_scaling_surft(1, soil, 1), &albobs_scaling_surft(1, soil, 2));
      }
      albpft(l_getprofile, land_pts, ilayers, albpft_call, &surft_pts(1), &surft_index(1, 1), &cosz_gb(1), &lai_pft(1, 1),
             albudir.v.data(), albudif.v.data(), alb_type_dummy.v.data(), fapar_dir.v.data(), fapar_dif.v.data(),
             fapar_dir2dif.v.data(), fapar_dif2dif.v.data(), fapar_dir2dir.v.data(), fsun.v.data(),
             &albobs_scaling_surft(1, 1, 1));
    } else {
      for (int n = 1; n <= npft; ++n) {
        set_soil_alb_components(land_pts, col(albsoil_soilt, m), cosz_gb.view(), slab(albudir.view(), n),
                                slab(albudif.view(), n));
      }
      albpft(l_getprofile, land_pts, ilayers, albpft_call, can_rad_mod, surft_pts, surft_index, cosz_gb.view(),
             lai_pft, albudir.view(), albudif.view(), alb_type_dummy.view(), fapar_dir.view(), fapar_dif.view(),
             fapar_dir2dif.view(), fapar_dif2dif.view(), fapar_dir2dir.view(), fsun.view());
    }
  }

  //-----------------------------------------------------------------------
  // Loop over the plant functional types
  //-----------------------------------------------------------------------
  for (int n = 1; n <= npft; ++n) {
    V1<int> sidx{&surft_index(1, n), 1};  // surft_index(:,n)

    // l_aggregate is .FALSE.
    for (int l = 1; l <= land_pts; ++l) {
      tstar(l) = tstar_surft(l, n);
      z0(l) = z0_surft(l, n);
    }

    for (int l = 1; l <= land_pts; ++l) root_param(l, n) = pp::rootd_ft[n - 1];

    // Root fraction in each soil layer
    for (int j = 1; j <= surft_pts(n); ++j) {
      const int i = sidx(j);
      root_frac(n, sm_levels, dzsoil, root_param(i, n), f_root_tmp.view());
      for (int k = 1; k <= sm_levels; ++k) f_root(i, k) = f_root_tmp(k);
    }

    for (int k = 1; k <= sm_levels; ++k)
      for (int l = 1; l <= land_pts; ++l) sthu_surft(l, m, k) = sthu_soilt(l, m, k);

    // Soil moisture at which stomata close and open (not l_use_pft_psi)
    for (int k = 1; k <= sm_levels; ++k) {
      for (int l = 1; l <= land_pts; ++l) {
        v_close(l, k) = smvcwt_soilt(l, m, k);
        v_open(l, k) = smvccl_soilt(l, m, k) - pp::fsmc_p0[n - 1] * (smvccl_soilt(l, m, k) - smvcwt_soilt(l, m, k));
      }
    }

    // Soil moisture availability and extraction (irrig_tile(n) /= 1)
    {
      A2<double> sthu_s(1, land_pts, 1, sm_levels), v_sat_s(1, land_pts, 1, sm_levels),
          bexp_s(1, land_pts, 1, sm_levels), sathh_s(1, land_pts, 1, sm_levels);
      for (int k = 1; k <= sm_levels; ++k) {
        for (int l = 1; l <= land_pts; ++l) {
          sthu_s(l, k) = sthu_surft(l, m, k);
          v_sat_s(l, k) = smvcst_soilt(l, m, k);
          bexp_s(l, k) = bexp_soilt(l, m, k);
          sathh_s(l, k) = sathh_soilt(l, m, k);
        }
      }
      smc_ext(land_pts, sm_levels, surft_pts(n), sidx, n, f_root.view(), sthu_s.view(), v_open.view(),
              v_sat_s.view(), v_close.view(), bexp_s.view(), sathh_s.view(), slab(wt_ext_type.view(), n),
              col(fsmc_pft, n), col(psi_root_zone_pft, n));
    }

    // Aerodynamic resistance
    raero(land_pts, land_index, surft_pts(n), sidx, rib.view(), vshr, z0.view(), z0.view(), z1_uv_ij, ra.view());

    // can_rad_mod /= 1
    for (int il = 1; il <= ilayers; ++il) {
      for (int k = 1; k <= surft_pts(n); ++k) {
        const int l = sidx(k);
        const int i = land_index(l);
        faparv(l, il) = (1.0 - diff_frac(i)) * fapar_dir(l, n, il) + diff_frac(i) * fapar_dif(l, n, il);
      }
    }

    // can_rad_mod 5 or 6
    for (int il = 1; il <= ilayers; ++il) {
      for (int k = 1; k <= surft_pts(n); ++k) {
        const int l = sidx(k);
        const int i = land_index(l);
        fapar_shd(l, il) = diff_frac(i) * fapar_dif2dif(l, n, il) + (1.0 - diff_frac(i)) * fapar_dir2dif(l, n, il);
        if (fsun(l, n, il) > eps) {
          fapar_sun(l, il) = fapar_shd(l, il) + (1.0 - diff_frac(i)) * fapar_dir2dir(l, n, il) / fsun(l, n, il);
        } else {
          fapar_sun(l, il) = 0.0;
        }
      }
    }

    for (int il = 1; il <= ilayers; ++il)
      for (int l = 1; l <= land_pts; ++l) fsun_tmp(l, il) = fsun(l, n, il);

    // Stomatal conductance, photosynthesis and respiration
    sf_stom(land_pts, land_index, surft_pts(n), sidx, n, co2_mmr, l_co2_interactive, col(fsmc_pft, n),
            col(canht_pft, n), ipar_land.view(), col(lai_pft, n), col(canht_pft, n), pstar_land.view(),
            q1_land.view(), ra.view(), tstar.view(), o3, can_rad_mod, ilayers, col(psi_root_zone_pft, n),
            col(lwp_c_pft, n), col(gpp_pft, n), col(npp_pft, n), col(resp_p_pft, n), col(resp_l_pft, n),
            col(resp_r_pft, n), col(resp_w_pft, n), col(growth_sug_pft, n), col(f_nsc_pft, n), col(n_leaf, n),
            col(n_root, n), col(n_stem, n), col(lai_bal, n), col(gs_type.view(), n), fapar_sun.view(),
            fapar_shd.view(), fsun_tmp.view(), col(flux_o3_pft, n), col(fo3_pft, n), col(fapar_diag_pft, n),
            col(apar_diag_pft, n), col(isoprene_pft, n), col(terpene_pft, n), col(methanol_pft, n),
            col(acetone_pft, n), open_index.view(), open_pts);

    // Store conductance before adjustment for soil evaporation
    for (int l = 1; l <= land_pts; ++l) gc_corr(l, n) = gs_type(l, n);

    if (sf_diag.l_et_stom || sf_diag.l_et_stom_surft) {
      for (int l = 1; l <= land_pts; ++l) gc_stom_surft(l, n) = gs_type(l, n);
    }

    // Soil evaporation under the canopy: with RP2b the scaling of lai is undone (lai_mult_rp is never zero)
    if (stochastic_physics_run_mod::l_rp2 && stochastic_physics_run_mod::i_rp_scheme == stochastic_physics_run_mod::i_rp2b)
      for (int l = 1; l <= land_pts; ++l) lai_pft_soil_evap(l, n) = lai_pft(l, n) / stochastic_physics_run_mod::lai_mult_rp[n - 1];
    else
      for (int l = 1; l <= land_pts; ++l) lai_pft_soil_evap(l, n) = lai_pft(l, n);

    if (std::fabs(pp::gsoil_f[n - 1] - 1.0) <= eps) {
      for (int l = 1; l <= land_pts; ++l) gsoil_under_canopy(l) = gsoil_soilt(l, m);
    } else {
      for (int l = 1; l <= land_pts; ++l) gsoil_under_canopy(l) = gsoil_soilt(l, m) * pp::gsoil_f[n - 1];
    }

    soil_evap(land_pts, sm_levels, surft_pts(n), sidx, irrig_tile, gsoil_under_canopy.view(),
              col(lai_pft_soil_evap.view(), n), col(gs_type.view(), n), slab(wt_ext_type.view(), n),
              col(fsoil.view(), n));

    leaf_lit(land_pts, surft_pts(n), sidx, n, col(fsmc_pft, n), tstar.view(), col(g_leaf, n));

    cancap(land_pts, surft_pts(n), sidx, can_model, n, col(canht_pft, n), col(lai_pft, n), col(ch_type.view(), n),
           col(vf_type.view(), n));

    for (int l = 1; l <= land_pts; ++l) fsoil_tot(l) = fsoil_tot(l) + frac(l, n) * fsoil(l, n);
  }

  //-----------------------------------------------------------------------
  // Non-vegetated surface types
  //-----------------------------------------------------------------------
  for (int n = npft + 1; n <= ntype; ++n) {
    for (int j = 1; j <= surft_pts(n); ++j) {
      const int l = surft_index(j, n);
      gs_type(l, n) = nvegparm::gs_nvg[n - npft - 1];
    }
  }

  // Bare soil
  {
    const int n = soil;
    for (int j = 1; j <= surft_pts(n); ++j) {
      const int l = surft_index(j, n);
      gs_type(l, n) = gsoil_soilt(l, m);
      if (irrig_tile != 1) {
        wt_ext_type(l, 1, n) = 1.0;
      }
    }
  }

  // Canopy heat capacity and vegetation fraction of the non-vegetated types
  for (int n = npft + 1; n <= ntype; ++n) {
    for (int j = 1; j <= surft_pts(n); ++j) {
      const int l = surft_index(j, n);
      ch_type(l, n) = nvegparm::ch_nvg[n - npft - 1];
      vf_type(l, n) = nvegparm::vf_nvg[n - npft - 1];
    }
  }

  // MORUSES: canyon and roof heat capacity (roof is done with the canyon)
  if (jules_urban_mod::l_moruses_storage) {
    using jules_surface_types_mod::urban_canyon;
    using jules_surface_types_mod::urban_roof;
    constexpr double omega_day = 7.272e-5, diffus_road = 0.38e-6, cap_road = 1.94e6, diffus_wall = 0.61e-6,
                     cap_wall = 1.37e6, diffus_roof = 0.47e-6, cap_roof = 1.77e6, dz_roof_p = 0.02;
    const double dz_wall = std::pow(2.0 * diffus_wall / omega_day, 1.0 / 2.0);
    const double dz_road = std::pow(2.0 * diffus_road / omega_day, 1.0 / 2.0);
    const double dz_roof_c = std::pow(2.0 * diffus_roof / omega_day, 1.0 / 2.0);
    const double dz_roof = jules_urban_mod::l_moruses_storage_thin ? std::min(dz_roof_c, dz_roof_p) : dz_roof_c;
    const int n = urban_canyon;
    for (int j = 1; j <= surft_pts(n); ++j) {
      const int l = surft_index(j, n);
      ch_type(l, n) = cap_road * dz_road + (2.0 * hwr_gb(l) * cap_wall * dz_wall);
      ch_type(l, urban_roof) = cap_roof * dz_roof;
    }
  }
  if (jules_urban_mod::l_moruses_emissivity && surft_pts(jules_surface_types_mod::urban_canyon) > 0 &&
      !l_emis_surft_set(jules_surface_types_mod::urban_canyon))
    throw std::runtime_error("physiol: MORUSES canyon emissivity (urbanemis) not ported");

  // Surface emissivity (l_aggregate is .FALSE.)
  for (int n = 1; n <= npft; ++n) {
    if (surft_pts(n) > 0) {
      if (!l_emis_surft_set(n)) {
        for (int j = 1; j <= surft_pts(n); ++j) {
          const int l = surft_index(j, n);
          emis_surft(l, n) = pp::emis_pft[n - 1];
        }
      }
    }
  }
  for (int n = npft + 1; n <= ntype; ++n) {
    if (surft_pts(n) > 0) {
      if (!l_emis_surft_set(n)) {
        for (int j = 1; j <= surft_pts(n); ++j) {
          const int l = surft_index(j, n);
          emis_surft(l, n) = nvegparm::emis_nvg[n - npft - 1];
        }
      }
    }
  }
  (void)emisc;
  (void)emisr_gb;
  (void)emisw_gb;
  (void)hwr_gb;

  for (int l = 1; l <= land_pts; ++l) emis_soil(l) = nvegparm::emis_nvg[soil - npft - 1];

  //-----------------------------------------------------------------------
  // Soil respiration
  //-----------------------------------------------------------------------
  if (jules_soil_biogeochem_mod::soil_bgc_model == jules_soil_biogeochem_mod::soil_model_1pool ||
      jules_soil_biogeochem_mod::soil_bgc_model == jules_soil_biogeochem_mod::soil_model_4pool) {
    if (jules_soil_biogeochem_mod::soil_bgc_model == jules_soil_biogeochem_mod::soil_model_4pool) {
      for (int l = 1; l <= land_pts; ++l) {
        // SUM(frac(l,1:npft))
        double sum = 0.0;
        for (int q = 1; q <= npft; ++q) sum = sum + frac(l, q);
        veg_frac(l) = sum;
      }
    }
    for (int mm = 1; mm <= nsoilt; ++mm) {
      // The Fortran passes sections (:,m,:) etc, which the compiler copies in and out
      A3<double> cs(1, land_pts, 1, dim_cslayer, 1, dim_cs1), resp_s(1, land_pts, 1, dim_cslayer, 1, dim_cs1);
      A2<double> sthu(1, land_pts, 1, sm_levels), sthf(1, land_pts, 1, sm_levels), v_sat(1, land_pts, 1, sm_levels),
          v_crit(1, land_pts, 1, sm_levels), v_wilt(1, land_pts, 1, sm_levels), tsoil(1, land_pts, 1, sm_levels);
      for (int q = 1; q <= dim_cs1; ++q)
        for (int k = 1; k <= dim_cslayer; ++k)
          for (int l = 1; l <= land_pts; ++l) cs(l, k, q) = cs_pool_soilt(l, mm, k, q);
      for (int k = 1; k <= sm_levels; ++k) {
        for (int l = 1; l <= land_pts; ++l) {
          sthu(l, k) = sthu_soilt(l, mm, k);
          sthf(l, k) = sthf_soilt(l, mm, k);
          v_sat(l, k) = smvcst_soilt(l, mm, k);
          v_crit(l, k) = smvccl_soilt(l, mm, k);
          v_wilt(l, k) = smvcwt_soilt(l, mm, k);
          tsoil(l, k) = t_soil_soilt(l, mm, k);
        }
      }
      microbe(land_pts, dim_cs1, dim_cslayer, jules_soil_biogeochem_mod::l_q10, cs.view(), sthu.view(), sthf.view(),
              v_sat.view(), v_crit.view(), v_wilt.view(), tsoil.view(), resp_s.view(), veg_frac.view(),
              l_soil_point);
      for (int q = 1; q <= dim_cs1; ++q)
        for (int k = 1; k <= dim_cslayer; ++k)
          for (int l = 1; l <= land_pts; ++l) resp_s_soilt(l, mm, k, q) = resp_s(l, k, q);
    }
  }

  //-----------------------------------------------------------------------
  // Gridbox-mean conductance
  //-----------------------------------------------------------------------
  for (int n = 1; n <= ntype; ++n) {
    for (int j = 1; j <= surft_pts(n); ++j) {
      const int l = surft_index(j, n);
      gs(l) = gs(l) + frac(l, n) * gs_type(l, n);
    }
  }

  //-----------------------------------------------------------------------
  // Tile outputs (l_aggregate is .FALSE.)
  //-----------------------------------------------------------------------
  for (int n = 1; n <= nsurft; ++n) {
    for (int i = 1; i <= land_pts; ++i) {
      gc_surft(i, n) = 0.0;
      canhc_surft(i, n) = 0.0;
      vfrac_surft(i, n) = 0.0;
    }
  }

  for (int n = 1; n <= ntype; ++n) {
    for (int j = 1; j <= surft_pts(n); ++j) {
      const int l = surft_index(j, n);
      flake(l, n) = 0.0;
      gc_surft(l, n) = gs_type(l, n);
      canhc_surft(l, n) = ch_type(l, n);
      vfrac_surft(l, n) = vf_type(l, n);

      for (int k = 1; k <= sm_levels; ++k) {
        if (!((l_flake_model) && (n == lake))) {
          wt_ext_soilt(l, m, k) = wt_ext_soilt(l, m, k) + frac(l, n) * wt_ext_type(l, k, n);
        }
        wt_ext_surft(l, k, n) = wt_ext_type(l, k, n);
      }
    }
  }

  for (int l = 1; l <= land_pts; ++l) {
    if ((non_irrig_frac(l) > eps) && (nsoilt == 1)) {
      for (int k = 1; k <= sm_levels; ++k) wt_ext_soilt(l, 1, k) = wt_ext_soilt(l, 1, k) / non_irrig_frac(l);
    }
  }

  if (l_flake_model) {
    for (int l = 1; l <= land_pts; ++l) {
      if ((non_lake_frac(l) > eps) && (nsoilt == 1)) {
        for (int k = 1; k <= sm_levels; ++k) wt_ext_soilt(l, 1, k) = wt_ext_soilt(l, 1, k) / non_lake_frac(l);
      }
    }
  }

  if (lake > 0) {
    const int n = lake;
    for (int j = 1; j <= surft_pts(n); ++j) {
      const int l = surft_index(j, n);
      flake(l, n) = 1.0;
    }
  }

  //-----------------------------------------------------------------------
  // Gridbox-mean productivities (l_triffid is .FALSE.)
  //-----------------------------------------------------------------------
  for (int n = 1; n <= npft; ++n) {
    for (int j = 1; j <= surft_pts(n); ++j) {
      const int l = surft_index(j, n);
      gpp(l) = gpp(l) + frac(l, n) * gpp_pft(l, n);
      npp(l) = npp(l) + frac(l, n) * npp_pft(l, n);
      resp_p(l) = resp_p(l) + frac(l, n) * resp_p_pft(l, n);
      growth_sug_gb(l) = growth_sug_gb(l) + frac(l, n) * growth_sug_pft(l, n);

      apar_diag_gb(l) = apar_diag_gb(l) + frac(l, n) * apar_diag_pft(l, n);

      isoprene_gb(l) = isoprene_gb(l) + frac(l, n) * isoprene_pft(l, n);
      terpene_gb(l) = terpene_gb(l) + frac(l, n) * terpene_pft(l, n);
      methanol_gb(l) = methanol_gb(l) + frac(l, n) * methanol_pft(l, n);
      acetone_gb(l) = acetone_gb(l) + frac(l, n) * acetone_pft(l, n);
    }
  }

  //-----------------------------------------------------------------------
  // Soil moisture content available to the plants (not l_use_pft_psi)
  //-----------------------------------------------------------------------
  for (int k = 1; k <= sm_levels; ++k) {
    for (int mm = 1; mm <= nsoilt; ++mm) {
      for (int l = 1; l <= land_pts; ++l) {
        smc_soilt(l, mm) = smc_soilt(l, mm) +
                           fmax2(0.0, wt_ext_soilt(l, mm, k) * rho_water * dzsoil(k) *
                                          (sthu_soilt(l, mm, k) * smvcst_soilt(l, mm, k) - smvcwt_soilt(l, mm, k)));
      }
    }
  }

  // sf_diag%l_wt_ext is taken as .FALSE.

  for (int mm = 1; mm <= nsoilt; ++mm) {
    for (int l = 1; l <= land_pts; ++l) {
      smc_soilt(l, mm) = (1.0 - fsoil_tot(l)) * smc_soilt(l, mm) +
                         fsoil_tot(l) * rho_water * dzsoil(1) * fmax2(0.0, sthu_soilt(l, mm, 1)) *
                             smvcst_soilt(l, mm, 1);
    }
  }
}

}  // namespace lfric::physics
