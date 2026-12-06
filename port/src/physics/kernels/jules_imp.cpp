// jules_imp_kernel_mod (lfric_atm): the implicit JULES surface scheme, ported for a domain with no land
// points and no sea ice (the BOMEX case: open sea, flux_bc_opt = specified_scalars_tstar). Land points,
// sea ice, coupled ocean points and the optional diagnostics throw.
#include "physics/kernels/jules_imp.hpp"

#include <cmath>
#include <stdexcept>

#include "physics/fortran.hpp"
#include "physics/jules/modules/jules_control_init_mod.hpp"
#include "physics/jules/modules/jules_exp_types_mod.hpp"
#include "physics/jules/modules/jules_science_fixes_mod.hpp"
#include "physics/jules/modules/jules_sea_seaice_mod.hpp"
#include "physics/jules/modules/jules_surface_mod.hpp"
#include "physics/jules/modules/theta_field_sizes_mod.hpp"
#include "physics/jules/sf_diags_mod.hpp"
#include "physics/jules/surf_couple_implicit_mod.hpp"
#include "physics/kcap.hpp"
#include "physics/um/farray.hpp"
#include "physics/um/modules/bl_option_mod.hpp"
#include "physics/um/modules/gas_calc_all_mod.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"
#include "physics/um/modules/rad_input_mod.hpp"
#include "physics/um/modules/timestep_mod.hpp"
#include "physics/um/modules/timestepping_config_mod.hpp"
#include "physics/um/modules/water_constants_mod.hpp"

// The land-only arguments (soil, snow, vegetation fields) are not used on the sea path.
#pragma GCC diagnostic ignored "-Wunused-parameter"

namespace lfric::physics {

void jules_imp_code(
    int32_t nlayers,
    int32_t seg_len,
    int32_t outer,
    int32_t loop,
    const double* wetrho_in_w3,
    const double* exner_in_wth,
    const double* height_wth,
    const double* tile_fraction,
    const double* sea_ice_thickness,
    double* sea_ice_temperature,
    double* sea_ice_pensolar,
    const double* sea_ice_pensolar_frac_direct,
    const double* sea_ice_pensolar_frac_diffuse,
    double* tile_temperature,
    double* screen_temperature,
    double* time_since_transition,
    const double* latitude,
    const double* tile_snow_mass,
    const int32_t* n_snow_layers,
    const double* snow_depth,
    const double* canopy_water,
    const double* soil_temperature,
    double* tile_heat_flux,
    double* tile_moisture_flux,
    const double* sw_up_tile,
    const double* sw_down_surf,
    const double* lw_down_surf,
    const double* sw_down_blue_surf,
    const double* sw_direct_blue_surf,
    const double* skyview,
    const double* tile_lw_grey_albedo,
    double* snowice_sublimation,
    double* surf_heat_flux,
    double* canopy_evap,
    double* water_extraction,
    double* snowice_melt,
    const double* m_cf,
    const double* rh_crit_wth,
    const double* rhokh_bl,
    double* moist_flux_bl,
    double* heat_flux_bl,
    const double* dtrdz_tq_bl,
    const double* alpha1_tile,
    const double* ashtf_prime_tile,
    const double* dtstar_tile,
    const double* fracaero_t_tile,
    const double* fracaero_s_tile,
    const double* z0h_tile,
    const double* z0m_tile,
    const double* rhokh_tile,
    const double* chr1p5m_tile,
    const double* resfs_tile,
    const double* canhc_tile,
    const double* tile_water_extract,
    const double* ustar,
    double* lake_evap,
    const double* soil_moist_avail,
    const int32_t* bl_type_ind,
    const double* qw_wth,
    const double* tl_wth,
    const double* dqw1_2d,
    const double* dtl1_2d,
    const double* ct_ctq1_2d,
    double* surf_ht_flux,
    double* t1p5m_surft,
    double* q1p5m_surft,
    double* t1p5m,
    double* q1p5m,
    double* qcl1p5m,
    double* rh1p5m,
    double* t1p5m_ssi,
    double* q1p5m_ssi,
    double* qcl1p5m_ssi,
    double* rh1p5m_ssi,
    const double* chr10m,
    double* t10m_ssi,
    double* q10m_ssi,
    double* t1p5m_land,
    double* q1p5m_land,
    double* qcl1p5m_land,
    double* rh1p5m_land,
    double* latent_heat,
    double* snomlt_surf_htf,
    double* soil_evap,
    double* soil_surf_ht_flux,
    double* surf_sw_net,
    double* surf_radnet,
    double* surf_lw_up,
    double* surf_lw_down,
    const int32_t* ocn_cpl_point,
    int32_t ndf_w3,
    int32_t undf_w3,
    const int32_t* map_w3,
    int32_t ndf_wth,
    int32_t undf_wth,
    const int32_t* map_wth,
    int32_t ndf_tile,
    int32_t undf_tile,
    const int32_t* map_tile,
    int32_t ndf_sice,
    int32_t undf_sice,
    const int32_t* map_sice,
    int32_t ndf_2d,
    int32_t undf_2d,
    const int32_t* map_2d,
    int32_t ndf_soil,
    int32_t undf_soil,
    const int32_t* map_soil,
    int32_t ndf_smtile,
    int32_t undf_smtile,
    const int32_t* map_smtile,
    int32_t ndf_bl,
    int32_t undf_bl,
    const int32_t* map_bl) {
  using namespace jules_control_init_mod;
  using planet_constants_mod::kappa;
  using planet_constants_mod::p_zero;
  using planet_constants_mod::two_omega;
  using water_constants_mod::tfs;
  const int nice = jules_sea_seaice_mod::nice;
  const int nice_use = jules_sea_seaice_mod::nice_use;
  const int n = seg_len;
  const int nsurft = n_land_tile;
  if (nice_use != n_sea_ice_tile || nice != n_sea_ice_tile)
    throw std::runtime_error("jules_imp: nice_use /= nice not ported");

  // Fortran dofmap(d,i) helpers
  auto map1 = [](const int32_t* map, int ndf, int d, int i) { return map[(d - 1) + (i - 1) * ndf]; };
  auto mwth = [&](int d, int i) { return map1(map_wth, ndf_wth, d, i); };
  auto mw3 = [&](int d, int i) { return map1(map_w3, ndf_w3, d, i); };
  auto m2d = [&](int d, int i) { return map1(map_2d, ndf_2d, d, i); };
  auto mtile = [&](int d, int i) { return map1(map_tile, ndf_tile, d, i); };
  auto msice = [&](int d, int i) { return map1(map_sice, ndf_sice, d, i); };
  // Fortran f(idx) = f[idx - 1]
  auto at = [](auto* a, int idx) -> decltype(a[0])& { return a[idx - 1]; };

  theta_field_sizes::t_i_length = n;  // um_sizes_init(ncells)
  theta_field_sizes::t_j_length = 1;

  // The optional diagnostics are not ported (none is requested in the reference configuration).
  if (snomlt_surf_htf || soil_evap || soil_surf_ht_flux || t1p5m || q1p5m || rh1p5m || qcl1p5m || t1p5m_ssi ||
      q1p5m_ssi || rh1p5m_ssi || qcl1p5m_ssi || t10m_ssi || q10m_ssi || t1p5m_land || q1p5m_land || rh1p5m_land ||
      qcl1p5m_land || t1p5m_surft || q1p5m_surft || surf_sw_net || surf_radnet || surf_lw_up ||
      surf_lw_down)
    throw std::runtime_error("jules_imp: optional diagnostics not ported");

  const int outer_iterations = timestepping_config_mod::outer_iterations;

  // Land tile fractions
  int land_field = 0;
  A2<double> flandg(1, n, 1, 1);
  for (int i = 1; i <= n; ++i) {
    flandg(i, 1) = 0.0;
    for (int nn = 1; nn <= n_land_tile; ++nn) flandg(i, 1) = flandg(i, 1) + at(tile_fraction, mtile(1, i) + nn - 1);
    if (flandg(i, 1) > 0.0) land_field = land_field + 1;
  }
  if (land_field > 0) throw std::runtime_error("jules_imp: land points not ported");

  ainfo_type ainfo;
  coastal_type coast;
  forcing_type forcing;
  fluxes_type fluxes;
  jules_vars_type jules_vars;
  progs_type progs;
  ainfo.surft_pts = A1<int>(1, jules_surface_types_mod::ntype, 0);
  ainfo.ssi_index = A1<int>(1, n, 0);
  ainfo.sea_index = A1<int>(1, n, 0);
  ainfo.sice_index = A1<int>(1, n, 0);
  ainfo.sice_pts_ncat = A1<int>(1, nice_use, 0);
  ainfo.sea_frac = A1<double>(1, n, 0.0);
  ainfo.sice_frac = A1<double>(1, n, 0.0);
  ainfo.fssi_ij = A2<double>(1, n, 1, 1, 0.0);
  ainfo.ice_fract_ij = A2<double>(1, n, 1, 1, 0.0);
  ainfo.z1_uv_ij = A2<double>(1, n, 1, 1, 0.0);
  ainfo.z1_tq_ij = A2<double>(1, n, 1, 1, 0.0);
  ainfo.sstfrz_ij = A2<double>(1, n, 1, 1, 0.0);
  ainfo.ocn_cpl_point = A2<int>(1, n, 1, 1, 0);
  ainfo.sice_frac_ncat = A2<double>(1, n, 1, nice_use, 0.0);
  ainfo.sice_index_ncat = A2<int>(1, n, 1, nice_use, 0);
  ainfo.ice_fract_ncat_sicat = A3<double>(1, n, 1, 1, 1, nice_use, 0.0);
  ainfo.ti_cat_sicat = A3<double>(1, n, 1, 1, 1, nice_use, 0.0);
  coast.tstar_sea_ij = A2<double>(1, n, 1, 1, 0.0);
  coast.tstar_ssi_ij = A2<double>(1, n, 1, 1, 0.0);
  coast.surf_ht_flux_land_ij = A2<double>(1, n, 1, 1, 0.0);
  coast.tstar_sice_sicat = A3<double>(1, n, 1, 1, 1, nice_use, 0.0);
  forcing.pstar_ij = A2<double>(1, n, 1, 1, 0.0);
  forcing.qw_1_ij = A2<double>(1, n, 1, 1, 0.0);
  forcing.tl_1_ij = A2<double>(1, n, 1, 1, 0.0);
  forcing.lw_down_ij = A2<double>(1, n, 1, 1, 0.0);
  fluxes.tstar_ij = A2<double>(1, n, 1, 1, 0.0);
  fluxes.sw_sicat = A2<double>(1, n, 1, nice_use, 0.0);
  fluxes.sw_sea = A1<double>(1, n, 0.0);
  fluxes.ftl_sicat = A3<double>(1, n, 1, 1, 1, nice_use, 0.0);
  fluxes.fqw_sicat = A3<double>(1, n, 1, 1, 1, nice_use, 0.0);
  fluxes.ei_sice = A3<double>(1, n, 1, 1, 1, nice_use, 0.0);
  fluxes.sice_melt = A3<double>(1, n, 1, 1, 1, nice_use, 0.0);
  fluxes.sea_ice_htf_sicat = A3<double>(1, n, 1, 1, 1, nice_use, 0.0);
  fluxes.surf_ht_flux_sice = A3<double>(1, n, 1, 1, 1, nice_use, 0.0);
  fluxes.e_sea_ij = A2<double>(1, n, 1, 1, 0.0);
  fluxes.h_sea_ij = A2<double>(1, n, 1, 1, 0.0);
  fluxes.surf_ht_flux_ij = A2<double>(1, n, 1, 1, 0.0);
  fluxes.ei_ij = A2<double>(1, n, 1, 1, 0.0);
  jules_vars.dtrdz_charney_grid_1_ij = A2<double>(1, n, 1, 1, 0.0);
  progs.ti_sicat = A3<double>(1, n, 1, 1, 1, nice_use, 0.0);
  progs.di_ncat_sicat = A3<double>(1, n, 1, 1, 1, nice_use, 0.0);

  // sf_diag flags (alloc_sf_imp leaves them for mt_lfric; none of the diagnostics is requested)
  strnewsfdiag sf_diag;
  sf_diag.sq1p5 = true;

  // Local profile and single level fields
  A2<double> fqw(1, n, 1, 1), ftl(1, n, 1, 1), rhokh(1, n, 1, 1), tstar_land(1, n, 1, 1), tstar_sice(1, n, 1, 1),
      dtstar_sea(1, n, 1, 1), alpha1_sea(1, n, 1, 1), ashtf_prime_sea(1, n, 1, 1), rhokh_sea(1, n, 1, 1),
      u_s(1, n, 1, 1), z0hssi(1, n, 1, 1), z0mssi(1, n, 1, 1), chr1p5m_sice(1, n, 1, 1), dqw1_1(1, n, 1, 1),
      dtl1_1(1, n, 1, 1), ctctq1_1(1, n, 1, 1), tstbtrans(1, n, 1, 1), f3_at_p(1, n, 1, 1), rho1(1, n, 1, 1),
      olr(1, n, 1, 1), rhokh_mix(1, n, 1, 1), ti_sice(1, n, 1, 1), tscrndcl_ssi(1, n, 1, 1);
  A3<double> alpha1_sice(1, n, 1, 1, 1, nice_use), ashtf_prime(1, n, 1, 1, 1, nice_use),
      rhokh_sice(1, n, 1, 1, 1, nice_use), dtstar_sice(1, n, 1, 1, 1, nice_use),
      radnet_sice(1, n, 1, 1, 1, nice_use);

  int ssi_pts = 31173, sice_pts = 31173, sea_pts = 31173;  // not set when loop == 2 (uninitialised in the Fortran)

  // Sea-ice fraction
  for (int i = 1; i <= n; ++i) {
    for (int nn = first_sea_ice_tile; nn <= first_sea_ice_tile + n_sea_ice_tile - 1; ++nn) {
      const int i_sice = nn - first_sea_ice_tile + 1;
      ainfo.ice_fract_ij(i, 1) = ainfo.ice_fract_ij(i, 1) + at(tile_fraction, mtile(1, i) + nn - 1);
      ainfo.ice_fract_ncat_sicat(i, 1, i_sice) = at(tile_fraction, mtile(1, i) + nn - 1);
    }
    // Because Jules tests on flandg < 1, flandg is made exactly 1 when no sea or sea-ice is present
    if (at(tile_fraction, mtile(1, i) + first_sea_tile - 1) == 0.0 && ainfo.ice_fract_ij(i, 1) == 0.0)
      flandg(i, 1) = 1.0;
    if (ainfo.ice_fract_ij(i, 1) > 0.0) {
      ainfo.ice_fract_ij(i, 1) = ainfo.ice_fract_ij(i, 1) / (1.0 - flandg(i, 1));
      for (int k = 1; k <= n_sea_ice_tile; ++k)
        ainfo.ice_fract_ncat_sicat(i, 1, k) = ainfo.ice_fract_ncat_sicat(i, 1, k) / (1.0 - flandg(i, 1));
    }
  }

  for (int i = 1; i <= n; ++i) {
    fqw(i, 1) = at(moist_flux_bl, mw3(1, i));
    ftl(i, 1) = at(heat_flux_bl, mw3(1, i));
  }

  if (loop == 1) {
    // (land index and tile fractions: no land points)

    // combined sea and sea-ice index
    ssi_pts = seg_len;
    for (int i = 1; i <= n; ++i) {
      if (flandg(i, 1) < 1.0) ainfo.ssi_index(i) = i;
      ainfo.fssi_ij(i, 1) = 1.0 - flandg(i, 1);
    }

    // individual sea and sea-ice indices
    sice_pts = 0;
    sea_pts = 0;
    for (int i = 1; i <= n; ++i) {
      if (ainfo.ssi_index(i) > 0) {
        if (ainfo.ice_fract_ij(i, 1) > 0.0) {
          sice_pts = sice_pts + 1;
          ainfo.sice_index(sice_pts) = i;
          ainfo.sice_frac(i) = ainfo.ice_fract_ij(i, 1);
        }
        if (ainfo.ice_fract_ij(i, 1) < 1.0) {
          sea_pts = sea_pts + 1;
          ainfo.sea_index(sea_pts) = i;
          ainfo.sea_frac(i) = 1.0 - ainfo.ice_fract_ij(i, 1);
        }
      }
    }
    for (int i = 1; i <= n; ++i) {
      for (int nn = 1; nn <= nice_use; ++nn) {
        if (ainfo.ssi_index(i) > 0 && ainfo.ice_fract_ncat_sicat(i, 1, nn) > 0.0) {
          ainfo.sice_pts_ncat(nn) = ainfo.sice_pts_ncat(nn) + 1;
          ainfo.sice_index_ncat(ainfo.sice_pts_ncat(nn), nn) = i;
          ainfo.sice_frac_ncat(i, nn) = ainfo.ice_fract_ncat_sicat(i, 1, nn);
        }
      }
    }

    // Land tile temperatures
    for (int i = 1; i <= n; ++i) tstar_land(i, 1) = 0.0;

    // Fields for decoupled screen temperature diagnostic
    for (int i = 1; i <= n; ++i) {
      tstbtrans(i, 1) = at(time_since_transition, m2d(1, i));
      f3_at_p(i, 1) = two_omega * std::sin(at(latitude, m2d(1, i)));
    }

    // Sea temperature
    for (int i = 1; i <= n; ++i) {
      if (at(tile_fraction, mtile(1, i) + first_sea_tile - 1) > 0.0) {
        coast.tstar_sea_ij(i, 1) = at(tile_temperature, mtile(1, i) + first_sea_tile - 1);
      } else {
        coast.tstar_sea_ij(i, 1) = tfs;
      }
      tscrndcl_ssi(i, 1) = at(screen_temperature, mtile(1, i) + first_sea_tile - 1);
    }

    // Sea-ice temperatures
    for (int i = 1; i <= n; ++i) {
      tstar_sice(i, 1) = 0.0;
      if (ainfo.ice_fract_ij(i, 1) > 0.0) {
        for (int nn = first_sea_ice_tile; nn <= first_sea_ice_tile + n_sea_ice_tile - 1; ++nn) {
          const int i_sice = nn - first_sea_ice_tile + 1;
          coast.tstar_sice_sicat(i, 1, i_sice) = at(tile_temperature, mtile(1, i) + nn - 1);
          tstar_sice(i, 1) = tstar_sice(i, 1) + ainfo.ice_fract_ncat_sicat(i, 1, i_sice) *
                                                    coast.tstar_sice_sicat(i, 1, i_sice) / ainfo.ice_fract_ij(i, 1);
          fluxes.ftl_sicat(i, 1, i_sice) = at(tile_heat_flux, mtile(1, i) + nn - 1);
          fluxes.fqw_sicat(i, 1, i_sice) = at(tile_moisture_flux, mtile(1, i) + nn - 1);
        }
      }
    }

    for (int i = 1; i <= n; ++i) {
      // Sea & Sea-ice temperature
      coast.tstar_ssi_ij(i, 1) =
          (1.0 - ainfo.ice_fract_ij(i, 1)) * coast.tstar_sea_ij(i, 1) + ainfo.ice_fract_ij(i, 1) * tstar_sice(i, 1);
    }

    // Carbon dioxide
    rad_input_mod::co2_mmr = gas_calc_all_mod::co2_mix_ratio_now;

    // Following variables need to be initialised to stop crashes in unused UM code
    for (int i = 1; i <= n; ++i) olr(i, 1) = 300.0;

    for (int i = 1; i <= n; ++i) {
      // Downwelling LW radiation at surface
      forcing.lw_down_ij(i, 1) = at(lw_down_surf, m2d(1, i));
    }

    // (net SW radiation on land tiles: none)

    for (int i = 1; i <= n; ++i) {
      // Penetrating solar into sea ice: l_sice_swpen is .false.
      for (int nn = first_sea_ice_tile; nn <= first_sea_ice_tile + n_sea_ice_tile - 1; ++nn) {
        const int i_sice = nn - first_sea_ice_tile + 1;
        at(sea_ice_pensolar, msice(1, i) + i_sice - 1) = 0.0;
      }
      for (int nn = first_sea_ice_tile; nn <= first_sea_ice_tile + n_sea_ice_tile - 1; ++nn) {
        const int i_sice = nn - first_sea_ice_tile + 1;
        // Net SW on sea-ice
        fluxes.sw_sicat(i, i_sice) = at(sw_down_surf, m2d(1, i)) - at(sw_up_tile, mtile(1, i) + nn - 1) -
                                     at(sea_ice_pensolar, msice(1, i) + i_sice - 1);
      }
    }

    // Assuming map_wth(1) points to level 0 and map_w3(1) points to level 1
    for (int i = 1; i <= n; ++i) {
      // Density on lowest level
      rho1(i, 1) = at(wetrho_in_w3, mw3(1, i));
      // surface pressure
      forcing.pstar_ij(i, 1) = p_zero * frpow(at(exner_in_wth, mwth(1, i) + 0), 1.0 / kappa);
      // height of lowest level above surface
      ainfo.z1_tq_ij(i, 1) = at(height_wth, mwth(1, i) + 1) - at(height_wth, mwth(1, i) + 0);
    }

    // Things passed from other parametrization schemes on this timestep
    for (int i = 1; i <= n; ++i) {
      rhokh(i, 1) = at(rhokh_bl, mw3(1, i));
      forcing.qw_1_ij(i, 1) = at(qw_wth, mwth(1, i) + 1);
      forcing.tl_1_ij(i, 1) = at(tl_wth, mwth(1, i) + 1);
      jules_vars.dtrdz_charney_grid_1_ij(i, 1) = at(dtrdz_tq_bl, mwth(1, i) + 1);
    }

    // (land tile fields: none)
    for (int i = 1; i <= n; ++i) alpha1_sea(i, 1) = at(alpha1_tile, mtile(1, i) + first_sea_tile - 1);
    // This is only calculated on sea points
    for (int l = 1; l <= sea_pts; ++l) {
      const int i = ainfo.sea_index(l);
      ashtf_prime_sea(i, 1) = at(ashtf_prime_tile, mtile(1, i) + first_sea_tile - 1);
      dtstar_sea(i, 1) = at(dtstar_tile, mtile(1, i) + first_sea_tile - 1);
    }
    // This is only used with multi-category sea-ice
    if (n_sea_ice_tile > 1) {
      for (int i = 1; i <= n; ++i) rhokh_sea(i, 1) = at(rhokh_tile, mtile(1, i) + first_sea_tile - 1);
    }

    for (int i = 1; i <= n; ++i) {
      for (int nn = first_sea_ice_tile; nn <= first_sea_ice_tile + n_sea_ice_tile - 1; ++nn) {
        const int i_sice = nn - first_sea_ice_tile + 1;
        alpha1_sice(i, 1, i_sice) = at(alpha1_tile, mtile(1, i) + nn - 1);
        rhokh_sice(i, 1, i_sice) = at(rhokh_tile, mtile(1, i) + nn - 1);
      }
      z0hssi(i, 1) = at(z0h_tile, mtile(1, i) + first_sea_ice_tile - 1);
      z0mssi(i, 1) = at(z0m_tile, mtile(1, i) + first_sea_ice_tile - 1);
      chr1p5m_sice(i, 1) = at(chr1p5m_tile, mtile(1, i) + first_sea_ice_tile - 1);
    }
    for (int nn = first_sea_ice_tile; nn <= first_sea_ice_tile + n_sea_ice_tile - 1; ++nn) {
      const int i_sice = nn - first_sea_ice_tile + 1;
      for (int l = 1; l <= ainfo.sice_pts_ncat(i_sice); ++l) {
        const int i = ainfo.sice_index_ncat(l, i_sice);
        ashtf_prime(i, 1, i_sice) = at(ashtf_prime_tile, mtile(1, i) + nn - 1);
        dtstar_sice(i, 1, i_sice) = at(dtstar_tile, mtile(1, i) + nn - 1);
      }
    }

    for (int i = 1; i <= n; ++i) {
      u_s(i, 1) = at(ustar, m2d(1, i));
      dqw1_1(i, 1) = at(dqw1_2d, m2d(1, i));
      dtl1_1(i, 1) = at(dtl1_2d, m2d(1, i));
      ctctq1_1(i, 1) = at(ct_ctq1_2d, m2d(1, i));
    }
    // (fields for diagnostics only: qcf_latest feeds the unrequested 1.5 m diagnostics)
  } else {  // loop=2
    // Ocean coupling point
    for (int i = 1; i <= n; ++i) {
      if (at(ocn_cpl_point, m2d(1, i)) == 1) {
        ainfo.ocn_cpl_point(i, 1) = 1;
        throw std::runtime_error("jules_imp: coupled ocean points not ported");
      } else {
        ainfo.ocn_cpl_point(i, 1) = 0;
      }
    }
    // Sea-ice bulk temperature and thickness
    for (int i = 1; i <= n; ++i) {
      if (ainfo.ice_fract_ij(i, 1) > 0.0) {
        for (int nn = 1; nn <= n_sea_ice_tile; ++nn) {
          progs.ti_sicat(i, 1, nn) = at(sea_ice_temperature, msice(1, i) + nn - 1);
          progs.di_ncat_sicat(i, 1, nn) = at(sea_ice_thickness, msice(1, i) + nn - 1);
        }
      }
    }
    if (outer == outer_iterations) {
      for (int i = 1; i <= n; ++i)
        for (int nn = first_sea_ice_tile; nn <= first_sea_ice_tile + n_sea_ice_tile - 1; ++nn) {
          const int i_sice = nn - first_sea_ice_tile + 1;
          fluxes.surf_ht_flux_sice(i, 1, i_sice) = at(surf_ht_flux, mtile(1, i) + nn - 1);
        }
    }
  }

  // Code from ni_imp_ctl
  double r_gamma = bl_option_mod::alpha_cd(1);
  if (bl_option_mod::flux_bc_opt > bl_option_mod::interactive_fluxes) {
    // explicit scalar surface fluxes means surface evaporation, snow melt, etc will all be
    // consistent with specified surface fluxes
    r_gamma = 0.0;
  }
  // (the i1/e1/e2/gamma1/gamma2 weights of the BL solver are only passed down to im_sf_pt2, which
  //  does not use them)
  const bool l_correct = (loop != 1);

  SurfCoupleImplicitFields f;
  f.rhokh = rhokh;
  f.alpha1_sea = alpha1_sea;
  f.ashtf_prime_sea = ashtf_prime_sea;
  f.rhokh_sea = rhokh_sea;
  f.z0hssi = z0hssi;
  f.z0mssi = z0mssi;
  f.chr1p5m_sice = chr1p5m_sice;
  f.dtstar_sea = dtstar_sea;
  f.olr = olr;
  f.ctctq1 = ctctq1_1;
  f.dqw1_1 = dqw1_1;
  f.dtl1_1 = dtl1_1;
  f.fqw_1 = fqw;
  f.ftl_1 = ftl;
  f.flandg = flandg;
  f.tstar_land = tstar_land;
  f.tstar_sice = tstar_sice;
  f.rhokh_mix = rhokh_mix;
  f.ti_gb = ti_sice;
  f.tscrndcl_ssi = tscrndcl_ssi;
  f.tstbtrans = tstbtrans;
  f.rho1 = rho1;
  f.f3_at_p = f3_at_p;
  f.u_s = u_s;
  f.alpha1_sice = alpha1_sice;
  f.ashtf_prime = ashtf_prime;
  f.rhokh_sice = rhokh_sice;
  f.dtstar_sice = dtstar_sice;
  f.radnet_sice = radnet_sice;
  surf_couple_implicit(l_correct, r_gamma, nsurft, land_field, ssi_pts, sice_pts, sea_pts, sf_diag, f, ainfo, coast,
                       jules_vars, fluxes, forcing, progs);

  for (int i = 1; i <= n; ++i) at(heat_flux_bl, mw3(1, i)) = ftl(i, 1);

  if (loop == 1) {
    for (int i = 1; i <= n; ++i) at(moist_flux_bl, mw3(1, i)) = fqw(i, 1);
  }

  // Diagnostics
  if (outer == outer_iterations) {
    if (loop == 1) {
      for (int i = 1; i <= n; ++i) {
        at(tile_heat_flux, mtile(1, i) + first_sea_tile - 1) = 0.0;
        at(tile_moisture_flux, mtile(1, i) + first_sea_tile - 1) = 0.0;
      }
      // Update land tiles: none

      // Update sea tile
      for (int i = 1; i <= n; ++i) {
        at(tile_temperature, mtile(1, i) + first_sea_tile - 1) = coast.tstar_sea_ij(i, 1);
        at(screen_temperature, mtile(1, i) + first_sea_tile - 1) = tscrndcl_ssi(i, 1);
        at(time_since_transition, m2d(1, i)) = tstbtrans(i, 1);
      }

      // Update sea-ice tiles
      for (int nn = first_sea_ice_tile; nn <= first_sea_ice_tile + n_sea_ice_tile - 1; ++nn) {
        const int i_sice = nn - first_sea_ice_tile + 1;
        for (int i = 1; i <= n; ++i) {
          at(tile_temperature, mtile(1, i) + nn - 1) = coast.tstar_sice_sicat(i, 1, i_sice);
          at(tile_heat_flux, mtile(1, i) + nn - 1) = fluxes.ftl_sicat(i, 1, i_sice);
          at(tile_moisture_flux, mtile(1, i) + nn - 1) = fluxes.fqw_sicat(i, 1, i_sice);
          at(snowice_melt, mtile(1, i) + nn - 1) = fluxes.sice_melt(i, 1, i_sice);
          at(snowice_sublimation, mtile(1, i) + nn - 1) = fluxes.ei_sice(i, 1, i_sice);
          // Sum the fluxes over the sea-ice for use in sea point calculation
          at(tile_heat_flux, mtile(1, i) + first_sea_tile - 1) =
              at(tile_heat_flux, mtile(1, i) + first_sea_tile - 1) +
              at(tile_heat_flux, mtile(1, i) + nn - 1) * at(tile_fraction, mtile(1, i) + nn - 1);
          at(tile_moisture_flux, mtile(1, i) + first_sea_tile - 1) =
              at(tile_moisture_flux, mtile(1, i) + first_sea_tile - 1) +
              at(tile_moisture_flux, mtile(1, i) + nn - 1) * at(tile_fraction, mtile(1, i) + nn - 1);
        }
      }

      // (surf_ht_flux on land tiles: none)
      for (int nn = first_sea_ice_tile; nn <= first_sea_ice_tile + n_sea_ice_tile - 1; ++nn) {
        const int i_sice = nn - first_sea_ice_tile + 1;
        for (int i = 1; i <= n; ++i)
          if (at(tile_fraction, mtile(1, i) + nn - 1) > 0.0)
            at(surf_ht_flux, mtile(1, i) + nn - 1) = fluxes.surf_ht_flux_sice(i, 1, i_sice);
      }
      // (water extraction and lake evaporation on land points: none)

      // diagnostics
      if (latent_heat) {
        // (land tiles: none)
        for (int nn = first_sea_ice_tile; nn <= first_sea_ice_tile + n_sea_ice_tile - 1; ++nn)
          for (int i = 1; i <= n; ++i)
            if (at(tile_fraction, mtile(1, i) + nn - 1) > 0.0)
              at(latent_heat, mtile(1, i) + nn - 1) = (water_constants_mod::lc + water_constants_mod::lf) *
                                                      at(tile_moisture_flux, mtile(1, i) + nn - 1);
      }
    } else {  // loop = 2
      if (bl_option_mod::flux_bc_opt == bl_option_mod::specified_fluxes_only) {
        // tstar on sea surfaces will not have been updated so, to try and maintain consistency
        // between tstar and the supplied surface flux, update estimate of tstar with the increment
        // to level 1 temperature
        for (int i = 1; i <= n; ++i)
          at(tile_temperature, mtile(1, i) + first_sea_tile - 1) =
              at(tile_temperature, mtile(1, i) + first_sea_tile - 1) + at(dtl1_2d, m2d(1, i));
      }

      // Sea-ice bulk temperature
      for (int nn = 1; nn <= n_sea_ice_tile; ++nn)
        for (int i = 1; i <= n; ++i) at(sea_ice_temperature, msice(1, i) + nn - 1) = progs.ti_sicat(i, 1, nn);

      // Sea tile fluxes
      for (int i = 1; i <= n; ++i) {
        if (at(tile_fraction, mtile(1, i) + first_sea_tile - 1) > 0.0) {
          at(tile_heat_flux, mtile(1, i) + first_sea_tile - 1) =
              (ftl(i, 1) - at(tile_heat_flux, mtile(1, i) + first_sea_tile - 1)) /
              at(tile_fraction, mtile(1, i) + first_sea_tile - 1);
          at(tile_moisture_flux, mtile(1, i) + first_sea_tile - 1) =
              (fqw(i, 1) - at(tile_moisture_flux, mtile(1, i) + first_sea_tile - 1)) /
              at(tile_fraction, mtile(1, i) + first_sea_tile - 1);
        } else {
          at(tile_heat_flux, mtile(1, i) + first_sea_tile - 1) = 0.0;
          at(tile_moisture_flux, mtile(1, i) + first_sea_tile - 1) = 0.0;
        }
        at(snowice_melt, mtile(1, i) + first_sea_tile - 1) = 0.0;
      }

      if (latent_heat) {
        for (int i = 1; i <= n; ++i)
          if (at(tile_fraction, mtile(1, i) + first_sea_tile - 1) > 0.0)
            at(latent_heat, mtile(1, i) + first_sea_tile - 1) =
                water_constants_mod::lc * at(tile_moisture_flux, mtile(1, i) + first_sea_tile - 1);
      }
    }
  }
}

namespace {

// The optional diagnostic fields are empty_real_data (a field of size 1) when not requested.
double* opt(kcap::Record& r, const char* name) {
  kcap::Array& a = r.get(name);
  return a.count() <= 1 ? nullptr : a.r8();
}

void run(kcap::Record& r, const kcap::Context& ctx) {
  const lfric::NamelistFile& nml = ctx.config;
  if (nml.get_string("section_choice", "surface") != "jules")
    throw std::runtime_error("jules_imp: surface scheme other than jules not ported");
  planet_constants_mod::init(nml);
  bl_option_mod::init(nml);
  timestepping_config_mod::init(nml);
  jules_control_init_mod::init(nml);
  jules_sea_seaice_mod::init_explicit(nml);
  jules_surface_mod::init_explicit(nml);
  jules_science_fixes_mod::init();
  timestep_mod::init(nml);
  gas_calc_all_mod::init(nml);

  jules_imp_code(
      r.i4s("nlayers_wetrho_in_w3"),
      r.i4s("ncell_2d_no_halos"),
      r.i4s("outer"),
      r.i4s("loop"),
      r.r8("wetrho_in_w3_data"),
      r.r8("exner_in_wth_data"),
      r.r8("height_wth_data"),
      r.r8("tile_fraction_data"),
      r.r8("sea_ice_thickness_data"),
      r.r8("sea_ice_temperature_data"),
      r.r8("sea_ice_pensolar_data"),
      r.r8("sea_ice_pensolar_frac_direct_data"),
      r.r8("sea_ice_pensolar_frac_diffuse_data"),
      r.r8("tile_temperature_data"),
      r.r8("screen_temperature_data"),
      r.r8("time_since_transition_data"),
      r.r8("latitude_data"),
      r.r8("tile_snow_mass_data"),
      r.i4("n_snow_layers_data"),
      r.r8("snow_depth_data"),
      r.r8("canopy_water_data"),
      r.r8("soil_temperature_data"),
      r.r8("tile_heat_flux_data"),
      r.r8("tile_moisture_flux_data"),
      r.r8("sw_up_tile_data"),
      r.r8("sw_down_surf_data"),
      r.r8("lw_down_surf_data"),
      r.r8("sw_down_blue_surf_data"),
      r.r8("sw_direct_blue_surf_data"),
      r.r8("skyview_data"),
      r.r8("tile_lw_grey_albedo_data"),
      r.r8("snowice_sublimation_data"),
      r.r8("surf_heat_flux_data"),
      r.r8("canopy_evap_data"),
      r.r8("water_extraction_data"),
      r.r8("snowice_melt_data"),
      r.r8("mr_ice_data"),
      r.r8("rh_crit_data"),
      r.r8("rhokh_data"),
      r.r8("fqw_data"),
      r.r8("ftl_data"),
      r.r8("dtrdz_tq_bl_data"),
      r.r8("alpha1_tile_data"),
      r.r8("ashtf_prime_tile_data"),
      r.r8("dtstar_tile_data"),
      r.r8("fracaero_t_tile_data"),
      r.r8("fracaero_s_tile_data"),
      r.r8("z0h_tile_data"),
      r.r8("z0m_tile_data"),
      r.r8("rhokh_tile_data"),
      r.r8("chr1p5m_tile_data"),
      r.r8("resfs_tile_data"),
      r.r8("canhc_tile_data"),
      r.r8("tile_water_extract_data"),
      r.r8("ustar_data"),
      r.r8("lake_evap_data"),
      r.r8("soil_moist_avail_data"),
      r.i4("bl_type_ind_data"),
      r.r8("qw_data"),
      r.r8("tl_data"),
      r.r8("dqw1_data"),
      r.r8("dtl1_data"),
      r.r8("ct_ctq1_data"),
      r.r8("surf_ht_flux_data"),
      opt(r, "t1p5m_surft_data"),
      opt(r, "q1p5m_surft_data"),
      opt(r, "t1p5m_data"),
      opt(r, "q1p5m_data"),
      opt(r, "qcl1p5m_data"),
      opt(r, "rh1p5m_data"),
      opt(r, "t1p5m_ssi_data"),
      opt(r, "q1p5m_ssi_data"),
      opt(r, "qcl1p5m_ssi_data"),
      opt(r, "rh1p5m_ssi_data"),
      r.r8("chr10m_data"),
      opt(r, "t10m_ssi_data"),
      opt(r, "q10m_ssi_data"),
      opt(r, "t1p5m_land_data"),
      opt(r, "q1p5m_land_data"),
      opt(r, "qcl1p5m_land_data"),
      opt(r, "rh1p5m_land_data"),
      opt(r, "latent_heat_data"),
      opt(r, "snomlt_surf_htf_data"),
      opt(r, "soil_evap_data"),
      opt(r, "soil_surf_ht_flux_data"),
      opt(r, "surf_sw_net_data"),
      opt(r, "surf_radnet_data"),
      opt(r, "surf_lw_up_data"),
      opt(r, "surf_lw_down_data"),
      r.i4("ocn_cpl_point_data"),
      r.i4s("ndf_w3"),
      r.i4s("undf_w3"),
      r.i4("map_w3"),
      r.i4s("ndf_wtheta"),
      r.i4s("undf_wtheta"),
      r.i4("map_wtheta"),
      r.i4s("ndf_ads2_tile_fraction"),
      r.i4s("undf_ads2_tile_fraction"),
      r.i4("map_ads2_tile_fraction"),
      r.i4s("ndf_a4_sa_ie_ts"),
      r.i4s("undf_a4_sa_ie_ts"),
      r.i4("map_a4_sa_ie_ts"),
      r.i4s("ndf_a1_te_se_tn"),
      r.i4s("undf_a1_te_se_tn"),
      r.i4("map_a1_te_se_tn"),
      r.i4s("ndf_a5_sl_te"),
      r.i4s("undf_a5_sl_te"),
      r.i4("map_a5_sl_te"),
      r.i4s("ndf_a6_te_wr_et"),
      r.i4s("undf_a6_te_wr_et"),
      r.i4("map_a6_te_wr_et"),
      r.i4s("ndf_ads7_bl_type_ind"),
      r.i4s("undf_ads7_bl_type_ind"),
      r.i4("map_ads7_bl_type_ind"));
}

}  // namespace

LFRIC_KCAP_KERNEL("jules_imp", run);

}  // namespace lfric::physics
