// jules_imp_kernel_mod (lfric_atm): the implicit JULES surface scheme, ported for a domain with no land
// points and no sea ice (the BOMEX case: open sea, flux_bc_opt = specified_scalars_tstar). Land points,
// sea ice, coupled ocean points and the optional diagnostics throw.
#include "interfaces/jules_interface/kernel/jules_imp.hpp"

#include <cmath>
#include <stdexcept>
#include <vector>
#include <algorithm>

#include "support/fortran.hpp"
#include "interfaces/jules_interface/modules/jules_control_init_mod.hpp"
#include "jules/modules/csigma_mod.hpp"
#include "jules/modules/jules_exp_types_mod.hpp"
#include "jules/modules/jules_science_fixes_mod.hpp"
#include "jules/modules/jules_sea_seaice_mod.hpp"
#include "jules/land_state.hpp"
#include "jules/modules/jules_snow_mod.hpp"
#include "science/physics_schemes/um/modules/radiation_config_mod.hpp"
#include "jules/modules/jules_soil_mod.hpp"
#include "jules/modules/jules_surface_mod.hpp"
#include "jules/modules/jules_surface_types_mod.hpp"
#include "jules/modules/jules_vegetation_mod.hpp"
#include "jules/tilepts_jls.hpp"
#include "jules/modules/theta_field_sizes_mod.hpp"
#include "jules/sf_diags_mod.hpp"
#include "jules/surf_couple_implicit_mod.hpp"
#include "support/column_chunks.hpp"
#include "support/kcap.hpp"
#include "support/farray.hpp"
#include "science/physics_schemes/hoc/gen/ls_cld.hpp"
#include "support/f2c_rt.hpp"
#include "science/physics_schemes/um/modules/atm_fields_bounds_mod.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/cv_run_mod.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/bl_option_mod.hpp"
#include "science/physics_schemes/um/modules/gas_calc_all_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/rad_input_mod.hpp"
#include "science/physics_schemes/um/modules/timestep_mod.hpp"
#include "science/physics_schemes/um/modules/timestepping_config_mod.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"

#ifdef KOKKOS_ENABLE_CUDA
#include "science/physics_schemes/um/modules/gen_phys_inputs_mod.hpp"
#include "support/device_run.hpp"
#include "interfaces/jules_interface/kernel/jules_imp_device_gen.hpp"
#endif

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
  auto msoil = [&](int d, int i) { return map1(map_soil, ndf_soil, d, i); };
  auto msmtile = [&](int d, int i) { return map1(map_smtile, ndf_smtile, d, i); };
  // Fortran f(idx) = f[idx - 1]
  auto at = [](auto* a, int idx) -> decltype(a[0])& { return a[idx - 1]; };

  theta_field_sizes::t_i_length = n;  // um_sizes_init(ncells)
  theta_field_sizes::t_j_length = 1;

  // The optional diagnostics ported: all but the temperature and humidity at 10 m over sea and sea ice.
  if (t10m_ssi || q10m_ssi) throw std::runtime_error("jules_imp: optional diagnostics not ported");
  const bool want_screen = t1p5m || q1p5m || rh1p5m || qcl1p5m || t1p5m_ssi || q1p5m_ssi || rh1p5m_ssi ||
                           qcl1p5m_ssi || t1p5m_land || q1p5m_land || rh1p5m_land || qcl1p5m_land || t1p5m_surft ||
                           q1p5m_surft;

  const int outer_iterations = timestepping_config_mod::outer_iterations;

  // Land tile fractions
  int land_field = 0;
  A2<double> flandg(1, n, 1, 1);
  for (int i = 1; i <= n; ++i) {
    flandg(i, 1) = 0.0;
    for (int nn = 1; nn <= n_land_tile; ++nn) flandg(i, 1) = flandg(i, 1) + at(tile_fraction, mtile(1, i) + nn - 1);
    if (flandg(i, 1) > 0.0) land_field = land_field + 1;
  }
  const int ntype = jules_surface_types_mod::ntype;
  const int sm_levels = jules_soil_mod::sm_levels, nsmax = jules_snow_mod::nsmax;
  const int lake = jules_surface_types_mod::lake;
  LandState LS;
  A2<double> tstar_land(1, n, 1, 1, 0.0);
  if (land_field > 0) {
    const int lf = land_field;
    LS.land_pts = lf;
    LS.nsurft = n_land_tile;
    LS.ntype = ntype;
    LS.sm_levels = sm_levels;
    LS.nsmax = nsmax;
    auto Z1 = [&](int a) { return A1<double>(1, a, 0.0); };
    auto Z2 = [&](int a, int b) { return A2<double>(1, a, 1, b, 0.0); };
    auto Z3 = [&](int a, int b, int c) { return A3<double>(1, a, 1, b, 1, c, 0.0); };
    auto U2 = [&](int a, int b) { return A2<double>(1, a, 1, b); };
    LS.land_index = A1<int>(1, lf, 0);
    LS.surft_pts = A1<int>(1, ntype, 0);
    LS.surft_index = A2<int>(1, lf, 1, ntype, 0);
    LS.frac_surft = Z2(lf, ntype);
    LS.l_lice_point = B1(lf, false);
    LS.l_lice_surft = B1(ntype, false);
    LS.fland = Z1(lf);
    LS.non_irrig_frac = A1<double>(1, lf, 1.0);
    LS.non_lake_frac = Z1(lf);
    LS.canopy_surft = Z2(lf, n_land_tile);
    LS.snow_surft = Z2(lf, n_land_tile);
    LS.tstar_surft = Z2(lf, n_land_tile);
    LS.smc_soilt = Z2(lf, 1);
    LS.t_soil_soilt = Z3(lf, 1, sm_levels);
    LS.nsnow_surft = A2<int>(1, lf, 1, n_land_tile, 0);
    LS.sw_surft = Z2(lf, n_land_tile);
    LS.emis_surft = Z2(lf, n_land_tile);
    LS.ftl_surft = Z2(lf, n_land_tile);
    LS.fqw_surft = Z2(lf, n_land_tile);
    LS.z0h_surft = Z2(lf, n_land_tile);
    LS.z0m_surft = Z2(lf, n_land_tile);
    LS.anthrop_heat_surft = Z2(lf, n_land_tile);
    LS.lw_down_elevcorr_surft = Z2(lf, n_land_tile);
    LS.snowdep_surft = Z2(lf, n_land_tile);
    LS.alpha1 = U2(lf, n_land_tile);
    LS.ashtf_prime_surft = U2(lf, n_land_tile);
    LS.epot_surft = U2(lf, n_land_tile);
    LS.fracaero_t = U2(lf, n_land_tile);
    LS.fracaero_s = U2(lf, n_land_tile);
    LS.resfs = U2(lf, n_land_tile);
    LS.resft = U2(lf, n_land_tile);
    LS.rhokh_surft = U2(lf, n_land_tile);
    LS.dtstar_surft = U2(lf, n_land_tile);
    LS.chr1p5m = U2(lf, n_land_tile);
    LS.canhc_surft = U2(lf, n_land_tile);
    LS.flake = U2(lf, n_land_tile);
    LS.wt_ext_surft = A3<double>(1, lf, 1, sm_levels, 1, n_land_tile);
    LS.ecan_surft = Z2(lf, n_land_tile);
    LS.esoil_surft = Z2(lf, n_land_tile);
    LS.ei_surft = Z2(lf, n_land_tile);
    LS.melt_surft = Z2(lf, n_land_tile);
    LS.snowinc_surft = Z2(lf, n_land_tile);
    LS.le_surft = Z2(lf, n_land_tile);
    LS.radnet_surft = Z2(lf, n_land_tile);
    LS.surf_htf_surft = Z2(lf, n_land_tile);
    LS.surf_ht_store_surft = Z2(lf, n_land_tile);
    LS.tstar_surft_old = U2(lf, n_land_tile);
    LS.tscrndcl_surft = U2(lf, n_land_tile);
    LS.ecan_ij = Z2(n, 1);
    LS.ext_soilt = Z3(lf, 1, sm_levels);
    LS.esoil_ij_soilt = Z3(n, 1, 1);
    LS.lake_evap = A1<double>(1, lf, -32768.0 * 32768.0);
  }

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

  // sf_diag flags (alloc_sf_imp leaves them for mt_lfric)
  strnewsfdiag sf_diag;
  sf_diag.sq1p5 = true;
  if (snomlt_surf_htf) {
    sf_diag.smlt = true;
    sf_diag.snomlt_surf_htf = A2<double>(1, n, 1, 1, 0.0);
  }
  if (surf_lw_up || surf_lw_down) {
    sf_diag.l_lw_surft = true;
    sf_diag.lw_up_surft = A2<double>(1, std::max(land_field, 1), 1, nsurft, 0.0);
    sf_diag.lw_down_surft = A2<double>(1, std::max(land_field, 1), 1, nsurft, 0.0);
  }
  if (surf_lw_up) {
    sf_diag.l_lw_up_sice_weighted_cat = true;
    sf_diag.lw_up_sice_weighted_cat = A3<double>(1, n, 1, 1, 1, nice_use, 0.0);
  }
  if (want_screen) {
    sf_diag.l_screen_store = true;
    sf_diag.t1p5m = A2<double>(1, n, 1, 1, 0.0);
    sf_diag.q1p5m = A2<double>(1, n, 1, 1, 0.0);
    sf_diag.t1p5m_ssi = A2<double>(1, n, 1, 1, 0.0);
    sf_diag.q1p5m_ssi = A2<double>(1, n, 1, 1, 0.0);
    sf_diag.t1p5m_surft = A2<double>(1, std::max(land_field, 1), 1, nsurft, 0.0);
    sf_diag.q1p5m_surft = A2<double>(1, std::max(land_field, 1), 1, nsurft, 0.0);
  }

  // Local profile and single level fields
  A2<double> fqw(1, n, 1, 1), ftl(1, n, 1, 1), rhokh(1, n, 1, 1), tstar_sice(1, n, 1, 1),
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
    if (land_field > 0) {
      int l = 0;
      for (int i = 1; i <= n; ++i)
        if (flandg(i, 1) > 0.0) LS.land_index(++l) = i;
      for (l = 1; l <= land_field; ++l) {
        LS.fland(l) = flandg(LS.land_index(l), 1);
        for (int nn = 1; nn <= n_land_tile; ++nn)
          LS.frac_surft(l, nn) = at(tile_fraction, mtile(1, LS.land_index(l)) + nn - 1) / LS.fland(l);
      }
      tilepts(land_field, LS.frac_surft, LS.surft_pts, LS.surft_index, LS.l_lice_point.view(), LS.l_lice_surft.view());
      ainfo.surft_pts = LS.surft_pts;
    }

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
    for (int l = 1; l <= land_field; ++l) {
      const int i = LS.land_index(l);
      for (int nn = 1; nn <= n_land_tile; ++nn) {
        LS.tstar_surft(l, nn) = at(tile_temperature, mtile(1, i) + nn - 1);
        LS.tscrndcl_surft(l, nn) = at(screen_temperature, mtile(1, i) + nn - 1);
        tstar_land(i, 1) = tstar_land(i, 1) + LS.frac_surft(l, nn) * LS.tstar_surft(l, nn);
        LS.ftl_surft(l, nn) = at(tile_heat_flux, mtile(1, i) + nn - 1);
        LS.fqw_surft(l, nn) = at(tile_moisture_flux, mtile(1, i) + nn - 1);
      }
    }

    for (int l = 1; l <= land_field; ++l)
      for (int m = 1; m <= sm_levels; ++m) {
        LS.t_soil_soilt(l, 1, m) = at(soil_temperature, msoil(1, LS.land_index(l)) + m - 1);
      }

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
    // (run() has already set it, so chunks running at the same time on several threads do not write it)
    if (rad_input_mod::co2_mmr != gas_calc_all_mod::co2_mix_ratio_now)
      rad_input_mod::co2_mmr = gas_calc_all_mod::co2_mix_ratio_now;

    // Following variables need to be initialised to stop crashes in unused UM code
    for (int i = 1; i <= n; ++i) olr(i, 1) = 300.0;

    for (int i = 1; i <= n; ++i) {
      // Downwelling LW radiation at surface
      forcing.lw_down_ij(i, 1) = at(lw_down_surf, m2d(1, i));
    }

    // topography 'horizon': the skyview factor corrects the net surface longwave (solinc_data's sky, l_skyview)
    if (radiation_config_mod::topography == "horizon") {
      LS.sky = A2<double>(1, n, 1, 1, 0.0);
      for (int i = 1; i <= n; ++i) LS.sky(i, 1) = at(skyview, m2d(1, i));
      LS.l_skyview = true;
    }

    for (int l = 1; l <= land_field; ++l)
      for (int nn = 1; nn <= n_land_tile; ++nn)
        LS.sw_surft(l, nn) = at(sw_down_surf, m2d(1, LS.land_index(l))) - at(sw_up_tile, mtile(1, LS.land_index(l)) + nn - 1);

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

    for (int l = 1; l <= land_field; ++l) {
      const int i = LS.land_index(l);
      for (int nn = 1; nn <= n_land_tile; ++nn) {
        LS.canopy_surft(l, nn) = at(canopy_water, mtile(1, i) + nn - 1);
        LS.snow_surft(l, nn) = at(tile_snow_mass, mtile(1, i) + nn - 1);
        LS.nsnow_surft(l, nn) = at(n_snow_layers, mtile(1, i) + nn - 1);
      }
    }
    for (int nn = 1; nn <= n_land_tile; ++nn) {
      const bool cansnow = nn <= int(jules_snow_mod::cansnowtile.size()) && jules_snow_mod::cansnowtile[nn - 1];
      if (jules_vegetation_mod::can_model == 4 && cansnow && jules_snow_mod::l_snowdep_surf) {
        for (int l = 1; l <= land_field; ++l)
          LS.snowdep_surft(l, nn) = LS.snow_surft(l, nn) / jules_snow_mod::rho_snow_const;
      } else {
        for (int l = 1; l <= land_field; ++l)
          LS.snowdep_surft(l, nn) = at(snow_depth, mtile(1, LS.land_index(l)) + nn - 1);
      }
    }
    for (int l = 1; l <= land_field; ++l) {
      const int i = LS.land_index(l);
      for (int nn = 1; nn <= n_land_tile; ++nn) {
        LS.alpha1(l, nn) = at(alpha1_tile, mtile(1, i) + nn - 1);
        LS.fracaero_t(l, nn) = at(fracaero_t_tile, mtile(1, i) + nn - 1);
        LS.fracaero_s(l, nn) = at(fracaero_s_tile, mtile(1, i) + nn - 1);
        LS.z0h_surft(l, nn) = at(z0h_tile, mtile(1, i) + nn - 1);
        LS.z0m_surft(l, nn) = at(z0m_tile, mtile(1, i) + nn - 1);
        LS.chr1p5m(l, nn) = at(chr1p5m_tile, mtile(1, i) + nn - 1);
        LS.resfs(l, nn) = at(resfs_tile, mtile(1, i) + nn - 1);
        LS.canhc_surft(l, nn) = at(canhc_tile, mtile(1, i) + nn - 1);
        LS.emis_surft(l, nn) = 1.0 - at(tile_lw_grey_albedo, mtile(1, i) + nn - 1);
        LS.epot_surft(l, nn) = 0.0;
      }
      for (int nn = 1; nn <= n_land_tile; ++nn)
        LS.resft(l, nn) = LS.fracaero_t(l, nn) + (1.0 - LS.fracaero_t(l, nn)) * LS.resfs(l, nn);
      LS.resft(l, lake) = 1.0;
      for (int nn = 1; nn <= n_land_tile; ++nn) LS.flake(l, nn) = 0.0;
      LS.flake(l, lake) = 1.0;
    }
    for (int nn = 1; nn <= n_land_tile; ++nn)
      for (int m = 1; m <= ainfo.surft_pts(nn); ++m) {
        const int l = LS.surft_index(m, nn);
        const int i = LS.land_index(l);
        LS.ashtf_prime_surft(l, nn) = at(ashtf_prime_tile, mtile(1, i) + nn - 1);
        LS.dtstar_surft(l, nn) = at(dtstar_tile, mtile(1, i) + nn - 1);
        LS.rhokh_surft(l, nn) = at(rhokh_tile, mtile(1, i) + nn - 1);
      }
    for (int nn = 1; nn <= n_land_tile; ++nn)
      for (int m = 1; m <= sm_levels; ++m) {
        const int i_tile = sm_levels * (nn - 1) + m - 1;
        for (int k = 1; k <= ainfo.surft_pts(nn); ++k) {
          const int l = LS.surft_index(k, nn);
          LS.wt_ext_surft(l, m, nn) = at(tile_water_extract, msmtile(1, LS.land_index(l)) + i_tile);
        }
      }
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
    for (int l = 1; l <= land_field; ++l) LS.smc_soilt(l, 1) = at(soil_moist_avail, m2d(1, LS.land_index(l)));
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
  if (land_field > 0) f.land = &LS;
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
      // Update land tiles
      for (int nn = 1; nn <= n_land_tile; ++nn)
        for (int l = 1; l <= land_field; ++l) {
          const int i = LS.land_index(l);
          at(tile_temperature, mtile(1, i) + nn - 1) = LS.tstar_surft(l, nn);
          at(screen_temperature, mtile(1, i) + nn - 1) = LS.tscrndcl_surft(l, nn);
          at(tile_heat_flux, mtile(1, i) + nn - 1) = LS.ftl_surft(l, nn);
          at(tile_moisture_flux, mtile(1, i) + nn - 1) = LS.fqw_surft(l, nn);
          // Sum the fluxes over the land tiles for use in sea point calculation
          if (at(tile_fraction, mtile(1, i) + nn - 1) > 0.0) {
            at(tile_heat_flux, mtile(1, i) + first_sea_tile - 1) =
                at(tile_heat_flux, mtile(1, i) + first_sea_tile - 1) +
                LS.ftl_surft(l, nn) * at(tile_fraction, mtile(1, i) + nn - 1);
            at(tile_moisture_flux, mtile(1, i) + first_sea_tile - 1) =
                at(tile_moisture_flux, mtile(1, i) + first_sea_tile - 1) +
                LS.fqw_surft(l, nn) * at(tile_fraction, mtile(1, i) + nn - 1);
          }
          at(snowice_sublimation, mtile(1, i) + nn - 1) = LS.ei_surft(l, nn);
          at(surf_heat_flux, mtile(1, i) + nn - 1) = LS.surf_htf_surft(l, nn);
          at(canopy_evap, mtile(1, i) + nn - 1) = LS.ecan_surft(l, nn);
          at(snowice_melt, mtile(1, i) + nn - 1) = LS.melt_surft(l, nn);
        }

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

      for (int nn = 1; nn <= n_land_tile; ++nn)
        for (int l = 1; l <= land_field; ++l)
          at(surf_ht_flux, mtile(1, LS.land_index(l)) + nn - 1) = LS.surf_htf_surft(l, nn);
      for (int nn = first_sea_ice_tile; nn <= first_sea_ice_tile + n_sea_ice_tile - 1; ++nn) {
        const int i_sice = nn - first_sea_ice_tile + 1;
        for (int i = 1; i <= n; ++i)
          if (at(tile_fraction, mtile(1, i) + nn - 1) > 0.0)
            at(surf_ht_flux, mtile(1, i) + nn - 1) = fluxes.surf_ht_flux_sice(i, 1, i_sice);
      }
      for (int m = 1; m <= sm_levels; ++m)
        for (int l = 1; l <= land_field; ++l)
          at(water_extraction, msoil(1, LS.land_index(l)) + m - 1) = LS.ext_soilt(l, 1, m);
      for (int l = 1; l <= land_field; ++l)
        at(lake_evap, m2d(1, LS.land_index(l))) =
            LS.lake_evap(l) * at(tile_fraction, mtile(1, LS.land_index(l)) + lake - 1);

      if (snomlt_surf_htf)
        for (int i = 1; i <= n; ++i) at(snomlt_surf_htf, m2d(1, i)) = sf_diag.snomlt_surf_htf(i, 1);
      if (soil_evap)
        for (int i = 1; i <= n; ++i) at(soil_evap, m2d(1, i)) = land_field > 0 ? LS.esoil_ij_soilt(i, 1, 1) : 0.0;
      if (soil_surf_ht_flux)
        for (int i = 1; i <= n; ++i) at(soil_surf_ht_flux, m2d(1, i)) = coast.surf_ht_flux_land_ij(i, 1);

      // 1.5 m screen-level diagnostics (grid-box mean, sea and sea-ice, land mean, land tiles)
      if (want_screen) {
        auto qcf_latest = [&](int i) { return bl_option_mod::l_noice_in_turb ? 0.0 : at(m_cf, mwth(1, i) + 1); };
        // Convert fields to specific quantities, as happens in imp_solver in UM
        for (int i = 1; i <= n; ++i) {
          sf_diag.q1p5m(i, 1) = sf_diag.q1p5m(i, 1) / (1.0 + sf_diag.q1p5m(i, 1) + qcf_latest(i));
          sf_diag.q1p5m_ssi(i, 1) = sf_diag.q1p5m_ssi(i, 1) / (1.0 + sf_diag.q1p5m_ssi(i, 1) + qcf_latest(i));
        }
        for (int nn = 1; land_field > 0 && nn <= nsurft; ++nn)
          for (int m = 1; m <= LS.surft_pts(nn); ++m) {
            const int l = LS.surft_index(m, nn);
            const int i = LS.land_index(l);
            sf_diag.q1p5m_surft(l, nn) =
                sf_diag.q1p5m_surft(l, nn) / (1.0 + sf_diag.q1p5m_surft(l, nn) + qcf_latest(i));
          }
        // ls_cld reads the module bounds: one set of n columns (the whole domain: not chunked)
        namespace afb = atm_fields_bounds_mod;
        const afb::array_dims sv_p = afb::pdims, sv_t = afb::tdims, sv_w = afb::wdims, sv_ws = afb::wdims_s,
                              sv_wl = afb::wdims_l, sv_ts = afb::tdims_s, sv_tl = afb::tdims_l,
                              sv_ps = afb::pdims_s, sv_pl = afb::pdims_l, sv_u = afb::udims, sv_v = afb::vdims;
        afb::set_bounds_all(n, 1, 1);
        std::vector<double> rhcpt(n), qcf_v(n), cf1(n), cfl1(n), cff1(n), qcl_loc(n), work(n);
        std::vector<int> ntml1(n, 1);
        std::vector<lg> cumulus1(n, 0);
        for (int i = 1; i <= n; ++i) {
          rhcpt[i - 1] = at(rh_crit_wth, mwth(1, i) + 1);
          qcf_v[i - 1] = qcf_latest(i);
        }
        auto cld = [&](double* t, double* q) {
          int levels = 1, bl_levels = 1, rhc_row_length = n, rhc_rows = 1, err = 0;
          lg l_mixing_ratio = 0;
          hoc::ls_cld(&forcing.pstar_ij(1, 1), rhcpt.data(), levels, bl_levels, rhc_row_length, rhc_rows,
                      ntml1.data(), cumulus1.data(), l_mixing_ratio, t, cf1.data(), q, qcf_v.data(),
                      qcl_loc.data(), cfl1.data(), cff1.data(), err);
        };
        auto rh_out = [&](double* out, const double* t, const double* q) {
          qsat(work.data(), t, &forcing.pstar_ij(1, 1), n);
          for (int i = 1; i <= n; ++i) at(out, m2d(1, i)) = std::max(0.0, q[i - 1]) * 100.0 / work[i - 1];
        };
        auto put = [&](double* out, const double* v) {
          for (int i = 1; i <= n; ++i) at(out, m2d(1, i)) = v[i - 1];
        };
        if (t1p5m || q1p5m || rh1p5m || qcl1p5m) cld(&sf_diag.t1p5m(1, 1), &sf_diag.q1p5m(1, 1));
        if (t1p5m) put(t1p5m, &sf_diag.t1p5m(1, 1));
        if (q1p5m) put(q1p5m, &sf_diag.q1p5m(1, 1));
        if (qcl1p5m) put(qcl1p5m, qcl_loc.data());
        if (rh1p5m) rh_out(rh1p5m, &sf_diag.t1p5m(1, 1), &sf_diag.q1p5m(1, 1));
        if (t1p5m_ssi || q1p5m_ssi || rh1p5m_ssi || qcl1p5m_ssi) cld(&sf_diag.t1p5m_ssi(1, 1), &sf_diag.q1p5m_ssi(1, 1));
        if (t1p5m_ssi) put(t1p5m_ssi, &sf_diag.t1p5m_ssi(1, 1));
        if (q1p5m_ssi) put(q1p5m_ssi, &sf_diag.q1p5m_ssi(1, 1));
        if (qcl1p5m_ssi) put(qcl1p5m_ssi, qcl_loc.data());
        if (rh1p5m_ssi) rh_out(rh1p5m_ssi, &sf_diag.t1p5m_ssi(1, 1), &sf_diag.q1p5m_ssi(1, 1));
        if (t1p5m_land || q1p5m_land || rh1p5m_land || qcl1p5m_land) {
          std::vector<double> t_land(n, 0.0), q_land(n, 0.0);
          for (int nn = 1; nn <= n_land_tile; ++nn)
            for (int l = 1; l <= land_field; ++l) {
              t_land[LS.land_index(l) - 1] = t_land[LS.land_index(l) - 1] + LS.frac_surft(l, nn) * sf_diag.t1p5m_surft(l, nn);
              q_land[LS.land_index(l) - 1] = q_land[LS.land_index(l) - 1] + LS.frac_surft(l, nn) * sf_diag.q1p5m_surft(l, nn);
            }
          cld(t_land.data(), q_land.data());
          if (t1p5m_land) put(t1p5m_land, t_land.data());
          if (q1p5m_land) put(q1p5m_land, q_land.data());
          if (qcl1p5m_land) put(qcl1p5m_land, qcl_loc.data());
          if (rh1p5m_land) rh_out(rh1p5m_land, t_land.data(), q_land.data());
        }
        afb::pdims = sv_p; afb::tdims = sv_t; afb::wdims = sv_w; afb::wdims_s = sv_ws; afb::wdims_l = sv_wl;
        afb::tdims_s = sv_ts; afb::tdims_l = sv_tl; afb::pdims_s = sv_ps; afb::pdims_l = sv_pl; afb::udims = sv_u;
        afb::vdims = sv_v;
        if (t1p5m_surft)
          for (int nn = 1; nn <= n_land_tile; ++nn)
            for (int l = 1; l <= land_field; ++l)
              at(t1p5m_surft, mtile(1, LS.land_index(l)) + nn - 1) = sf_diag.t1p5m_surft(l, nn);
        if (q1p5m_surft)
          for (int nn = 1; nn <= n_land_tile; ++nn)
            for (int l = 1; l <= land_field; ++l)
              at(q1p5m_surft, mtile(1, LS.land_index(l)) + nn - 1) = sf_diag.q1p5m_surft(l, nn);
      }

      // The radiative fluxes of each tile
      const double emis_sea = jules_sea_seaice_mod::emis_sea, sbcon = csigma::sbcon;
      const int last_sea_ice_tile = first_sea_ice_tile + n_sea_ice_tile - 1;
      if (surf_sw_net) {
        for (int nn = 1; nn <= n_land_tile; ++nn)
          for (int l = 1; l <= land_field; ++l) {
            const int i = LS.land_index(l);
            at(surf_sw_net, mtile(1, i) + nn - 1) = at(sw_down_surf, m2d(1, i)) - at(sw_up_tile, mtile(1, i) + nn - 1);
          }
        for (int nn = first_sea_tile; nn <= last_sea_ice_tile; ++nn)  // (the sea tile, then the sea ice)
          for (int i = 1; i <= n; ++i)
            if (at(tile_fraction, mtile(1, i) + nn - 1) > 0.0)
              at(surf_sw_net, mtile(1, i) + nn - 1) = at(sw_down_surf, m2d(1, i)) - at(sw_up_tile, mtile(1, i) + nn - 1);
      }
      if (surf_radnet) {
        for (int nn = 1; nn <= n_land_tile; ++nn)
          for (int l = 1; l <= land_field; ++l) at(surf_radnet, mtile(1, LS.land_index(l)) + nn - 1) = LS.radnet_surft(l, nn);
        for (int nn = first_sea_ice_tile; nn <= last_sea_ice_tile; ++nn) {
          const int i_sice = nn - first_sea_ice_tile + 1;
          for (int i = 1; i <= n; ++i)
            if (at(tile_fraction, mtile(1, i) + nn - 1) > 0.0)
              at(surf_radnet, mtile(1, i) + nn - 1) = radnet_sice(i, 1, i_sice) / ainfo.ice_fract_ncat_sicat(i, 1, i_sice);
        }
        for (int i = 1; i <= n; ++i)
          if (at(tile_fraction, mtile(1, i) + first_sea_tile - 1) > 0.0)
            at(surf_radnet, mtile(1, i) + first_sea_tile - 1) =
                at(sw_down_surf, m2d(1, i)) - at(sw_up_tile, mtile(1, i) + first_sea_tile - 1) +
                emis_sea * (forcing.lw_down_ij(i, 1) - sbcon * frpow(coast.tstar_sea_ij(i, 1), 4.0));
      }
      if (surf_lw_up) {
        for (int nn = 1; nn <= n_land_tile; ++nn)
          for (int l = 1; l <= land_field; ++l) at(surf_lw_up, mtile(1, LS.land_index(l)) + nn - 1) = sf_diag.lw_up_surft(l, nn);
        for (int nn = first_sea_ice_tile; nn <= last_sea_ice_tile; ++nn) {
          const int i_sice = nn - first_sea_ice_tile + 1;
          for (int i = 1; i <= n; ++i)
            if (at(tile_fraction, mtile(1, i) + nn - 1) > 0.0)
              at(surf_lw_up, mtile(1, i) + nn - 1) =
                  sf_diag.lw_up_sice_weighted_cat(i, 1, i_sice) / ainfo.ice_fract_ncat_sicat(i, 1, i_sice);
        }
        for (int i = 1; i <= n; ++i)
          if (at(tile_fraction, mtile(1, i) + first_sea_tile - 1) > 0.0)
            at(surf_lw_up, mtile(1, i) + first_sea_tile - 1) =
                (1.0 - emis_sea) * forcing.lw_down_ij(i, 1) + emis_sea * sbcon * frpow(coast.tstar_sea_ij(i, 1), 4.0);
      }
      if (surf_lw_down) {
        for (int nn = 1; nn <= n_land_tile; ++nn)
          for (int l = 1; l <= land_field; ++l) at(surf_lw_down, mtile(1, LS.land_index(l)) + nn - 1) = sf_diag.lw_down_surft(l, nn);
        for (int nn = first_sea_tile; nn <= last_sea_ice_tile; ++nn)
          for (int i = 1; i <= n; ++i)
            if (at(tile_fraction, mtile(1, i) + nn - 1) > 0.0) at(surf_lw_down, mtile(1, i) + nn - 1) = forcing.lw_down_ij(i, 1);
      }

      // diagnostics
      if (latent_heat) {
        for (int nn = 1; nn <= n_land_tile; ++nn)
          for (int l = 1; l <= land_field; ++l) at(latent_heat, mtile(1, LS.land_index(l)) + nn - 1) = LS.le_surft(l, nn);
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

#ifdef KOKKOS_ENABLE_CUDA
// What the device copy leaves to the host: the 1.5 m diagnostics (their cloud scheme works on the whole domain), the diagnostics and the
// coupled ocean points jules_imp_code refuses.
bool jules_imp_wants_host(kcap::Record& r) {
  for (const char* name :
       {"t1p5m_data", "q1p5m_data", "rh1p5m_data", "qcl1p5m_data", "t1p5m_ssi_data", "q1p5m_ssi_data", "rh1p5m_ssi_data",
        "qcl1p5m_ssi_data", "t1p5m_land_data", "q1p5m_land_data", "rh1p5m_land_data", "qcl1p5m_land_data", "t1p5m_surft_data",
        "q1p5m_surft_data", "snomlt_surf_htf_data", "soil_evap_data", "soil_surf_ht_flux_data", "t10m_ssi_data", "q10m_ssi_data",
        "surf_sw_net_data", "surf_radnet_data", "surf_lw_up_data", "surf_lw_down_data"})
    if (opt(r, name)) return true;
  if (r.i4s("loop") == 1) return false;
  const int32_t *coupled = r.i4("ocn_cpl_point_data"), *map = r.i4("map_a1_te_se_tn");
  const std::size_t ncol = r.i4s("ncell_2d_no_halos"), ndf = r.i4s("ndf_a1_te_se_tn");
  for (std::size_t i = 0; i < ncol; ++i)
    if (coupled[map[i * ndf] - 1] == 1) return true;
  return false;
}

// 8-byte words per column of the interleaved arena: the arrays over the tiles, soil layers and ice categories, counted generously
// (LFRIC_MDEV_PEAK prints the use; an arena that runs out stops the kernel).
std::size_t jules_imp_words() {
  const std::size_t tiles = jules_surface_types_mod::ntype + 4, soil = jules_soil_mod::sm_levels, ice = jules_sea_seaice_mod::nice_use;
  return 72 * tiles + 2 * tiles * soil + 8 * soil + 40 * ice + 512;
}

// Runs the columns on the device; false when this call needs the host code: see jules_imp_wants_host, or an option the host code refuses
// (impdev_host::device_options_ok, generated with the device copy: tools/gen_surface_imp_device.py stops when a refusal has no
// condition there).
bool run_device(kcap::Record& r) {
  using devrun::DeviceTiming;
  if (jules_imp_wants_host(r)) return false;
  const int ncells = r.i4s("ncell_2d_no_halos");
  if (ncells < 1) return true;
  bool land = false;
  {
    const double* tile_fraction = r.r8("tile_fraction_data");
    const int32_t* map = r.i4("map_ads2_tile_fraction");
    const std::size_t ndf = r.i4s("ndf_ads2_tile_fraction");
    for (int i = 0; i < ncells && !land; ++i)
      for (int nn = 0; nn < jules_control_init_mod::n_land_tile; ++nn) land = land || tile_fraction[map[i * ndf] - 1 + nn] > 0.0;
  }
  if (!impdev_host::device_options_ok(land, r.i4s("loop")) || !impdev_host::tables_fit()) return false;
  // LFRIC_SURFACE_IMP_TIMING=1: the split of the time (support/device_run.hpp); LFRIC_SURFACE_IMP_STAGE=0: the managed fields in place
  static DeviceTiming timing("jules_imp", "LFRIC_SURFACE_IMP_TIMING");
  static const bool staged = !devrun::environment_is("LFRIC_SURFACE_IMP_STAGE", '0');
  timing.start(ncells);
  impdev::JulesImpDevice f;
  devrun::DeviceArrays arrays(r, staged);
  impdev::bind_arguments(r, arrays, f);
  f.l_horizon = radiation_config_mod::topography == "horizon";
  arrays.upload();
  timing.mark(DeviceTiming::upload, true);
  impdev::upload(Kokkos::DefaultExecutionSpace().cuda_stream());
  devrun::launch_columns("jules_imp", f, arrays, timing, ncells, jules_imp_words());
  return true;
}
#endif  // KOKKOS_ENABLE_CUDA

void run(kcap::Record& r, const kcap::Context& ctx) {
  const lfric::NamelistFile& nml = ctx.config;
  if (nml.get_string("section_choice", "surface") != "jules")
    throw std::runtime_error("jules_imp: surface scheme other than jules not ported");
  radiation_config_mod::init_topography(nml);
  planet_constants_mod::init(nml);
  bl_option_mod::init(nml);
  timestepping_config_mod::init(nml);
  jules_control_init_mod::init(nml);
  jules_sea_seaice_mod::init_explicit(nml);
  jules_surface_mod::init_explicit(nml);
  jules_science_fixes_mod::init();
  jules_surface_mod::init_tiles(nml);
  jules_snow_mod::init_canopy_snow(nml);
  jules_surface_types_mod::init_albedo(nml);
  timestep_mod::init(nml);
  gas_calc_all_mod::init(nml);
  cv_run_mod::init(nml);
  rad_input_mod::co2_mmr = gas_calc_all_mod::co2_mix_ratio_now;

#ifdef KOKKOS_ENABLE_CUDA
  // Opt-in (LFRIC_SURFACE_IMP_DEVICE=1): not built, tested or timed yet (JOURNAL 2026-12-22), so the host is the default.
  static const bool want_device = devrun::environment_is("LFRIC_SURFACE_IMP_DEVICE", '1');
  if (want_device && devphys::enabled() && run_device(r)) return;
  if (want_device && std::getenv("LFRIC_MDEV_PEAK"))
    std::fprintf(stderr, "jules_imp device: host fallback (enabled=%d)\n", int(devphys::enabled()));
#endif

  const int ncol = r.i4s("ncell_2d_no_halos");
  const bool want_screen = opt(r, "t1p5m_data") || opt(r, "q1p5m_data") || opt(r, "rh1p5m_data") ||
                           opt(r, "qcl1p5m_data") || opt(r, "t1p5m_ssi_data") || opt(r, "q1p5m_ssi_data") ||
                           opt(r, "rh1p5m_ssi_data") || opt(r, "qcl1p5m_ssi_data") || opt(r, "t1p5m_land_data") ||
                           opt(r, "q1p5m_land_data") || opt(r, "rh1p5m_land_data") || opt(r, "qcl1p5m_land_data") ||
                           opt(r, "t1p5m_surft_data") || opt(r, "q1p5m_surft_data");
  const int ndf_w3 = r.i4s("ndf_w3"), ndf_wth = r.i4s("ndf_wtheta"), ndf_tile = r.i4s("ndf_ads2_tile_fraction"),
            ndf_sice = r.i4s("ndf_a4_sa_ie_ts"), ndf_2d = r.i4s("ndf_a1_te_se_tn"), ndf_soil = r.i4s("ndf_a5_sl_te"),
            ndf_smtile = r.i4s("ndf_a6_te_wr_et"), ndf_bl = r.i4s("ndf_ads7_bl_type_ind");
  // The columns are independent (the land points are compacted per call, and the no-land and land paths give the
  // same values for sea points), so chunks of columns run in parallel (support/column_chunks.hpp).
  for_column_chunks("jules_imp_chunks", ncol, [&](const int first, const int n) {
  jules_imp_code(
      r.i4s("nlayers_wetrho_in_w3"),
      n,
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
      ndf_w3,
      r.i4s("undf_w3"),
      r.i4("map_w3") + first * ndf_w3,
      ndf_wth,
      r.i4s("undf_wtheta"),
      r.i4("map_wtheta") + first * ndf_wth,
      ndf_tile,
      r.i4s("undf_ads2_tile_fraction"),
      r.i4("map_ads2_tile_fraction") + first * ndf_tile,
      ndf_sice,
      r.i4s("undf_a4_sa_ie_ts"),
      r.i4("map_a4_sa_ie_ts") + first * ndf_sice,
      ndf_2d,
      r.i4s("undf_a1_te_se_tn"),
      r.i4("map_a1_te_se_tn") + first * ndf_2d,
      ndf_soil,
      r.i4s("undf_a5_sl_te"),
      r.i4("map_a5_sl_te") + first * ndf_soil,
      ndf_smtile,
      r.i4s("undf_a6_te_wr_et"),
      r.i4("map_a6_te_wr_et") + first * ndf_smtile,
      ndf_bl,
      r.i4s("undf_ads7_bl_type_ind"),
      r.i4("map_ads7_bl_type_ind") + first * ndf_bl);
  }, want_screen ? 0 : column_chunk_size);  // (ls_cld reads the module bounds: one chunk of every column)
}

}  // namespace

LFRIC_KCAP_KERNEL("jules_imp", run);

}  // namespace lfric::physics
