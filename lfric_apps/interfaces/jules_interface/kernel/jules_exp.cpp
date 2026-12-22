// jules_exp_kernel_mod (lfric_atm): the explicit JULES surface scheme, ported for a domain with
// no land points (the BOMEX case: sea with prescribed surface fluxes, flux_bc_opt =
// specified_scalars_tstar). Land points, sea ice and the optional diagnostics throw.
#include "interfaces/jules_interface/kernel/jules_exp.hpp"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <vector>

#include "support/fortran.hpp"
#include "jules/host/stochastic_physics_run_mod.hpp"
#include "support/column_chunks.hpp"
#include "interfaces/jules_interface/modules/jules_control_init_mod.hpp"
#include "jules/modules/jules_exp_types_mod.hpp"
#include "jules/modules/c_kappai_mod.hpp"
#include "jules/modules/jules_science_fixes_mod.hpp"
#include "jules/modules/jules_sea_seaice_mod.hpp"
#include "jules/modules/jules_snow_mod.hpp"
#include "jules/modules/jules_radiation_mod.hpp"
#include "jules/modules/jules_soil_mod.hpp"
#include "jules/modules/jules_urban_mod.hpp"
#include "jules/modules/jules_vegetation_mod.hpp"
#include "science/physics_schemes/um/dust_srce.hpp"
#include "jules/sparm_jls.hpp"
#include "jules/tilepts_jls.hpp"
#include "jules/physiol_jls.hpp"
#include "jules/modules/jules_surface_mod.hpp"
#include "jules/modules/jules_surface_types_mod.hpp"
#include "jules/modules/theta_field_sizes_mod.hpp"
#include "jules/sf_diags_mod.hpp"
#include "jules/surf_couple_explicit_mod.hpp"
#include "support/kcap.hpp"
#include "science/physics_schemes/um/buoy_tq.hpp"
#include "support/farray.hpp"
#include "science/physics_schemes/um/modules/aerosol_config_mod.hpp"
#include "science/physics_schemes/um/modules/bl_option_mod.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/gas_calc_all_mod.hpp"
#include "science/physics_schemes/um/modules/gen_phys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/radiation_config_mod.hpp"
#include "science/physics_schemes/um/modules/timestep_mod.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"
#ifdef KOKKOS_ENABLE_CUDA
#include "interfaces/jules_interface/kernel/jules_exp_device_gen.hpp"
#endif

// The land-only arguments (soil, snow, vegetation, urban fields) are not used on the sea path.
#pragma GCC diagnostic ignored "-Wunused-parameter"

namespace lfric::physics {

namespace {
// c_z0h_z0m: z0h_z0m(1:npft) from the jules_pftparm groups, z0h_z0m(npft+1:ntype) from jules_nvegparm
std::vector<double> g_z0h_z0m;
// (jules_land_sf_explicit sets the pft and soil ratios to the perturbed values with RP2b)
std::vector<double> z0h_z0m_tiles() {
  namespace rp = stochastic_physics_run_mod;
  std::vector<double> z = g_z0h_z0m;
  if (rp::l_rp2 && rp::i_rp_scheme == rp::i_rp2b) {
    for (int n = 1; n <= jules_surface_types_mod::npft; ++n) z[n - 1] = rp::z0hm_pft_rp[n - 1];
    z[jules_surface_types_mod::soil - 1] = rp::z0hm_soil_rp[rp::rp_idx - 1];
  }
  return z;
}
}  // namespace

void jules_exp_code(
    int32_t nlayers,
    int32_t seg_len,
    int32_t seg_len_halo,
    const double* theta_in_wth,
    const double* exner_in_wth,
    const double* u_in_w3,
    const int32_t* u_w3_stencil_size,
    const int32_t* u_w3_stencil,
    const double* v_in_w3,
    const int32_t* v_w3_stencil_size,
    const int32_t* v_w3_stencil,
    const double* m_v_n,
    const double* m_cl_n,
    const double* m_cf_n,
    const double* height_w3,
    const double* height_wth,
    const double* zh_2d,
    double* z0msea_2d,
    double* z0m_2d,
    const double* tile_fraction,
    const int32_t* tile_stencil_size,
    const int32_t* tile_stencil,
    const double* leaf_area_index,
    const double* canopy_height,
    const double* peak_to_trough_orog,
    const double* silhouette_area_orog,
    const double* soil_albedo,
    const double* soil_roughness,
    const double* soil_moist_wilt,
    const double* soil_moist_crit,
    const double* soil_moist_sat,
    const double* soil_thermal_cond,
    const double* soil_suction_sat,
    const double* clapp_horn_b,
    double* soil_respiration,
    double* thermal_cond_wet_soil,
    const double* sea_u_current,
    const int32_t* sea_u_w3_stencil_size,
    const int32_t* sea_u_w3_stencil,
    const double* sea_v_current,
    const int32_t* sea_v_w3_stencil_size,
    const int32_t* sea_v_w3_stencil,
    const double* sea_ice_temperature,
    const double* sea_ice_conductivity,
    double* sea_ice_pensolar,
    const double* sea_ice_pensolar_frac_direct,
    const double* sea_ice_pensolar_frac_diffuse,
    double* tile_temperature,
    const double* tile_snow_mass,
    const int32_t* n_snow_layers,
    const double* snow_depth,
    const double* snow_layer_thickness,
    const double* snow_layer_ice_mass,
    const double* snow_layer_liq_mass,
    const double* snow_layer_temp,
    double* surface_conductance,
    const double* canopy_water,
    const double* soil_temperature,
    const double* soil_moisture,
    const double* unfrozen_soil_moisture,
    const double* frozen_soil_moisture,
    double* tile_heat_flux,
    double* tile_moisture_flux,
    double* net_prim_prod,
    const double* cos_zen_angle,
    const double* skyview,
    const double* sw_up_tile,
    const double* tile_lw_grey_albedo,
    const double* sw_down_surf,
    const double* lw_down_surf,
    const double* sw_down_blue_surf,
    const double* sw_direct_blue_surf,
    const double* dd_mf_cb,
    const double* ozone,
    const double* cf_bulk,
    const double* cf_liquid,
    double* rhokm_bl,
    double* surf_interp,
    double* rhokh_bl,
    double* moist_flux_bl,
    double* heat_flux_bl,
    double* gradrinr,
    double* alpha1_tile,
    double* ashtf_prime_tile,
    double* dtstar_tile,
    double* fracaero_t_tile,
    double* fracaero_s_tile,
    double* z0h_tile,
    double* z0m_tile,
    double* rhokh_tile,
    double* chr1p5m_tile,
    double* resfs_tile,
    double* gc_tile,
    double* canhc_tile,
    double* tile_water_extract,
    int32_t* blend_height_tq,
    double* z0m_eff,
    double* ustar,
    double* soil_moist_avail,
    double* snow_unload_rate,
    const double* albedo_obs_scaling,
    const double* soil_clay_2d,
    const double* soil_sand_2d,
    const double* dust_div_mrel,
    double* dust_div_flux,
    int32_t day_of_year,
    int32_t second_of_day,
    double flux_e,
    double flux_h,
    const double* urbwrr,
    const double* urbhwr,
    const double* urbhgt,
    const double* urbztm,
    const double* urbdisp,
    double* rhostar_2d,
    double* recip_l_mo_sea_2d,
    double* t1_sd_2d,
    double* q1_sd_2d,
    double* gross_prim_prod,
    double* z0h_eff,
    double* chr10m,
    const int32_t* ocn_cpl_point,
    int32_t ndf_wth,
    int32_t undf_wth,
    const int32_t* map_wth,
    int32_t ndf_w3,
    int32_t undf_w3,
    const int32_t* map_w3,
    int32_t ndf_2d,
    int32_t undf_2d,
    const int32_t* map_2d,
    int32_t ndf_tile,
    int32_t undf_tile,
    const int32_t* map_tile,
    int32_t ndf_pft,
    int32_t undf_pft,
    const int32_t* map_pft,
    int32_t ndf_sice,
    int32_t undf_sice,
    const int32_t* map_sice,
    int32_t ndf_snow,
    int32_t undf_snow,
    const int32_t* map_snow,
    int32_t ndf_soil,
    int32_t undf_soil,
    const int32_t* map_soil,
    int32_t ndf_surf,
    int32_t undf_surf,
    const int32_t* map_surf,
    int32_t ndf_smtile,
    int32_t undf_smtile,
    const int32_t* map_smtile,
    int32_t ndf_scal,
    int32_t undf_scal,
    const int32_t* map_scal,
    int32_t ndf_dust,
    int32_t undf_dust,
    const int32_t* map_dust) {
  using namespace jules_control_init_mod;
  using planet_constants_mod::c_virtual;
  using planet_constants_mod::cp;
  using planet_constants_mod::g;
  using planet_constants_mod::kappa;
  using planet_constants_mod::lcrcp;
  using planet_constants_mod::lsrcp;
  using planet_constants_mod::p_zero;
  using planet_constants_mod::vkman;
  using water_constants_mod::lc;
  (void)nlayers;
  (void)second_of_day;
  constexpr int ndiv = 6;  // dust_parameters_mod (l_twobin_dust = .false.)
  constexpr int ndivl = 6;
  const int nice_use = jules_sea_seaice_mod::nice_use;
  const int n_all = seg_len;
  const int nh_all = seg_len_halo;
  if (nice_use != n_sea_ice_tile) throw std::runtime_error("jules_exp: nice_use /= n_sea_ice_tile");
  const bool z0h_eff_wanted = z0h_eff != nullptr;
  const bool chr10m_wanted = chr10m != nullptr;
  (void)tile_snow_mass;
  (void)n_snow_layers;
  (void)snow_depth;

  // Fortran dofmap(d,i) / stencil(d,m,i) helpers
  auto map1 = [](const int32_t* map, int ndf, int d, int i) { return map[(d - 1) + (i - 1) * ndf]; };
  auto max_of = [](const int32_t* sizes, int len) {
    int mx = sizes[0];
    for (int i = 1; i < len; ++i) mx = sizes[i] > mx ? sizes[i] : mx;
    return mx;
  };
  const int tile_maxsize = max_of(tile_stencil_size, nh_all);
  const int u_maxsize = max_of(u_w3_stencil_size, nh_all);
  const int v_maxsize = max_of(v_w3_stencil_size, nh_all);
  const int sea_u_maxsize = max_of(sea_u_w3_stencil_size, nh_all);
  const int sea_v_maxsize = max_of(sea_v_w3_stencil_size, nh_all);
  auto tile_st_g = [&](int d, int m, int i) { return tile_stencil[(d - 1) + (m - 1) * ndf_tile + (i - 1) * ndf_tile * tile_maxsize]; };
  auto u_st_g = [&](int d, int m, int i) { return u_w3_stencil[(d - 1) + (m - 1) * ndf_w3 + (i - 1) * ndf_w3 * u_maxsize]; };
  auto v_st_g = [&](int d, int m, int i) { return v_w3_stencil[(d - 1) + (m - 1) * ndf_w3 + (i - 1) * ndf_w3 * v_maxsize]; };
  auto su_st_g = [&](int d, int m, int i) { return sea_u_w3_stencil[(d - 1) + (m - 1) * ndf_w3 + (i - 1) * ndf_w3 * sea_u_maxsize]; };
  auto sv_st_g = [&](int d, int m, int i) { return sea_v_w3_stencil[(d - 1) + (m - 1) * ndf_w3 + (i - 1) * ndf_w3 * sea_v_maxsize]; };
  // Fortran f(idx) = f[idx - 1]
  auto at = [](auto* a, int idx) -> decltype(a[0])& { return a[idx - 1]; };

  const int k_blend_uv = 1, k_blend_tq = 1;

  // buddy_sea: the coastal stencil indexes the whole-domain (halo included) land fraction and surface winds with
  // absolute cell numbers. Those four fields are built once for the whole domain; every column chunk reads them
  // through coast.mapi and the rest of its work uses chunk-local arrays.
  A2<double> flandg_all, u_1_all, v_1_all, u_0_all, v_0_all;
  const bool buddy_full = jules_sea_seaice_mod::buddy_sea_on;
  if (buddy_full) {
    flandg_all = A2<double>(1, nh_all, 1, 1);
    u_1_all = A2<double>(1, nh_all, 1, 1, 0.0);
    v_1_all = A2<double>(1, nh_all, 1, 1, 0.0);
    u_0_all = A2<double>(1, nh_all, 1, 1, 0.0);
    v_0_all = A2<double>(1, nh_all, 1, 1, 0.0);
    for (int i = 1; i <= nh_all; ++i) {
      flandg_all(i, 1) = 0.0;
      for (int nn = 1; nn <= n_land_tile; ++nn)
        flandg_all(i, 1) = flandg_all(i, 1) + at(tile_fraction, tile_st_g(1, 1, i) + nn - 1);
      u_1_all(i, 1) = at(u_in_w3, u_st_g(1, 1, i) + k_blend_uv - 1);
      v_1_all(i, 1) = at(v_in_w3, v_st_g(1, 1, i) + k_blend_uv - 1);
      u_0_all(i, 1) = at(sea_u_current, su_st_g(1, 1, i));
      v_0_all(i, 1) = at(sea_v_current, sv_st_g(1, 1, i));
    }
    // a cell with no sea and no ice tile is land (the owned cells only, as in the sea-ice loop below)
    for (int i = 1; i <= n_all; ++i) {
      double ice = 0.0;
      for (int nn = first_sea_ice_tile; nn <= first_sea_ice_tile + n_sea_ice_tile - 1; ++nn)
        ice = ice + at(tile_fraction, tile_st_g(1, 1, i) + nn - 1);
      if (at(tile_fraction, tile_st_g(1, 1, i) + first_sea_tile - 1) == 0.0 && ice == 0.0) flandg_all(i, 1) = 1.0;
    }
  }

  // The columns are independent: they are processed in fixed chunks, in parallel. Inside a chunk the column index i
  // runs 1..n and the dof maps and stencils are read at column c0 + i. theta_field_sizes is thread_local.
  for_column_chunks("jules_exp", n_all, [&](const int c0, const int n) {
  const int nh = n;
  auto mwth = [&](int d, int i) { return map1(map_wth, ndf_wth, d, c0 + i); };
  auto mw3 = [&](int d, int i) { return map1(map_w3, ndf_w3, d, c0 + i); };
  auto m2d = [&](int d, int i) { return map1(map_2d, ndf_2d, d, c0 + i); };
  auto mtile = [&](int d, int i) { return map1(map_tile, ndf_tile, d, c0 + i); };
  auto mpft = [&](int d, int i) { return map1(map_pft, ndf_pft, d, c0 + i); };
  auto msnow = [&](int d, int i) { return map1(map_snow, ndf_snow, d, c0 + i); };
  auto msoil = [&](int d, int i) { return map1(map_soil, ndf_soil, d, c0 + i); };
  auto msmtile = [&](int d, int i) { return map1(map_smtile, ndf_smtile, d, c0 + i); };
  auto msice = [&](int d, int i) { return map1(map_sice, ndf_sice, d, c0 + i); };
  auto msurf = [&](int d, int i) { return map1(map_surf, ndf_surf, d, c0 + i); };
  auto mscal = [&](int d, int i) { return map1(map_scal, ndf_scal, d, c0 + i); };
  auto mdust = [&](int d, int i) { return map1(map_dust, ndf_dust, d, c0 + i); };
  auto tile_st = [&](int d, int m, int i) { return tile_st_g(d, m, c0 + i); };
  auto u_st = [&](int d, int m, int i) { return u_st_g(d, m, c0 + i); };
  auto v_st = [&](int d, int m, int i) { return v_st_g(d, m, c0 + i); };
  auto su_st = [&](int d, int m, int i) { return su_st_g(d, m, c0 + i); };
  auto sv_st = [&](int d, int m, int i) { return sv_st_g(d, m, c0 + i); };
  theta_field_sizes::t_i_length = n;  // um_sizes_init(ncells)
  theta_field_sizes::t_j_length = 1;


  // land fraction
  A2<double> flandg(1, nh, 1, 1);
  for (int i = 1; i <= nh; ++i) {
    flandg(i, 1) = 0.0;
    for (int nn = 1; nn <= n_land_tile; ++nn) flandg(i, 1) = flandg(i, 1) + at(tile_fraction, tile_st(1, 1, i) + nn - 1);
  }
  int land_field = 0;
  for (int i = 1; i <= n; ++i)
    if (flandg(i, 1) > 0.0) ++land_field;

  ainfo_type ainfo;
  coastal_type coast;
  forcing_type forcing;
  fluxes_type fluxes;
  jules_vars_type jules_vars;
  progs_type progs;
  ainfo.surft_pts = A1<int>(1, jules_surface_types_mod::ntype, 0);
  ainfo.ssi_index = A1<int>(1, n, 0);
  ainfo.sea_index = A1<int>(1, n, 0);
  ainfo.sice_pts_ncat = A1<int>(1, nice_use, 0);
  ainfo.sea_frac = A1<double>(1, n, 0.0);
  ainfo.fssi_ij = A2<double>(1, n, 1, 1, 0.0);
  ainfo.ice_fract_ij = A2<double>(1, n, 1, 1, 0.0);
  ainfo.z1_uv_ij = A2<double>(1, n, 1, 1, 0.0);
  ainfo.z1_tq_ij = A2<double>(1, n, 1, 1, 0.0);
  ainfo.sice_frac_ncat = A2<double>(1, n, 1, nice_use, 0.0);
  ainfo.sice_index_ncat = A2<int>(1, n, 1, nice_use, 0);
  ainfo.ice_fract_ncat_sicat = A3<double>(1, n, 1, 1, 1, nice_use, 0.0);
  ainfo.ti_cat_sicat = A3<double>(1, n, 1, 1, 1, nice_use, 0.0);
  coast.tstar_sea_ij = A2<double>(1, n, 1, 1, 0.0);
  coast.tstar_ssi_ij = A2<double>(1, n, 1, 1, 0.0);
  coast.vshr_land_ij = A2<double>(1, n, 1, 1, 0.0);
  coast.vshr_ssi_ij = A2<double>(1, n, 1, 1, 0.0);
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
  jules_vars.u_1_p_ij = A2<double>(1, nh, 1, 1, 0.0);
  jules_vars.v_1_p_ij = A2<double>(1, nh, 1, 1, 0.0);
  jules_vars.u_0_p_ij = A2<double>(1, nh, 1, 1, 0.0);
  jules_vars.v_0_p_ij = A2<double>(1, nh, 1, 1, 0.0);
  jules_vars.zh = A2<double>(1, n, 1, 1, 0.0);
  jules_vars.z0m_eff_ij = A2<double>(1, n, 1, 1, 0.0);
  jules_vars.blendht = A2<double>(1, n, 1, 1, 0.0);
  jules_vars.z_land_ij = A2<double>(1, n, 1, 1, 0.0);
  jules_vars.h_blend_orog_ij = A2<double>(1, n, 1, 1, 0.0);
  progs.z0msea_ij = A2<double>(1, n, 1, 1, 0.0);
  progs.k_sice_sicat = A3<double>(1, n, 1, 1, 1, nice_use, 0.0);
  progs.ti_sicat = A3<double>(1, n, 1, 1, 1, nice_use, 0.0);

  // sea ice
  for (int i = 1; i <= n; ++i) {
    for (int nn = first_sea_ice_tile; nn <= first_sea_ice_tile + n_sea_ice_tile - 1; ++nn) {
      const int i_sice = nn - first_sea_ice_tile + 1;
      ainfo.ice_fract_ij(i, 1) = ainfo.ice_fract_ij(i, 1) + at(tile_fraction, tile_st(1, 1, i) + nn - 1);
      ainfo.ice_fract_ncat_sicat(i, 1, i_sice) = at(tile_fraction, tile_st(1, 1, i) + nn - 1);
    }
    if (at(tile_fraction, tile_st(1, 1, i) + first_sea_tile - 1) == 0.0 && ainfo.ice_fract_ij(i, 1) == 0.0)
      flandg(i, 1) = 1.0;
    if (ainfo.ice_fract_ij(i, 1) > 0.0) {
      ainfo.ice_fract_ij(i, 1) = ainfo.ice_fract_ij(i, 1) / (1.0 - flandg(i, 1));
      for (int k = 1; k <= n_sea_ice_tile; ++k)
        ainfo.ice_fract_ncat_sicat(i, 1, k) = ainfo.ice_fract_ncat_sicat(i, 1, k) / (1.0 - flandg(i, 1));
    }
  }

  A2<double> flandfac(1, nh, 1, 1), fseafac(1, nh, 1, 1);
  if (jules_sea_seaice_mod::buddy_sea_on) {
    // Set up the stencil maps (coastal_alloc with stencil_i = maxval(tile_stencil_size), stencil_j = 1)
    coast.stencil_i = tile_maxsize;
    coast.stencil_j = 1;
    coast.mapi = A2<int>(1, n, 1, coast.stencil_i);
    coast.mapj = A2<int>(1, 1, 1, 1);
    const int n_surf_tile = jules_control_init_mod::n_surf_tile;
    for (int i = 1; i <= n; ++i) {
      for (int m = 1; m <= tile_stencil_size[c0 + i - 1]; ++m) coast.mapi(i, m) = tile_st(1, m, i) / n_surf_tile + 1;
      // Corners of the cube sphere: the missing point is set to the central point
      if (tile_stencil_size[c0 + i - 1] == 8) coast.mapi(i, 9) = tile_st(1, 1, i) / n_surf_tile + 1;
    }
    coast.mapj(1, 1) = 1;
    coast.flandg_all = flandg_all.view();
    coast.u_1_all = u_1_all.view();
    coast.v_1_all = v_1_all.view();
    coast.u_0_all = u_0_all.view();
    coast.v_0_all = v_0_all.view();
  } else {
    for (int i = 1; i <= nh; ++i) {
      flandfac(i, 1) = 1.0;
      fseafac(i, 1) = 1.0;
    }
  }
  for (int i = 1; i <= nh; ++i) {
    jules_vars.u_1_p_ij(i, 1) = at(u_in_w3, u_st(1, 1, i) + k_blend_uv - 1);
    jules_vars.v_1_p_ij(i, 1) = at(v_in_w3, v_st(1, 1, i) + k_blend_uv - 1);
  }
  for (int i = 1; i <= nh; ++i) {
    jules_vars.u_0_p_ij(i, 1) = at(sea_u_current, su_st(1, 1, i));
    jules_vars.v_0_p_ij(i, 1) = at(sea_v_current, sv_st(1, 1, i));
  }

  // land points
  const int ntype = jules_surface_types_mod::ntype, npft = jules_surface_types_mod::npft;
  const int sm_levels = jules_soil_mod::sm_levels, nsmax = jules_snow_mod::nsmax;
  LandState LS;
  A2<double> tstar_land(1, n, 1, 1, 0.0);
  {
    const int lf = land_field;
    LS.land_pts = lf;
    LS.nsurft = n_land_tile;
    LS.ntype = ntype;
    LS.npft = npft;
    LS.sm_levels = sm_levels;
    LS.nsmax = nsmax;
    LS.co2_mmr = gas_calc_all_mod::co2_mix_ratio_now;
    auto Z1 = [&](int a) { return A1<double>(1, a, 0.0); };
    auto Z2 = [&](int a, int b) { return A2<double>(1, a, 1, b, 0.0); };
    auto Z3 = [&](int a, int b, int c) { return A3<double>(1, a, 1, b, 1, c, 0.0); };
    auto U2 = [&](int a, int b) { return A2<double>(1, a, 1, b); };
    LS.land_index = A1<int>(1, lf, 0);
    LS.surft_pts = A1<int>(1, ntype, 0);
    LS.surft_index = A2<int>(1, lf, 1, ntype, 0);
    LS.frac_surft = Z2(lf, ntype);
    LS.l_lice_point = B1(lf, false);
    LS.l_soil_point = B1(lf, false);
    LS.l_lice_surft = B1(ntype, false);
    LS.catch_surft = U2(lf, n_land_tile);
    LS.catch_snow_surft = U2(lf, n_land_tile);
    LS.z0_surft = U2(lf, n_land_tile);
    LS.z0h_bare_surft = U2(lf, n_land_tile);
    LS.albsoil_soilt = Z2(lf, 1);
    LS.z0m_soil_gb = Z1(lf);
    LS.hcon_soilt = Z3(lf, 1, sm_levels);
    LS.smvccl_soilt = Z3(lf, 1, sm_levels);
    LS.smvcst_soilt = Z3(lf, 1, sm_levels);
    LS.smvcwt_soilt = Z3(lf, 1, sm_levels);
    LS.sthf_soilt = Z3(lf, 1, sm_levels);
    LS.sthu_soilt = Z3(lf, 1, sm_levels);
    LS.bexp_soilt = Z3(lf, 1, sm_levels);
    LS.sathh_soilt = Z3(lf, 1, sm_levels);
    LS.cosz_ij = Z2(n, 1);
    LS.canopy_surft = Z2(lf, n_land_tile);
    LS.snow_surft = Z2(lf, n_land_tile);
    LS.canht_pft = Z2(lf, npft);
    LS.lai_pft = Z2(lf, npft);
    LS.tstar_surft = Z2(lf, n_land_tile);
    LS.smc_soilt = Z2(lf, 1);
    LS.gc_surft = Z2(lf, n_land_tile);
    LS.snowdepth_surft = Z2(lf, n_land_tile);
    LS.tsurf_elev_surft = Z2(lf, n_land_tile);
    LS.t_soil_soilt = Z3(lf, 1, sm_levels);
    LS.gs_gb = Z1(lf);
    LS.nsnow_surft = A2<int>(1, lf, 1, n_land_tile, 0);
    LS.ds_surft = Z3(lf, n_land_tile, nsmax);
    LS.sice_surft = Z3(lf, n_land_tile, nsmax);
    LS.sliq_surft = Z3(lf, n_land_tile, nsmax);
    LS.tsnow_surft = Z3(lf, n_land_tile, nsmax);
    LS.sw_surft = Z2(lf, n_land_tile);
    LS.emis_surft = Z2(lf, n_land_tile);
    LS.ftl_surft = Z2(lf, n_land_tile);
    LS.fqw_surft = Z2(lf, n_land_tile);
    LS.z0h_surft = Z2(lf, n_land_tile);
    LS.z0m_surft = Z2(lf, n_land_tile);
    LS.anthrop_heat_surft = Z2(lf, n_land_tile);
    LS.fsmc_pft = Z2(lf, npft);
    LS.u_s_std_surft = Z2(lf, n_land_tile);
    LS.l_emis_surft_set = B1(n_land_tile, false);
    LS.ho2r2_orog_gb = Z1(lf);
    LS.sil_orog_land_gb = Z1(lf);
    LS.diff_frac = Z1(n);  // (per column, indexed by land_index in physiol)
    LS.albobs_scaling_surft = Z3(lf, jules_surface_types_mod::ntype, jules_radiation_mod::l_spec_albedo ? 2 : 1);
    LS.surf_hgt_surft = Z2(lf, n_land_tile);
    LS.lw_down_elevcorr_surft = Z2(lf, n_land_tile);
    LS.snowdep_surft = Z2(lf, n_land_tile);
    LS.unload_backgrnd_pft = Z2(lf, npft);
    LS.o3_gb = Z1(lf);
    LS.gpp_gb = Z1(lf);
    LS.npp_gb = Z1(lf);
    LS.resp_p_gb = Z1(lf);
    LS.urban_hwr_gb = Z1(lf);
    LS.urban_ztm_gb = Z1(lf);
    LS.urban_hgt_gb = Z1(lf);
    LS.urban_disp_gb = Z1(lf);
    LS.urban_wrr_gb = Z1(lf);
    LS.urban_emisr_gb = Z1(lf);
    LS.urban_emisw_gb = Z1(lf);
    LS.non_lake_frac = Z1(lf);
    LS.gc_corr = Z2(lf, npft);
    for (auto* a : {&LS.g_leaf_pft, &LS.gpp_pft, &LS.npp_pft, &LS.resp_p_pft, &LS.resp_l_pft, &LS.resp_r_pft,
                    &LS.resp_w_pft, &LS.n_leaf_pft, &LS.n_root_pft, &LS.n_stem_pft, &LS.lai_bal_pft, &LS.f_nsc_pft,
                    &LS.growth_sug_pft, &LS.psi_root_zone_pft, &LS.lwp_c_pft, &LS.flux_o3_pft, &LS.fo3_pft,
                    &LS.isoprene_pft, &LS.terpene_pft, &LS.methanol_pft, &LS.acetone_pft, &LS.fapar_diag_pft,
                    &LS.apar_diag_pft})
      *a = Z2(lf, npft);
    LS.resp_s_soilt = A4<double>(1, lf, 1, 1, 1, LS.dim_cslayer, 1, LS.dim_cs1, 0.0);
    LS.cs_pool_soilt = A4<double>(1, lf, 1, 1, 1, LS.dim_cslayer, 1, LS.dim_cs1, 0.0);
    for (auto* a : {&LS.growth_sug_gb, &LS.isoprene_gb, &LS.terpene_gb, &LS.methanol_gb, &LS.acetone_gb,
                    &LS.apar_diag_gb})
      *a = Z1(lf);
    LS.smc_irr_soilt = Z2(lf, 1);
    LS.alpha1 = U2(lf, n_land_tile);
    LS.ashtf_prime_surft = U2(lf, n_land_tile);
    LS.epot_surft = Z2(lf, n_land_tile);
    LS.fracaero_t = Z2(lf, n_land_tile);
    LS.fracaero_s = Z2(lf, n_land_tile);
    LS.resfs = U2(lf, n_land_tile);
    LS.resft = U2(lf, n_land_tile);
    LS.rhokh_surft = U2(lf, n_land_tile);
    LS.dtstar_surft = U2(lf, n_land_tile);
    LS.chr1p5m = U2(lf, n_land_tile);
    LS.canhc_surft = U2(lf, n_land_tile);
    LS.flake = U2(lf, n_land_tile);
    LS.vfrac_surft = Z2(lf, n_land_tile);
    LS.rib_surft = Z2(lf, n_land_tile);
    LS.wt_ext_surft = A3<double>(1, lf, 1, sm_levels, 1, n_land_tile);
    LS.hcons_soilt = A1<double>(1, lf);
    LS.emis_soil = A1<double>(1, lf);
    LS.resp_s_tot_soilt = A1<double>(1, lf);
    LS.z0h_z0m = z0h_z0m_tiles();
    if (jules_vegetation_mod::can_rad_mod == 6)
      for (int i = 1; i <= n; ++i) LS.diff_frac(i) = 0.4;
    int l = 0;
    for (int i = 1; i <= n; ++i)
      if (flandg(i, 1) > 0.0) LS.land_index(++l) = i;
    for (l = 1; l <= lf; ++l) {
      const int i = LS.land_index(l);
      const double fland = flandg(i, 1);
      for (int nn = 1; nn <= n_land_tile; ++nn)
        LS.frac_surft(l, nn) = at(tile_fraction, tile_st(1, 1, i) + nn - 1) / fland;
    }
    tilepts(lf, LS.frac_surft, LS.surft_pts, LS.surft_index, LS.l_lice_point.view(), LS.l_lice_surft.view());
    for (l = 1; l <= lf; ++l) {
      const int i = LS.land_index(l);
      for (int nn = 1; nn <= n_land_tile; ++nn) {
        LS.tstar_surft(l, nn) = at(tile_temperature, mtile(1, i) + nn - 1);
        tstar_land(i, 1) = tstar_land(i, 1) + LS.frac_surft(l, nn) * LS.tstar_surft(l, nn);
      }
    }
    for (l = 1; l <= lf; ++l) {
      const int i = LS.land_index(l);
      for (int nn = 1; nn <= npft; ++nn) {
        LS.lai_pft(l, nn) = at(leaf_area_index, mpft(1, i) + nn - 1);
        LS.canht_pft(l, nn) = at(canopy_height, mpft(1, i) + nn - 1);
      }
      LS.z0m_soil_gb(l) = at(soil_roughness, m2d(1, i));
    }
    if (jules_urban_mod::l_urban2t) {
      for (l = 1; l <= lf; ++l) {
        const int i = LS.land_index(l);
        LS.urban_wrr_gb(l) = at(urbwrr, m2d(1, i));
        LS.urban_hwr_gb(l) = at(urbhwr, m2d(1, i));
        LS.urban_hgt_gb(l) = at(urbhgt, m2d(1, i));
        LS.urban_ztm_gb(l) = at(urbztm, m2d(1, i));
        LS.urban_disp_gb(l) = at(urbdisp, m2d(1, i));
      }
      // generate_anthropogenic_heat (anthrop_heat_option dukes, l_360 false, l_anthrop_heat_use_wrr false)
      if (jules_urban_mod::l_anthrop_heat_src) {
        using jules_surface_types_mod::urban_canyon;
        using jules_surface_types_mod::urban_roof;
        if (jules_urban_mod::anthrop_heat_flanner || jules_urban_mod::l_anthrop_heat_use_wrr)
          throw std::runtime_error("jules_exp: anthrop_heat flanner / use_wrr not ported");
        static const double urban_month[12] = {25.1447, 23.4529, 24.6175, 20.7802, 18.8677, 18.1567,
                                               17.1881, 16.6732, 18.5490, 20.7435, 22.9870, 26.1500};
        const double dpm = double(365) / 12.0;
        double mm = day_of_year / dpm - 0.5;
        int im = int(mm);
        mm = mm - im;
        im = im + 1;
        int im1 = im + 1;
        if (im == 0) im = 12;
        else if (im1 == 13) im1 = 1;
        const double ah = mm * urban_month[im1 - 1] + (1.0 - mm) * urban_month[im - 1];
        const double scale = jules_urban_mod::anthrop_heat_scale;
        for (int k = 1; k <= LS.surft_pts(urban_canyon); ++k) {
          const int ll = LS.surft_index(k, urban_canyon);
          const double furb = LS.frac_surft(ll, urban_canyon) + LS.frac_surft(ll, urban_roof);
          LS.anthrop_heat_surft(ll, urban_canyon) =
              ah * furb / (LS.frac_surft(ll, urban_canyon) + scale * LS.frac_surft(ll, urban_roof));
          LS.anthrop_heat_surft(ll, urban_roof) = scale * LS.anthrop_heat_surft(ll, urban_canyon);
        }
      }
    }
    sparm(lf, n_land_tile, LS.surft_pts, LS.surft_index, LS.frac_surft, LS.canht_pft, LS.lai_pft, LS.z0m_soil_gb,
          LS.catch_snow_surft, LS.catch_surft, LS.z0_surft, LS.z0h_bare_surft, LS.urban_ztm_gb);
    for (l = 1; l <= lf; ++l) {
      const int i = LS.land_index(l);
      LS.albsoil_soilt(l, 1) = at(soil_albedo, m2d(1, i));
      for (int m = 1; m <= sm_levels; ++m) {
        LS.smvcwt_soilt(l, 1, m) = at(soil_moist_wilt, m2d(1, i));
        LS.smvccl_soilt(l, 1, m) = at(soil_moist_crit, m2d(1, i));
        LS.smvcst_soilt(l, 1, m) = at(soil_moist_sat, m2d(1, i));
        LS.sathh_soilt(l, 1, m) = at(soil_suction_sat, m2d(1, i));
        LS.bexp_soilt(l, 1, m) = at(clapp_horn_b, m2d(1, i));
        LS.t_soil_soilt(l, 1, m) = at(soil_temperature, msoil(1, i) + m - 1);
        LS.sthu_soilt(l, 1, m) = at(unfrozen_soil_moisture, msoil(1, i) + m - 1);
        LS.sthf_soilt(l, 1, m) = at(frozen_soil_moisture, msoil(1, i) + m - 1);
        LS.hcon_soilt(l, 1, m) = at(soil_thermal_cond, m2d(1, i));
      }
      if (LS.smvcst_soilt(l, 1, 1) > 0.0) LS.l_soil_point(l) = true;
    }
    // Scaling factors needed for use in surface exchange code
    if (jules_radiation_mod::l_albedo_obs) {
      const int rad_nband = jules_radiation_mod::l_spec_albedo ? 2 : 1;
      for (l = 1; l <= lf; ++l) {
        const int i = LS.land_index(l);
        if (flandg(i, 1) > 0.0)
          for (int nb = 1; nb <= rad_nband; ++nb)
            for (int ii = 1; ii <= n_land_tile; ++ii)
              LS.albobs_scaling_surft(l, ii, nb) = at(albedo_obs_scaling, mscal(1, i) + n_land_tile * (nb - 1) + ii - 1);
      }
    }
    for (int i = 1; i <= n; ++i) LS.cosz_ij(i, 1) = at(cos_zen_angle, m2d(1, i));
    for (l = 1; l <= lf; ++l) {
      const int i = LS.land_index(l);
      for (int nn = 1; nn <= n_land_tile; ++nn) {
        LS.sw_surft(l, nn) = at(sw_down_surf, m2d(1, i)) - at(sw_up_tile, mtile(1, i) + nn - 1);
        LS.emis_surft(l, nn) = 1.0 - at(tile_lw_grey_albedo, mtile(1, i) + nn - 1);
      }
    }
    for (int nn = 1; nn <= n_land_tile; ++nn) LS.l_emis_surft_set(nn) = true;
    for (l = 1; l <= lf; ++l) LS.o3_gb(l) = at(ozone, mwth(1, LS.land_index(l)));
    for (l = 1; l <= lf; ++l) {
      const int i = LS.land_index(l);
      LS.ho2r2_orog_gb(l) = at(peak_to_trough_orog, m2d(1, i));
      LS.sil_orog_land_gb(l) = at(silhouette_area_orog, m2d(1, i));
      LS.gs_gb(l) = at(surface_conductance, m2d(1, i));
      for (int nn = 1; nn <= n_land_tile; ++nn)
        LS.canopy_surft(l, nn) = at(canopy_water, mtile(1, i) + nn - 1);
      int i_snow = 0;
      for (int nn = 1; nn <= n_land_tile; ++nn) {
        LS.snow_surft(l, nn) = at(tile_snow_mass, mtile(1, i) + nn - 1);
        LS.nsnow_surft(l, nn) = at(n_snow_layers, mtile(1, i) + nn - 1);
        LS.snowdepth_surft(l, nn) = at(snow_depth, mtile(1, i) + nn - 1);
        for (int j = 1; j <= nsmax; ++j) {
          LS.ds_surft(l, nn, j) = at(snow_layer_thickness, msnow(1, i) + i_snow);
          LS.sice_surft(l, nn, j) = at(snow_layer_ice_mass, msnow(1, i) + i_snow);
          LS.sliq_surft(l, nn, j) = at(snow_layer_liq_mass, msnow(1, i) + i_snow);
          LS.tsnow_surft(l, nn, j) = at(snow_layer_temp, msnow(1, i) + i_snow);
          ++i_snow;
        }
      }
    }
  }
  A2<double> photosynth_act_rad(1, n, 1, 1, 0.0);
  const bool have_land = land_field > 0;
  const int ssi_pts = n;
  for (int i = 1; i <= n; ++i) {
    if (flandg(i, 1) < 1.0) ainfo.ssi_index(i) = i;
    ainfo.fssi_ij(i, 1) = 1.0 - flandg(i, 1);
  }
  int sea_pts = 0;
  for (int i = 1; i <= n; ++i) {
    if (ainfo.ssi_index(i) > 0) {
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

  // surface temperatures
  A2<double> tstar_sice(1, n, 1, 1);
  for (int i = 1; i <= n; ++i) {
    if (at(tile_fraction, tile_st(1, 1, i) + first_sea_tile - 1) > 0.0) {
      coast.tstar_sea_ij(i, 1) = at(tile_temperature, mtile(1, i) + first_sea_tile - 1);
    } else {
      coast.tstar_sea_ij(i, 1) = water_constants_mod::tfs;
    }
  }
  for (int i = 1; i <= n; ++i) {
    tstar_sice(i, 1) = 0.0;
    if (ainfo.ice_fract_ij(i, 1) > 0.0) {
      for (int nn = first_sea_ice_tile; nn <= first_sea_ice_tile + n_sea_ice_tile - 1; ++nn) {
        const int i_sice = nn - first_sea_ice_tile + 1;
        coast.tstar_sice_sicat(i, 1, i_sice) = at(tile_temperature, mtile(1, i) + nn - 1);
        tstar_sice(i, 1) = tstar_sice(i, 1) + ainfo.ice_fract_ncat_sicat(i, 1, i_sice) *
                                                  coast.tstar_sice_sicat(i, 1, i_sice) / ainfo.ice_fract_ij(i, 1);
      }
    }
  }
  for (int i = 1; i <= n; ++i) {
    coast.tstar_ssi_ij(i, 1) =
        (1.0 - ainfo.ice_fract_ij(i, 1)) * coast.tstar_sea_ij(i, 1) + ainfo.ice_fract_ij(i, 1) * tstar_sice(i, 1);
    fluxes.tstar_ij(i, 1) = flandg(i, 1) * tstar_land(i, 1) + (1.0 - flandg(i, 1)) * coast.tstar_ssi_ij(i, 1);
  }

  for (int i = 1; i <= n; ++i) {
    if (ainfo.ice_fract_ij(i, 1) > 0.0) {
      for (int nn = 1; nn <= n_sea_ice_tile; ++nn) {
        progs.k_sice_sicat(i, 1, nn) = at(sea_ice_conductivity, msice(1, i) + nn - 1);
        ainfo.ti_cat_sicat(i, 1, nn) = at(sea_ice_temperature, msice(1, i) + nn - 1);
        progs.ti_sicat(i, 1, 1) =
            progs.ti_sicat(i, 1, 1) + ainfo.ice_fract_ncat_sicat(i, 1, nn) * ainfo.ti_cat_sicat(i, 1, nn) / ainfo.ice_fract_ij(i, 1);
      }
    }
  }
  for (int i = 1; i <= n; ++i) forcing.lw_down_ij(i, 1) = at(lw_down_surf, m2d(1, i));
  // topography 'horizon': the skyview factor corrects the net surface longwave (solinc_data's sky, l_skyview)
  if (radiation_config_mod::topography == "horizon") {
    LS.sky = A2<double>(1, n, 1, 1, 0.0);
    for (int i = 1; i <= n; ++i) LS.sky(i, 1) = at(skyview, m2d(1, i));
    LS.l_skyview = true;
  }

  // radiation
  for (int i = 1; i <= n; ++i) {
    fluxes.sw_sea(i) = at(sw_down_surf, m2d(1, i)) - at(sw_up_tile, mtile(1, i) + first_sea_tile - 1);
    photosynth_act_rad(i, 1) = at(sw_down_blue_surf, m2d(1, i));
    // l_sice_swpen is .false.
    for (int nn = first_sea_ice_tile; nn <= first_sea_ice_tile + n_sea_ice_tile - 1; ++nn) {
      const int i_sice = nn - first_sea_ice_tile + 1;
      at(sea_ice_pensolar, msice(1, i) + i_sice - 1) = 0.0;
    }
    for (int nn = first_sea_ice_tile; nn <= first_sea_ice_tile + n_sea_ice_tile - 1; ++nn) {
      const int i_sice = nn - first_sea_ice_tile + 1;
      fluxes.sw_sicat(i, i_sice) = at(sw_down_surf, m2d(1, i)) - at(sw_up_tile, mtile(1, i) + nn - 1) -
                                   at(sea_ice_pensolar, msice(1, i) + i_sice - 1);
    }
  }

  // level heights
  A2<double> z1_uv_top(1, n, 1, 1), z1_tq_top(1, n, 1, 1);
  for (int i = 1; i <= n; ++i) {
    ainfo.z1_tq_ij(i, 1) = at(height_wth, mwth(1, i) + k_blend_tq) - at(height_wth, mwth(1, i));
    ainfo.z1_uv_ij(i, 1) = at(height_w3, mw3(1, i) + k_blend_uv - 1) - at(height_wth, mwth(1, i));
    z1_uv_top(i, 1) = at(height_wth, mwth(1, i) + 1) - at(height_wth, mwth(1, i));
    z1_tq_top(i, 1) = at(height_w3, mw3(1, i) + 1) - at(height_wth, mwth(1, i));
  }

  if (have_land) {
    int l = 0;
    for (int i = 1; i <= n; ++i) {
      if (flandg(i, 1) > 0.0) {
        ++l;
        const double fl = flandg(i, 1);
        if ((jules_sea_seaice_mod::l_ctile && fl > 0.0 && fl < 1.0)) {
          jules_vars.z_land_ij(i, 1) = (at(height_wth, mwth(1, i)) + planet_constants_mod::planet_radius) -
                                       planet_constants_mod::planet_radius;
          if (jules_vars.z_land_ij(i, 1) < 0.0) jules_vars.z_land_ij(i, 1) = 0.0;
        }
      }
    }
  }

  // thermodynamic variables and pressure
  A2<double> temperature(1, n, 1, 1), bulk_cloud_fraction(1, n, 1, 1), p_theta_levels(1, n, 0, 1),
      q(1, n, 0, 1), qcl(1, n, 0, 1), qcf(1, n, 0, 1);
  for (int i = 1; i <= n; ++i) {
    temperature(i, 1) = at(theta_in_wth, mwth(1, i) + k_blend_tq) * at(exner_in_wth, mwth(1, i) + k_blend_tq);
    q(i, 1) = at(m_v_n, mwth(1, i) + k_blend_tq);
    qcl(i, 1) = at(m_cl_n, mwth(1, i) + k_blend_tq);
    if (bl_option_mod::l_noice_in_turb) {
      qcf(i, 1) = 0.0;
      bulk_cloud_fraction(i, 1) = at(cf_liquid, mwth(1, i) + k_blend_tq);
    } else {
      qcf(i, 1) = at(m_cf_n, mwth(1, i) + k_blend_tq);
      bulk_cloud_fraction(i, 1) = at(cf_bulk, mwth(1, i) + k_blend_tq);
    }
    forcing.qw_1_ij(i, 1) = q(i, 1) + qcl(i, 1) + qcf(i, 1);
    forcing.tl_1_ij(i, 1) = temperature(i, 1) - lcrcp * qcl(i, 1) - lsrcp * qcf(i, 1);
    p_theta_levels(i, 1) = p_zero * frpow(at(exner_in_wth, mwth(1, i) + k_blend_tq), 1.0 / kappa);
    forcing.pstar_ij(i, 1) = p_zero * frpow(at(exner_in_wth, mwth(1, i) + 0), 1.0 / kappa);
  }

  // surface forcing: iseasurfalg == iseasurfalg_specified_roughness
  const bool l_spec_z0 = jules_sea_seaice_mod::specified_roughness;
  A2<double> z0m_specified(1, n, 1, 1), z0h_specified(1, n, 1, 1);
  if (l_spec_z0) {
    for (int i = 1; i <= n; ++i) {
      z0m_specified(i, 1) = jules_sea_seaice_mod::z0m_specified;
      z0h_specified(i, 1) = jules_sea_seaice_mod::z0h_specified;
    }
    for (int i = 1; i <= n; ++i) at(z0msea_2d, m2d(1, i)) = z0m_specified(i, 1);
  }

  // things saved from one timestep to the next
  A2<double> ddmfx(1, n, 1, 1);
  for (int i = 1; i <= n; ++i) {
    jules_vars.zh(i, 1) = at(zh_2d, m2d(1, i));
    progs.z0msea_ij(i, 1) = at(z0msea_2d, m2d(1, i));
    ddmfx(i, 1) = at(dd_mf_cb, m2d(1, i));
  }

  strnewsfdiag sf_diag;
  sf_diag.suv10m_n = true;
  sf_diag.l_z0h_eff_gb = z0h_eff_wanted;
  sf_diag.l_z0m_gb = true;
  sf_diag.l_t10m = chr10m_wanted;
  sf_diag.l_q10m = chr10m_wanted;
  // alloc_sf_expl (model_type = mt_lfric leaves the switches alone)
  sf_diag.z0m_gb = A2<double>(1, n, 1, 1);
  sf_diag.z0h_eff_gb = A2<double>(1, z0h_eff_wanted ? n : 1, 1, 1);
  sf_diag.cdr10m_n = A2<double>(1, nh, 1, 1);
  sf_diag.cd10m_n = A2<double>(1, nh, 1, 1);
  sf_diag.chr10m = A2<double>(1, chr10m_wanted ? n : 1, 1, 1);

  A2<double> bt(1, n, 1, 1), bq(1, n, 1, 1), bt_cld(1, n, 1, 1), bq_cld(1, n, 1, 1), bt_blend(1, n, 1, 1),
      bq_blend(1, n, 1, 1), a_qs(1, n, 1, 1), a_dqsdt(1, n, 1, 1), dqsdt(1, n, 1, 1);
  buoy_tq(n, 1, p_theta_levels, temperature, q, qcf, qcl, bulk_cloud_fraction, bt, bq, bt_cld, bq_cld, bt_blend,
          bq_blend, a_qs, a_dqsdt, dqsdt);

  // surface scheme
  A2<double> fqw(1, n, 1, 1), ftl(1, n, 1, 1), rhokh(1, n, 1, 1), rhokm(1, nh, 1, 1), rhokm_land(1, nh, 1, 1),
      rhokm_ssi(1, nh, 1, 1), cdr10m(1, nh, 1, 1), rhostar(1, n, 1, 1), recip_l_mo_sea(1, n, 1, 1),
      rib_gb(1, n, 1, 1), fb_surf(1, n, 1, 1), ustargbm(1, n, 1, 1), t1_sd(1, n, 1, 1), q1_sd(1, n, 1, 1),
      vshr(1, n, 1, 1), alpha1_sea(1, n, 1, 1), ashtf_prime_sea(1, n, 1, 1), rhokh_sea(1, n, 1, 1),
      dtstar_sea(1, n, 1, 1), z0hssi(1, n, 1, 1), z0mssi(1, n, 1, 1), chr1p5m_sice(1, n, 1, 1),
      charnock_w(1, n, 1, 1);
  A3<double> radnet_sice(1, n, 1, 1, 1, nice_use), alpha1_sice(1, n, 1, 1, 1, nice_use),
      ashtf_prime(1, n, 1, 1, 1, nice_use), rhokh_sice(1, n, 1, 1, 1, nice_use),
      dtstar_sice(1, n, 1, 1, 1, nice_use);
  SurfCoupleExplicitFields f;
  f.bq_1 = bq_blend;
  f.bt_1 = bt_blend;
  f.fqw_1 = fqw;
  f.ftl_1 = ftl;
  f.rhokm_1 = rhokm;
  f.rhokm_land = rhokm_land;
  f.rhokm_ssi = rhokm_ssi;
  f.cdr10m = cdr10m;
  f.alpha1_sea = alpha1_sea;
  f.ashtf_prime_sea = ashtf_prime_sea;
  f.rhokh = rhokh;
  f.rhokh_sea = rhokh_sea;
  f.dtstar_sea = dtstar_sea;
  f.z0hssi = z0hssi;
  f.z0mssi = z0mssi;
  f.chr1p5m_sice = chr1p5m_sice;
  f.charnock_w = charnock_w;
  f.flandg = flandg;
  f.z1_uv_top = z1_uv_top;
  f.z1_tq_top = z1_tq_top;
  f.ddmfx = ddmfx;
  f.recip_l_mo_sea = recip_l_mo_sea;
  f.rib = rib_gb;
  f.flandfac = flandfac;
  f.fseafac = fseafac;
  f.fb_surf = fb_surf;
  f.u_s = ustargbm;
  f.t1_sd = t1_sd;
  f.q1_sd = q1_sd;
  f.rhostar = rhostar;
  f.vshr = vshr;
  f.radnet_sice = radnet_sice;
  f.alpha1_sice = alpha1_sice;
  f.ashtf_prime = ashtf_prime;
  f.rhokh_sice = rhokh_sice;
  f.dtstar_sice = dtstar_sice;
  f.photosynth_act_rad = photosynth_act_rad;
  if (have_land) f.land = &LS;
  f.z0m_scm = z0m_specified;
  f.z0h_scm = z0h_specified;
  surf_couple_explicit(land_field, nice_use, ssi_pts, sea_pts, l_spec_z0, sf_diag, f, ainfo, coast, jules_vars,
                       fluxes, forcing, progs);

  if (bl_option_mod::flux_bc_opt > bl_option_mod::interactive_fluxes) {
    // Surface fluxes calculated in SFEXPL are substituted with forcing values.
    if (bl_option_mod::flux_bc_opt == bl_option_mod::specified_fluxes_cd)
      throw std::runtime_error("jules_exp: flux_bc_opt = specified_fluxes_cd not ported");
    for (int i = 1; i <= n; ++i) {
      // Converts fluxes from W/m^2 to rho*K/s
      const double rholem = rhostar(i, 1);
      fqw(i, 1) = (rhostar(i, 1) * flux_e) / (lc * rholem);
      ftl(i, 1) = (rhostar(i, 1) * flux_h) / (cp * rholem);
      fb_surf(i, 1) = g * (bt_blend(i, 1) * ftl(i, 1) + bq_blend(i, 1) * fqw(i, 1)) / rhostar(i, 1);
      recip_l_mo_sea(i, 1) = -vkman * fb_surf(i, 1) / (ustargbm(i, 1) * ustargbm(i, 1) * ustargbm(i, 1));
      double w_m = 0.0;
      double tv1_sd = 0.0;
      if (fb_surf(i, 1) > 0.0) {
        w_m = frpow(0.25 * jules_vars.zh(i, 1) * fb_surf(i, 1) + ustargbm(i, 1) * ustargbm(i, 1) * ustargbm(i, 1),
                    bl_option_mod::one_third);
        t1_sd(i, 1) = 1.93 * ftl(i, 1) / (rhostar(i, 1) * w_m);
        q1_sd(i, 1) = 1.93 * fqw(i, 1) / (rhostar(i, 1) * w_m);
        tv1_sd = temperature(i, 1) * (bt_blend(i, 1) * t1_sd(i, 1) + bq_blend(i, 1) * q1_sd(i, 1));
        t1_sd(i, 1) = fmax2(0.0, t1_sd(i, 1));
        q1_sd(i, 1) = fmax2(0.0, q1_sd(i, 1));
        if (tv1_sd <= 0.0) {
          t1_sd(i, 1) = 0.0;
          q1_sd(i, 1) = 0.0;
        }
      } else {
        t1_sd(i, 1) = 0.0;
        q1_sd(i, 1) = 0.0;
      }
    }
    for (int l = 1; l <= land_field; ++l)
      for (int nn = 1; nn <= n_land_tile; ++nn) {
        LS.fqw_surft(l, nn) = fqw(LS.land_index(l), 1);
        LS.ftl_surft(l, nn) = ftl(LS.land_index(l), 1);
      }
    if (bl_option_mod::flux_bc_opt == bl_option_mod::specified_fluxes_only) {
      // recalculate the surface temperature here to be consistent with fixed fluxes
      using planet_constants_mod::grcp;
      using planet_constants_mod::r;
      using planet_constants_mod::repsilon;
      A2<double> qs_star(1, n, 1, 1);
      for (int i = 1; i <= n; ++i) {
        // start with simple extrapolation from level 1
        fluxes.tstar_ij(i, 1) = temperature(i, 1) + grcp * ainfo.z1_tq_ij(i, 1);
        qsat_mix(&qs_star(i, 1), &fluxes.tstar_ij(i, 1), &forcing.pstar_ij(i, 1), 1);
        const double dqsdt_star = repsilon * lc * qs_star(i, 1) / (r * fluxes.tstar_ij(i, 1) * fluxes.tstar_ij(i, 1));
        const double theta1 = temperature(i, 1) * frpow(p_zero / p_theta_levels(i, 1), kappa);
        const double wthvbar =
            theta1 * (1.0 + c_virtual * q(i, 1) - qcl(i, 1) - qcf(i, 1)) * fb_surf(i, 1) / g;
        const double ch = rhokh(i, 1) / (vshr(i, 1) * rhostar(i, 1));
        // Now more complicated formula based on fluxes
        fluxes.tstar_ij(i, 1) =
            (theta1 + wthvbar / (ch * fmax2(0.1, vshr(i, 1))) -
             c_virtual * theta1 * (qs_star(i, 1) - q(i, 1) - dqsdt_star * fluxes.tstar_ij(i, 1))) /
            (frpow(p_zero / forcing.pstar_ij(i, 1), kappa) + c_virtual * theta1 * dqsdt_star);
        tstar_land(i, 1) = fluxes.tstar_ij(i, 1);
        coast.tstar_sea_ij(i, 1) = fluxes.tstar_ij(i, 1);
        for (int k = 1; k <= nice_use; ++k) coast.tstar_sice_sicat(i, 1, k) = fluxes.tstar_ij(i, 1);
        coast.tstar_ssi_ij(i, 1) = fluxes.tstar_ij(i, 1);
      }
    }
  }

  // dust: the CLASSIC dust emission fluxes (l_dust_flux_only, i_dust = i_dust_flux for glomap_mode ukca and dust_and_clim)
  A3<double> dust_flux(1, n, 1, 1, 1, ndiv);
  for (int k = 1; k <= ndiv; ++k)
    for (int i = 1; i <= n; ++i) dust_flux(i, 1, k) = 0.0;
  if (have_land && (aerosol_config_mod::glomap_mode == aerosol_config_mod::glomap_mode_ukca ||
      aerosol_config_mod::glomap_mode == aerosol_config_mod::glomap_mode_dust_and_clim)) {
    const int lf = land_field;
    const int ntiles = n_land_tile;
    A1<double> rhostar_land(1, lf), sand_land(1, lf), clay_land(1, lf), dust_emsc_land(1, lf), fland_l(1, lf);
    A2<double> mrel_land(1, lf, 1, ndivl), soil_layer_moisture(1, lf, 1, sm_levels);
    for (int l = 1; l <= lf; ++l) {
      const int i = LS.land_index(l);
      fland_l(l) = flandg(i, 1);
      rhostar_land(l) = rhostar(i, 1);
      sand_land(l) = at(soil_sand_2d, m2d(1, i));
      clay_land(l) = at(soil_clay_2d, m2d(1, i));
      for (int k = 1; k <= ndivl; ++k) mrel_land(l, k) = at(dust_div_mrel, mdust(1, i) + k - 1);
      dust_emsc_land(l) = 1.0;
      for (int m = 1; m <= sm_levels; ++m) soil_layer_moisture(l, m) = at(soil_moisture, msoil(1, i) + m - 1);
    }
    A3<double> dust_flux_surft(1, lf, 1, ntiles, 1, ndiv);
    dust_srce(lf, ntiles, LS.surft_pts.view(), LS.surft_index.view(), fland_l.view(), LS.tstar_surft.view(),
              rhostar_land.view(), soil_layer_moisture.view(), LS.snow_surft.view(), LS.u_s_std_surft.view(),
              mrel_land.view(), clay_land.view(), sand_land.view(), LS.ho2r2_orog_gb.view(), dust_emsc_land.view(),
              dust_flux_surft.view());
    A2<double> dust_emiss_frac(1, lf, 1, ntiles);
    dust_calc_emiss_frac(lf, ntiles, LS.surft_pts.view(), LS.surft_index.view(), LS.frac_surft.view(),
                         LS.lai_pft.view(), dust_emiss_frac.view());
    for (int idiv = 1; idiv <= ndiv; ++idiv)
      for (int m = 1; m <= ntiles; ++m)
        for (int k = 1; k <= LS.surft_pts(m); ++k) {
          const int l = LS.surft_index(k, m);
          const int i = LS.land_index(l);
          dust_flux(i, 1, idiv) = dust_flux(i, 1, idiv) + dust_flux_surft(l, m, idiv) * dust_emiss_frac(l, m);
        }
  }

  // output fields
  for (int i = 1; i <= n; ++i) {
    at(rhostar_2d, m2d(1, i)) = rhostar(i, 1);
    at(recip_l_mo_sea_2d, m2d(1, i)) = recip_l_mo_sea(i, 1);
    at(t1_sd_2d, m2d(1, i)) = t1_sd(i, 1);
    at(q1_sd_2d, m2d(1, i)) = q1_sd(i, 1);

    // surf_interp (index 5 is not set)
    at(surf_interp, msurf(1, i) + 0) = flandg(i, 1);
    at(surf_interp, msurf(1, i) + 1) = rhokm_land(i, 1);
    at(surf_interp, msurf(1, i) + 2) = rhokm_ssi(i, 1);
    at(surf_interp, msurf(1, i) + 3) = flandfac(i, 1);
    at(surf_interp, msurf(1, i) + 4) = fseafac(i, 1);
    at(surf_interp, msurf(1, i) + 6) = fb_surf(i, 1);
    at(surf_interp, msurf(1, i) + 7) = double(k_blend_uv - 1);
    at(surf_interp, msurf(1, i) + 8) = cdr10m(i, 1);
    at(surf_interp, msurf(1, i) + 9) = sf_diag.cd10m_n(i, 1);
    at(surf_interp, msurf(1, i) + 10) = sf_diag.cdr10m_n(i, 1);

    // boundary layer
    at(rhokm_bl, mwth(1, i)) = rhokm(i, 1);
    at(rhokh_bl, mw3(1, i)) = rhokh(i, 1);
    at(moist_flux_bl, mw3(1, i)) = fqw(i, 1);
    at(heat_flux_bl, mw3(1, i)) = ftl(i, 1);
    at(gradrinr, mwth(1, i)) = rib_gb(i, 1);
  }

  // surface prognostics and things needed elsewhere
  for (int nn = 1; nn <= n_land_tile; ++nn) {
    for (int l = 1; l <= land_field; ++l) {
      const int i = LS.land_index(l);
      at(alpha1_tile, mtile(1, i) + nn - 1) = LS.alpha1(l, nn);
      at(fracaero_t_tile, mtile(1, i) + nn - 1) = LS.fracaero_t(l, nn);
      at(fracaero_s_tile, mtile(1, i) + nn - 1) = LS.fracaero_s(l, nn);
      at(z0h_tile, mtile(1, i) + nn - 1) = LS.z0h_surft(l, nn);
      at(z0m_tile, mtile(1, i) + nn - 1) = LS.z0m_surft(l, nn);
      at(chr1p5m_tile, mtile(1, i) + nn - 1) = LS.chr1p5m(l, nn);
      at(resfs_tile, mtile(1, i) + nn - 1) = LS.resfs(l, nn);
      at(gc_tile, mtile(1, i) + nn - 1) = LS.gc_surft(l, nn);
      at(canhc_tile, mtile(1, i) + nn - 1) = LS.canhc_surft(l, nn);
    }
    for (int m = 1; m <= LS.surft_pts(nn); ++m) {
      const int l = LS.surft_index(m, nn);
      const int i = LS.land_index(l);
      at(ashtf_prime_tile, mtile(1, i) + nn - 1) = LS.ashtf_prime_surft(l, nn);
      at(dtstar_tile, mtile(1, i) + nn - 1) = LS.dtstar_surft(l, nn);
      at(rhokh_tile, mtile(1, i) + nn - 1) = LS.rhokh_surft(l, nn);
    }
  }
  for (int nn = 1; nn <= n_land_tile; ++nn)
    for (int m = 1; m <= sm_levels; ++m) {
      const int i_tile = sm_levels * (nn - 1) + m - 1;
      for (int k = 1; k <= LS.surft_pts(nn); ++k) {
        const int l = LS.surft_index(k, nn);
        at(tile_water_extract, msmtile(1, LS.land_index(l)) + i_tile) = LS.wt_ext_surft(l, m, nn);
      }
    }
  for (int i = 1; i <= n; ++i) {
    at(alpha1_tile, mtile(1, i) + first_sea_tile - 1) = alpha1_sea(i, 1);
    at(z0m_tile, mtile(1, i) + first_sea_tile - 1) = progs.z0msea_ij(i, 1);
  }
  for (int l = 1; l <= sea_pts; ++l) {
    const int i = ainfo.sea_index(l);
    at(ashtf_prime_tile, mtile(1, i) + first_sea_tile - 1) = ashtf_prime_sea(i, 1);
    at(dtstar_tile, mtile(1, i) + first_sea_tile - 1) = dtstar_sea(i, 1);
  }
  // only used with multi-category sea ice
  if (n_sea_ice_tile > 1)
    for (int i = 1; i <= n; ++i) at(rhokh_tile, mtile(1, i) + first_sea_tile - 1) = rhokh_sea(i, 1);
  for (int nn = first_sea_ice_tile; nn <= first_sea_ice_tile + n_sea_ice_tile - 1; ++nn) {
    const int i_sice = nn - first_sea_ice_tile + 1;
    for (int i = 1; i <= n; ++i) {
      at(alpha1_tile, mtile(1, i) + nn - 1) = alpha1_sice(i, 1, i_sice);
      at(rhokh_tile, mtile(1, i) + nn - 1) = rhokh_sice(i, 1, i_sice);
    }
    for (int l = 1; l <= ainfo.sice_pts_ncat(i_sice); ++l) {
      const int i = ainfo.sice_index_ncat(l, i_sice);
      at(ashtf_prime_tile, mtile(1, i) + nn - 1) = ashtf_prime(i, 1, i_sice);
      at(dtstar_tile, mtile(1, i) + nn - 1) = dtstar_sice(i, 1, i_sice);
    }
  }
  for (int i = 1; i <= n; ++i) {
    at(z0h_tile, mtile(1, i) + first_sea_ice_tile - 1) = z0hssi(i, 1);
    at(z0m_tile, mtile(1, i) + first_sea_ice_tile - 1) = z0mssi(i, 1);
    at(chr1p5m_tile, mtile(1, i) + first_sea_ice_tile - 1) = chr1p5m_sice(i, 1);
    at(blend_height_tq, m2d(1, i)) = k_blend_tq;
    at(z0m_eff, m2d(1, i)) = jules_vars.z0m_eff_ij(i, 1);
    at(ustar, m2d(1, i)) = ustargbm(i, 1);
  }

  for (int l = 1; l <= land_field; ++l) at(soil_moist_avail, m2d(1, LS.land_index(l))) = LS.smc_soilt(l, 1);
  for (int nn = 1; nn <= npft; ++nn)
    for (int l = 1; l <= land_field; ++l)
      at(snow_unload_rate, mpft(1, LS.land_index(l)) + nn - 1) = LS.unload_backgrnd_pft(l, nn);
  for (int nn = 1; nn <= n_land_tile; ++nn)
    for (int l = 1; l <= land_field; ++l) {
      const int i = LS.land_index(l);
      at(tile_temperature, mtile(1, i) + nn - 1) = LS.tstar_surft(l, nn);
      at(tile_heat_flux, mtile(1, i) + nn - 1) = LS.ftl_surft(l, nn);
      at(tile_moisture_flux, mtile(1, i) + nn - 1) = LS.fqw_surft(l, nn);
    }
  for (int l = 1; l <= land_field; ++l) {
    const int i = LS.land_index(l);
    at(net_prim_prod, m2d(1, i)) = LS.npp_gb(l);
    at(surface_conductance, m2d(1, i)) = LS.gs_gb(l);
    at(thermal_cond_wet_soil, m2d(1, i)) = LS.hcons_soilt(l);
  }
  if (soil_respiration)
    for (int l = 1; l <= land_field; ++l)
      at(soil_respiration, m2d(1, LS.land_index(l))) = LS.resp_s_soilt(l, 1, 1, 1);
  if (gross_prim_prod) {
    for (int i = 1; i <= n; ++i) at(gross_prim_prod, m2d(1, i)) = 0.0;
    for (int l = 1; l <= land_field; ++l) at(gross_prim_prod, m2d(1, LS.land_index(l))) = LS.gpp_gb(l);
  }

  // sea temperature
  for (int i = 1; i <= n; ++i) at(tile_temperature, mtile(1, i) + first_sea_tile - 1) = coast.tstar_sea_ij(i, 1);
  for (int nn = first_sea_ice_tile; nn <= first_sea_ice_tile + n_sea_ice_tile - 1; ++nn) {
    const int i_sice = nn - first_sea_ice_tile + 1;
    for (int i = 1; i <= n; ++i) {
      at(tile_temperature, mtile(1, i) + nn - 1) = coast.tstar_sice_sicat(i, 1, i_sice);
      at(tile_heat_flux, mtile(1, i) + nn - 1) = fluxes.ftl_sicat(i, 1, i_sice);
      at(tile_moisture_flux, mtile(1, i) + nn - 1) = fluxes.fqw_sicat(i, 1, i_sice);
    }
  }

  for (int i = 1; i <= n; ++i) {
    at(z0m_2d, m2d(1, i)) = sf_diag.z0m_gb(i, 1);
    at(z0msea_2d, m2d(1, i)) = progs.z0msea_ij(i, 1);
  }

  for (int nn = 1; nn <= ndiv; ++nn)
    for (int i = 1; i <= n; ++i) at(dust_div_flux, mdust(1, i) + nn - 1) = dust_flux(i, 1, nn);

  // optional diagnostics: only written when requested
  if (z0h_eff_wanted) throw std::runtime_error("jules_exp: z0h_eff diagnostic not ported");
  if (chr10m_wanted) throw std::runtime_error("jules_exp: chr10m diagnostic not ported");
  // soil_respiration / gross_prim_prod: land points only (and not requested here)
  (void)zh_2d;
  (void)ozone;
  (void)tile_lw_grey_albedo;
  (void)sw_down_blue_surf;
  (void)sw_direct_blue_surf;
  (void)cos_zen_angle;
  (void)rhostar_2d;
  (void)undf_wth;
  (void)undf_w3;
  (void)undf_2d;
  (void)undf_tile;
  (void)undf_pft;
  (void)undf_sice;
  (void)undf_snow;
  (void)undf_soil;
  (void)undf_surf;
  (void)undf_smtile;
  (void)undf_scal;
  (void)undf_dust;
  (void)ndf_pft;
  (void)ndf_snow;
  (void)ndf_soil;
  (void)ndf_smtile;
  (void)ndf_scal;
  });
}

namespace {

// The optional diagnostic fields are empty_real_data (a field of size 1) when not requested.
double* opt(kcap::Record& r, const char* name) {
  kcap::Array& a = r.get(name);
  return a.count() <= 1 ? nullptr : a.r8();
}

#ifdef KOKKOS_ENABLE_CUDA
// 8-byte words per column of the interleaved arena: the arrays over the tiles, plant types, soil and snow layers and canopy layers that
// one column has at a time, counted generously (LFRIC_MDEV_PEAK prints the use; an arena that runs out stops the kernel).
std::size_t jules_exp_words() {
  const std::size_t tiles = jules_surface_types_mod::ntype + 4, pft = jules_surface_types_mod::npft, soil = jules_soil_mod::sm_levels,
                    snow = jules_snow_mod::nsmax, layers = std::max(jules_vegetation_mod::ilayers, 0) + 1,
                    ice = jules_sea_seaice_mod::nice_use;
  return 160 * tiles + 64 * pft + 64 * soil + 24 * tiles * snow + 8 * tiles * soil + 12 * pft * layers + 12 * layers + 80 * ice + 1024;
}

// Runs the columns on the device; false when this call needs the host code: optional diagnostics, or an option the host code refuses
// (surface_host::device_options_ok, generated with the device copy from the refusals' conditions: tools/gen_surface_device.py stops
// when a refusal has none).
bool run_device(kcap::Record& r) {
  using devrun::DeviceTiming;
  if (opt(r, "z0h_eff") || opt(r, "chr10m")) return false;
  const int32_t ncells = r.i4s("ncells");
  if (ncells < 1) return true;
  bool land = false;
  {
    namespace jc = jules_control_init_mod;
    const double* tile_fraction = r.r8("tile_fraction");
    const int32_t* map = r.i4("map_adspc2_tile_fraction");
    const int32_t ndf = r.i4s("ndf_adspc2_tile_fraction");
    for (int i = 0; i < ncells && !land; ++i)
      for (int nn = 0; nn < jc::n_land_tile; ++nn) land = land || tile_fraction[map[std::size_t(i) * ndf] + nn - 1] > 0.0;
  }
  const std::vector<double> z0h_z0m = z0h_z0m_tiles();
  if (!surface_host::device_options_ok(land) || !surface_host::tables_fit(z0h_z0m)) return false;

  // LFRIC_SURFACE_TIMING=1: the split of the time (support/device_run.hpp); LFRIC_SURFACE_STAGE=0: the managed fields in place
  static DeviceTiming timing("jules_exp", "LFRIC_SURFACE_TIMING");
  static const bool staged = !devrun::environment_is("LFRIC_SURFACE_STAGE", '0');
  timing.start(ncells);
  sdev::JulesExpDevice f;
  devrun::DeviceArrays arrays(r, staged);
  sdev::bind_arguments(r, arrays, f);
  // the fields the coastal stencil reads from neighbouring cells, built by the host for the whole domain
  const surface_host::WholeDomainHost whole = surface_host::whole_domain(r);
  f.whole = whole.w;
  std::vector<double> wide[5];
  if (jules_sea_seaice_mod::buddy_sea_on) {
    const A2<double>* from[5] = {&whole.flandg_all, &whole.u_1_all, &whole.v_1_all, &whole.u_0_all, &whole.v_0_all};
    const double** to[5] = {&f.whole.flandg_all, &f.whole.u_1_all, &f.whole.v_1_all, &f.whole.u_0_all, &f.whole.v_0_all};
    for (int k = 0; k < 5; ++k) {
      wide[k].assign(from[k]->v.begin(), from[k]->v.end());
      arrays.in(wide[k], *to[k]);
    }
  }
  arrays.upload();
  timing.mark(DeviceTiming::upload, true);

  sdev::upload(Kokkos::DefaultExecutionSpace().cuda_stream(), z0h_z0m, radiation_config_mod::topography == "horizon");
  const std::size_t words = jules_exp_words();
  const std::size_t fit = (std::size_t(256) << 20) / (words * 8) / devarena::column_lanes * devarena::column_lanes;
  const int chunk = int(std::max<std::size_t>(devarena::column_lanes, std::min<std::size_t>(8192, fit)));
  static devarena::DeviceBuffer arena_buffer;
  void* arena = arena_buffer.get(devarena::interleaved_bytes(std::min(chunk, int(ncells)), words));
  int last = 0;
  for (int first = 0; first < ncells; first += chunk) {
    f.first = first;
    last = std::min(chunk, ncells - first);
    devarena::column_launch_interleaved(f, last, arena, words);
  }
  timing.mark(DeviceTiming::launch, false);
  timing.mark(DeviceTiming::kernel, true);
  if (std::getenv("LFRIC_MDEV_PEAK"))
    std::fprintf(stderr, "jules_exp device: arena peak %zu of %zu words, %d columns\n",
                 devarena::interleaved_peak(arena, last, words), words, int(ncells));
  arrays.copy_back();
  devphys::wait();
  timing.mark(DeviceTiming::copy_back, false);
  timing.stop();
  return true;
}
#endif  // KOKKOS_ENABLE_CUDA

void run(kcap::Record& r, const kcap::Context& ctx) {
  const lfric::NamelistFile& nml = ctx.config;
  if (nml.get_string("section_choice", "surface") != "jules")
    throw std::runtime_error("jules_exp: surface scheme other than jules not ported");
  radiation_config_mod::init_topography(nml);
  planet_constants_mod::init(nml);
  planet_constants_mod::init_radius(nml);
  timestep_mod::init(nml);
  bl_option_mod::init(nml);
  jules_control_init_mod::init(nml);
  jules_sea_seaice_mod::init_explicit(nml);
  jules_surface_mod::init_explicit(nml);
  jules_science_fixes_mod::init();
  jules_snow_mod::init_canopy_snow(nml);
  physiol_init(nml);
  gas_calc_all_mod::init(nml);
  jules_surface_mod::init_tiles(nml);
  jules_surface_types_mod::init_albedo(nml);
  jules_urban_mod::init(nml);
  {
    // c_z0h_z0m
    const int npft = nml.get_int("jules_surface_types", "npft");
    g_z0h_z0m.assign(npft, 0.0);
    for (int k = 0; k < nml.group_count("jules_pftparm"); ++k) {
      const lfric::NamelistFile g = nml.instance("jules_pftparm", k);
      const std::string name = g.get_string("jules_pftparm", "pft_name_io");
      int i = 0;
      for (const char* kk : {"brd_leaf", "ndl_leaf", "c3_grass", "c4_grass", "shrub"})
        if (name == kk) i = nml.get_int("jules_surface_types", kk);
      g_z0h_z0m[i - 1] = g.get_real("jules_pftparm", "z0hm_pft_io");
    }
    for (double v : nml.get_real_list("jules_nvegparm", "z0hm_nvg_io")) g_z0h_z0m.push_back(v);
  }
  c_kappai_mod::init(nml);

#ifdef KOKKOS_ENABLE_CUDA
  // Opt-in (LFRIC_SURFACE_DEVICE=1): not built, tested or timed yet (JOURNAL 2026-12-22), so the host is the default.
  static const bool want_device = devrun::environment_is("LFRIC_SURFACE_DEVICE", '1');
  if (want_device && devphys::enabled() && run_device(r)) return;
  if (want_device && std::getenv("LFRIC_MDEV_PEAK"))
    std::fprintf(stderr, "jules_exp device: host fallback (enabled=%d)\n", int(devphys::enabled()));
#endif
  jules_exp_code(
        r.i4s("nlayers"),
        r.i4s("ncells"),
        r.i4s("ncells_halo"),
        r.r8("theta"),
        r.r8("exner_in_wth"),
        r.r8("u_in_w3"),
        r.i4("u_in_w3_stencil_size"),
        r.i4("u_in_w3_stencil_dofmap"),
        r.r8("v_in_w3"),
        r.i4("u_in_w3_stencil_size"),
        r.i4("u_in_w3_stencil_dofmap"),
        r.r8("mr_n"),
        r.r8("mr_n_1"),
        r.r8("mr_n_2"),
        r.r8("height_w3"),
        r.r8("height_wth"),
        r.r8("zh"),
        r.r8("z0msea"),
        r.r8("z0m"),
        r.r8("tile_fraction"),
        r.i4("tile_fraction_stencil_size"),
        r.i4("tile_fraction_stencil_dofmap"),
        r.r8("leaf_area_index"),
        r.r8("canopy_height"),
        r.r8("peak_to_trough_orog"),
        r.r8("silhouette_area_orog"),
        r.r8("soil_albedo"),
        r.r8("soil_roughness"),
        r.r8("soil_moist_wilt"),
        r.r8("soil_moist_crit"),
        r.r8("soil_moist_sat"),
        r.r8("soil_thermal_cond"),
        r.r8("soil_suction_sat"),
        r.r8("clapp_horn_b"),
        opt(r, "soil_respiration"),
        r.r8("thermal_cond_wet_soil"),
        r.r8("sea_u_current_ptr"),
        r.i4("sea_u_current_ptr_stencil_size"),
        r.i4("sea_u_current_ptr_stencil_dofmap"),
        r.r8("sea_v_current_ptr"),
        r.i4("sea_v_current_ptr_stencil_size"),
        r.i4("sea_v_current_ptr_stencil_dofmap"),
        r.r8("sea_ice_temperature"),
        r.r8("sea_ice_conductivity"),
        r.r8("sea_ice_pensolar"),
        r.r8("sea_ice_pensolar_frac_direct"),
        r.r8("sea_ice_pensolar_frac_diffuse"),
        r.r8("tile_temperature"),
        r.r8("tile_snow_mass"),
        r.i4("n_snow_layers"),
        r.r8("snow_depth"),
        r.r8("snow_layer_thickness"),
        r.r8("snow_layer_ice_mass"),
        r.r8("snow_layer_liq_mass"),
        r.r8("snow_layer_temp"),
        r.r8("surface_conductance"),
        r.r8("canopy_water"),
        r.r8("soil_temperature"),
        r.r8("soil_moisture"),
        r.r8("unfrozen_soil_moisture"),
        r.r8("frozen_soil_moisture"),
        r.r8("tile_heat_flux"),
        r.r8("tile_moisture_flux"),
        r.r8("net_prim_prod"),
        r.r8("cos_zenith_angle"),
        r.r8("skyview"),
        r.r8("sw_up_tile"),
        r.r8("tile_lw_grey_albedo"),
        r.r8("sw_down_surf"),
        r.r8("lw_down_surf"),
        r.r8("sw_down_blue_surf"),
        r.r8("sw_direct_blue_surf"),
        r.r8("dd_mf_cb"),
        r.r8("ozone"),
        r.r8("cf_bulk"),
        r.r8("cf_liquid"),
        r.r8("rhokm_bl"),
        r.r8("surf_interp"),
        r.r8("rhokh_bl"),
        r.r8("moist_flux_bl"),
        r.r8("heat_flux_bl"),
        r.r8("gradrinr"),
        r.r8("alpha1_tile"),
        r.r8("ashtf_prime_tile"),
        r.r8("dtstar_tile"),
        r.r8("fracaero_t_tile"),
        r.r8("fracaero_s_tile"),
        r.r8("z0h_tile"),
        r.r8("z0m_tile"),
        r.r8("rhokh_tile"),
        r.r8("chr1p5m_tile"),
        r.r8("resfs_tile"),
        r.r8("gc_tile"),
        r.r8("canhc_tile"),
        r.r8("tile_water_extract"),
        r.i4("blend_height_tq"),
        r.r8("z0m_eff"),
        r.r8("ustar"),
        r.r8("soil_moist_avail"),
        r.r8("snow_unload_rate"),
        r.r8("albedo_obs_scaling"),
        r.r8("soil_clay"),
        r.r8("soil_sand"),
        r.r8("dust_mrel"),
        r.r8("dust_flux"),
        r.i4s("day_of_year"),
        r.i4s("second_of_day"),
        r.r8s("flux_e"),
        r.r8s("flux_h"),
        r.r8("urbwrr"),
        r.r8("urbhwr"),
        r.r8("urbhgt"),
        r.r8("urbztm"),
        r.r8("urbdisp"),
        r.r8("rhostar"),
        r.r8("recip_l_mo_sea"),
        r.r8("t1_sd_2d"),
        r.r8("q1_sd_2d"),
        opt(r, "gross_prim_prod"),
        opt(r, "z0h_eff"),
        opt(r, "chr10m"),
        r.i4("ocn_cpl_point"),
        r.i4s("ndf_wtheta"),
        r.i4s("undf_wtheta"),
        r.i4("map_wtheta"),
        r.i4s("ndf_w3"),
        r.i4s("undf_w3"),
        r.i4("map_w3"),
        r.i4s("ndf_adspc1_zh"),
        r.i4s("undf_adspc1_zh"),
        r.i4("map_adspc1_zh"),
        r.i4s("ndf_adspc2_tile_fraction"),
        r.i4s("undf_adspc2_tile_fraction"),
        r.i4("map_adspc2_tile_fraction"),
        r.i4s("ndf_adspc3_leaf_area_index"),
        r.i4s("undf_adspc3_leaf_area_index"),
        r.i4("map_adspc3_leaf_area_index"),
        r.i4s("ndf_adspc4_sea_ice_temperature"),
        r.i4s("undf_adspc4_sea_ice_temperature"),
        r.i4("map_adspc4_sea_ice_temperature"),
        r.i4s("ndf_adspc5_snow_layer_thickness"),
        r.i4s("undf_adspc5_snow_layer_thickness"),
        r.i4("map_adspc5_snow_layer_thickness"),
        r.i4s("ndf_adspc6_soil_temperature"),
        r.i4s("undf_adspc6_soil_temperature"),
        r.i4("map_adspc6_soil_temperature"),
        r.i4s("ndf_adspc7_surf_interp"),
        r.i4s("undf_adspc7_surf_interp"),
        r.i4("map_adspc7_surf_interp"),
        r.i4s("ndf_adspc8_tile_water_extract"),
        r.i4s("undf_adspc8_tile_water_extract"),
        r.i4("map_adspc8_tile_water_extract"),
        r.i4s("ndf_adspc9_albedo_obs_scaling"),
        r.i4s("undf_adspc9_albedo_obs_scaling"),
        r.i4("map_adspc9_albedo_obs_scaling"),
        r.i4s("ndf_adspc10_dust_mrel"),
        r.i4s("undf_adspc10_dust_mrel"),
        r.i4("map_adspc10_dust_mrel"));
}

}  // namespace

LFRIC_KCAP_KERNEL("jules_exp", run);

}  // namespace lfric::physics
