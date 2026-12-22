// The land-point state of the explicit surface scheme (the land parts of ancil_info, psparms, prognostics,
// fluxes, jules_vars, trifctl, chemvars, urban_param and the kernel's per-land-point arrays). Each member
// is allocated with the value its Fortran *_alloc routine gives it (0.0 unless noted).
#pragma once

#include <cstdint>
#include <vector>

#include "support/farray.hpp"

namespace lfric::physics {

// Logical arrays (std::vector<bool> has no data()).
struct B1 {
  std::vector<unsigned char> v;
  B1() = default;
  B1(int n, bool init) : v(n, init ? 1 : 0) {}
  bool& operator()(int i) { return *reinterpret_cast<bool*>(&v[i - 1]); }
  V1<bool> view() { return {reinterpret_cast<bool*>(v.data()), 1}; }
  operator V1<bool>() { return view(); }
};

struct LandState {
  double co2_mmr = 0.0;
  int land_pts = 0, nsurft = 0, ntype = 0, npft = 0, sm_levels = 0, nsmax = 0, nsoilt = 1, dim_cs1 = 1, dim_cslayer = 1;
  // ancil_info
  A1<int> land_index, surft_pts;
  A2<int> surft_index;
  A2<double> frac_surft;  // (land, ntype)
  B1 l_lice_point, l_soil_point, l_lice_surft;
  A1<double> non_irrig_frac;
  // psparms (the soil ones are (land, 1, sm_levels))
  A2<double> catch_surft, catch_snow_surft, z0_surft, z0h_bare_surft, albsoil_soilt;
  A1<double> z0m_soil_gb;
  A3<double> hcon_soilt, smvccl_soilt, smvcst_soilt, smvcwt_soilt, sthf_soilt, sthu_soilt, bexp_soilt, sathh_soilt;
  A2<double> cosz_ij;
  // the skyview correction of the net surface longwave (solinc_data's sky and l_skyview: topography 'horizon')
  A2<double> sky;
  bool l_skyview = false;
  // prognostics
  A2<double> canopy_surft, snow_surft, canht_pft, lai_pft, tstar_surft, smc_soilt, gc_surft, snowdepth_surft,
      tsurf_elev_surft;
  A3<double> t_soil_soilt;
  A1<double> gs_gb;
  A2<int> nsnow_surft;
  A3<double> ds_surft, sice_surft, sliq_surft, tsnow_surft;  // (land, nsurft, nsmax)
  // fluxes
  A2<double> sw_surft, emis_surft, ftl_surft, fqw_surft, z0h_surft, z0m_surft, anthrop_heat_surft, fsmc_pft;
  A2<double> u_s_std_surft;  // (aerotype%u_s_std_surft: the friction velocity of fcdch, for the dust emission)
  B1 l_emis_surft_set;
  // jules_vars
  A1<double> ho2r2_orog_gb, sil_orog_land_gb, diff_frac;
  A3<double> albobs_scaling_surft;  // (land, ntype, rad_nband): the observed-albedo scaling of l_albedo_obs
  A2<double> surf_hgt_surft, lw_down_elevcorr_surft, snowdep_surft, unload_backgrnd_pft;
  // chemvars / trifctl / urban / lake
  A1<double> urban_ztm_gb, o3_gb, gpp_gb, npp_gb, resp_p_gb, urban_hwr_gb, urban_hgt_gb, urban_disp_gb, urban_wrr_gb,
      urban_emisr_gb, urban_emisw_gb, non_lake_frac;
  A2<double> gc_corr, g_leaf_pft, gpp_pft, npp_pft, resp_p_pft, resp_l_pft, resp_r_pft, resp_w_pft, n_leaf_pft,
      n_root_pft, n_stem_pft, lai_bal_pft, f_nsc_pft, growth_sug_pft, psi_root_zone_pft, lwp_c_pft, flux_o3_pft,
      fo3_pft, isoprene_pft, terpene_pft, methanol_pft, acetone_pft, fapar_diag_pft, apar_diag_pft;
  A4<double> resp_s_soilt, cs_pool_soilt;
  A1<double> growth_sug_gb, isoprene_gb, terpene_gb, methanol_gb, acetone_gb, apar_diag_gb;
  A2<double> smc_irr_soilt;
  // outputs of surf_couple_explicit
  A2<double> alpha1, ashtf_prime_surft, epot_surft, fracaero_t, fracaero_s, resfs, resft, rhokh_surft, dtstar_surft,
      chr1p5m, canhc_surft, flake, vfrac_surft, rib_surft, cd_land_dummy;
  A3<double> wt_ext_surft;  // (land, sm_levels, nsurft)
  A1<double> hcons_soilt, emis_soil, resp_s_tot_soilt;
  // implicit scheme (jules_imp)
  A1<double> fland, lake_evap;
  A2<double> ecan_surft, esoil_surft, ei_surft, melt_surft, snowinc_surft, le_surft, radnet_surft, surf_htf_surft,
      surf_ht_store_surft, tstar_surft_old, tscrndcl_surft, ecan_ij;
  A3<double> ext_soilt, esoil_ij_soilt;  // (land, 1, sm_levels), (i, j, 1)
  // z0h/z0m ratio per tile (c_z0h_z0m)
  std::vector<double> z0h_z0m;
};

}  // namespace lfric::physics
