// physiol (JULES jules/science/surface/physiol_jls_mod.f90): vegetation physiology of the land tiles
// (stomatal conductance, photosynthesis, soil moisture availability, canopy heat capacity, emissivity,
// soil respiration, soil moisture content) for the active LFRic configuration.
//
// The Fortran dummy arguments are kept in the same order, as 1-based Fortran-shaped views (V1/V2/V3/V4,
// see um/farray.hpp), with these changes:
//  * Arguments not passed (the options they belong to are off or throw):
//      n_wtrac_jls, sthu_soilt_wtrac, smc_soilt_wtrac (water tracers: not ported, LFRic has none here),
//      co2_3d, co2_dim_len, co2_dim_row (l_co2_interactive throws), veg_state (l_red throws),
//      asteps_since_triffid, gpp_gb_acc, gpp_pft_acc (l_triffid throws), rootc_cpft, dvi_cpft (crop: l_crop
//      throws), sthu_irr_soilt, frac_irr_soilt, frac_irr_surft, gs_irr_surft, wt_ext_irr_surft, gc_irr_surft
//      (irrigation: l_irrig_dmd is .FALSE. in LFRic), v_close_pft, v_open_pft (l_use_pft_psi throws),
//      t_home_gb, t_growth_gb (Farquhar only), albobs_scaling_surft (l_albedo_obs: albpft_call 2 through the generated albpft).
//    Their Fortran-side values are therefore left untouched, except smc_irr_soilt, which the Fortran always
//    zeroes and which is kept.
//  * Added arguments for module variables of ancil_info: nsoilt (must be 1) and dim_cslayer.
//  * sf_diag: only l_et_stom and l_et_stom_surft are read. The switches l_wt_ext (sf_diag%wt_ext) and
//    l_ftemp / l_fsth / l_fprf (microbe) are taken as .FALSE. (strnewsfdiag has no such members yet).
//  * can_rad_mod and ilayers are dummy arguments in the Fortran too (jules_vegetation_mod values).
//  * l_aggregate (a constant .FALSE. in jules_surface_mod.hpp) paths are not ported.
//
// Module state (call physiol_init(nml) once; the other modules it reads are set by the usual inits):
// jules_surface_types_mod (npft, ntype, soil, and lake from init_albedo), atm_fields_bounds_mod::tdims,
// theta_field_sizes (t_i_length), jules_soil_mod::dzsoil, planet constants.
//
// Not ported (throws): nsoilt /= 1, l_triffid, l_crop, l_use_pft_psi, l_rp2,
// l_co2_interactive, l_moruses_storage / l_moruses_emissivity, can_rad_mod 1 and 4, plus the options
// listed in sf_stom.hpp.
#pragma once

#include "infrastructure/namelist.hpp"
#include "physics/jules/sf_diags_mod.hpp"
#include "physics/um/farray.hpp"

namespace lfric::physics {

// The namelist-derived module state physiol reads (all idempotent): pftparm, nvegparm, jules_vegetation_mod,
// jules_surface_mod (init_veg), jules_radiation_mod, jules_urban_mod.
void physiol_init(const lfric::NamelistFile& nml);

// Sizes: tdims arrays are (tdims%i_start:tdims%i_end, tdims%j_start:tdims%j_end); the others as in the
// Fortran declarations: (land_pts, ...) with npft = jules_surface_types_mod::npft, ntype = npft + nnvg.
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
             V1<double> diff_frac, V3<double> albobs_scaling_surft);

}  // namespace lfric::physics
