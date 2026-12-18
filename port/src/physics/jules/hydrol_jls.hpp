// hydrol (JULES jules/science/soil/hydrol_jls_mod.f90): soil hydrology driver (surf_hyd, TOPMODEL base flow,
// soil_hyd water movement, soil_hyd_wt, soil_htc / ice_htc heat conduction, soilmc), nsoilt = 1.
//
// Ported on the active path (l_top = .true., l_pdm = .false., l_vg_soil = .false., l_irrig_dmd = .false.,
// l_wtrac_jls = .false., soil_bgc_model = 1pool).
// Dropped arguments (water tracers / irrigation): n_wtrac_jls, frac_irr_soilt, con_rain_land_wtrac,
// ls_rain_land_wtrac, ext_irr_soilt, ecan_surft_wtrac, ext_soilt_wtrac, melt_surft_wtrac, snow_melt_wtrac,
// inlandout_atm_gb_wtrac, canopy_surft_wtrac, sthu_irr_soilt, smcl_soilt_wtrac, sthf_soilt_wtrac,
// sthu_soilt_wtrac, sthzw_soilt_wtrac, surf_roff_gb_wtrac, sub_surf_roff_gb_wtrac. All other dummy arguments are kept,
// in the Fortran order and with the Fortran names (unused ones included).
// Module variables (ancil_info) are not arguments: nsoilt is taken from the 2nd extent of smcl_soilt and must be 1
// (throws otherwise), dim_cslayer from the 3rd extent of cs_pool_soilt.
//
// NOT PORTED (skipped, verified): soilt and ch4_wetl (the `soil_bgc_model` select in hydrol, only for l_top). ch4_wetl
// only writes fch4_wetl_soilt, fch4_wetl_cs_soilt, fch4_wetl_npp_soilt, fch4_wetl_resps_soilt (set to 0.0 here for
// all points, as hydrol does before the call; the values it adds at soil points are NOT computed) and, only with
// l_ch4_microbe (module default .false.), acclim_ch4, substr_ch4, mic_ch4, mic_act_ch4; cs_pool_soilt is
// INTENT(IN OUT) there but never written. fwetl_soilt is computed here. soilt only fills a local tsoil_d_soilt.
// Nothing else reads them.
// Not ported (throws): nsoilt /= 1, l_wetland_unfrozen (calc_zw_inund, in l_top block), l_elev_land_ice with
// lice_pts /= 0 (elev_htc), soil_bgc_model 4pool with l_nitrogen (n_leach), sm_levels /= 4. The l_irrig_dmd branch
// (soil_hyd_update, *_nir_*) is not ported (l_irrig_dmd = .false.). The accumulation of t_soil_soilt_acc for
// (4pool with l_layeredC) or ecosse IS ported.
// Unused locals of the water-tracer / wetland-unfrozen paths (wutot, zw_inund, qbase_unfr...) are omitted.
//
// Shapes (Fortran declarations, 1-based unless noted): (land_pts) V1; (land_pts,nsurft) or (land_pts,nsoilt) V2;
// (land_pts,nsoilt,sm_levels) V3; hcon_soilt, satcon_soilt and w_flux_soilt are (land_pts,nsoilt,0:sm_levels):
// V3 with lower bound 0 in dim 3 (lo3 = 0); qbase_l_soilt is (land_pts,nsoilt,sm_levels+1);
// cs_pool_soilt, resp_s_soilt are V4 (land_pts,nsoilt,dim_cslayer,dim_cs1); tsoil_deep_gb(land_pts,ns_deep);
// substr_ch4... (land_pts,dim_ch4layer) V2; n_inorg_avail_pft(land_pts,npft,dim_cslayer),
// n_inorg_soilt_lyrs(land_pts,nsoilt,dim_cslayer) V3; l_lice_surft(ntype) V1<bool>.
// Calls surf_hyd, soil_htc, ice_htc (jules/*_jls.hpp, HYD_B), soil_hyd, soil_hyd_wt, calc_baseflow_jules, soilmc.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void hydrol(int land_pts, int soil_pts, int lice_pts, int sm_levels, int npft, int nsurft, int dim_cs1,
            int asteps_since_triffid, double timestep, V1<bool> l_lice_surft, bool l_inland, bool l_pdm,
            bool l_soil_sat_down, bool l_top, bool stf_sub_surf_roff, V1<int> soil_index, V1<int> lice_index,
            V1<int> surft_pts, V2<int> surft_index, V2<int> nsnow_surft, V3<double> bexp_soilt,
            V3<double> hcap_soilt, V3<double> hcon_soilt, V3<double> satcon_soilt, V3<double> sathh_soilt,
            V3<double> smvcst_soilt, V3<double> smvcwt_soilt, V2<double> catch_surft, V2<double> infil_surft,
            V1<double> non_lake_frac, V1<double> slope_gb, V2<double> tile_frac, V1<double> con_rainfrac_land,
            V1<double> con_rain_land, V1<double> ls_rainfrac_land, V1<double> ls_rain_land,
            V1<double> surf_ht_flux_ld, V2<double> ecan_surft, V3<double> ext_soilt,
            V2<double> snowdepth_surft, V2<double> melt_surft, V1<double> snow_melt, V2<double> snow_soil_htf,
            V2<double> a_fsat_soilt, V2<double> c_fsat_soilt, V2<double> a_fwet_soilt, V2<double> c_fwet_soilt,
            V2<double> fexp_soilt, V2<double> ti_mean_soilt, V2<double> npp_soilt, V1<double> inlandout_atm_gb,
            V2<double> canopy_surft, V3<double> smcl_soilt, V3<double> sthf_soilt, V3<double> sthu_soilt,
            V2<double> tsoil_deep_gb, V3<double> t_soil_soilt, V3<double> t_soil_soilt_acc,
            V2<double> tsurf_elev_surft, V2<double> fsat_soilt, V2<double> fwetl_soilt, V2<double> sthzw_soilt,
            V2<double> zw_soilt, V4<double> cs_pool_soilt, V4<double> resp_s_soilt, V2<double> cs_ch4_soilt,
            V2<double> fch4_wetl_acc_soilt, V2<double> substr_ch4, V2<double> mic_ch4, V2<double> mic_act_ch4,
            V2<double> acclim_ch4, V3<double> n_inorg_avail_pft, V3<double> n_inorg_soilt_lyrs,
            V1<double> n_leach_gb_acc, V1<double> canopy_gb, V2<double> smc_soilt, V2<double> drain_soilt,
            V2<double> dun_roff_soilt, V1<double> sub_surf_roff_gb, V1<double> surf_roff_gb,
            V1<double> tot_tfall_gb, V2<double> tot_tfall_surft, V3<double> w_flux_soilt, V2<double> qbase_soilt,
            V3<double> qbase_l_soilt, V2<double> qbase_zw_soilt, V2<double> fch4_wetl_soilt,
            V2<double> fch4_wetl_cs_soilt, V2<double> fch4_wetl_npp_soilt, V2<double> fch4_wetl_resps_soilt,
            V2<double> n_leach_soilt, int soil_pts_domain = -1);
// soil_pts_domain: the number of soil points of the whole domain when this call handles only a chunk of its columns
// (the Fortran branches on `soil_pts /= 0` for the whole domain; the branches differ at land-ice points), else -1.

}  // namespace lfric::physics
