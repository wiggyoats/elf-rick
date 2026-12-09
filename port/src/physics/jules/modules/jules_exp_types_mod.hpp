// The JULES derived types that the explicit surface scheme (surf_couple_explicit) passes around
// (ancil_info, coastal, jules_forcing_mod, fluxes_mod, jules_vars_mod, prognostics), reduced to
// the members used on the sea/sea-ice path. Every array is allocated with the Fortran's
// initial value (the *_alloc routines zero them).
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

struct ainfo_type {  // ancil_info
  A1<int> surft_pts, ssi_index, sea_index, sice_pts_ncat;
  A1<double> sea_frac;
  A2<double> fssi_ij, ice_fract_ij, z1_uv_ij, z1_tq_ij, sice_frac_ncat;
  A2<int> sice_index_ncat;
  A3<double> ice_fract_ncat_sicat, ti_cat_sicat;
  // implicit scheme (jules_imp)
  A1<int> sice_index;
  A1<double> sice_frac;
  A2<int> ocn_cpl_point;  // logical
  A2<double> sstfrz_ij;
};

struct coastal_type {  // coastal
  A2<double> tstar_sea_ij, tstar_ssi_ij, vshr_land_ij, vshr_ssi_ij;
  A3<double> tstar_sice_sicat;
  A2<double> surf_ht_flux_land_ij;  // implicit scheme
  A2<int> mapi, mapj;               // stencil maps (buddy_sea)
  // buddy_sea with column chunks: mapi holds absolute cell numbers, which index these whole-domain (halo included)
  // fields; they are empty (null) when the stencil indexes the caller's own arrays
  V2<double> flandg_all, u_1_all, v_1_all, u_0_all, v_0_all;
  int stencil_i = 3, stencil_j = 3;
};

struct forcing_type {  // jules_forcing_mod
  A2<double> pstar_ij, qw_1_ij, tl_1_ij, lw_down_ij;
};

struct fluxes_type {  // fluxes_mod
  A2<double> tstar_ij, sw_sicat;  // sw_sicat is (ssi points, nice_use)
  A1<double> sw_sea;
  A3<double> ftl_sicat, fqw_sicat;
  // implicit scheme (jules_imp)
  A3<double> ei_sice, sice_melt, sea_ice_htf_sicat, surf_ht_flux_sice;
  A2<double> e_sea_ij, h_sea_ij, surf_ht_flux_ij, ei_ij;
};

struct jules_vars_type {  // jules_vars_mod
  A2<double> u_1_p_ij, v_1_p_ij, u_0_p_ij, v_0_p_ij, zh, z0m_eff_ij, blendht, z_land_ij, h_blend_orog_ij;
  A2<double> dtrdz_charney_grid_1_ij;  // implicit scheme
};

struct progs_type {  // prognostics
  A2<double> z0msea_ij;
  A3<double> k_sice_sicat, ti_sicat;
  A3<double> di_ncat_sicat;  // implicit scheme
};

}  // namespace lfric::physics
