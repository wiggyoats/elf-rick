// jules_ssi_sf_explicit (JULES jules/science/surface/jules_ssi_sf_explicit_jls.f90): explicit surface
// fluxes over sea and sea ice (single sea-ice category, no water tracers).
#pragma once

#include "physics/jules/sf_diags_mod.hpp"
#include "physics/um/farray.hpp"

namespace lfric::physics {

void jules_ssi_sf_explicit(int nice, int nice_use, V2<double> bq_1, V2<double> bt_1, V2<double> z1_uv,
                           V2<double> z1_uv_top, V2<double> z1_tq, V2<double> z1_tq_top, V2<double> qw_1,
                           V2<double> tl_1, V2<double> flandg, V3<double> ice_fract_cat, V3<double> k_sice,
                           V2<double> charnock_w, V2<double> pstar, V2<double> lw_down, V2<double> zh,
                           V2<double> ddmfx, bool l_mr_physics, V3<double> ti, V3<double> ti_cat, V2<double> tstar_sea,
                           V3<double> tstar_sice_cat, V2<double> z_land, bool l_spec_z0, V2<double> z0m_scm,
                           V2<double> z0h_scm, bool l_cdr10m_snow,
                           strnewsfdiag& sf_diag, V2<double> z0msea, V2<double> rhostar, V2<double> fqw_1,
                           V2<double> ftl_1, V2<double> t1_sd, V2<double> q1_sd, V2<double> cdr10m,
                           V2<double> recip_l_mo_sea, V3<double> radnet_sice, V2<double> rhokm_ssi,
                           V2<double> alpha1_sea, V3<double> alpha1_sice, V3<double> ashtf_prime,
                           V2<double> ashtf_prime_sea, V3<double> fqw_ice, V3<double> ftl_ice,
                           V3<double> rhokh_1_sice_ncats, V2<double> rhokh_sea, V2<double> dtstar_sea,
                           V3<double> dtstar_sice, V2<double> chr1p5m_ssi_mean, V2<double> vshr_ssi,
                           V2<double> cd_ssi, V2<double> ch_ssi, V2<double> rhokh_1_sice, V2<double> rib_sea,
                           V2<double> z0h_sea, V3<double> rib_ice, V3<double> z0m_ice, V3<double> z0h_ice,
                           V2<double> ice_fract, V1<int> ssi_index, V1<int> sea_index, V2<double> fssi_ij,
                           V1<double> sea_frac, V2<int> sice_index_ncat, V2<double> sice_frac_ncat,
                           V1<int> sice_pts_ncat, int ssi_pts, int sea_pts, V2<double> sw_sicat,
                           V1<double> sw_sea);

}  // namespace lfric::physics
