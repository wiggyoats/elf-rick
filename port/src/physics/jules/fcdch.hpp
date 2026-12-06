// fcdch (JULES jules/science/surface/fcdch.f90): surface exchange coefficients, with the
// Monin-Obukhov iteration, for the sea, sea-ice and land-tile points (with or without
// l_mo_buoyancy_calc). l_vegdrag, i_modiscopt off, srf_ex_cnv_gust off-with-gust-mixes and
// cor_mo_iter /= Improve_Initial_Guess throw.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

// Only the Fortran arguments that are used are passed (not passed: zdt, canht, lai, nsnow, n, l_soil_point,
// scaling_urban: used only by l_vegdrag or by arguments sf_flux ignores). The arguments after u_s_std are
// read only when l_mo_buoyancy_calc (land tiles) and may be left default (empty) by the sea callers.
// canopy..snow are (land_pts) arrays, rhostar/bq_1/bt_1 are (tdims) fields.
void fcdch(int cor_mo_iter, int points, int surft_pts, V1<int> surft_index, V1<int> pts_index, V1<double> db,
           V2<double> vshr, V1<double> z0m, V1<double> z0h, V2<double> zh, V2<double> z1_uv, V2<double> z1_uv_top,
           V2<double> z1_tq, V2<double> z1_tq_top, V1<double> wind_profile_factor, V2<double> ddmfx, int i_surfalg,
           double charnock, V2<double> charnock_w, bool l_vegdrag, bool l_mo_buoyancy_calc, V1<double> cdv,
           V1<double> chv, V1<double> cdv_std, V1<double> v_s, V1<double> v_s_std, V1<double> recip_l_mo,
           V1<double> u_s_std, bool cansnowtile = false, V1<double> canopy = {}, V1<double> catch_ = {},
           V1<double> flake = {}, V1<double> gc = {}, V1<double> gcan_snow = {}, V1<double> gc_irr_surft = {},
           V1<double> frac_irr_surft = {}, V1<double> snowdep = {}, V1<double> snow = {}, V1<double> canhc = {},
           V1<double> dzsurf = {}, V1<double> qstar = {}, V1<double> q_elev = {}, V1<double> radnet = {},
           V1<double> snowdepth = {}, double timestep = 0.0, V1<double> t_elev = {}, V1<double> tsurf = {},
           V1<double> tstar = {}, V1<double> vfrac = {}, V1<double> emis = {}, V1<double> emis_soil = {},
           V1<double> anthrop_heat = {}, V1<double> alpha1 = {}, V1<double> hcons = {}, V1<double> ashtf = {},
           V2<double> rhostar = {}, V2<double> bq_1 = {}, V2<double> bt_1 = {});

}  // namespace lfric::physics
