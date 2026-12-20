// sfl_int (JULES jules/science/surface/sfl_int_mod.f90): interpolation of the surface exchange to
// 10 m wind and 1.5 m screen level diagnostics.
#pragma once

#include "physics/jules/sf_diags_mod.hpp"
#include "physics/um/farray.hpp"

namespace lfric::physics {

// chr10m is optional in the Fortran (V1 with p == nullptr when absent).
void sfl_int(int points, int surft_pts, bool l_cdr10m_snow, V1<int> surft_index, V1<int> pts_index,
             V2<double> fld_sea, V2<double> vshr, V1<double> cd_std, V1<double> cd, V1<double> ch,
             V1<double> surft_frac, V1<double> z0m, V1<double> z0m_std, V1<double> z0h, V1<double> recip_l_mo,
             V1<double> v_s, V1<double> v_s_std, V2<double> z1_uv, V2<double> z1_tq, V1<double> db,
             strnewsfdiag& sf_diag, V2<double> cdr10m, V2<double> cdr10m_n, V2<double> cd10m_n, V1<double> chr1p5m,
             V1<double> chr10m);

}  // namespace lfric::physics
