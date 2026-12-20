// init_conv6a_mod (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/init_conv6a_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/fortran.hpp"
#include "support/farray.hpp"
#include "support/f2c_rt.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/cv_stash_flg_mod.hpp"
#include "science/physics_schemes/um/modules/wtrac_conv_mod.hpp"
#include "science/physics_schemes/um/modules/cv_run_mod.hpp"

namespace lfric::physics {

// init_6a_rain (init_conv6a_mod.f90 lines 32-135)
void init_6a_rain(int npnts, int nlev, int n_sh, int n_dp, int n_cg, int n_md, double* rain_3d_sh_p, double* snow_3d_sh_p, double* rain_3d_dp_p, double* snow_3d_dp_p, double* rain_3d_cg_p, double* snow_3d_cg_p, double* rain_3d_md_p, double* snow_3d_md_p, double* ind_cape_reduced_p, double* cape_ts_used_p, double* ind_deep_p, double* ind_shall_p, int* kterm_deep_p, int* kterm_shall_p, int* kterm_congest_p) {
  V2<double> rain_3d_sh{rain_3d_sh_p, 1, (n_sh), 1};
  V2<double> snow_3d_sh{snow_3d_sh_p, 1, (n_sh), 1};
  V2<double> rain_3d_dp{rain_3d_dp_p, 1, (n_dp), 1};
  V2<double> snow_3d_dp{snow_3d_dp_p, 1, (n_dp), 1};
  V2<double> rain_3d_cg{rain_3d_cg_p, 1, (n_cg), 1};
  V2<double> snow_3d_cg{snow_3d_cg_p, 1, (n_cg), 1};
  V2<double> rain_3d_md{rain_3d_md_p, 1, (n_md), 1};
  V2<double> snow_3d_md{snow_3d_md_p, 1, (n_md), 1};
  V1<double> ind_cape_reduced{ind_cape_reduced_p, 1};
  V1<double> cape_ts_used{cape_ts_used_p, 1};
  V1<double> ind_deep{ind_deep_p, 1};
  V1<double> ind_shall{ind_shall_p, 1};
  V1<int> kterm_deep{kterm_deep_p, 1};
  V1<int> kterm_shall{kterm_shall_p, 1};
  V1<int> kterm_congest{kterm_congest_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "INIT_6A_RAIN";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = nlev;
  for (k = 1; k <= _e1; ++k) {
    { const int _e2 = n_sh;
    for (i = 1; i <= _e2; ++i) {
      rain_3d_sh(i, k) = 0.0;
      snow_3d_sh(i, k) = 0.0;
    } }
  } }
  { const int _e3 = nlev;
  for (k = 1; k <= _e3; ++k) {
    { const int _e4 = n_dp;
    for (i = 1; i <= _e4; ++i) {
      rain_3d_dp(i, k) = 0.0;
      snow_3d_dp(i, k) = 0.0;
    } }
  } }
  { const int _e5 = nlev;
  for (k = 1; k <= _e5; ++k) {
    { const int _e6 = n_cg;
    for (i = 1; i <= _e6; ++i) {
      rain_3d_cg(i, k) = 0.0;
      snow_3d_cg(i, k) = 0.0;
    } }
  } }
  { const int _e7 = nlev;
  for (k = 1; k <= _e7; ++k) {
    { const int _e8 = n_md;
    for (i = 1; i <= _e8; ++i) {
      rain_3d_md(i, k) = 0.0;
      snow_3d_md(i, k) = 0.0;
    } }
  } }
  { const int _e9 = npnts;
  for (i = 1; i <= _e9; ++i) {
    ind_cape_reduced(i) = 0.0;
    cape_ts_used(i) = 0.0;
    ind_deep(i) = 0.0;
    ind_shall(i) = 0.0;
    kterm_deep(i) = 0;
    kterm_shall(i) = 0;
    kterm_congest(i) = 0;
  } }
  return;
}

// init_6a_w2p (init_conv6a_mod.f90 lines 137-204)
void init_6a_w2p(int nlev, int n_sh, int n_dp, int n_cg, int n_md, double* w2p_sh_p, double* w2p_cg_p, double* w2p_md_p, double* w2p_dp_p) {
  V2<double> w2p_sh{w2p_sh_p, 1, (n_sh), 1};
  V2<double> w2p_cg{w2p_cg_p, 1, (n_cg), 1};
  V2<double> w2p_md{w2p_md_p, 1, (n_md), 1};
  V2<double> w2p_dp{w2p_dp_p, 1, (n_dp), 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "INIT_6A_W2P";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = nlev;
  for (k = 1; k <= _e1; ++k) {
    { const int _e2 = n_sh;
    for (i = 1; i <= _e2; ++i) {
      w2p_sh(i, k) = 0.0;
    } }
    { const int _e3 = n_md;
    for (i = 1; i <= _e3; ++i) {
      w2p_md(i, k) = 0.0;
    } }
    { const int _e4 = n_dp;
    for (i = 1; i <= _e4; ++i) {
      w2p_dp(i, k) = 0.0;
    } }
    { const int _e5 = n_cg;
    for (i = 1; i <= _e5; ++i) {
      w2p_cg(i, k) = 0.0;
    } }
  } }
  return;
}

// init_6a_npnts (init_conv6a_mod.f90 lines 206-686)
void init_6a_npnts(int npnts, int nlev, int n_cca_lev, int np_field, int n_wtrac, double* dqbydt_p, double* dthbydt_p, double* dqclbydt_p, double* dqcfbydt_p, double* dcflbydt_p, double* dcffbydt_p, double* dbcfbydt_p, double* dqbydt_wtrac_p, double* dqclbydt_wtrac_p, double* dqcfbydt_wtrac_p, double* ccw_p, double* cca_p, double* dt_dd_p, double* dq_dd_p, double* du_dd_p, double* dv_dd_p, double* area_ud_p, double* area_dd_p, double* up_flux_p, double* up_flux_half_p, double* dwn_flux_p, double* entrain_up_p, double* detrain_up_p, double* entrain_dwn_p, double* detrain_dwn_p, double* mf_deep_p, double* mf_congest_p, double* mf_shall_p, double* mf_midlev_p, double* dt_deep_p, double* dt_congest_p, double* dt_shall_p, double* dt_midlev_p, double* dq_deep_p, double* dq_congest_p, double* dq_shall_p, double* dq_midlev_p, double* du_deep_p, double* du_congest_p, double* du_shall_p, double* du_midlev_p, double* dv_deep_p, double* dv_congest_p, double* dv_shall_p, double* dv_midlev_p, double* wqt_flux_sh_p, double* wql_flux_sh_p, double* wthetal_flux_sh_p, double* wthetav_flux_sh_p, double* uw_deep_p, double* vw_deep_p, double* uw_shall_p, double* vw_shall_p, double* uw_mid_p, double* vw_mid_p) {
  using cv_stash_flg_mod::flg_up_flx;
  using cv_stash_flg_mod::flg_up_flx_half;
  using cv_stash_flg_mod::flg_dwn_flx;
  using cv_stash_flg_mod::flg_entr_up;
  using cv_stash_flg_mod::flg_entr_dwn;
  using cv_stash_flg_mod::flg_detr_up;
  using cv_stash_flg_mod::flg_detr_dwn;
  using cv_stash_flg_mod::flg_uw_dp;
  using cv_stash_flg_mod::flg_vw_dp;
  using cv_stash_flg_mod::flg_uw_shall;
  using cv_stash_flg_mod::flg_vw_shall;
  using cv_stash_flg_mod::flg_uw_mid;
  using cv_stash_flg_mod::flg_vw_mid;
  using cv_stash_flg_mod::flg_wqt_flux;
  using cv_stash_flg_mod::flg_wthetal_flux;
  using cv_stash_flg_mod::flg_wthetav_flux;
  using cv_stash_flg_mod::flg_wql_flux;
  using cv_stash_flg_mod::flg_mf_deep;
  using cv_stash_flg_mod::flg_mf_congest;
  using cv_stash_flg_mod::flg_mf_shall;
  using cv_stash_flg_mod::flg_mf_midlev;
  using cv_stash_flg_mod::flg_dt_deep;
  using cv_stash_flg_mod::flg_dt_congest;
  using cv_stash_flg_mod::flg_dt_shall;
  using cv_stash_flg_mod::flg_dt_midlev;
  using cv_stash_flg_mod::flg_dq_deep;
  using cv_stash_flg_mod::flg_dq_congest;
  using cv_stash_flg_mod::flg_dq_shall;
  using cv_stash_flg_mod::flg_dq_midlev;
  using cv_stash_flg_mod::flg_du_deep;
  using cv_stash_flg_mod::flg_du_congest;
  using cv_stash_flg_mod::flg_du_shall;
  using cv_stash_flg_mod::flg_du_midlev;
  using cv_stash_flg_mod::flg_dv_deep;
  using cv_stash_flg_mod::flg_dv_congest;
  using cv_stash_flg_mod::flg_dv_shall;
  using cv_stash_flg_mod::flg_dv_midlev;
  using wtrac_conv_mod::l_wtrac_conv;
  V2<double> dqbydt{dqbydt_p, 1, (np_field), 1};
  V2<double> dthbydt{dthbydt_p, 1, (np_field), 1};
  V2<double> dqclbydt{dqclbydt_p, 1, (np_field), 1};
  V2<double> dqcfbydt{dqcfbydt_p, 1, (np_field), 1};
  V2<double> dcflbydt{dcflbydt_p, 1, (np_field), 1};
  V2<double> dcffbydt{dcffbydt_p, 1, (np_field), 1};
  V2<double> dbcfbydt{dbcfbydt_p, 1, (np_field), 1};
  V3<double> dqbydt_wtrac{dqbydt_wtrac_p, 1, (np_field), 1, (nlev), 1};
  V3<double> dqclbydt_wtrac{dqclbydt_wtrac_p, 1, (np_field), 1, (nlev), 1};
  V3<double> dqcfbydt_wtrac{dqcfbydt_wtrac_p, 1, (np_field), 1, (nlev), 1};
  V2<double> ccw{ccw_p, 1, (np_field), 1};
  V2<double> cca{cca_p, 1, (np_field), 1};
  V2<double> dt_dd{dt_dd_p, 1, (np_field), 1};
  V2<double> dq_dd{dq_dd_p, 1, (np_field), 1};
  V2<double> du_dd{du_dd_p, 1, (np_field), 1};
  V2<double> dv_dd{dv_dd_p, 1, (np_field), 1};
  V2<double> area_ud{area_ud_p, 1, (np_field), 1};
  V2<double> area_dd{area_dd_p, 1, (np_field), 1};
  V2<double> up_flux{up_flux_p, 1, (np_field), 1};
  V2<double> up_flux_half{up_flux_half_p, 1, (np_field), 1};
  V2<double> dwn_flux{dwn_flux_p, 1, (np_field), 1};
  V2<double> entrain_up{entrain_up_p, 1, (np_field), 1};
  V2<double> detrain_up{detrain_up_p, 1, (np_field), 1};
  V2<double> entrain_dwn{entrain_dwn_p, 1, (np_field), 1};
  V2<double> detrain_dwn{detrain_dwn_p, 1, (np_field), 1};
  V2<double> mf_deep{mf_deep_p, 1, (np_field), 1};
  V2<double> mf_congest{mf_congest_p, 1, (np_field), 1};
  V2<double> mf_shall{mf_shall_p, 1, (np_field), 1};
  V2<double> mf_midlev{mf_midlev_p, 1, (np_field), 1};
  V2<double> dt_deep{dt_deep_p, 1, (np_field), 1};
  V2<double> dt_congest{dt_congest_p, 1, (np_field), 1};
  V2<double> dt_shall{dt_shall_p, 1, (np_field), 1};
  V2<double> dt_midlev{dt_midlev_p, 1, (np_field), 1};
  V2<double> dq_deep{dq_deep_p, 1, (np_field), 1};
  V2<double> dq_congest{dq_congest_p, 1, (np_field), 1};
  V2<double> dq_shall{dq_shall_p, 1, (np_field), 1};
  V2<double> dq_midlev{dq_midlev_p, 1, (np_field), 1};
  V2<double> du_deep{du_deep_p, 1, (np_field), 1};
  V2<double> du_congest{du_congest_p, 1, (np_field), 1};
  V2<double> du_shall{du_shall_p, 1, (np_field), 1};
  V2<double> du_midlev{du_midlev_p, 1, (np_field), 1};
  V2<double> dv_deep{dv_deep_p, 1, (np_field), 1};
  V2<double> dv_congest{dv_congest_p, 1, (np_field), 1};
  V2<double> dv_shall{dv_shall_p, 1, (np_field), 1};
  V2<double> dv_midlev{dv_midlev_p, 1, (np_field), 1};
  V2<double> wqt_flux_sh{wqt_flux_sh_p, 1, (np_field), 1};
  V2<double> wql_flux_sh{wql_flux_sh_p, 1, (np_field), 1};
  V2<double> wthetal_flux_sh{wthetal_flux_sh_p, 1, (np_field), 1};
  V2<double> wthetav_flux_sh{wthetav_flux_sh_p, 1, (np_field), 1};
  V2<double> uw_deep{uw_deep_p, 1, (np_field), 1};
  V2<double> vw_deep{vw_deep_p, 1, (np_field), 1};
  V2<double> uw_shall{uw_shall_p, 1, (np_field), 1};
  V2<double> vw_shall{vw_shall_p, 1, (np_field), 1};
  V2<double> uw_mid{uw_mid_p, 1, (np_field), 1};
  V2<double> vw_mid{vw_mid_p, 1, (np_field), 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "INIT_6A_NPNTS";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int i_wt = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = nlev;
  for (k = 1; k <= _e1; ++k) {
    { const int _e2 = npnts;
    for (i = 1; i <= _e2; ++i) {
      dqbydt(i, k) = 0.0;
      dthbydt(i, k) = 0.0;
      dqclbydt(i, k) = 0.0;
      dqcfbydt(i, k) = 0.0;
      dcflbydt(i, k) = 0.0;
      dcffbydt(i, k) = 0.0;
      dbcfbydt(i, k) = 0.0;
      ccw(i, k) = 0.0;
      dt_dd(i, k) = 0.0;
      dq_dd(i, k) = 0.0;
      du_dd(i, k) = 0.0;
      dv_dd(i, k) = 0.0;
      area_ud(i, k) = 0.0;
      area_dd(i, k) = 0.0;
    } }
  } }
  { const int _e3 = n_cca_lev;
  for (k = 1; k <= _e3; ++k) {
    { const int _e4 = npnts;
    for (i = 1; i <= _e4; ++i) {
      cca(i, k) = 0.0;
    } }
  } }
  if (l_wtrac_conv) {
    throw std::runtime_error("init_6a_npnts: lines 408-416 not ported (not run in the BOMEX reference)");
  }
  if (flg_up_flx) {
    { const int _e5 = nlev;
    for (k = 1; k <= _e5; ++k) {
      { const int _e6 = npnts;
      for (i = 1; i <= _e6; ++i) {
        up_flux(i, k) = 0.0;
      } }
    } }
  }
  if (flg_up_flx_half) {
    { const int _e7 = nlev;
    for (k = 1; k <= _e7; ++k) {
      { const int _e8 = npnts;
      for (i = 1; i <= _e8; ++i) {
        up_flux_half(i, k) = 0.0;
      } }
    } }
  }
  if (flg_dwn_flx) {
    { const int _e9 = nlev;
    for (k = 1; k <= _e9; ++k) {
      { const int _e10 = npnts;
      for (i = 1; i <= _e10; ++i) {
        dwn_flux(i, k) = 0.0;
      } }
    } }
  }
  if (flg_entr_up) {
    { const int _e11 = nlev;
    for (k = 1; k <= _e11; ++k) {
      { const int _e12 = npnts;
      for (i = 1; i <= _e12; ++i) {
        entrain_up(i, k) = 0.0;
      } }
    } }
  }
  if (flg_detr_up) {
    { const int _e13 = nlev;
    for (k = 1; k <= _e13; ++k) {
      { const int _e14 = npnts;
      for (i = 1; i <= _e14; ++i) {
        detrain_up(i, k) = 0.0;
      } }
    } }
  }
  if (flg_entr_dwn) {
    { const int _e15 = nlev;
    for (k = 1; k <= _e15; ++k) {
      { const int _e16 = npnts;
      for (i = 1; i <= _e16; ++i) {
        entrain_dwn(i, k) = 0.0;
      } }
    } }
  }
  if (flg_detr_dwn) {
    { const int _e17 = nlev;
    for (k = 1; k <= _e17; ++k) {
      { const int _e18 = npnts;
      for (i = 1; i <= _e18; ++i) {
        detrain_dwn(i, k) = 0.0;
      } }
    } }
  }
  if (flg_mf_deep) {
    { const int _e19 = nlev;
    for (k = 1; k <= _e19; ++k) {
      { const int _e20 = npnts;
      for (i = 1; i <= _e20; ++i) {
        mf_deep(i, k) = 0.0;
      } }
    } }
  }
  if (flg_mf_congest) {
    { const int _e21 = nlev;
    for (k = 1; k <= _e21; ++k) {
      { const int _e22 = npnts;
      for (i = 1; i <= _e22; ++i) {
        mf_congest(i, k) = 0.0;
      } }
    } }
  }
  if (flg_mf_shall) {
    { const int _e23 = nlev;
    for (k = 1; k <= _e23; ++k) {
      { const int _e24 = npnts;
      for (i = 1; i <= _e24; ++i) {
        mf_shall(i, k) = 0.0;
      } }
    } }
  }
  if (flg_mf_midlev) {
    { const int _e25 = nlev;
    for (k = 1; k <= _e25; ++k) {
      { const int _e26 = npnts;
      for (i = 1; i <= _e26; ++i) {
        mf_midlev(i, k) = 0.0;
      } }
    } }
  }
  if (flg_dt_deep) {
    { const int _e27 = nlev;
    for (k = 1; k <= _e27; ++k) {
      { const int _e28 = npnts;
      for (i = 1; i <= _e28; ++i) {
        dt_deep(i, k) = 0.0;
      } }
    } }
  }
  if (flg_dt_congest) {
    { const int _e29 = nlev;
    for (k = 1; k <= _e29; ++k) {
      { const int _e30 = npnts;
      for (i = 1; i <= _e30; ++i) {
        dt_congest(i, k) = 0.0;
      } }
    } }
  }
  if (flg_dt_shall) {
    { const int _e31 = nlev;
    for (k = 1; k <= _e31; ++k) {
      { const int _e32 = npnts;
      for (i = 1; i <= _e32; ++i) {
        dt_shall(i, k) = 0.0;
      } }
    } }
  }
  if (flg_dt_midlev) {
    { const int _e33 = nlev;
    for (k = 1; k <= _e33; ++k) {
      { const int _e34 = npnts;
      for (i = 1; i <= _e34; ++i) {
        dt_midlev(i, k) = 0.0;
      } }
    } }
  }
  if (flg_dq_deep) {
    { const int _e35 = nlev;
    for (k = 1; k <= _e35; ++k) {
      { const int _e36 = npnts;
      for (i = 1; i <= _e36; ++i) {
        dq_deep(i, k) = 0.0;
      } }
    } }
  }
  if (flg_dq_congest) {
    { const int _e37 = nlev;
    for (k = 1; k <= _e37; ++k) {
      { const int _e38 = npnts;
      for (i = 1; i <= _e38; ++i) {
        dq_congest(i, k) = 0.0;
      } }
    } }
  }
  if (flg_dq_shall) {
    { const int _e39 = nlev;
    for (k = 1; k <= _e39; ++k) {
      { const int _e40 = npnts;
      for (i = 1; i <= _e40; ++i) {
        dq_shall(i, k) = 0.0;
      } }
    } }
  }
  if (flg_dq_midlev) {
    { const int _e41 = nlev;
    for (k = 1; k <= _e41; ++k) {
      { const int _e42 = npnts;
      for (i = 1; i <= _e42; ++i) {
        dq_midlev(i, k) = 0.0;
      } }
    } }
  }
  if (flg_du_deep) {
    { const int _e43 = (nlev + 1);
    for (k = 1; k <= _e43; ++k) {
      { const int _e44 = npnts;
      for (i = 1; i <= _e44; ++i) {
        du_deep(i, k) = 0.0;
      } }
    } }
  }
  if (flg_du_congest) {
    { const int _e45 = (nlev + 1);
    for (k = 1; k <= _e45; ++k) {
      { const int _e46 = npnts;
      for (i = 1; i <= _e46; ++i) {
        du_congest(i, k) = 0.0;
      } }
    } }
  }
  if (flg_du_shall) {
    { const int _e47 = (nlev + 1);
    for (k = 1; k <= _e47; ++k) {
      { const int _e48 = npnts;
      for (i = 1; i <= _e48; ++i) {
        du_shall(i, k) = 0.0;
      } }
    } }
  }
  if (flg_du_midlev) {
    { const int _e49 = (nlev + 1);
    for (k = 1; k <= _e49; ++k) {
      { const int _e50 = npnts;
      for (i = 1; i <= _e50; ++i) {
        du_midlev(i, k) = 0.0;
      } }
    } }
  }
  if (flg_dv_deep) {
    { const int _e51 = (nlev + 1);
    for (k = 1; k <= _e51; ++k) {
      { const int _e52 = npnts;
      for (i = 1; i <= _e52; ++i) {
        dv_deep(i, k) = 0.0;
      } }
    } }
  }
  if (flg_dv_congest) {
    { const int _e53 = (nlev + 1);
    for (k = 1; k <= _e53; ++k) {
      { const int _e54 = npnts;
      for (i = 1; i <= _e54; ++i) {
        dv_congest(i, k) = 0.0;
      } }
    } }
  }
  if (flg_dv_shall) {
    { const int _e55 = (nlev + 1);
    for (k = 1; k <= _e55; ++k) {
      { const int _e56 = npnts;
      for (i = 1; i <= _e56; ++i) {
        dv_shall(i, k) = 0.0;
      } }
    } }
  }
  if (flg_dv_midlev) {
    { const int _e57 = (nlev + 1);
    for (k = 1; k <= _e57; ++k) {
      { const int _e58 = npnts;
      for (i = 1; i <= _e58; ++i) {
        dv_midlev(i, k) = 0.0;
      } }
    } }
  }
  if (flg_wqt_flux) {
    { const int _e59 = nlev;
    for (k = 1; k <= _e59; ++k) {
      { const int _e60 = npnts;
      for (i = 1; i <= _e60; ++i) {
        wqt_flux_sh(i, k) = 0.0;
      } }
    } }
  }
  if (flg_wql_flux) {
    { const int _e61 = nlev;
    for (k = 1; k <= _e61; ++k) {
      { const int _e62 = npnts;
      for (i = 1; i <= _e62; ++i) {
        wql_flux_sh(i, k) = 0.0;
      } }
    } }
  }
  if (flg_wthetal_flux) {
    { const int _e63 = nlev;
    for (k = 1; k <= _e63; ++k) {
      { const int _e64 = npnts;
      for (i = 1; i <= _e64; ++i) {
        wthetal_flux_sh(i, k) = 0.0;
      } }
    } }
  }
  if (flg_wthetav_flux) {
    { const int _e65 = nlev;
    for (k = 1; k <= _e65; ++k) {
      { const int _e66 = npnts;
      for (i = 1; i <= _e66; ++i) {
        wthetav_flux_sh(i, k) = 0.0;
      } }
    } }
  }
  if (flg_uw_dp) {
    { const int _e67 = nlev;
    for (k = 1; k <= _e67; ++k) {
      { const int _e68 = npnts;
      for (i = 1; i <= _e68; ++i) {
        uw_deep(i, k) = 0.0;
      } }
    } }
  }
  if (flg_vw_dp) {
    { const int _e69 = nlev;
    for (k = 1; k <= _e69; ++k) {
      { const int _e70 = npnts;
      for (i = 1; i <= _e70; ++i) {
        vw_deep(i, k) = 0.0;
      } }
    } }
  }
  if (flg_uw_shall) {
    { const int _e71 = nlev;
    for (k = 1; k <= _e71; ++k) {
      { const int _e72 = npnts;
      for (i = 1; i <= _e72; ++i) {
        uw_shall(i, k) = 0.0;
      } }
    } }
  }
  if (flg_vw_shall) {
    { const int _e73 = nlev;
    for (k = 1; k <= _e73; ++k) {
      { const int _e74 = npnts;
      for (i = 1; i <= _e74; ++i) {
        vw_shall(i, k) = 0.0;
      } }
    } }
  }
  if (flg_uw_mid) {
    { const int _e75 = nlev;
    for (k = 1; k <= _e75; ++k) {
      { const int _e76 = npnts;
      for (i = 1; i <= _e76; ++i) {
        uw_mid(i, k) = 0.0;
      } }
    } }
  }
  if (flg_vw_mid) {
    { const int _e77 = nlev;
    for (k = 1; k <= _e77; ++k) {
      { const int _e78 = npnts;
      for (i = 1; i <= _e78; ++i) {
        vw_mid(i, k) = 0.0;
      } }
    } }
  }
  return;
}

// init_6a_moist (init_conv6a_mod.f90 lines 689-771)
void init_6a_moist(int npnts, int nlev, int np_field, int ntra, double* rho_theta_p, double* rho_dry_theta_p, double* mt_p, double* dubydt_p, double* dvbydt_p, double* dtrabydt_p, lg l_tracer) {
  using cv_run_mod::l_mom;
  V2<double> rho_theta{rho_theta_p, 1, (np_field), 1};
  V2<double> rho_dry_theta{rho_dry_theta_p, 1, (np_field), 1};
  V2<double> mt{mt_p, 1, (npnts), 1};
  V2<double> dubydt{dubydt_p, 1, (np_field), 1};
  V2<double> dvbydt{dvbydt_p, 1, (np_field), 1};
  V3<double> dtrabydt{dtrabydt_p, 1, (npnts), 1, (nlev), 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "INIT_6A_MOIST";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int ktra = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = nlev;
  for (k = 1; k <= _e1; ++k) {
    { const int _e2 = npnts;
    for (i = 1; i <= _e2; ++i) {
      mt(i, k) = (((rho_theta(i, k) / rho_dry_theta(i, k))) - 1.0);
    } }
  } }
  if (l_mom) {
    { const int _e3 = (nlev + 1);
    for (k = 1; k <= _e3; ++k) {
      { const int _e4 = npnts;
      for (i = 1; i <= _e4; ++i) {
        dubydt(i, k) = 0.0;
        dvbydt(i, k) = 0.0;
      } }
    } }
  }
  if (l_tracer) {
    { const int _e5 = ntra;
    for (ktra = 1; ktra <= _e5; ++ktra) {
      { const int _e6 = nlev;
      for (k = 1; k <= _e6; ++k) {
        { const int _e7 = npnts;
        for (i = 1; i <= _e7; ++i) {
          dtrabydt(i, k, ktra) = 0.0;
        } }
      } }
    } }
  }
  return;
}

}  // namespace lfric::physics
