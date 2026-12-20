// mym_initialize (HoC boundary layer and Smith cloud), ported from the preprocessed Fortran by hoc/f2c/f2c.py
#include "science/physics_schemes/hoc/gen/mym_initialize.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/atm_fields_bounds_mod.hpp"
#include "science/physics_schemes/hoc/modules/mym_const_mod.hpp"
#include "science/physics_schemes/hoc/modules/mym_option_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/hoc/modules/um_types.hpp"
#include "science/physics_schemes/hoc/gen/mym_level2.hpp"
#include "science/physics_schemes/hoc/gen/mym_calcphi.hpp"
#include "science/physics_schemes/hoc/gen/mym_length.hpp"
#include "science/physics_schemes/hoc/gen/mym_diff_matcoef.hpp"
#include "science/physics_schemes/hoc/gen/mym_implic.hpp"

namespace lfric::physics::hoc {

// mym_initialize (mym_initialize.f90 lines 57-515)
void mym_initialize(int bl_levels, double* z_uv_p, double* z_tq_p, double* dbdz_p, double* dvdzm_p, double* dtldzm_p, double* dqwdzm_p, double* fqw_p, double* ftl_p, double* u_s_p, double* r_mosurf_p, double* fb_surf_p, double* delta_smag_p, double* e_trb_p, double* tsq_p, double* qsq_p, double* cov_p) {
  using atm_fields_bounds_mod::tdims;
  using atm_fields_bounds_mod::pdims;
  using atm_fields_bounds_mod::tdims_s;
  using mym_const_mod::qke_max;
  using mym_const_mod::coef_trbvar_diff;
  using mym_const_mod::coef_trbvar_diff_tke;
  using mym_option_mod::my_lowest_pd_surf;
  using mym_option_mod::l_my_extra_level;
  using mym_option_mod::my_z_extra_fact;
  using mym_option_mod::tke_levels;
  using mym_option_mod::l_my_lowest_pd_surf_tqc;
  using planet_constants_mod::vkman;
  using um_types::real_eps;
  V3<double> z_uv{z_uv_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, ((bl_levels + 1))};
  V3<double> z_tq{z_tq_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> dbdz{dbdz_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 2, (tke_levels) - (2) + 1};
  V3<double> dvdzm{dvdzm_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 2, (bl_levels) - (2) + 1};
  V3<double> dtldzm{dtldzm_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 2, (bl_levels) - (2) + 1};
  V3<double> dqwdzm{dqwdzm_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 2, (bl_levels) - (2) + 1};
  V3<double> fqw{fqw_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> ftl{ftl_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V2<double> u_s{u_s_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1};
  V2<double> r_mosurf{r_mosurf_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1};
  V2<double> fb_surf{fb_surf_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1};
  V2<double> delta_smag{delta_smag_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1};
  V3<double> e_trb{e_trb_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> tsq{tsq_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> qsq{qsq_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> cov{cov_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "MYM_INITIALIZE";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int ll = uninit_value<int>();
  [[maybe_unused]] double phm = uninit_value<double>();
  [[maybe_unused]] double elq = uninit_value<double>();
  [[maybe_unused]] A3<double> gm(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> gh(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> sm(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> sh(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> el(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> qkw(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A2<double> pmz(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end);
  [[maybe_unused]] A2<double> phh(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end);
  [[maybe_unused]] A3<double> pdk(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> pdt(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> pdq(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> pdc(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A2<double> pdk0(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end);
  [[maybe_unused]] A2<double> pdt0(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end);
  [[maybe_unused]] A2<double> pdq0(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end);
  [[maybe_unused]] A2<double> pdc0(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end);
  [[maybe_unused]] A3<double> aa_qke(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> bb_qke(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> cc_qke(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> aa_tsq(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> bb_tsq(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> cc_tsq(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> aa_qsq(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> bb_qsq(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> cc_qsq(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> aa_cov(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> bb_cov(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> cc_cov(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> aa_oth(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> bb_oth(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> cc_oth(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> qke_nohalo(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> dfm(tdims_s.i_start, tdims_s.i_end, tdims_s.j_start, tdims_s.j_end, 1, bl_levels);
  [[maybe_unused]] int my3_itr_ini = uninit_value<int>();
  [[maybe_unused]] int k_start = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  my3_itr_ini = (tke_levels + 1);
  if ((my_lowest_pd_surf == 0)) {
    l_my_extra_level = false;
    my_z_extra_fact = 1.0;
  }
  if (l_my_extra_level) {
    k_start = 1;
  } else {
    k_start = 2;
  }
  { const int _e1 = bl_levels;
  for (k = 1; k <= _e1; ++k) {
    { const int _e2 = tdims.j_end;
    for (j = tdims.j_start; j <= _e2; ++j) {
      { const int _e3 = tdims.i_end;
      for (i = tdims.i_start; i <= _e3; ++i) {
        e_trb(i, j, k) = 0.0;
        tsq(i, j, k) = 0.0;
        qsq(i, j, k) = 0.0;
        cov(i, j, k) = 0.0;
      } }
    } }
  } }
  mym_level2(bl_levels, ptr(dbdz), ptr(dvdzm), ptr(gm), ptr(gh), ptr(sm), ptr(sh));
  { const int _e4 = tdims.j_end;
  for (j = tdims.j_start; j <= _e4; ++j) {
    { const int _e5 = tdims.i_end;
    for (i = tdims.i_start; i <= _e5; ++i) {
      qke_nohalo(i, j, 1) = 0.0;
    } }
  } }
  { const int _e6 = tke_levels;
  for (k = 2; k <= _e6; ++k) {
    { const int _e7 = tdims.j_end;
    for (j = tdims.j_start; j <= _e7; ++j) {
      { const int _e8 = tdims.i_end;
      for (i = tdims.i_start; i <= _e8; ++i) {
        pdk(i, j, k) = ((sm(i, j, k) * gm(i, j, k)) + (sh(i, j, k) * gh(i, j, k)));
        if ((pdk(i, j, k) <= 0.0)) {
          qke_nohalo(i, j, k) = 0.0;
          pdk(i, j, k) = 0.0;
          pdt(i, j, k) = 0.0;
          pdq(i, j, k) = 0.0;
          pdc(i, j, k) = 0.0;
        } else {
          qke_nohalo(i, j, k) = 1.0e-5;
          pdt(i, j, k) = (sh(i, j, k) * fipow(dtldzm(i, j, k), 2));
          pdq(i, j, k) = (sh(i, j, k) * fipow(dqwdzm(i, j, k), 2));
          pdc(i, j, k) = ((sh(i, j, k) * dtldzm(i, j, k)) * dqwdzm(i, j, k));
        }
      } }
    } }
  } }
  if ((my_lowest_pd_surf > 0)) {
    mym_calcphi(bl_levels, ptr(z_tq), ptr(r_mosurf), ptr(pmz), ptr(phh));
    if (l_my_extra_level) {
      throw std::runtime_error("mym_initialize: lines 334-351 not ported (not run in the BOMEX reference)");
    } else {
      { const int _e9 = tdims.j_end;
      for (j = tdims.j_start; j <= _e9; ++j) {
        { const int _e10 = tdims.i_end;
        for (i = tdims.i_start; i <= _e10; ++i) {
          pdk0(i, j) = (((1.0 * fipow(u_s(i, j), 3)) * pmz(i, j)) / ((vkman * z_tq(i, j, 1))));
        } }
      } }
      if (l_my_lowest_pd_surf_tqc) {
        { const int _e11 = tdims.j_end;
        for (j = tdims.j_start; j <= _e11; ++j) {
          { const int _e12 = tdims.i_end;
          for (i = tdims.i_start; i <= _e12; ++i) {
            phm = (((1.0 / u_s(i, j)) * phh(i, j)) / ((vkman * z_tq(i, j, 1))));
            pdt0(i, j) = (phm * fipow(ftl(i, j, 1), 2));
            pdq0(i, j) = (phm * fipow(fqw(i, j, 1), 2));
            pdc0(i, j) = ((phm * ftl(i, j, 1)) * fqw(i, j, 1));
          } }
        } }
      }
    }
  }
  { const int _e13 = my3_itr_ini;
  for (ll = 1; ll <= _e13; ++ll) {
    mym_length(tdims.i_end, tdims.j_end, 0, 0, bl_levels, ptr(qke_nohalo), ptr(z_uv), ptr(z_tq), ptr(dbdz), ptr(delta_smag), ptr(r_mosurf), ptr(fb_surf), ptr(qkw), ptr(el));
    { const int _e14 = tke_levels;
    for (k = 2; k <= _e14; ++k) {
      { const int _e15 = tdims.j_end;
      for (j = tdims.j_start; j <= _e15; ++j) {
        { const int _e16 = tdims.i_end;
        for (i = tdims.i_start; i <= _e16; ++i) {
          if ((qke_nohalo(i, j, k) <= 0.0)) {
            qkw(i, j, k) = 0.0;
          }
          dfm(i, j, k) = ((sm(i, j, k) * qkw(i, j, k)) * el(i, j, k));
        } }
      } }
    } }
    mym_diff_matcoef(bl_levels, coef_trbvar_diff_tke, ptr(z_uv), ptr(z_tq), ptr(dfm), ptr(aa_qke), ptr(bb_qke), ptr(cc_qke));
    mym_diff_matcoef(bl_levels, coef_trbvar_diff, ptr(z_uv), ptr(z_tq), ptr(dfm), ptr(aa_oth), ptr(bb_oth), ptr(cc_oth));
    { const int _e17 = tke_levels;
    for (k = k_start; k <= _e17; ++k) {
      { const int _e18 = tdims.j_end;
      for (j = tdims.j_start; j <= _e18; ++j) {
        { const int _e19 = tdims.i_end;
        for (i = tdims.i_start; i <= _e19; ++i) {
          if ((bb_qke(i, j, k) == 0.0)) {
            aa_qke(i, j, k) = 0.0;
            bb_qke(i, j, k) = 1.0;
            cc_qke(i, j, k) = 0.0;
            qke_nohalo(i, j, k) = 0.0;
            aa_tsq(i, j, k) = 0.0;
            bb_tsq(i, j, k) = 1.0;
            cc_tsq(i, j, k) = 0.0;
            tsq(i, j, k) = 0.0;
            aa_qsq(i, j, k) = 0.0;
            bb_qsq(i, j, k) = 1.0;
            cc_qsq(i, j, k) = 0.0;
            qsq(i, j, k) = 0.0;
            aa_cov(i, j, k) = 0.0;
            bb_cov(i, j, k) = 1.0;
            cc_cov(i, j, k) = 0.0;
            cov(i, j, k) = 0.0;
          } else {
            throw std::runtime_error("mym_initialize: lines 423-453 not ported (not run in the BOMEX reference)");
          }
        } }
      } }
    } }
    if ((my_lowest_pd_surf > 0)) {
      k = k_start;
      { const int _e20 = tdims.j_end;
      for (j = tdims.j_start; j <= _e20; ++j) {
        { const int _e21 = tdims.i_end;
        for (i = tdims.i_start; i <= _e21; ++i) {
          if ((std::abs(bb_qke(i, j, k)) >= real_eps)) {
            qke_nohalo(i, j, k) = (2.0 * pdk0(i, j));
          }
        } }
      } }
      if (l_my_lowest_pd_surf_tqc) {
        { const int _e22 = tdims.j_end;
        for (j = tdims.j_start; j <= _e22; ++j) {
          { const int _e23 = tdims.i_end;
          for (i = tdims.i_start; i <= _e23; ++i) {
            if ((std::abs(bb_qke(i, j, k)) >= real_eps)) {
              tsq(i, j, k) = (2.0 * pdt0(i, j));
              qsq(i, j, k) = (2.0 * pdq0(i, j));
              cov(i, j, k) = (2.0 * pdc0(i, j));
            }
          } }
        } }
      }
    }
    mym_implic(tke_levels, k_start, tke_levels, ptr(aa_qke), ptr(bb_qke), ptr(cc_qke), ptr(qke_nohalo));
    mym_implic(tke_levels, k_start, tke_levels, ptr(aa_tsq), ptr(bb_tsq), ptr(cc_tsq), ptr(tsq));
    mym_implic(tke_levels, k_start, tke_levels, ptr(aa_qsq), ptr(bb_qsq), ptr(cc_qsq), ptr(qsq));
    mym_implic(tke_levels, k_start, tke_levels, ptr(aa_cov), ptr(bb_cov), ptr(cc_cov), ptr(cov));
  } }
  { const int _e24 = tke_levels;
  for (k = k_start; k <= _e24; ++k) {
    { const int _e25 = tdims.j_end;
    for (j = tdims.j_start; j <= _e25; ++j) {
      { const int _e26 = tdims.i_end;
      for (i = tdims.i_start; i <= _e26; ++i) {
        e_trb(i, j, k) = (0.5 * fmin2(fmax2(qke_nohalo(i, j, k), 1.0e-20), qke_max));
        tsq(i, j, k) = fmax2(tsq(i, j, k), 0.0);
        qsq(i, j, k) = fmax2(qsq(i, j, k), 0.0);
      } }
    } }
  } }
  return;
}

}  // namespace lfric::physics::hoc
