// mym_turbulence (HoC boundary layer and Smith cloud), ported from the preprocessed Fortran by hoc/f2c/f2c.py
#include "science/physics_schemes/hoc/gen/mym_turbulence.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/atm_fields_bounds_mod.hpp"
#include "science/physics_schemes/um/modules/conversions_mod.hpp"
#include "science/physics_schemes/hoc/modules/mym_const_mod.hpp"
#include "science/physics_schemes/hoc/modules/mym_option_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/hoc/gen/mym_level2.hpp"
#include "science/physics_schemes/hoc/gen/mym_length.hpp"
#include "science/physics_schemes/hoc/gen/mym_update_covariance.hpp"
#include "science/physics_schemes/hoc/gen/mym_update_fields.hpp"

namespace lfric::physics::hoc {

// mym_turbulence (mym_turbulence.f90 lines 58-1268)
void mym_turbulence(int bl_levels, int levflag, strnewbldiag& bl_diag, double* z_uv_p, double* z_tq_p, double* vq_p, double* vt_p, double* gtr_p, double* fqw_p, double* ftl_p, double* wb_ng_p, double* dbdz_p, double* dtldz_p, double* dqwdz_p, double* dvdzm_p, double* dudz_p, double* dvdz_p, double* delta_smag_p, double* r_mosurf_p, double* u_s_p, double* fb_surf_p, double* pmz_p, double* phh_p, double* qke_p, double* tsq_p, double* qsq_p, double* cov_p, double* dfm_p, double* dfh_p, double* dfu_cg_p, double* dfv_cg_p, double* dft_cg_p, double* dfq_cg_p, double* leonard_kl_tke_p) {
  using atm_fields_bounds_mod::tdims;
  using atm_fields_bounds_mod::pdims;
  using atm_fields_bounds_mod::tdims_l;
  using atm_fields_bounds_mod::tdims_s;
  using conversions_mod::pi;
  using mym_const_mod::e1c;
  using mym_const_mod::e2c;
  using mym_const_mod::e3c;
  using mym_const_mod::e4c;
  using mym_const_mod::e5c;
  using mym_const_mod::a1;
  using mym_const_mod::a2;
  using mym_const_mod::c1;
  using mym_const_mod::c5;
  using mym_const_mod::b2;
  using mym_const_mod::qke_max;
  using mym_const_mod::coef_trbvar_diff;
  using mym_const_mod::coef_trbvar_diff_tke;
  using mym_const_mod::a1_2;
  using mym_const_mod::b1;
  using mym_const_mod::one_third;
  using mym_const_mod::cc3;
  using mym_option_mod::my_lowest_pd_surf;
  using mym_option_mod::l_my_extra_level;
  using mym_option_mod::l_my_prod_adj;
  using mym_option_mod::my_prod_adj_fact;
  using mym_option_mod::tke_levels;
  using mym_option_mod::l_my_lowest_pd_surf_tqc;
  using mym_option_mod::l_leonard_tke;
  using mym_option_mod::mymodel25;
  using mym_option_mod::mymodel3;
  using planet_constants_mod::vkman;
  V3<double> z_uv{z_uv_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, ((bl_levels + 1))};
  V3<double> z_tq{z_tq_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> vq{vq_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tke_levels)};
  V3<double> vt{vt_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tke_levels)};
  V3<double> gtr{gtr_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tke_levels)};
  V3<double> fqw{fqw_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> ftl{ftl_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> wb_ng{wb_ng_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tke_levels)};
  V3<double> dbdz{dbdz_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 2, (tke_levels) - (2) + 1};
  V3<double> dtldz{dtldz_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 2, (bl_levels) - (2) + 1};
  V3<double> dqwdz{dqwdz_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 2, (bl_levels) - (2) + 1};
  V3<double> dvdzm{dvdzm_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 2, (bl_levels) - (2) + 1};
  V3<double> dudz{dudz_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 2, (bl_levels) - (2) + 1};
  V3<double> dvdz{dvdz_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 2, (bl_levels) - (2) + 1};
  V2<double> delta_smag{delta_smag_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1};
  V2<double> r_mosurf{r_mosurf_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1};
  V2<double> u_s{u_s_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1};
  V2<double> fb_surf{fb_surf_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1};
  V2<double> pmz{pmz_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1};
  V2<double> phh{phh_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1};
  V3<double> qke{qke_p, tdims_l.i_start, (tdims_l.i_end) - (tdims_l.i_start) + 1, tdims_l.j_start, (tdims_l.j_end) - (tdims_l.j_start) + 1, 1, (bl_levels)};
  V3<double> tsq{tsq_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> qsq{qsq_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> cov{cov_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> dfm{dfm_p, tdims_s.i_start, (tdims_s.i_end) - (tdims_s.i_start) + 1, tdims_s.j_start, (tdims_s.j_end) - (tdims_s.j_start) + 1, 1, (bl_levels)};
  V3<double> dfh{dfh_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> dfu_cg{dfu_cg_p, tdims_s.i_start, (tdims_s.i_end) - (tdims_s.i_start) + 1, tdims_s.j_start, (tdims_s.j_end) - (tdims_s.j_start) + 1, 2, (bl_levels) - (2) + 1};
  V3<double> dfv_cg{dfv_cg_p, tdims_s.i_start, (tdims_s.i_end) - (tdims_s.i_start) + 1, tdims_s.j_start, (tdims_s.j_end) - (tdims_s.j_start) + 1, 2, (bl_levels) - (2) + 1};
  V3<double> dft_cg{dft_cg_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 2, (bl_levels) - (2) + 1};
  V3<double> dfq_cg{dfq_cg_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 2, (bl_levels) - (2) + 1};
  V4<double> leonard_kl_tke{leonard_kl_tke_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels) - (1) + 1, 1, (2)};
  const int full_impl = 0;
  const int half_impl = 1;
  const int expl = 2;
  const int imp_mode = full_impl;
  const std::string routinename = "MYM_TURBULENCE";
  const int zhook_in = 0;
  const int zhook_out = 1;
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int k_start = uninit_value<int>();
  [[maybe_unused]] int k_start_cor = uninit_value<int>();
  [[maybe_unused]] double e1 = uninit_value<double>();
  [[maybe_unused]] double e3 = uninit_value<double>();
  [[maybe_unused]] double e4 = uninit_value<double>();
  [[maybe_unused]] double q2sq = uninit_value<double>();
  [[maybe_unused]] double t2sq = uninit_value<double>();
  [[maybe_unused]] double r2sq = uninit_value<double>();
  [[maybe_unused]] double t3sq = uninit_value<double>();
  [[maybe_unused]] double r3sq = uninit_value<double>();
  [[maybe_unused]] double c3sq = uninit_value<double>();
  [[maybe_unused]] double wden = uninit_value<double>();
  [[maybe_unused]] double eden = uninit_value<double>();
  [[maybe_unused]] double reden = uninit_value<double>();
  [[maybe_unused]] double e6c = uninit_value<double>();
  [[maybe_unused]] double coef = uninit_value<double>();
  [[maybe_unused]] double elq = uninit_value<double>();
  [[maybe_unused]] double elh = uninit_value<double>();
  [[maybe_unused]] double phm = uninit_value<double>();
  [[maybe_unused]] double disp_coef = uninit_value<double>();
  [[maybe_unused]] double b1l = uninit_value<double>();
  [[maybe_unused]] double b2l = uninit_value<double>();
  [[maybe_unused]] double clow = uninit_value<double>();
  [[maybe_unused]] double cupp = uninit_value<double>();
  [[maybe_unused]] A3<double> gm(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> gh(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> sm(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> sh(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> qkw(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> elsq(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> gmel(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> ghel(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> qdiv(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> gamv(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> gamv_coef(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> gamt(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> gamt_tsq(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> gamt_cov(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> gamt_res(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> gamt_factor(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> gamq(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> gamq_qsq(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> gamq_cov(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> gamq_res(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> gamq_factor(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> pdc_factor(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> smd(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> smd_coef(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> e2(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> cu(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> cv(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> cu25(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> cv25(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> cw25(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> pdk(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> pdt_tsq(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> pdt_cov(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> pdt(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> pdq_qsq(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> pdq_cov(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> pdq(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> pdc_tsq(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> pdc_qsq(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> pdc_cov(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> pdc(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> bp(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> rp(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> el(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> q3sq(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> c2sq(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> bp_tsq;
  [[maybe_unused]] A3<double> rp_tsq;
  [[maybe_unused]] A3<double> bp_qsq;
  [[maybe_unused]] A3<double> rp_qsq;
  [[maybe_unused]] A3<double> bp_cov;
  [[maybe_unused]] A3<double> rp_cov;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if (l_my_extra_level) {
    k_start = 1;
  } else {
    k_start = 2;
  }
  if (l_leonard_tke) {
    { const int _e1 = bl_levels;
    for (k = 1; k <= _e1; ++k) {
      { const int _e2 = tdims.j_end;
      for (j = tdims.j_start; j <= _e2; ++j) {
        { const int _e3 = tdims.i_end;
        for (i = tdims.i_start; i <= _e3; ++i) {
          leonard_kl_tke(i, j, k, 1) = 1.0;
          leonard_kl_tke(i, j, k, 2) = 1.0;
        } }
      } }
    } }
  }
  mym_level2(bl_levels, ptr(dbdz), ptr(dvdzm), ptr(gm), ptr(gh), ptr(sm), ptr(sh));
  mym_length(tdims.i_end, tdims.j_end, tdims_l.halo_i, tdims_l.halo_j, bl_levels, ptr(qke), ptr(z_uv), ptr(z_tq), ptr(dbdz), ptr(delta_smag), ptr(r_mosurf), ptr(fb_surf), ptr(qkw), ptr(el));
  { const int _e4 = tke_levels;
  for (k = 2; k <= _e4; ++k) {
    { const int _e5 = tdims.j_end;
    for (j = tdims.j_start; j <= _e5; ++j) {
      { const int _e6 = tdims.i_end;
      for (i = tdims.i_start; i <= _e6; ++i) {
        elsq(i, j, k) = fipow(el(i, j, k), 2);
        q2sq = ((b1 * elsq(i, j, k)) * (((sm(i, j, k) * gm(i, j, k)) + (sh(i, j, k) * gh(i, j, k)))));
        q3sq(i, j, k) = fipow(qkw(i, j, k), 2);
        gmel(i, j, k) = (gm(i, j, k) * elsq(i, j, k));
        ghel(i, j, k) = (gh(i, j, k) * elsq(i, j, k));
        if ((q3sq(i, j, k) < q2sq)) {
          qdiv(i, j, k) = std::sqrt((q3sq(i, j, k) / q2sq));
          sm(i, j, k) = (sm(i, j, k) * qdiv(i, j, k));
          sh(i, j, k) = (sh(i, j, k) * qdiv(i, j, k));
          e1 = (q3sq(i, j, k) - ((e1c * ghel(i, j, k)) * fipow(qdiv(i, j, k), 2)));
          e2(i, j, k) = (q3sq(i, j, k) - ((e2c * ghel(i, j, k)) * fipow(qdiv(i, j, k), 2)));
          e3 = (e1 + ((e3c * ghel(i, j, k)) * fipow(qdiv(i, j, k), 2)));
          e4 = (e1 - ((e4c * ghel(i, j, k)) * fipow(qdiv(i, j, k), 2)));
          eden = ((e2(i, j, k) * e4) + (((e3 * e5c) * gmel(i, j, k)) * fipow(qdiv(i, j, k), 2)));
          eden = fmax2(eden, 1.0e-20);
          reden = (1.0 / eden);
        } else {
          e1 = (q3sq(i, j, k) - (e1c * ghel(i, j, k)));
          e2(i, j, k) = (q3sq(i, j, k) - (e2c * ghel(i, j, k)));
          e3 = (e1 + (e3c * ghel(i, j, k)));
          e4 = (e1 - (e4c * ghel(i, j, k)));
          eden = ((e2(i, j, k) * e4) + ((e3 * e5c) * gmel(i, j, k)));
          eden = fmax2(eden, 1.0e-20);
          reden = (1.0 / eden);
          qdiv(i, j, k) = 1.0;
          sm(i, j, k) = (((q3sq(i, j, k) * a1) * ((e3 - ((3.0 * c1) * e4)))) * reden);
          sh(i, j, k) = (((q3sq(i, j, k) * a2) * ((e2(i, j, k) + (((3.0 * c1) * e5c) * gmel(i, j, k))))) * reden);
        }
        cu25(i, j, k) = ((((e2(i, j, k) + ((((3.0 * c1) * e5c) * gmel(i, j, k)) * fipow(qdiv(i, j, k), 2)))) * one_third) * reden);
        cv25(i, j, k) = (cu25(i, j, k) * ((e4 - (((0.5 * e4c) * ghel(i, j, k)) * fipow(qdiv(i, j, k), 2)))));
        cw25(i, j, k) = (cu25(i, j, k) * e1);
        cu25(i, j, k) = ((1.0 - cv25(i, j, k)) - cw25(i, j, k));
      } }
    } }
  } }
  if (l_leonard_tke) {
    { const int _e7 = tke_levels;
    for (k = 2; k <= _e7; ++k) {
      { const int _e8 = tdims.j_end;
      for (j = tdims.j_start; j <= _e8; ++j) {
        { const int _e9 = tdims.i_end;
        for (i = tdims.i_start; i <= _e9; ++i) {
          e1 = fipow(((el(i, j, k) / delta_smag(i, j))), 2);
          leonard_kl_tke(i, j, k, 1) = (((36.0 * a2) * e1) * ((sm(i, j, k) + (((1.0 - c5)) * sh(i, j, k)))));
          leonard_kl_tke(i, j, k, 2) = ((((72.0 * a1) * e1) * ((1.0 - c5))) * sm(i, j, k));
        } }
      } }
    } }
  }
  if ((levflag == mymodel3)) {
    { const int _e10 = tke_levels;
    for (k = 2; k <= _e10; ++k) {
      { const int _e11 = tdims.j_end;
      for (j = tdims.j_start; j <= _e11; ++j) {
        { const int _e12 = tdims.i_end;
        for (i = tdims.i_start; i <= _e12; ++i) {
          t2sq = ((((qdiv(i, j, k) * b2) * elsq(i, j, k)) * sh(i, j, k)) * fipow(dtldz(i, j, k), 2));
          r2sq = ((((qdiv(i, j, k) * b2) * elsq(i, j, k)) * sh(i, j, k)) * fipow(dqwdz(i, j, k), 2));
          c2sq(i, j, k) = (((((qdiv(i, j, k) * b2) * elsq(i, j, k)) * sh(i, j, k)) * dtldz(i, j, k)) * dqwdz(i, j, k));
          t3sq = fmax2(tsq(i, j, k), 0.0);
          r3sq = fmax2(qsq(i, j, k), 0.0);
          c3sq = cov(i, j, k);
          c3sq = fsign(fmin2(std::abs(c3sq), std::sqrt((t3sq * r3sq))), c3sq);
          t2sq = ((vt(i, j, k) * t2sq) + (vq(i, j, k) * c2sq(i, j, k)));
          r2sq = ((vt(i, j, k) * c2sq(i, j, k)) + (vq(i, j, k) * r2sq));
          c2sq(i, j, k) = fmax2(((vt(i, j, k) * t2sq) + (vq(i, j, k) * r2sq)), 0.0);
          t3sq = ((vt(i, j, k) * t3sq) + (vq(i, j, k) * c3sq));
          r3sq = ((vt(i, j, k) * c3sq) + (vq(i, j, k) * r3sq));
          c3sq = fmax2(((vt(i, j, k) * t3sq) + (vq(i, j, k) * r3sq)), 0.0);
          if ((q3sq(i, j, k) < (-(gh(i, j, k) * elsq(i, j, k))))) {
            q3sq(i, j, k) = (-(elsq(i, j, k) * gh(i, j, k)));
          }
          e2(i, j, k) = (q3sq(i, j, k) - ((e2c * ghel(i, j, k)) * fipow(qdiv(i, j, k), 2)));
          e3 = (q3sq(i, j, k) + ((e3c * ghel(i, j, k)) * fipow(qdiv(i, j, k), 2)));
          e4 = (q3sq(i, j, k) - ((e4c * ghel(i, j, k)) * fipow(qdiv(i, j, k), 2)));
          eden = ((e2(i, j, k) * e4) + (((e3 * e5c) * gmel(i, j, k)) * fipow(qdiv(i, j, k), 2)));
          wden = (((((cc3 * fipow(gtr(i, j, k), 2)) * fipow(elsq(i, j, k), 2)) / elsq(i, j, k)) * fipow(qdiv(i, j, k), 2)) * (((e2(i, j, k) * e4c) - (((e3c * e5c) * gmel(i, j, k)) * fipow(qdiv(i, j, k), 2)))));
          if ((wden != 0.0)) {
            clow = (((q3sq(i, j, k) * ((0.12 - cw25(i, j, k)))) * eden) / wden);
            cupp = (((q3sq(i, j, k) * ((0.76 - cw25(i, j, k)))) * eden) / wden);
            if ((wden > 0.0)) {
              c3sq = fmin2(fmax2(c3sq, (c2sq(i, j, k) + clow)), (c2sq(i, j, k) + cupp));
            } else {
              c3sq = fmax2(fmin2(c3sq, (c2sq(i, j, k) + clow)), (c2sq(i, j, k) + cupp));
            }
          }
          e1 = (e2(i, j, k) + ((e5c * gmel(i, j, k)) * fipow(qdiv(i, j, k), 2)));
          eden = fmax2(eden, 1.0e-20);
          reden = (1.0 / eden);
          e6c = (((3.0 * a2) * cc3) * gtr(i, j, k));
          coef = (-(((e1 * qdiv(i, j, k)) * e6c) * reden));
          gamt_tsq(i, j, k) = (coef * vt(i, j, k));
          gamt_cov(i, j, k) = (coef * vq(i, j, k));
          gamt_res(i, j, k) = (-(coef * t2sq));
          gamq_qsq(i, j, k) = (coef * vq(i, j, k));
          gamq_cov(i, j, k) = (coef * vt(i, j, k));
          gamq_res(i, j, k) = (-(coef * r2sq));
          smd_coef(i, j, k) = (((((((elsq(i, j, k) * qdiv(i, j, k)) * e6c) * gtr(i, j, k)) * reden) * fipow(qdiv(i, j, k), 2)) * ((e3c + e4c))) * a1_2);
          gamv_coef(i, j, k) = ((((e1 * qdiv(i, j, k)) * e6c) * gtr(i, j, k)) * reden);
          smd(i, j, k) = (smd_coef(i, j, k) * ((c3sq - c2sq(i, j, k))));
          gamv(i, j, k) = (gamv_coef(i, j, k) * ((c3sq - c2sq(i, j, k))));
          qdiv(i, j, k) = 1.0;
          elq = (el(i, j, k) * qkw(i, j, k));
          dfm(i, j, k) = (elq * sm(i, j, k));
          dfh(i, j, k) = (elq * sh(i, j, k));
        } }
      } }
    } }
    if ((l_my_prod_adj && (((imp_mode == half_impl) || (imp_mode == full_impl))))) {
      { const int _e13 = tke_levels;
      for (k = 2; k <= _e13; ++k) {
        { const int _e14 = tdims.j_end;
        for (j = tdims.j_start; j <= _e14; ++j) {
          { const int _e15 = tdims.i_end;
          for (i = tdims.i_start; i <= _e15; ++i) {
            elq = (el(i, j, k) * qkw(i, j, k));
            elh = (elq * qdiv(i, j, k));
            disp_coef = ((qkw(i, j, k) / ((b2 * el(i, j, k)))) + (((0.5 * coef_trbvar_diff) * dfm(i, j, k)) * fipow(((((2.0 * pi) * my_prod_adj_fact(k)) / ((z_uv(i, j, k) - z_uv(i, j, (k - 1)))))), 2)));
            pdt_tsq(i, j, k) = ((elh * gamt_tsq(i, j, k)) * dtldz(i, j, k));
            if ((disp_coef < pdt_tsq(i, j, k))) {
              gamt_factor(i, j, k) = (disp_coef / pdt_tsq(i, j, k));
            } else {
              gamt_factor(i, j, k) = 1.0;
            }
            pdq_qsq(i, j, k) = ((elh * gamq_qsq(i, j, k)) * dqwdz(i, j, k));
            if ((disp_coef < pdq_qsq(i, j, k))) {
              gamq_factor(i, j, k) = (disp_coef / pdq_qsq(i, j, k));
            } else {
              gamq_factor(i, j, k) = 1.0;
            }
            gamt_tsq(i, j, k) = (gamt_factor(i, j, k) * gamt_tsq(i, j, k));
            gamt_cov(i, j, k) = (gamt_factor(i, j, k) * gamt_cov(i, j, k));
            gamt_res(i, j, k) = (gamt_factor(i, j, k) * gamt_res(i, j, k));
            gamq_qsq(i, j, k) = (gamq_factor(i, j, k) * gamq_qsq(i, j, k));
            gamq_cov(i, j, k) = (gamq_factor(i, j, k) * gamq_cov(i, j, k));
            gamq_res(i, j, k) = (gamq_factor(i, j, k) * gamq_res(i, j, k));
            pdc_cov(i, j, k) = ((elh * (((gamt_cov(i, j, k) * dqwdz(i, j, k)) + (gamq_cov(i, j, k) * dtldz(i, j, k))))) * 0.5);
            if ((disp_coef < pdc_cov(i, j, k))) {
              pdc_factor(i, j, k) = (disp_coef / pdc_cov(i, j, k));
            } else {
              pdc_factor(i, j, k) = 1.0;
            }
            gamt_tsq(i, j, k) = (pdc_factor(i, j, k) * gamt_tsq(i, j, k));
            gamt_cov(i, j, k) = (pdc_factor(i, j, k) * gamt_cov(i, j, k));
            gamt_res(i, j, k) = (pdc_factor(i, j, k) * gamt_res(i, j, k));
            gamq_qsq(i, j, k) = (pdc_factor(i, j, k) * gamq_qsq(i, j, k));
            gamq_cov(i, j, k) = (pdc_factor(i, j, k) * gamq_cov(i, j, k));
            gamq_res(i, j, k) = (pdc_factor(i, j, k) * gamq_res(i, j, k));
            gamt(i, j, k) = (((gamt_tsq(i, j, k) * tsq(i, j, k)) + (gamt_cov(i, j, k) * cov(i, j, k))) + gamt_res(i, j, k));
            gamq(i, j, k) = (((gamq_qsq(i, j, k) * qsq(i, j, k)) + (gamq_cov(i, j, k) * cov(i, j, k))) + gamq_res(i, j, k));
          } }
        } }
      } }
    } else {
      throw std::runtime_error("mym_turbulence: lines 770-788 not ported (not run in the BOMEX reference)");
    }
    { const int _e16 = tke_levels;
    for (k = 2; k <= _e16; ++k) {
      { const int _e17 = tdims.j_end;
      for (j = tdims.j_start; j <= _e17; ++j) {
        { const int _e18 = tdims.i_end;
        for (i = tdims.i_start; i <= _e18; ++i) {
          elq = (el(i, j, k) * qkw(i, j, k));
          elh = (elq * qdiv(i, j, k));
          pdk(i, j, k) = ((elq * (((sm(i, j, k) * gm(i, j, k)) + (sh(i, j, k) * gh(i, j, k))))) + wb_ng(i, j, k));
          pdt(i, j, k) = ((elh * (((sh(i, j, k) * dtldz(i, j, k)) + gamt_res(i, j, k)))) * dtldz(i, j, k));
          pdt_tsq(i, j, k) = ((elh * gamt_tsq(i, j, k)) * dtldz(i, j, k));
          pdt_cov(i, j, k) = ((elh * gamt_cov(i, j, k)) * dtldz(i, j, k));
          pdq(i, j, k) = ((elh * (((sh(i, j, k) * dqwdz(i, j, k)) + gamq_res(i, j, k)))) * dqwdz(i, j, k));
          pdq_qsq(i, j, k) = ((elh * gamq_qsq(i, j, k)) * dqwdz(i, j, k));
          pdq_cov(i, j, k) = ((elh * gamq_cov(i, j, k)) * dqwdz(i, j, k));
          pdc(i, j, k) = ((0.5 * elh) * ((((((sh(i, j, k) * dtldz(i, j, k)) + gamt_res(i, j, k))) * dqwdz(i, j, k)) + ((((sh(i, j, k) * dqwdz(i, j, k)) + gamq_res(i, j, k))) * dtldz(i, j, k)))));
          pdc_tsq(i, j, k) = (((elh * gamt_tsq(i, j, k)) * dqwdz(i, j, k)) * 0.5);
          pdc_qsq(i, j, k) = (((elh * gamq_qsq(i, j, k)) * dtldz(i, j, k)) * 0.5);
          pdc_cov(i, j, k) = ((0.5 * elh) * (((gamt_cov(i, j, k) * dqwdz(i, j, k)) + (gamq_cov(i, j, k) * dtldz(i, j, k)))));
          dfu_cg(i, j, k) = ((elq * smd(i, j, k)) * dudz(i, j, k));
          dfv_cg(i, j, k) = ((elq * smd(i, j, k)) * dvdz(i, j, k));
          dft_cg(i, j, k) = (elq * gamt(i, j, k));
          dfq_cg(i, j, k) = (elq * gamq(i, j, k));
        } }
      } }
    } }
  } else {
    throw std::runtime_error("mym_turbulence: lines 863-897 not ported (not run in the BOMEX reference)");
  }
  if ((my_lowest_pd_surf > 0)) {
    if (l_my_extra_level) {
      throw std::runtime_error("mym_turbulence: lines 903-919 not ported (not run in the BOMEX reference)");
    } else {
      { const int _e19 = tdims.j_end;
      for (j = tdims.j_start; j <= _e19; ++j) {
        { const int _e20 = tdims.i_end;
        for (i = tdims.i_start; i <= _e20; ++i) {
          pdk(i, j, 2) = (((1.0 * fipow(u_s(i, j), 3)) * pmz(i, j)) / ((vkman * z_tq(i, j, 1))));
          pdk(i, j, 1) = 0.0;
          pdt(i, j, 1) = 0.0;
          pdq(i, j, 1) = 0.0;
          pdc(i, j, 1) = 0.0;
        } }
      } }
      if (l_my_lowest_pd_surf_tqc) {
        { const int _e21 = tdims.j_end;
        for (j = tdims.j_start; j <= _e21; ++j) {
          { const int _e22 = tdims.i_end;
          for (i = tdims.i_start; i <= _e22; ++i) {
            phm = (((1.0 / u_s(i, j)) * phh(i, j)) / ((vkman * z_tq(i, j, 1))));
            pdt(i, j, 2) = (phm * fipow(ftl(i, j, 1), 2));
            pdq(i, j, 2) = (phm * fipow(fqw(i, j, 1), 2));
            pdc(i, j, 2) = ((phm * ftl(i, j, 1)) * fqw(i, j, 1));
            pdt_tsq(i, j, 2) = 0.0;
            pdt_cov(i, j, 2) = 0.0;
            pdq_qsq(i, j, 2) = 0.0;
            pdq_cov(i, j, 2) = 0.0;
            pdc_tsq(i, j, 2) = 0.0;
            pdc_qsq(i, j, 2) = 0.0;
            pdc_cov(i, j, 2) = 0.0;
          } }
        } }
      }
    }
  } else {
    throw std::runtime_error("mym_turbulence: lines 951-958 not ported (not run in the BOMEX reference)");
  }
  { const int _e23 = tdims.j_end;
  for (j = tdims.j_start; j <= _e23; ++j) {
    { const int _e24 = tdims.i_end;
    for (i = tdims.i_start; i <= _e24; ++i) {
      gamt(i, j, 1) = 0.0;
      gamq(i, j, 1) = 0.0;
      gamv(i, j, 1) = 0.0;
      smd(i, j, 1) = 0.0;
      dfh(i, j, 1) = 0.0;
      pdt_tsq(i, j, 1) = 0.0;
      pdt_cov(i, j, 1) = 0.0;
      pdq_qsq(i, j, 1) = 0.0;
      pdq_cov(i, j, 1) = 0.0;
      pdc_tsq(i, j, 1) = 0.0;
      pdc_qsq(i, j, 1) = 0.0;
      pdc_cov(i, j, 1) = 0.0;
    } }
  } }
  if (bl_diag.l_tke_shr_prod) {
    throw std::runtime_error("mym_turbulence: lines 980-988 not ported (not run in the BOMEX reference)");
  }
  if (bl_diag.l_tke_boy_prod) {
    throw std::runtime_error("mym_turbulence: lines 992-1000 not ported (not run in the BOMEX reference)");
  }
  if (bl_diag.l_tke_dissp) {
    throw std::runtime_error("mym_turbulence: lines 1004-1011 not ported (not run in the BOMEX reference)");
  }
  if ((levflag == mymodel3)) {
    if ((imp_mode == full_impl)) {
      mym_update_covariance(bl_levels, ptr(z_uv), ptr(z_tq), ptr(qkw), ptr(el), ptr(dfm), ptr(pdt_tsq), ptr(pdt_cov), ptr(pdt), ptr(pdq_qsq), ptr(pdq_cov), ptr(pdq), ptr(pdc_cov), ptr(pdc_tsq), ptr(pdc_qsq), ptr(pdc), ptr(tsq), ptr(qsq), ptr(cov));
    } else {
      bp_tsq = A3<double>(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
      rp_tsq = A3<double>(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
      bp_qsq = A3<double>(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
      rp_qsq = A3<double>(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
      bp_cov = A3<double>(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
      rp_cov = A3<double>(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
      if ((imp_mode == half_impl)) {
        { const int _e25 = tke_levels;
        for (k = k_start; k <= _e25; ++k) {
          { const int _e26 = tdims.j_end;
          for (j = tdims.j_start; j <= _e26; ++j) {
            { const int _e27 = tdims.i_end;
            for (i = tdims.i_start; i <= _e27; ++i) {
              pdt(i, j, k) = (pdt(i, j, k) + (pdt_cov(i, j, k) * cov(i, j, k)));
              pdq(i, j, k) = (pdq(i, j, k) + (pdq_cov(i, j, k) * cov(i, j, k)));
              pdc(i, j, k) = ((pdc(i, j, k) + (pdc_tsq(i, j, k) * tsq(i, j, k))) + (pdc_qsq(i, j, k) * qsq(i, j, k)));
              b2l = ((2.0 * qkw(i, j, k)) / ((b2 * el(i, j, k))));
              bp_tsq(i, j, k) = (b2l - (2.0 * pdt_tsq(i, j, k)));
              rp_tsq(i, j, k) = (2.0 * pdt(i, j, k));
              bp_qsq(i, j, k) = (b2l - (2.0 * pdq_qsq(i, j, k)));
              rp_qsq(i, j, k) = (2.0 * pdq(i, j, k));
              bp_cov(i, j, k) = (b2l - (2.0 * pdc_cov(i, j, k)));
              rp_cov(i, j, k) = (2.0 * pdc(i, j, k));
            } }
          } }
        } }
      } else if ((imp_mode == expl)) {
        { const int _e28 = tke_levels;
        for (k = k_start; k <= _e28; ++k) {
          { const int _e29 = tdims.j_end;
          for (j = tdims.j_start; j <= _e29; ++j) {
            { const int _e30 = tdims.i_end;
            for (i = tdims.i_start; i <= _e30; ++i) {
              pdt(i, j, k) = ((pdt(i, j, k) + (pdt_tsq(i, j, k) * tsq(i, j, k))) + (pdt_cov(i, j, k) * cov(i, j, k)));
              pdq(i, j, k) = ((pdq(i, j, k) + (pdq_qsq(i, j, k) * qsq(i, j, k))) + (pdq_cov(i, j, k) * cov(i, j, k)));
              pdc(i, j, k) = (((pdc(i, j, k) + (pdc_cov(i, j, k) * cov(i, j, k))) + (pdc_tsq(i, j, k) * tsq(i, j, k))) + (pdc_qsq(i, j, k) * qsq(i, j, k)));
              b2l = ((2.0 * qkw(i, j, k)) / ((b2 * el(i, j, k))));
              bp_tsq(i, j, k) = b2l;
              rp_tsq(i, j, k) = (2.0 * pdt(i, j, k));
              bp_qsq(i, j, k) = b2l;
              rp_qsq(i, j, k) = (2.0 * pdq(i, j, k));
              bp_cov(i, j, k) = b2l;
              rp_cov(i, j, k) = (2.0 * pdc(i, j, k));
            } }
          } }
        } }
      }
      mym_update_fields(bl_levels, coef_trbvar_diff, ptr(z_uv), ptr(z_tq), ptr(dfm), ptr(rp_tsq), ptr(bp_tsq), ptr(tsq));
      mym_update_fields(bl_levels, coef_trbvar_diff, ptr(z_uv), ptr(z_tq), ptr(dfm), ptr(rp_qsq), ptr(bp_qsq), ptr(qsq));
      mym_update_fields(bl_levels, coef_trbvar_diff, ptr(z_uv), ptr(z_tq), ptr(dfm), ptr(rp_cov), ptr(bp_cov), ptr(cov));
      rp_cov = decltype(rp_cov)();
      bp_cov = decltype(bp_cov)();
      rp_qsq = decltype(rp_qsq)();
      bp_qsq = decltype(bp_qsq)();
      rp_tsq = decltype(rp_tsq)();
      bp_tsq = decltype(bp_tsq)();
    }
  } else {
    throw std::runtime_error("mym_turbulence: lines 1117-1130 not ported (not run in the BOMEX reference)");
  }
  if ((levflag >= mymodel25)) {
    if ((my_lowest_pd_surf > 0)) {
      k_start_cor = (k_start + 1);
    } else {
      k_start_cor = k_start;
    }
    if (((levflag == mymodel3) && (((imp_mode == half_impl) || (imp_mode == full_impl))))) {
      { const int _e31 = tke_levels;
      for (k = k_start_cor; k <= _e31; ++k) {
        { const int _e32 = tdims.j_end;
        for (j = tdims.j_start; j <= _e32; ++j) {
          { const int _e33 = tdims.i_end;
          for (i = tdims.i_start; i <= _e33; ++i) {
            t3sq = fmax2(tsq(i, j, k), 0.0);
            r3sq = fmax2(qsq(i, j, k), 0.0);
            c3sq = cov(i, j, k);
            c3sq = fsign(fmin2(std::abs(c3sq), std::sqrt((t3sq * r3sq))), c3sq);
            t3sq = ((vt(i, j, k) * t3sq) + (vq(i, j, k) * c3sq));
            r3sq = ((vt(i, j, k) * c3sq) + (vq(i, j, k) * r3sq));
            c3sq = fmax2(((vt(i, j, k) * t3sq) + (vq(i, j, k) * r3sq)), 0.0);
            elq = (el(i, j, k) * qkw(i, j, k));
            smd(i, j, k) = (smd_coef(i, j, k) * ((c3sq - c2sq(i, j, k))));
            pdk(i, j, k) = (pdk(i, j, k) + (elq * (((smd(i, j, k) * gm(i, j, k)) + (gamv_coef(i, j, k) * ((c3sq - c2sq(i, j, k))))))));
          } }
        } }
      } }
    } else {
      throw std::runtime_error("mym_turbulence: lines 1170-1178 not ported (not run in the BOMEX reference)");
    }
    { const int _e34 = tke_levels;
    for (k = k_start; k <= _e34; ++k) {
      { const int _e35 = tdims.j_end;
      for (j = tdims.j_start; j <= _e35; ++j) {
        { const int _e36 = tdims.i_end;
        for (i = tdims.i_start; i <= _e36; ++i) {
          b1l = (b1 * el(i, j, k));
          bp(i, j, k) = ((2.0 * qkw(i, j, k)) / b1l);
          rp(i, j, k) = (2.0 * pdk(i, j, k));
        } }
      } }
    } }
    mym_update_fields(bl_levels, coef_trbvar_diff_tke, ptr(z_uv), ptr(z_tq), ptr(dfm), ptr(rp), ptr(bp), ptr(qke));
  } else {
    throw std::runtime_error("mym_turbulence: lines 1197-1205 not ported (not run in the BOMEX reference)");
  }
  { const int _e37 = tke_levels;
  for (k = 1; k <= _e37; ++k) {
    { const int _e38 = tdims.j_end;
    for (j = tdims.j_start; j <= _e38; ++j) {
      { const int _e39 = tdims.i_end;
      for (i = tdims.i_start; i <= _e39; ++i) {
        qke(i, j, k) = fmin2(fmax2(qke(i, j, k), 1.0e-20), qke_max);
        tsq(i, j, k) = fmax2(tsq(i, j, k), 0.0);
        qsq(i, j, k) = fmax2(qsq(i, j, k), 0.0);
      } }
    } }
  } }
  { const int _e40 = bl_levels;
  for (k = (tke_levels + 1); k <= _e40; ++k) {
    { const int _e41 = tdims.j_end;
    for (j = tdims.j_start; j <= _e41; ++j) {
      throw std::runtime_error("mym_turbulence: lines 1220-1231 not ported (not run in the BOMEX reference)");
    } }
  } }
  if (bl_diag.l_elm) {
    throw std::runtime_error("mym_turbulence: lines 1236-1242 not ported (not run in the BOMEX reference)");
  }
  if (bl_diag.l_sm) {
    throw std::runtime_error("mym_turbulence: lines 1246-1252 not ported (not run in the BOMEX reference)");
  }
  if (bl_diag.l_sh) {
    throw std::runtime_error("mym_turbulence: lines 1256-1262 not ported (not run in the BOMEX reference)");
  }
  return;
}

}  // namespace lfric::physics::hoc
