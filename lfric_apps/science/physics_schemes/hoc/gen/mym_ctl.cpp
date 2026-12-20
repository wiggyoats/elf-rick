// mym_ctl (HoC boundary layer and Smith cloud), ported from the preprocessed Fortran by hoc/f2c/f2c.py
#include "science/physics_schemes/hoc/gen/mym_ctl.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/atm_fields_bounds_mod.hpp"
#include "science/physics_schemes/um/modules/gen_phys_inputs_mod.hpp"
#include "science/physics_schemes/hoc/modules/mym_option_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/hoc/gen/mym_const_set.hpp"
#include "science/physics_schemes/hoc/gen/mym_initialize.hpp"
#include "science/physics_schemes/hoc/gen/mym_condensation.hpp"
#include "science/physics_schemes/hoc/gen/mym_calcphi.hpp"
#include "science/physics_schemes/hoc/gen/mym_turbulence.hpp"

namespace lfric::physics::hoc {

// mym_ctl (mym_ctl.f90 lines 54-657)
void mym_ctl(int bl_levels, int levflag, strnewbldiag& bl_diag, double* z_uv_p, double* z_tq_p, double* u_p_p, double* v_p_p, double* qw_p, double* tl_p, double* t_p, double* q_p, double* qcl_p, double* qcf_p, double* bq_gb_p, double* bt_gb_p, double* rho_mix_p, double* rho_wet_tq_p, double* fqw_p, double* ftl_p, double* dtldzm_p, double* dqwdzm_p, double* dudz_p, double* dvdz_p, double* dbdz_p, double* dvdzm_p, double* delta_smag_p, double* p_theta_levels_p, double* p_half_p, double* u_s_p, double* fb_surf_p, double* pstar_p, double* e_trb_p, double* tsq_trb_p, double* qsq_trb_p, double* cov_trb_p, double* rhokm_p, double* rhokh_p, double* zhpar_shcu_p, double* visc_m_p, double* visc_h_p, double* rhogamu_p, double* rhogamv_p, double* rhogamt_p, double* rhogamq_p, double* leonard_kl_tke_p) {
  using atm_fields_bounds_mod::tdims;
  using atm_fields_bounds_mod::pdims;
  using atm_fields_bounds_mod::tdims_l;
  using atm_fields_bounds_mod::tdims_s;
  using gen_phys_inputs_mod::l_mr_physics;
  using mym_option_mod::l_my_condense;
  using mym_option_mod::l_shcu_buoy;
  using mym_option_mod::my_lowest_pd_surf;
  using mym_option_mod::tke_levels;
  using mym_option_mod::l_my_initialize;
  using mym_option_mod::l_my_ini_zero;
  using mym_option_mod::my_ini_dbdz_min;
  using mym_option_mod::l_3dtke;
  using planet_constants_mod::vkman;
  using planet_constants_mod::kappa;
  using planet_constants_mod::pref;
  using planet_constants_mod::c_virtual;
  using planet_constants_mod::g;
  V3<double> z_uv{z_uv_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, ((bl_levels + 1))};
  V3<double> z_tq{z_tq_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> u_p{u_p_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, (bl_levels)};
  V3<double> v_p{v_p_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, (bl_levels)};
  V3<double> qw{qw_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> tl{tl_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> t{t_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> q{q_p, tdims_l.i_start, (tdims_l.i_end) - (tdims_l.i_start) + 1, tdims_l.j_start, (tdims_l.j_end) - (tdims_l.j_start) + 1, tdims_l.k_start, (bl_levels) - (tdims_l.k_start) + 1};
  V3<double> qcl{qcl_p, tdims_l.i_start, (tdims_l.i_end) - (tdims_l.i_start) + 1, tdims_l.j_start, (tdims_l.j_end) - (tdims_l.j_start) + 1, tdims_l.k_start, (bl_levels) - (tdims_l.k_start) + 1};
  V3<double> qcf{qcf_p, tdims_l.i_start, (tdims_l.i_end) - (tdims_l.i_start) + 1, tdims_l.j_start, (tdims_l.j_end) - (tdims_l.j_start) + 1, tdims_l.k_start, (bl_levels) - (tdims_l.k_start) + 1};
  V3<double> bq_gb{bq_gb_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> bt_gb{bt_gb_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> rho_mix{rho_mix_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, ((bl_levels + 1))};
  V3<double> rho_wet_tq{rho_wet_tq_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> fqw{fqw_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> ftl{ftl_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> dtldzm{dtldzm_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 2, (bl_levels) - (2) + 1};
  V3<double> dqwdzm{dqwdzm_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 2, (bl_levels) - (2) + 1};
  V3<double> dudz{dudz_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 2, (bl_levels) - (2) + 1};
  V3<double> dvdz{dvdz_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 2, (bl_levels) - (2) + 1};
  V3<double> dbdz{dbdz_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 2, (bl_levels) - (2) + 1};
  V3<double> dvdzm{dvdzm_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 2, (bl_levels) - (2) + 1};
  V2<double> delta_smag{delta_smag_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1};
  V3<double> p_theta_levels{p_theta_levels_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 0, ((bl_levels + 1)) - (0) + 1};
  V3<double> p_half{p_half_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, (bl_levels)};
  V2<double> u_s{u_s_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1};
  V2<double> fb_surf{fb_surf_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1};
  V2<double> pstar{pstar_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1};
  V3<double> e_trb{e_trb_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> tsq_trb{tsq_trb_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> qsq_trb{qsq_trb_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> cov_trb{cov_trb_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> rhokm{rhokm_p, tdims_s.i_start, (tdims_s.i_end) - (tdims_s.i_start) + 1, tdims_s.j_start, (tdims_s.j_end) - (tdims_s.j_start) + 1, 1, (bl_levels)};
  V3<double> rhokh{rhokh_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, (bl_levels)};
  V2<double> zhpar_shcu{zhpar_shcu_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1};
  V3<double> visc_m{visc_m_p, tdims_l.i_start, (tdims_l.i_end) - (tdims_l.i_start) + 1, tdims_l.j_start, (tdims_l.j_end) - (tdims_l.j_start) + 1, 1, (bl_levels)};
  V3<double> visc_h{visc_h_p, tdims_l.i_start, (tdims_l.i_end) - (tdims_l.i_start) + 1, tdims_l.j_start, (tdims_l.j_end) - (tdims_l.j_start) + 1, 1, (bl_levels)};
  V3<double> rhogamu{rhogamu_p, tdims_s.i_start, (tdims_s.i_end) - (tdims_s.i_start) + 1, tdims_s.j_start, (tdims_s.j_end) - (tdims_s.j_start) + 1, 2, (bl_levels) - (2) + 1};
  V3<double> rhogamv{rhogamv_p, tdims_s.i_start, (tdims_s.i_end) - (tdims_s.i_start) + 1, tdims_s.j_start, (tdims_s.j_end) - (tdims_s.j_start) + 1, 2, (bl_levels) - (2) + 1};
  V3<double> rhogamt{rhogamt_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 2, (bl_levels) - (2) + 1};
  V3<double> rhogamq{rhogamq_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 2, (bl_levels) - (2) + 1};
  V4<double> leonard_kl_tke{leonard_kl_tke_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels) - (1) + 1, 1, (2)};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "MYM_CTL";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  static lg l_first = true;
  [[maybe_unused]] double r_weight1 = uninit_value<double>();
  [[maybe_unused]] double weight2 = uninit_value<double>();
  [[maybe_unused]] double weight3 = uninit_value<double>();
  [[maybe_unused]] A2<double> pmz(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end);
  [[maybe_unused]] A2<double> phh(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end);
  [[maybe_unused]] A2<double> r_mosurf(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end);
  [[maybe_unused]] A3<double> qke(tdims_l.i_start, tdims_l.i_end, tdims_l.j_start, tdims_l.j_end, 1, bl_levels);
  [[maybe_unused]] A3<double> dbdz_l(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 2, tke_levels);
  [[maybe_unused]] A3<double> vt(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> vq(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> tv(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> exner(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> gtr(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> rhokh_tq(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, bl_levels);
  [[maybe_unused]] A3<double> rhogamt_tq(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 2, bl_levels);
  [[maybe_unused]] A3<double> rhogamq_tq(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 2, bl_levels);
  [[maybe_unused]] A3<double> q1(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> cld(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> ql(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> wb_ng(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> frac_shcu(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = tdims.j_end;
  for (j = tdims.j_start; j <= _e1; ++j) {
    { const int _e2 = tdims.i_end;
    for (i = tdims.i_start; i <= _e2; ++i) {
      r_mosurf(i, j) = (-((vkman * fb_surf(i, j)) / fmax2(((u_s(i, j) * u_s(i, j)) * u_s(i, j)), std::numeric_limits<double>::min())));
    } }
  } }
  if (l_first) {
    mym_const_set();
    if (l_my_initialize) {
      if (l_my_ini_zero) {
        throw std::runtime_error("mym_ctl: lines 359-368 not ported (not run in the BOMEX reference)");
      } else {
        { const int _e3 = tke_levels;
        for (k = 2; k <= _e3; ++k) {
          { const int _e4 = tdims.j_end;
          for (j = tdims.j_start; j <= _e4; ++j) {
            { const int _e5 = tdims.i_end;
            for (i = tdims.i_start; i <= _e5; ++i) {
              dbdz_l(i, j, k) = fmax2(my_ini_dbdz_min, dbdz(i, j, k));
            } }
          } }
        } }
        mym_initialize(bl_levels, ptr(z_uv), ptr(z_tq), ptr(dbdz_l), ptr(dvdzm), ptr(dtldzm), ptr(dqwdzm), ptr(fqw), ptr(ftl), ptr(u_s), ptr(r_mosurf), ptr(fb_surf), ptr(delta_smag), ptr(e_trb), ptr(tsq_trb), ptr(qsq_trb), ptr(cov_trb));
        { const int _e6 = bl_levels;
        for (k = (tke_levels + 1); k <= _e6; ++k) {
          { const int _e7 = tdims.j_end;
          for (j = tdims.j_start; j <= _e7; ++j) {
            throw std::runtime_error("mym_ctl: lines 396-401 not ported (not run in the BOMEX reference)");
          } }
        } }
      }
    }
    if ((l_shcu_buoy && l_my_initialize)) {
      throw std::runtime_error("mym_ctl: lines 408-412 not ported (not run in the BOMEX reference)");
    }
    l_first = false;
  }
  { const int _e8 = bl_levels;
  for (k = 1; k <= _e8; ++k) {
    { const int _e9 = tdims.j_end;
    for (j = tdims.j_start; j <= _e9; ++j) {
      { const int _e10 = tdims.i_end;
      for (i = tdims.i_start; i <= _e10; ++i) {
        qke(i, j, k) = (2.0 * e_trb(i, j, k));
      } }
    } }
  } }
  { const int _e11 = tke_levels;
  for (k = 2; k <= _e11; ++k) {
    { const int _e12 = tdims.j_end;
    for (j = tdims.j_start; j <= _e12; ++j) {
      { const int _e13 = tdims.i_end;
      for (i = tdims.i_start; i <= _e13; ++i) {
        tv(i, j, k) = (t(i, j, (k - 1)) * ((((1.0 + (c_virtual * q(i, j, (k - 1)))) - qcl(i, j, (k - 1))) - qcf(i, j, (k - 1)))));
        exner(i, j, k) = frpow(((p_theta_levels(i, j, (k - 1)) / pref)), kappa);
        gtr(i, j, k) = ((g * exner(i, j, k)) / tv(i, j, k));
      } }
    } }
  } }
  if ((l_my_condense || l_shcu_buoy)) {
    mym_condensation(bl_levels, levflag, bl_diag, ptr(qw), ptr(tl), ptr(t), ptr(p_theta_levels), ptr(tsq_trb), ptr(qsq_trb), ptr(cov_trb), ptr(vt), ptr(vq), ptr(q1), ptr(cld), ptr(ql));
  }
  if (l_my_condense) {
    { const int _e14 = tke_levels;
    for (k = 2; k <= _e14; ++k) {
      { const int _e15 = tdims.j_end;
      for (j = tdims.j_start; j <= _e15; ++j) {
        { const int _e16 = tdims.i_end;
        for (i = tdims.i_start; i <= _e16; ++i) {
          dbdz_l(i, j, k) = (gtr(i, j, k) * (((vt(i, j, k) * dtldzm(i, j, k)) + (vq(i, j, k) * dqwdzm(i, j, k)))));
        } }
      } }
    } }
  } else {
    throw std::runtime_error("mym_ctl: lines 466-476 not ported (not run in the BOMEX reference)");
  }
  if (bl_diag.l_dbdz) {
    throw std::runtime_error("mym_ctl: lines 480-486 not ported (not run in the BOMEX reference)");
  }
  if (bl_diag.l_dvdzm) {
    throw std::runtime_error("mym_ctl: lines 490-496 not ported (not run in the BOMEX reference)");
  }
  if (l_shcu_buoy) {
    throw std::runtime_error("mym_ctl: lines 502-511 not ported (not run in the BOMEX reference)");
  } else {
    { const int _e17 = tke_levels;
    for (k = 1; k <= _e17; ++k) {
      { const int _e18 = tdims.j_end;
      for (j = tdims.j_start; j <= _e18; ++j) {
        { const int _e19 = tdims.i_end;
        for (i = tdims.i_start; i <= _e19; ++i) {
          wb_ng(i, j, k) = 0.0;
          frac_shcu(i, j, k) = cld(i, j, k);
        } }
      } }
    } }
  }
  if ((my_lowest_pd_surf > 0)) {
    mym_calcphi(bl_levels, ptr(z_tq), ptr(r_mosurf), ptr(pmz), ptr(phh));
  }
  mym_turbulence(bl_levels, levflag, bl_diag, ptr(z_uv), ptr(z_tq), ptr(vq), ptr(vt), ptr(gtr), ptr(fqw), ptr(ftl), ptr(wb_ng), ptr(dbdz_l), ptr(dtldzm), ptr(dqwdzm), ptr(dvdzm), ptr(dudz), ptr(dvdz), ptr(delta_smag), ptr(r_mosurf), ptr(u_s), ptr(fb_surf), ptr(pmz), ptr(phh), ptr(qke), ptr(tsq_trb), ptr(qsq_trb), ptr(cov_trb), ptr(rhokm), ptr(rhokh_tq), ptr(rhogamu), ptr(rhogamv), ptr(rhogamt_tq), ptr(rhogamq_tq), ptr(leonard_kl_tke));
  if (l_3dtke) {
    { const int _e20 = (bl_levels - 1);
    for (k = 1; k <= _e20; ++k) {
      { const int _e21 = pdims.j_end;
      for (j = pdims.j_start; j <= _e21; ++j) {
        { const int _e22 = pdims.i_end;
        for (i = pdims.i_start; i <= _e22; ++i) {
          visc_m(i, j, k) = rhokm(i, j, (k + 1));
          visc_h(i, j, k) = rhokh_tq(i, j, (k + 1));
        } }
      } }
    } }
  }
  { const int _e23 = bl_levels;
  for (k = 2; k <= _e23; ++k) {
    { const int _e24 = tdims.j_end;
    for (j = tdims.j_start; j <= _e24; ++j) {
      { const int _e25 = tdims.i_end;
      for (i = tdims.i_start; i <= _e25; ++i) {
        rhokm(i, j, k) = (rho_wet_tq(i, j, (k - 1)) * rhokm(i, j, k));
        rhogamu(i, j, k) = (rho_wet_tq(i, j, (k - 1)) * rhogamu(i, j, k));
        rhogamv(i, j, k) = (rho_wet_tq(i, j, (k - 1)) * rhogamv(i, j, k));
      } }
    } }
  } }
  if ((!l_mr_physics)) {
    throw std::runtime_error("mym_ctl: lines 568-579 not ported (not run in the BOMEX reference)");
  }
  { const int _e26 = bl_levels;
  for (k = 1; k <= _e26; ++k) {
    { const int _e27 = tdims.j_end;
    for (j = tdims.j_start; j <= _e27; ++j) {
      { const int _e28 = tdims.i_end;
      for (i = tdims.i_start; i <= _e28; ++i) {
        e_trb(i, j, k) = (0.5 * qke(i, j, k));
      } }
    } }
  } }
  { const int _e29 = (tke_levels - 1);
  for (k = 2; k <= _e29; ++k) {
    { const int _e30 = tdims.j_end;
    for (j = tdims.j_start; j <= _e30; ++j) {
      { const int _e31 = tdims.i_end;
      for (i = tdims.i_start; i <= _e31; ++i) {
        r_weight1 = (1.0 / ((z_tq(i, j, k) - z_tq(i, j, (k - 1)))));
        weight2 = (((z_tq(i, j, k) - z_uv(i, j, k))) * r_weight1);
        weight3 = (((z_uv(i, j, k) - z_tq(i, j, (k - 1)))) * r_weight1);
        rhokh(i, j, k) = ((weight3 * rhokh_tq(i, j, (k + 1))) + (weight2 * rhokh_tq(i, j, k)));
        rhogamt(i, j, k) = ((weight3 * rhogamt_tq(i, j, (k + 1))) + (weight2 * rhogamt_tq(i, j, k)));
        rhogamq(i, j, k) = ((weight3 * rhogamq_tq(i, j, (k + 1))) + (weight2 * rhogamq_tq(i, j, k)));
      } }
    } }
  } }
  k = tke_levels;
  { const int _e32 = tdims.j_end;
  for (j = tdims.j_start; j <= _e32; ++j) {
    { const int _e33 = tdims.i_end;
    for (i = tdims.i_start; i <= _e33; ++i) {
      r_weight1 = (1.0 / ((z_tq(i, j, k) - z_tq(i, j, (k - 1)))));
      weight2 = (((z_tq(i, j, k) - z_uv(i, j, k))) * r_weight1);
      weight3 = (((z_uv(i, j, k) - z_tq(i, j, (k - 1)))) * r_weight1);
      rhokh(i, j, k) = (weight2 * rhokh_tq(i, j, k));
      rhogamt(i, j, k) = (weight2 * rhogamt_tq(i, j, k));
      rhogamq(i, j, k) = (weight2 * rhogamq_tq(i, j, k));
    } }
  } }
  { const int _e34 = bl_levels;
  for (k = (tke_levels + 1); k <= _e34; ++k) {
    { const int _e35 = tdims.j_end;
    for (j = tdims.j_start; j <= _e35; ++j) {
      throw std::runtime_error("mym_ctl: lines 633-637 not ported (not run in the BOMEX reference)");
    } }
  } }
  if (l_mr_physics) {
    { const int _e36 = bl_levels;
    for (k = 2; k <= _e36; ++k) {
      { const int _e37 = tdims.j_end;
      for (j = tdims.j_start; j <= _e37; ++j) {
        { const int _e38 = tdims.i_end;
        for (i = tdims.i_start; i <= _e38; ++i) {
          rhokh(i, j, k) = (rho_mix(i, j, k) * rhokh(i, j, k));
          rhogamt(i, j, k) = (rho_mix(i, j, k) * rhogamt(i, j, k));
          rhogamq(i, j, k) = (rho_mix(i, j, k) * rhogamq(i, j, k));
        } }
      } }
    } }
  }
  return;
}

}  // namespace lfric::physics::hoc
