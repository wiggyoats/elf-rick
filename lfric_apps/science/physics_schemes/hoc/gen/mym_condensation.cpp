// mym_condensation (HoC boundary layer and Smith cloud), ported from the preprocessed Fortran by hoc/f2c/f2c.py
#include "science/physics_schemes/hoc/gen/mym_condensation.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/atm_fields_bounds_mod.hpp"
#include "science/physics_schemes/um/modules/conversions_mod.hpp"
#include "science/physics_schemes/um/modules/gen_phys_inputs_mod.hpp"
#include "science/physics_schemes/hoc/modules/mym_option_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"
#include "science/physics_schemes/hoc/gen/mym_errfunc.hpp"

namespace lfric::physics::hoc {

// mym_condensation (mym_condensation.f90 lines 60-436)
void mym_condensation(int bl_levels, int levflag, strnewbldiag& bl_diag, double* qw_p, double* tl_p, double* t_p, double* p_theta_levels_p, double* tsq_p, double* qsq_p, double* cov_p, double* vt_p, double* vq_p, double* q1_p, double* cld_p, double* ql_p) {
  using atm_fields_bounds_mod::tdims;
  using conversions_mod::pi;
  using gen_phys_inputs_mod::l_mr_physics;
  using mym_option_mod::tke_levels;
  using planet_constants_mod::cp;
  using planet_constants_mod::r;
  using planet_constants_mod::repsilon;
  using planet_constants_mod::pref;
  using planet_constants_mod::kappa;
  using planet_constants_mod::c_virtual;
  using planet_constants_mod::ls;
  using water_constants_mod::lc;
  V3<double> qw{qw_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> tl{tl_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> t{t_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> p_theta_levels{p_theta_levels_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 0, ((bl_levels + 1)) - (0) + 1};
  V3<double> tsq{tsq_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> qsq{qsq_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> cov{cov_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> vt{vt_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tke_levels)};
  V3<double> vq{vq_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tke_levels)};
  V3<double> q1{q1_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tke_levels)};
  V3<double> cld{cld_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tke_levels)};
  V3<double> ql{ql_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tke_levels)};
  const double e0cw = 6.11e2;
  const double tetn1w = 17.27;
  const double tetn2w = 273.15;
  const double tetn3w = 35.85;
  const double e0ci = 6.11e2;
  const double tetn1i = 21.875;
  const double tetn2i = 273.15;
  const double tetn3i = 7.65;
  const double ttriple = 273.16;
  const double temp_ice = 237.15;
  const double my_sgm_min_fct = 0.0;
  const double my_sgm_max_fct = 1.0;
  const std::string routinename = "MYM_CONDENSATION";
  const int zhook_in = 0;
  const int zhook_out = 1;
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] double rr2 = uninit_value<double>();
  [[maybe_unused]] double rrp = uninit_value<double>();
  [[maybe_unused]] double hl = uninit_value<double>();
  [[maybe_unused]] double qsl = uninit_value<double>();
  [[maybe_unused]] double dqsl = uninit_value<double>();
  [[maybe_unused]] double t3sq = uninit_value<double>();
  [[maybe_unused]] double r3sq = uninit_value<double>();
  [[maybe_unused]] double c3sq = uninit_value<double>();
  [[maybe_unused]] double alp_qsl = uninit_value<double>();
  [[maybe_unused]] double eq1 = uninit_value<double>();
  [[maybe_unused]] double qll = uninit_value<double>();
  [[maybe_unused]] double r_exner = uninit_value<double>();
  [[maybe_unused]] double q2p = uninit_value<double>();
  [[maybe_unused]] double pt_tmp = uninit_value<double>();
  [[maybe_unused]] double qt = uninit_value<double>();
  [[maybe_unused]] double rac = uninit_value<double>();
  [[maybe_unused]] A3<double> rice(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> hl_ovr_cp(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> exner(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> qmq(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> alp(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> bet(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> sgm(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> erf_arg(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> erf_val(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> qsw(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> qsi(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  rr2 = (1.0 / std::sqrt(2.0));
  rrp = (1.0 / std::sqrt((2.0 * pi)));
  { const int _e1 = tke_levels;
  for (k = 2; k <= _e1; ++k) {
    { const int _e2 = tdims.j_end;
    for (j = tdims.j_start; j <= _e2; ++j) {
      { const int _e3 = tdims.i_end;
      for (i = tdims.i_start; i <= _e3; ++i) {
        qsw(i, j, k) = (e0cw * std::exp(((tetn1w * ((tl(i, j, (k - 1)) - tetn2w))) / ((tl(i, j, (k - 1)) - tetn3w)))));
        qsi(i, j, k) = (e0ci * std::exp(((tetn1i * ((tl(i, j, (k - 1)) - tetn2i))) / ((tl(i, j, (k - 1)) - tetn3i)))));
      } }
    } }
  } }
  if (l_mr_physics) {
    { const int _e4 = tke_levels;
    for (k = 2; k <= _e4; ++k) {
      { const int _e5 = tdims.j_end;
      for (j = tdims.j_start; j <= _e5; ++j) {
        { const int _e6 = tdims.i_end;
        for (i = tdims.i_start; i <= _e6; ++i) {
          qsw(i, j, k) = ((repsilon * qsw(i, j, k)) / p_theta_levels(i, j, (k - 1)));
          qsi(i, j, k) = ((repsilon * qsi(i, j, k)) / p_theta_levels(i, j, (k - 1)));
        } }
      } }
    } }
  } else {
    throw std::runtime_error("mym_condensation: lines 280-291 not ported (not run in the BOMEX reference)");
  }
  { const int _e7 = tke_levels;
  for (k = 2; k <= _e7; ++k) {
    { const int _e8 = tdims.j_end;
    for (j = tdims.j_start; j <= _e8; ++j) {
      { const int _e9 = tdims.i_end;
      for (i = tdims.i_start; i <= _e9; ++i) {
        if ((tl(i, j, (k - 1)) >= ttriple)) {
          rice(i, j, k) = 0.0;
        } else if ((tl(i, j, (k - 1)) < temp_ice)) {
          rice(i, j, k) = 1.0;
        } else {
          rice(i, j, k) = (((ttriple - tl(i, j, (k - 1)))) / ((ttriple - temp_ice)));
        }
        hl = ((((1.0 - rice(i, j, k))) * lc) + (rice(i, j, k) * ls));
        qsl = ((((1.0 - rice(i, j, k))) * qsw(i, j, k)) + (rice(i, j, k) * qsi(i, j, k)));
        hl_ovr_cp(i, j, k) = (hl / cp);
        dqsl = (((qsl * repsilon) * hl) / ((r * fipow(tl(i, j, (k - 1)), 2))));
        exner(i, j, k) = frpow(((p_theta_levels(i, j, (k - 1)) / pref)), kappa);
        qmq(i, j, k) = (qw(i, j, (k - 1)) - qsl);
        alp(i, j, k) = (1.0 / ((1.0 + (dqsl * hl_ovr_cp(i, j, k)))));
        bet(i, j, k) = (dqsl * exner(i, j, k));
        t3sq = fmax2(tsq(i, j, k), 0.0);
        r3sq = fmax2(qsq(i, j, k), 0.0);
        c3sq = cov(i, j, k);
        c3sq = fsign(fmin2(std::abs(c3sq), std::sqrt((t3sq * r3sq))), c3sq);
        r3sq = ((r3sq + (fipow(bet(i, j, k), 2) * t3sq)) - ((2.0 * bet(i, j, k)) * c3sq));
        alp_qsl = fmin2((alp(i, j, k) * qsl), qw(i, j, (k - 1)));
        sgm(i, j, k) = fmax2(fmax2(fmin2(((0.5 * alp(i, j, k)) * std::sqrt(fmax2(r3sq, 0.0))), (my_sgm_max_fct * alp_qsl)), (my_sgm_min_fct * alp_qsl)), 1.0e-10);
      } }
    } }
  } }
  if ((levflag != 3)) {
    throw std::runtime_error("mym_condensation: lines 337-341 not ported (not run in the BOMEX reference)");
  }
  { const int _e10 = tdims.j_end;
  for (j = tdims.j_start; j <= _e10; ++j) {
    { const int _e11 = tdims.i_end;
    for (i = tdims.i_start; i <= _e11; ++i) {
      erf_arg(i, j, 1) = 0.0;
      cld(i, j, 1) = 0.0;
      ql(i, j, 1) = 0.0;
      sgm(i, j, 1) = 0.0;
      q1(i, j, 1) = 0.0;
    } }
  } }
  { const int _e12 = tke_levels;
  for (k = 2; k <= _e12; ++k) {
    { const int _e13 = tdims.j_end;
    for (j = tdims.j_start; j <= _e13; ++j) {
      { const int _e14 = tdims.i_end;
      for (i = tdims.i_start; i <= _e14; ++i) {
        q1(i, j, k) = (((0.5 * alp(i, j, k)) * qmq(i, j, k)) / sgm(i, j, k));
        erf_arg(i, j, k) = (q1(i, j, k) * rr2);
      } }
    } }
  } }
  mym_errfunc(((tdims.i_end * tdims.j_end) * tke_levels), ptr(erf_arg), ptr(erf_val));
  { const int _e15 = tke_levels;
  for (k = 2; k <= _e15; ++k) {
    { const int _e16 = tdims.j_end;
    for (j = tdims.j_start; j <= _e16; ++j) {
      { const int _e17 = tdims.i_end;
      for (i = tdims.i_start; i <= _e17; ++i) {
        cld(i, j, k) = (0.5 * ((1.0 + erf_val(i, j, k))));
        if ((std::abs(q1(i, j, k)) > 10.0)) {
          eq1 = 0.0;
        } else {
          eq1 = (rrp * std::exp((-(0.5 * fipow(q1(i, j, k), 2)))));
        }
        qll = fmax2(((cld(i, j, k) * q1(i, j, k)) + eq1), 0.0);
        if ((qw(i, j, k) < 1.0e-10)) {
          ql(i, j, k) = 0.0;
        } else {
          ql(i, j, k) = fmax2(((2.0 * sgm(i, j, k)) * qll), 0.0);
        }
        ql(i, j, k) = fmin2(ql(i, j, k), (qw(i, j, (k - 1)) * 0.5));
        r_exner = (1.0 / exner(i, j, k));
        q2p = (hl_ovr_cp(i, j, k) * r_exner);
        pt_tmp = (t(i, j, (k - 1)) * r_exner);
        qt = ((1.0 + (c_virtual * qw(i, j, (k - 1)))) - (((1.0 + c_virtual)) * ql(i, j, k)));
        rac = ((alp(i, j, k) * ((cld(i, j, k) - (qll * eq1)))) * (((q2p * qt) - (((1.0 + c_virtual)) * pt_tmp))));
        vt(i, j, k) = (qt - (rac * bet(i, j, k)));
        vq(i, j, k) = ((c_virtual * pt_tmp) + rac);
      } }
    } }
  } }
  if (bl_diag.l_cf_trb) {
    throw std::runtime_error("mym_condensation: lines 404-410 not ported (not run in the BOMEX reference)");
  }
  if (bl_diag.l_ql_trb) {
    throw std::runtime_error("mym_condensation: lines 414-420 not ported (not run in the BOMEX reference)");
  }
  if (bl_diag.l_sgm_trb) {
    throw std::runtime_error("mym_condensation: lines 424-430 not ported (not run in the BOMEX reference)");
  }
  return;
}

}  // namespace lfric::physics::hoc
