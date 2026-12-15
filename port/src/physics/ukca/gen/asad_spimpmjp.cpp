// asad_spimpmjp (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/asad_spimpmjp.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/um/modules/umprintmgr.hpp"
#include "physics/ukca/gen/asad_steady.hpp"
#include "physics/ukca/gen/asad_sparse_vars.hpp"
#include "physics/ukca/gen/asad_ftoy.hpp"
#include "physics/ukca/gen/asad_diffun.hpp"

namespace lfric::physics::uk {

// asad_spimpmjp (asad_spimpmjp.f90 lines 266-619)
void asad_spimpmjp(int& exit_code, int ix, int jy, int nlev, int n_points, int location, int& solver_iter) {
  using asad_mod::ptol;
  using asad_mod::peps;
  using asad_mod::cdt;
  using asad_mod::f;
  using asad_mod::fdot;
  using asad_mod::nitnr;
  using asad_mod::nstst;
  using asad_mod::nonzero_map;
  using asad_mod::ltrig;
  using asad_mod::jpcspf;
  using asad_mod::spfj;
  using asad_mod::modified_map;
  using asad_mod::nonzero_map_unordered;
  using ukca_config_specification_mod::ukca_config;
  using umprintmgr::printstatus;
  using umprintmgr::prstatus_oper;
  using umprintmgr::prstatus_diag;
  const int maxneg = 2000;
  const double f_max = 1.0e30;
  const double max_val = (-1.0);
  const int ltrig_iter = 51;
  const int incr_limiter = 7;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ASAD_SPIMPMJP";
  [[maybe_unused]] int iter = uninit_value<int>();
  [[maybe_unused]] int jl = uninit_value<int>();
  [[maybe_unused]] int jtr = uninit_value<int>();
  [[maybe_unused]] int ifi = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int itr = uninit_value<int>();
  [[maybe_unused]] int count_negatives = uninit_value<int>();
  [[maybe_unused]] double ztmp = uninit_value<double>();
  [[maybe_unused]] double f_min = uninit_value<double>();
  [[maybe_unused]] double reltol_residual_error = uninit_value<double>();
  [[maybe_unused]] double reltol_error = uninit_value<double>();
  [[maybe_unused]] double rafmin = uninit_value<double>();
  [[maybe_unused]] double rafmax = uninit_value<double>();
  [[maybe_unused]] double deltt = uninit_value<double>();
  [[maybe_unused]] double damp1 = uninit_value<double>();
  [[maybe_unused]] double error_norm = uninit_value<double>();
  [[maybe_unused]] double residual_error = uninit_value<double>();
  static lg not_first_call = false;
  [[maybe_unused]] A2<double> f_initial(1, n_points, 1, jpcspf);
  [[maybe_unused]] A2<double> f_incr(1, n_points, 1, jpcspf);
  [[maybe_unused]] A2<double> g_f(1, n_points, 1, jpcspf);
  [[maybe_unused]] A2<double> g_f_old(1, n_points, 1, jpcspf);
  [[maybe_unused]] A2<double> g_ftmp(1, n_points, 1, jpcspf);
  [[maybe_unused]] A2<double> delta_g(1, n_points, 1, jpcspf);
  [[maybe_unused]] double coeff = uninit_value<double>();
  [[maybe_unused]] A1<double> zsum(1, jpcspf);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  std::string cmessage1;
  std::string cmessage2;
  static lg first = true;
  static lg first_pass = true;
  f_min = std::sqrt(peps);
  reltol_residual_error = 1.0e-10;
  reltol_error = (10 * ptol);
  rafmin = 1.0e-01;
  rafmax = 1.0e+04;
  exit_code = 0;
  error_norm = 1.0;
  deltt = (1.0 / cdt);
  damp1 = 0.5;
  for (int _i2 = 1; _i2 <= jpcspf; ++_i2)
    for (int _i1 = 1; _i1 <= n_points; ++_i1)
      f_initial(_i1, _i2) = f((_i1 - (1) + (f.lb(1))), (_i2 - (1) + (f.lb(2))));
  std::vector<char> _mask3(std::size_t(((f.ub(1)) - (f.lb(1)) + 1) * ((f.ub(2)) - (f.lb(2)) + 1)));
  for (int _i5 = f.lb(2); _i5 <= f.ub(2); ++_i5)
    for (int _i4 = f.lb(1); _i4 <= f.ub(1); ++_i4)
      _mask3[std::size_t((_i4 - (f.lb(1))) + (_i5 - (f.lb(2))) * ((f.ub(1)) - (f.lb(1)) + 1))] = ((f(_i4, _i5) < f_min));
  for (int _i7 = f.lb(2); _i7 <= f.ub(2); ++_i7)
    for (int _i6 = f.lb(1); _i6 <= f.ub(1); ++_i6)
      if (_mask3[std::size_t((_i6 - (f.lb(1))) + (_i7 - (f.lb(2))) * ((f.ub(1)) - (f.lb(1)) + 1))]) f(_i6, _i7) = f_min;
  if ((nstst != 0)) asad_steady(n_points);
  if (first_pass) {
    if (first) {
      setup_spfuljac();
      first = false;
    }
    first_pass = false;
  }
  spfuljac(n_points, cdt, f_min, ptr(nonzero_map), ptr(spfj));
  forward_euler(n_points, ptr(f), ptr(f_initial), f_min, ptr(nonzero_map), ptr(spfj));
  { const int _e8 = ukca_config.nrsteps;
  for (iter = 1; iter <= _e8; ++iter) {
    ifi = 0;
    if ((iter == 1)) ifi = nitnr;
    asad_ftoy(not_first_call, ifi, iter, n_points, ix, jy, nlev);
    if (((nstst != 0) && (ifi == 0))) asad_steady(n_points);
    if ((ltrig && (printstatus >= prstatus_oper))) {
      throw std::runtime_error("asad_spimpmjp: lines 407-420 not ported (not run in the BOMEX reference)");
    }
    asad_diffun(n_points);
    if ((error_norm < reltol_error)) {
      exit_code = 0;
      solver_iter = (iter - 1);
      goto lbl_9999;
    }
    if ((iter == ukca_config.nrsteps)) {
      exit_code = 2;
      goto lbl_9999;
    }
    for (int _i10 = 1; _i10 <= jpcspf; ++_i10)
      for (int _i9 = 1; _i9 <= n_points; ++_i9)
        g_f(_i9, _i10) = ((((f((_i9 - (1) + (f.lb(1))), (_i10 - (1) + (f.lb(2)))) - f_initial(_i9, _i10))) * deltt) - fdot((_i9 - (1) + (fdot.lb(1))), (_i10 - (1) + (fdot.lb(2)))));
    calc_residual_error(n_points, residual_error, ptr(g_f), f_min);
    if ((residual_error < reltol_residual_error)) {
      exit_code = 0;
      solver_iter = iter;
      goto lbl_9999;
    }
    { const int _e11 = n_points;
    for (jl = 1; jl <= _e11; ++jl) {
      { const int _e12 = jpcspf;
      for (jtr = 1; jtr <= _e12; ++jtr) {
        if ((f(jl, jtr) > f_max)) {
          exit_code = 3;
        }
      } }
    } }
    if ((exit_code == 3)) {
      goto lbl_9999;
    }
    spfuljac(n_points, cdt, f_min, ptr(nonzero_map), ptr(spfj));
    if ((ltrig && (printstatus == prstatus_diag))) {
      throw std::runtime_error("asad_spimpmjp: lines 465-481 not ported (not run in the BOMEX reference)");
    }
    splinslv2(n_points, ptr(g_f), ptr(f_incr), f_min, f_max, ptr(nonzero_map_unordered), ptr(modified_map), ptr(spfj));
    if ((ltrig && (printstatus == prstatus_diag))) {
      throw std::runtime_error("asad_spimpmjp: lines 488-518 not ported (not run in the BOMEX reference)");
    }
    if ((iter == 1)) {
      for (int _i14 = 1; _i14 <= jpcspf; ++_i14)
        for (int _i13 = 1; _i13 <= n_points; ++_i13)
          f_incr(_i13, _i14) = (damp1 * f_incr(_i13, _i14));
    }
    for (int _i16 = 1; _i16 <= jpcspf; ++_i16)
      for (int _i15 = 1; _i15 <= n_points; ++_i15)
        f_incr(_i15, _i16) = fmin2(fmax2(f_incr(_i15, _i16), (-f_max)), f_max);
    calc_error_norm(n_points, error_norm, ptr(f), ptr(f_incr), f_min);
    count_negatives = 0;
    { const int _e17 = jpcspf;
    for (jtr = 1; jtr <= _e17; ++jtr) {
      { const int _e18 = n_points;
      for (jl = 1; jl <= _e18; ++jl) {
        ztmp = (f(jl, jtr) + f_incr(jl, jtr));
        if ((iter < incr_limiter)) {
          ztmp = fmax2((rafmin * f(jl, jtr)), fmin2((rafmax * f(jl, jtr)), ztmp));
        }
        if ((ztmp == 0.0)) ztmp = f_min;
        if ((ztmp < 0.0)) {
          ztmp = f_min;
          count_negatives = (count_negatives + 1);
        }
        f(jl, jtr) = ztmp;
      } }
    } }
    if ((count_negatives > maxneg)) {
      exit_code = 2;
      goto lbl_9999;
    }
    if ((ukca_config.l_ukca_quasinewton && ((error_norm >= reltol_error)))) {
      if ((((iter >= ukca_config.i_ukca_quasinewton_start)) && ((iter <= ukca_config.i_ukca_quasinewton_end)))) {
        asad_ftoy(not_first_call, ifi, iter, n_points, ix, jy, nlev);
        asad_steady(n_points);
        asad_diffun(n_points);
        for (int _i20 = 1; _i20 <= jpcspf; ++_i20)
          for (int _i19 = 1; _i19 <= n_points; ++_i19)
            g_f_old(_i19, _i20) = g_f(_i19, _i20);
        for (int _i22 = 1; _i22 <= jpcspf; ++_i22)
          for (int _i21 = 1; _i21 <= n_points; ++_i21)
            g_f(_i21, _i22) = ((((f((_i21 - (1) + (f.lb(1))), (_i22 - (1) + (f.lb(2)))) - f_initial(_i21, _i22))) * deltt) - fdot((_i21 - (1) + (fdot.lb(1))), (_i22 - (1) + (fdot.lb(2)))));
        for (int _i24 = 1; _i24 <= jpcspf; ++_i24)
          for (int _i23 = 1; _i23 <= n_points; ++_i23)
            delta_g(_i23, _i24) = (g_f(_i23, _i24) - g_f_old(_i23, _i24));
        { const int _e25 = n_points;
        for (jl = 1; jl <= _e25; ++jl) {
          {  // hand: 574
            double dp1_ = 0.0, dp2_ = 0.0;
            for (int k_ = g_f.lb(2); k_ <= g_f.ub(2); ++k_) dp1_ += g_f(jl, k_) * delta_g(jl, k_);
            for (int k_ = delta_g.lb(2); k_ <= delta_g.ub(2); ++k_) dp2_ += delta_g(jl, k_) * delta_g(jl, k_);
            coeff = dp1_ / dp2_;
          }
          for (int _i26 = 1; _i26 <= jpcspf; ++_i26)
            g_ftmp(jl, _i26) = (g_f(jl, _i26) * ((1.0 - coeff)));
        } }
        spresolv2(n_points, ptr(g_ftmp), ptr(f_incr), f_min, ptr(modified_map), ptr(spfj), max_val);
        for (int _i28 = f.lb(2); _i28 <= f.ub(2); ++_i28)
          for (int _i27 = f.lb(1); _i27 <= f.ub(1); ++_i27)
            f(_i27, _i28) = (f(_i27, _i28) + f_incr((_i27 - (f.lb(1)) + (1)), (_i28 - (f.lb(2)) + (1))));
        for (int _i30 = f.lb(2); _i30 <= f.ub(2); ++_i30)
          for (int _i29 = f.lb(1); _i29 <= f.ub(1); ++_i29)
            f(_i29, _i30) = std::abs(f(_i29, _i30));
      }
    }
  } }
  lbl_9999:;
  if ((exit_code != 0)) {
    throw std::runtime_error("asad_spimpmjp: lines 595-614 not ported (not run in the BOMEX reference)");
  }
  return;
}

// forward_euler (asad_spimpmjp.f90 lines 137-176)
void forward_euler(int n_points, double* f_p, double* f_initial_p, double f_min, int* nonzero_map_p, double* spfj_p) {
  using asad_mod::cdt;
  using asad_mod::jpcspf;
  using asad_mod::fdot;
  using asad_mod::spfjsize_max;
  V2<double> f{f_p, 1, (n_points) - (1) + 1, 1, (jpcspf) - (1) + 1};
  V2<double> f_initial{f_initial_p, 1, (n_points) - (1) + 1, 1, (jpcspf) - (1) + 1};
  V2<int> nonzero_map{nonzero_map_p, 1, (jpcspf) - (1) + 1, 1, (jpcspf) - (1) + 1};
  V2<double> spfj{spfj_p, 1, (n_points) - (1) + 1, 1, (spfjsize_max)};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "FORWARD_EULER";
  [[maybe_unused]] int jl = uninit_value<int>();
  [[maybe_unused]] int jtr = uninit_value<int>();
  [[maybe_unused]] int ip = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = jpcspf;
  for (jtr = 1; jtr <= _e1; ++jtr) {
    ip = nonzero_map(jtr, jtr);
    { const int _e2 = n_points;
    for (jl = 1; jl <= _e2; ++jl) {
      if ((spfj(jl, ip) > 0.0)) {
        f(jl, jtr) = (f_initial(jl, jtr) + (cdt * fdot(jl, jtr)));
      } else {
        f(jl, jtr) = (f_initial(jl, jtr) + (((cdt * fdot(jl, jtr))) / ((1.0 - (cdt * spfj(jl, ip))))));
      }
      if ((f(jl, jtr) < f_min)) f(jl, jtr) = f_min;
    } }
  } }
}

// calc_residual_error (asad_spimpmjp.f90 lines 180-223)
void calc_residual_error(int n_points, double& residual_error, double* g_f_p, double f_min) {
  using asad_mod::jpcspf;
  using asad_mod::nlf;
  using asad_mod::prod;
  using asad_mod::slos;
  V2<double> g_f{g_f_p, 1, (n_points) - (1) + 1, 1, (jpcspf) - (1) + 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "CALC_RESIDUAL_ERROR";
  [[maybe_unused]] A2<double> tmprc(1, n_points, 1, jpcspf);
  [[maybe_unused]] int jl = uninit_value<int>();
  [[maybe_unused]] int jtr = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  residual_error = 0.0;
  { const int _e1 = jpcspf;
  for (jtr = 1; jtr <= _e1; ++jtr) {
    j = nlf(jtr);
    for (int _i2 = 1; _i2 <= n_points; ++_i2)
      tmprc(_i2, jtr) = (prod(_i2, j) + slos(_i2, j));
  } }
  { const int _e3 = jpcspf;
  for (jtr = 1; jtr <= _e3; ++jtr) {
    { const int _e4 = n_points;
    for (jl = 1; jl <= _e4; ++jl) {
      if ((std::abs(tmprc(jl, jtr)) > f_min)) {
        residual_error = fmax2(residual_error, std::abs((g_f(jl, jtr) / tmprc(jl, jtr))));
      }
    } }
  } }
}

// calc_error_norm (asad_spimpmjp.f90 lines 227-262)
void calc_error_norm(int n_points, double& error_norm, double* f_p, double* f_incr_p, double f_min) {
  using asad_mod::jpcspf;
  V2<double> f{f_p, 1, (n_points) - (1) + 1, 1, (jpcspf) - (1) + 1};
  V2<double> f_incr{f_incr_p, 1, (n_points) - (1) + 1, 1, (jpcspf) - (1) + 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "CALC_ERROR_NORM";
  [[maybe_unused]] int jl = uninit_value<int>();
  [[maybe_unused]] int jtr = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  error_norm = 0.0;
  { const int _e1 = jpcspf;
  for (jtr = 1; jtr <= _e1; ++jtr) {
    { const int _e2 = n_points;
    for (jl = 1; jl <= _e2; ++jl) {
      if ((std::abs(f_incr(jl, jtr)) > 1.0e-16)) {
        error_norm = fmax2(error_norm, std::abs((f_incr(jl, jtr) / fmax2(f(jl, jtr), f_min))));
      }
    } }
  } }
}

}  // namespace lfric::physics::uk
