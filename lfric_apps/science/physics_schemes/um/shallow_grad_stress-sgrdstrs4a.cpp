// shallow_grad_stress-sgrdstrs4a (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/shallow_grad_stress-sgrdstrs4a.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/fortran.hpp"
#include "support/farray.hpp"
#include "support/f2c_rt.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/tridiag-tridia4a.hpp"

namespace lfric::physics {

// shallow_grad_stress (shallow_grad_stress-sgrdstrs4a.f90 lines 30-247)
void shallow_grad_stress(int npnts, int n_cumulus, int nterm, int nlevs, int* cu_ind_p, int* nlcl_p, int* ntop_p, double* mb_p, double* wsc_p, double* wstr_p, double* zcld_p, double* plcl_p, double* ptop_p, double* p_p, double* phalf_p, double* rho_p, double* ue_p, double* ve_p, double timestep, double* weight_param_p, double* uw_p, double* vw_p) {
  using planet_constants_mod::g;
  V1<int> cu_ind{cu_ind_p, 1};
  V1<int> nlcl{nlcl_p, 1};
  V1<int> ntop{ntop_p, 1};
  V1<double> mb{mb_p, 1};
  V1<double> wsc{wsc_p, 1};
  V1<double> wstr{wstr_p, 1};
  V1<double> zcld{zcld_p, 1};
  V1<double> plcl{plcl_p, 1};
  V1<double> ptop{ptop_p, 1};
  V2<double> p{p_p, 1, (nlevs), 1};
  V2<double> phalf{phalf_p, 1, (nlevs), 1};
  V2<double> rho{rho_p, 1, (nlevs), 1};
  V2<double> ue{ue_p, 1, (nlevs), 1};
  V2<double> ve{ve_p, 1, (nlevs), 1};
  V1<double> weight_param{weight_param_p, 1};
  V2<double> uw{uw_p, 1, (nlevs), 1};
  V2<double> vw{vw_p, 1, (nlevs), 1};
  const double a_stress = 0.3;
  const double a_w02 = 10.24;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "SHALLOW_GRAD_STRESS";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int m = uninit_value<int>();
  [[maybe_unused]] int nlev = uninit_value<int>();
  [[maybe_unused]] A2<double> w(1, nlevs, 1, n_cumulus);
  [[maybe_unused]] A2<double> mass(1, nlevs, 1, n_cumulus);
  [[maybe_unused]] A2<double> visc(1, nlevs, 1, nterm);
  [[maybe_unused]] A1<double> a(1, nlevs);
  [[maybe_unused]] A1<double> b(1, nlevs);
  [[maybe_unused]] A1<double> c(1, nlevs);
  [[maybe_unused]] A1<double> u_t(1, nlevs);
  [[maybe_unused]] A1<double> v_t(1, nlevs);
  [[maybe_unused]] A1<double> u_tp1(1, nlevs);
  [[maybe_unused]] A1<double> v_tp1(1, nlevs);
  [[maybe_unused]] A2<double> ue_tp1(1, nlevs, 1, n_cumulus);
  [[maybe_unused]] A2<double> ve_tp1(1, nlevs, 1, n_cumulus);
  [[maybe_unused]] double w02 = uninit_value<double>();
  [[maybe_unused]] double p_depth = uninit_value<double>();
  [[maybe_unused]] double zeta = uninit_value<double>();
  [[maybe_unused]] double entr_sc = uninit_value<double>();
  [[maybe_unused]] double exp_k = uninit_value<double>();
  [[maybe_unused]] double exp_kp1 = uninit_value<double>();
  [[maybe_unused]] double dz = uninit_value<double>();
  [[maybe_unused]] double dz12 = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = nterm;
  for (i = 1; i <= _e1; ++i) {
    j = cu_ind(i);
    w02 = (a_w02 * frpow(((mb(j) * fipow(wstr(j), 2))), 0.6667));
    p_depth = (ptop(j) - plcl(j));
    { const int _e2 = ntop(j);
    for (k = nlcl(j); k <= _e2; ++k) {
      zeta = (((phalf(k, j) - plcl(j))) / p_depth);
      dz = fmin2((6.0 * zeta), 6.0);
      w(k, i) = (std::sqrt((w02 + (fipow(wsc(j), 2) * dz))) / wsc(j));
    } }
  } }
  { const int _e3 = nterm;
  for (i = 1; i <= _e3; ++i) {
    j = cu_ind(i);
    entr_sc = ((0.04 * wsc(j)) / ((mb(j) * zcld(j))));
    p_depth = (ptop(j) - plcl(j));
    mass(nlcl(j), i) = mb(j);
    exp_k = std::exp((-(((phalf(nlcl(j), j) - plcl(j))) / p_depth)));
    { const int _e4 = (ntop(j) - 1);
    for (k = nlcl(j); k <= _e4; ++k) {
      exp_kp1 = std::exp((-(((phalf((k + 1), j) - plcl(j))) / p_depth)));
      zeta = ((((((1.0 - 1.3)) * entr_sc) * p_depth) * ((exp_kp1 - exp_k))) / ((g * rho((k + 1), j))));
      mass((k + 1), i) = (mass(k, i) * std::exp(zeta));
      exp_k = exp_kp1;
    } }
  } }
  { const int _e5 = nterm;
  for (i = 1; i <= _e5; ++i) {
    j = cu_ind(i);
    { const int _e6 = (ntop(j) + 1);
    for (k = (nlcl(j) + 1); k <= _e6; ++k) {
      if ((k < ntop(j))) {
        visc(k, i) = (((a_stress * mass(k, i)) * w(k, i)) * zcld(j));
      } else if ((k == ntop(j))) {
        visc(k, i) = ((0.162 * mb(j)) * zcld(j));
      } else if ((k == (ntop(j) + 1))) {
        dz = (-(((p(k, j) - p((k - 1), j))) / (((g * ((rho(k, j) + rho((k - 1), j)))) / 2.0))));
        visc(k, i) = ((0.09 * mb(j)) * dz);
      }
      visc(k, i) = (weight_param(j) * visc(k, i));
    } }
  } }
  { const int _e7 = nterm;
  for (i = 1; i <= _e7; ++i) {
    j = cu_ind(i);
    nlev = 0;
    { const int _e8 = (ntop(j) + 1);
    for (k = nlcl(j); k <= _e8; ++k) {
      nlev = (nlev + 1);
      if ((k == nlcl(j))) {
        dz = (-(((phalf((k + 1), j) - phalf(k, j))) / ((g * rho(k, j)))));
        dz12 = (-(((p((k + 1), j) - p(k, j))) / (((g * ((rho((k + 1), j) + rho(k, j)))) / 2.0))));
        a(nlev) = 0.0;
        c(nlev) = (-((visc((k + 1), i) * timestep) / ((dz * dz12))));
      } else if ((k <= ntop(j))) {
        dz = (-(((phalf((k + 1), j) - phalf(k, j))) / ((g * rho(k, j)))));
        dz12 = (-(((p(k, j) - p((k - 1), j))) / (((g * ((rho(k, j) + rho((k - 1), j)))) / 2.0))));
        a(nlev) = (-((visc(k, i) * timestep) / ((dz * dz12))));
        dz12 = (-(((p((k + 1), j) - p(k, j))) / (((g * ((rho((k + 1), j) + rho(k, j)))) / 2.0))));
        c(nlev) = (-((visc((k + 1), i) * timestep) / ((dz * dz12))));
      } else if ((k == (ntop(j) + 1))) {
        dz = (-(((phalf((k + 1), j) - phalf(k, j))) / ((g * rho(k, j)))));
        dz12 = (-(((p(k, j) - p((k - 1), j))) / (((g * ((rho(k, j) + rho((k - 1), j)))) / 2.0))));
        a(nlev) = (-((visc(k, i) * timestep) / ((dz * dz12))));
        c(nlev) = 0.0;
      }
      b(nlev) = ((1.0 - a(nlev)) - c(nlev));
      u_t(nlev) = ue(k, j);
      v_t(nlev) = ve(k, j);
    } }
    tridiag(ptr(a), ptr(b), ptr(c), ptr(u_t), ptr(u_tp1), nlev);
    tridiag(ptr(a), ptr(b), ptr(c), ptr(v_t), ptr(v_tp1), nlev);
    nlev = 0;
    { const int _e9 = (ntop(j) + 1);
    for (k = nlcl(j); k <= _e9; ++k) {
      nlev = (nlev + 1);
      ue_tp1(k, j) = u_tp1(nlev);
      ve_tp1(k, j) = v_tp1(nlev);
    } }
  } }
  { const int _e10 = nterm;
  for (i = 1; i <= _e10; ++i) {
    j = cu_ind(i);
    m = nlcl(j);
    uw(m, j) = 0.0;
    vw(m, j) = 0.0;
    { const int _e11 = (ntop(j) + 1);
    for (k = (m + 1); k <= _e11; ++k) {
      dz = (-(((p(k, j) - p((k - 1), j))) / (((g * ((rho(k, j) + rho((k - 1), j)))) / 2.0))));
      uw(k, j) = (-((visc(k, i) * ((ue_tp1(k, j) - ue_tp1((k - 1), j)))) / dz));
      vw(k, j) = (-((visc(k, i) * ((ve_tp1(k, j) - ve_tp1((k - 1), j)))) / dz));
    } }
    uw((ntop(j) + 2), j) = 0.0;
    vw((ntop(j) + 2), j) = 0.0;
  } }
  return;
}

}  // namespace lfric::physics
