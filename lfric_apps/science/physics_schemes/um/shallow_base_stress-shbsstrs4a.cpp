// shallow_base_stress-shbsstrs4a (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/shallow_base_stress-shbsstrs4a.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/fortran.hpp"
#include "support/farray.hpp"
#include "support/f2c_rt.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/cv_stash_flg_mod.hpp"
#include "science/physics_schemes/um/modules/model_domain_mod.hpp"

namespace lfric::physics {

// shallow_base_stress (shallow_base_stress-shbsstrs4a.f90 lines 30-261)
void shallow_base_stress(int np_field, int npnts, int n_cumulus, int nlevs, int nterm, int* cu_ind_p, int* cu_full_p, int* nlcl_p, int* ntop_p, double* mb_p, double* wsc_p, double* zlcl_p, double* uw0_p, double* vw0_p, double* plcl_p, double* ptop_p, double* ue_p, double* ve_p, double* phalf_p, double* p_p, double* rho_p, double timestep, double* weight_param_p, double* uw_p, double* vw_p, double* uw_shall_p, double* vw_shall_p) {
  using planet_constants_mod::g;
  using cv_stash_flg_mod::flg_uw_shall;
  using cv_stash_flg_mod::flg_vw_shall;
  using model_domain_mod::model_type;
  using model_domain_mod::mt_single_column;
  using model_domain_mod::mt_lfric;
  V1<int> cu_ind{cu_ind_p, 1};
  V1<int> cu_full{cu_full_p, 1};
  V1<int> nlcl{nlcl_p, 1};
  V1<int> ntop{ntop_p, 1};
  V1<double> mb{mb_p, 1};
  V1<double> wsc{wsc_p, 1};
  V1<double> zlcl{zlcl_p, 1};
  V1<double> uw0{uw0_p, 1};
  V1<double> vw0{vw0_p, 1};
  V1<double> plcl{plcl_p, 1};
  V1<double> ptop{ptop_p, 1};
  V2<double> ue{ue_p, 1, (nlevs), 1};
  V2<double> ve{ve_p, 1, (nlevs), 1};
  V2<double> phalf{phalf_p, 1, (nlevs), 1};
  V2<double> p{p_p, 1, (nlevs), 1};
  V2<double> rho{rho_p, 1, (nlevs), 1};
  V1<double> weight_param{weight_param_p, 1};
  V2<double> uw{uw_p, 1, (nlevs), 1};
  V2<double> vw{vw_p, 1, (nlevs), 1};
  V2<double> uw_shall{uw_shall_p, 1, (np_field), 1};
  V2<double> vw_shall{vw_shall_p, 1, (np_field), 1};
  const double beta = 0.04;
  const double delta = 2.3;
  const double gamma_c = 1.63;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "SHALLOW_BASE_STRESS";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int n = uninit_value<int>();
  [[maybe_unused]] A1<double> omg2_jump(1, nterm);
  [[maybe_unused]] A1<double> omg1_jump(1, nterm);
  [[maybe_unused]] double zeta = uninit_value<double>();
  [[maybe_unused]] double dz = uninit_value<double>();
  [[maybe_unused]] double p_depth = uninit_value<double>();
  [[maybe_unused]] double a = uninit_value<double>();
  [[maybe_unused]] double b = uninit_value<double>();
  [[maybe_unused]] double c = uninit_value<double>();
  [[maybe_unused]] double t = uninit_value<double>();
  [[maybe_unused]] double du = uninit_value<double>();
  [[maybe_unused]] double dv = uninit_value<double>();
  [[maybe_unused]] double dz1 = uninit_value<double>();
  [[maybe_unused]] double rho_h = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if ((((model_type == mt_single_column)) || ((model_type == mt_lfric)))) {
    { const int _e1 = nterm;
    for (i = 1; i <= _e1; ++i) {
      j = cu_ind(i);
      n = cu_full(i);
      dz = (-(((p(nlcl(j), j) - plcl(j))) / ((g * rho(nlcl(j), j)))));
      du = ((ue(nlcl(j), j) - ue((nlcl(j) - 1), j)));
      dv = ((ve(nlcl(j), j) - ve((nlcl(j) - 1), j)));
      dz1 = (-(((phalf((nlcl(j) + 1), j) - phalf(nlcl(j), j))) / ((g * rho((nlcl(j) + 1), j)))));
      p_depth = ((ptop(j) - plcl(j)));
      zeta = (((beta * wsc(j)) * ((phalf((nlcl(j) + 1), j) - plcl(j)))) / ((mb(j) * p_depth)));
      b = (((1.0 / zlcl(n)) - (((std::exp((-zeta)) - 1.0)) / dz1)));
      a = (((zlcl(n) * mb(j)) * b) / ((delta * dz)));
      c = ((((b * ((1.0 - (gamma_c / delta)))) - (1.0 / zlcl(n)))) * uw0(n));
      if (((c == 0.0) && (((dv == 0.0) || (du == 0.0))))) {
        for (int _i2 = 1; _i2 <= nterm; ++_i2)
          omg2_jump(_i2) = 0.0;
      } else {
        t = (-(std::log((((((c * ((1.0 - std::exp((-(a * timestep)))))) / a) + (du * ((std::exp((-(a * timestep))) - 1.0))))) / ((((c - (a * du))) * timestep)))) / a));
        omg2_jump(i) = (((((c * ((1.0 - std::exp((-(a * t)))))) / a) + (du * std::exp((-(a * t)))))) / dz);
      }
      c = ((((b * ((1.0 - (gamma_c / delta)))) - (1.0 / zlcl(n)))) * vw0(n));
      if (((c == 0.0) && (((dv == 0.0) || (du == 0.0))))) {
        for (int _i3 = 1; _i3 <= nterm; ++_i3)
          omg1_jump(_i3) = 0.0;
      } else {
        t = (-(std::log((((((c * ((1.0 - std::exp((-(a * timestep)))))) / a) + (dv * ((std::exp((-(a * timestep))) - 1.0))))) / ((((c - (a * dv))) * timestep)))) / a));
        omg1_jump(i) = (-(((((c * ((1.0 - std::exp((-(a * t)))))) / a) + (dv * std::exp((-(a * t)))))) / dz));
      }
    } }
  } else {
    throw std::runtime_error("shallow_base_stress: lines 173-197 not ported (not run in the BOMEX reference)");
  }
  { const int _e4 = nterm;
  for (i = 1; i <= _e4; ++i) {
    j = cu_ind(i);
    n = cu_full(i);
    uw(nlcl(j), j) = (((zlcl(n) * (((-(mb(j) * omg2_jump(i))) - ((gamma_c * uw0(n)) / zlcl(n))))) / delta) + uw0(n));
    vw(nlcl(j), j) = (((zlcl(n) * (((mb(j) * omg1_jump(i)) - ((gamma_c * vw0(n)) / zlcl(n))))) / delta) + vw0(n));
    uw(nlcl(j), j) = (weight_param(j) * uw(nlcl(j), j));
    vw(nlcl(j), j) = (weight_param(j) * vw(nlcl(j), j));
  } }
  { const int _e5 = nterm;
  for (i = 1; i <= _e5; ++i) {
    j = cu_ind(i);
    n = cu_full(i);
    p_depth = ((ptop(j) - plcl(j)));
    { const int _e6 = (ntop(j) + 1);
    for (k = (nlcl(j) + 1); k <= _e6; ++k) {
      zeta = (((beta * wsc(j)) * ((phalf(k, j) - plcl(j)))) / ((mb(j) * p_depth)));
      rho_h = (rho((k - 1), j) + ((((rho(k, j) - rho((k - 1), j))) / ((p(k, j) - p((k - 1), j)))) * ((phalf(k, j) - p((k - 1), j)))));
      if ((k < ntop(j))) {
        uw(k, j) = (rho_h * ((uw(k, j) + (uw(nlcl(j), j) * std::exp((-zeta))))));
        vw(k, j) = (rho_h * ((vw(k, j) + (vw(nlcl(j), j) * std::exp((-zeta))))));
      } else if ((k == ntop(j))) {
        uw(k, j) = (rho_h * ((uw(k, j) + (uw(nlcl(j), j) * std::exp((-((beta * wsc(j)) / mb(j))))))));
        vw(k, j) = (rho_h * ((vw(k, j) + (vw(nlcl(j), j) * std::exp((-((beta * wsc(j)) / mb(j))))))));
      } else if ((k == (ntop(j) + 1))) {
        uw(k, j) = (rho_h * ((uw(k, j) + (uw(nlcl(j), j) * std::exp((-(((1.75 * beta) * wsc(j)) / mb(j))))))));
        vw(k, j) = (rho_h * ((vw(k, j) + (vw(nlcl(j), j) * std::exp((-(((1.75 * beta) * wsc(j)) / mb(j))))))));
      }
    } }
    k = nlcl(j);
    rho_h = (rho((k - 1), j) + ((((rho(k, j) - rho((k - 1), j))) / ((p(k, j) - p((k - 1), j)))) * ((phalf(k, j) - p((k - 1), j)))));
    uw(nlcl(j), j) = (rho_h * uw(nlcl(j), j));
    vw(nlcl(j), j) = (rho_h * vw(nlcl(j), j));
    if (flg_uw_shall) {
      { const int _e7 = (ntop(j) + 1);
      for (k = nlcl(j); k <= _e7; ++k) {
        uw_shall(n, k) = uw(k, j);
      } }
    }
    if (flg_vw_shall) {
      { const int _e8 = (ntop(j) + 1);
      for (k = nlcl(j); k <= _e8; ++k) {
        vw_shall(n, k) = vw(k, j);
      } }
    }
  } }
  return;
}

}  // namespace lfric::physics
