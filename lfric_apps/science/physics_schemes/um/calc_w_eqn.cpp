// calc_w_eqn (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/calc_w_eqn.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/fortran.hpp"
#include "support/farray.hpp"
#include "support/f2c_rt.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/cv_run_mod.hpp"
#include "science/physics_schemes/um/modules/cv_param_mod.hpp"

namespace lfric::physics {

// calc_w_eqn (calc_w_eqn.f90 lines 30-334)
void calc_w_eqn(int npnts, lg* bterm_p, lg* blowst_p, double* ekp14_p, double* ekp34_p, double* zk_p, double* zkp12_p, double* zkp1_p, double* thek_p, double* thekp1_p, double* thpk_p, double* thpkp1_p, double* qek_p, double* qekp1_p, double* qpk_p, double* qpkp1_p, double* qclek_p, double* qclekp1_p, double* qclpk_p, double* qclpkp1_p, double* qcfek_p, double* qcfekp1_p, double* qcfpk_p, double* qcfpkp1_p, double* w2p_k_p, double* w2p_kp1_p, int* idx_p, int ni) {
  using planet_constants_mod::c_virtual;
  using planet_constants_mod::g;
  using cv_run_mod::cnv_wat_load_opt;
  using cv_param_mod::gamma_in_w_eqn;
  using cv_param_mod::w2pi;
  using cv_param_mod::cumulus_r;
  using cv_param_mod::drag_coeff;
  using cv_param_mod::k2_const;
  using cv_param_mod::fix_alpha;
  using cv_param_mod::alpha_opt;
  using cv_param_mod::wcalcmethod;
  using cv_param_mod::negbuoyopt;
  using cv_param_mod::gamma_b;
  using cv_param_mod::negbuoyminw;
  V1<lg> bterm{bterm_p, 1};
  V1<lg> blowst{blowst_p, 1};
  V1<double> ekp14{ekp14_p, 1};
  V1<double> ekp34{ekp34_p, 1};
  V1<double> zk{zk_p, 1};
  V1<double> zkp12{zkp12_p, 1};
  V1<double> zkp1{zkp1_p, 1};
  V1<double> thek{thek_p, 1};
  V1<double> thekp1{thekp1_p, 1};
  V1<double> thpk{thpk_p, 1};
  V1<double> thpkp1{thpkp1_p, 1};
  V1<double> qek{qek_p, 1};
  V1<double> qekp1{qekp1_p, 1};
  V1<double> qpk{qpk_p, 1};
  V1<double> qpkp1{qpkp1_p, 1};
  V1<double> qclek{qclek_p, 1};
  V1<double> qclekp1{qclekp1_p, 1};
  V1<double> qclpk{qclpk_p, 1};
  V1<double> qclpkp1{qclpkp1_p, 1};
  V1<double> qcfek{qcfek_p, 1};
  V1<double> qcfekp1{qcfekp1_p, 1};
  V1<double> qcfpk{qcfpk_p, 1};
  V1<double> qcfpkp1{qcfpkp1_p, 1};
  V1<double> w2p_k{w2p_k_p, 1};
  V1<double> w2p_kp1{w2p_kp1_p, 1};
  V1<int> idx{idx_p, 1};
  const int method_simpsonwiggert = 1;
  const int method_buoyscale = 2;
  const int alpha_simpsonwiggert = 1;
  const int alpha_um = 2;
  const int alpha_const = 3;
  const int negbuoylimit = 1;
  const int negbuoyzero = 2;
  const int watload_simpsonwiggert = 1;
  const int watload_um = 2;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "CALC_W_EQN";
  [[maybe_unused]] A1<double> alpha(1, npnts);
  [[maybe_unused]] double coeff1 = uninit_value<double>();
  [[maybe_unused]] double dz = uninit_value<double>();
  [[maybe_unused]] double thvpk = uninit_value<double>();
  [[maybe_unused]] double thvek = uninit_value<double>();
  [[maybe_unused]] double thvpkp1 = uninit_value<double>();
  [[maybe_unused]] double thvekp1 = uninit_value<double>();
  [[maybe_unused]] double term2 = uninit_value<double>();
  [[maybe_unused]] double buoyexcess = uninit_value<double>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int m = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  for (int _i1 = 1; _i1 <= npnts; ++_i1)
    w2p_kp1(_i1) = 0.0;
  { const auto _c2 = wcalcmethod;
  if (_c2 == method_simpsonwiggert) {
    { const auto _c3 = alpha_opt;
    if (_c3 == alpha_simpsonwiggert) {
      for (int _i4 = 1; _i4 <= npnts; ++_i4)
        alpha(_i4) = ((((0.75 * k2_const) + drag_coeff)) * ((3.0 / ((8.0 * cumulus_r)))));
    }
    else if (_c3 == alpha_um) {
      for (int _i5 = 1; _i5 <= npnts; ++_i5)
        alpha(_i5) = (0.5 * (((ekp14(_i5) / ((zkp12(_i5) - zk(_i5)))) + (ekp34(_i5) / ((zkp1(_i5) - zkp12(_i5)))))));
    }
    else if (_c3 == alpha_const) {
      for (int _i6 = 1; _i6 <= npnts; ++_i6)
        alpha(_i6) = fix_alpha;
    }
    else {
      for (int _i7 = 1; _i7 <= npnts; ++_i7)
        alpha(_i7) = 0.0;
    }
    }
    coeff1 = ((2.0 * g) / ((1 + gamma_in_w_eqn)));
    { const int _e8 = ni;
    for (m = 1; m <= _e8; ++m) {
      i = idx(m);
      if ((!bterm(i))) {
        if ((cnv_wat_load_opt == 1)) {
          throw std::runtime_error("calc_w_eqn: lines 251-257 not ported (not run in the BOMEX reference)");
        } else {
          thvpk = (thpk(i) * ((1.0 + (c_virtual * qpk(i)))));
          thvek = (thek(i) * ((1.0 + (c_virtual * qek(i)))));
        }
        term2 = (((thvpk / thvek)) - 1.0);
        if (blowst(i)) w2p_k(i) = w2pi;
        dz = (zkp1(i) - zk(i));
        w2p_kp1(i) = ((dz * (((coeff1 * term2) - (alpha(i) * w2p_k(i))))) + w2p_k(i));
      }
    } }
  }
  else if (_c2 == method_buoyscale) {
    { const int _e9 = ni;
    for (m = 1; m <= _e9; ++m) {
      i = idx(m);
      if ((!bterm(i))) {
        if ((cnv_wat_load_opt == 1)) {
          thvpkp1 = (thpkp1(i) * ((((1.0 + (c_virtual * qpkp1(i))) - qclpkp1(i)) - qcfpkp1(i))));
          thvekp1 = (thekp1(i) * ((((1.0 + (c_virtual * qekp1(i))) - qclekp1(i)) - qcfekp1(i))));
        } else {
          thvpkp1 = (thpkp1(i) * ((1.0 + (c_virtual * qpkp1(i)))));
          thvekp1 = (thekp1(i) * ((1.0 + (c_virtual * qekp1(i)))));
        }
        buoyexcess = ((g * ((thvpkp1 - thvekp1))) / thvekp1);
        w2p_kp1(i) = (((gamma_b * buoyexcess)) * ((gamma_b * buoyexcess)));
        if ((buoyexcess < 0.0)) {
          { const auto _c10 = negbuoyopt;
          if (_c10 == negbuoylimit) {
            w2p_kp1(i) = (((gamma_b * negbuoyminw)) * ((gamma_b * negbuoyminw)));
          }
          else if (_c10 == negbuoyzero) {
            w2p_kp1(i) = 0.0;
          }
          }
        }
      }
    } }
  }
  }
  return;
}

}  // namespace lfric::physics
