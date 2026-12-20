// dd_env-ddenv6a (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/dd_env-ddenv6a.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/fortran.hpp"
#include "support/farray.hpp"
#include "support/f2c_rt.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/wtrac_conv_mod.hpp"

namespace lfric::physics {

// dd_env_6a (dd_env-ddenv6a.f90 lines 41-299)
void dd_env_6a(int npnts, int np_full, int ntra, int n_wtrac, lg l_tracer, lg* b_dd_end_p, lg* bdd_start_p, lg* bdd_on_p, double* thdd_k_p, double* thdd_km1_p, double* qdd_k_p, double* qdd_km1_p, double* the_k_p, double* the_km1_p, double* qe_k_p, double* qe_km1_p, double* flx_dd_k_p, double* flx_dd_km1_p, double* delpk_p, double* delpkm1_p, double* deltd_p, double* delqd_p, double* amdetk_p, double* ekm14_p, double* tradd_k_p, double* tradd_km1_p, double* trae_k_p, double* trae_km1_p, double* deltrad_p, double* qdd_km1_wtrac_p, double* dthbydt_k_p, double* dthbydt_km1_p, double* dqbydt_k_p, double* dqbydt_km1_p, double* dtrabydt_k_p, double* dtrabydt_km1_p, void* wtrac_dd2_p) {
  using wtrac_conv_mod::l_wtrac_conv;
  V1<lg> b_dd_end{b_dd_end_p, 1};
  V1<lg> bdd_start{bdd_start_p, 1};
  V1<lg> bdd_on{bdd_on_p, 1};
  V1<double> thdd_k{thdd_k_p, 1};
  V1<double> thdd_km1{thdd_km1_p, 1};
  V1<double> qdd_k{qdd_k_p, 1};
  V1<double> qdd_km1{qdd_km1_p, 1};
  V1<double> the_k{the_k_p, 1};
  V1<double> the_km1{the_km1_p, 1};
  V1<double> qe_k{qe_k_p, 1};
  V1<double> qe_km1{qe_km1_p, 1};
  V1<double> flx_dd_k{flx_dd_k_p, 1};
  V1<double> flx_dd_km1{flx_dd_km1_p, 1};
  V1<double> delpk{delpk_p, 1};
  V1<double> delpkm1{delpkm1_p, 1};
  V1<double> deltd{deltd_p, 1};
  V1<double> delqd{delqd_p, 1};
  V1<double> amdetk{amdetk_p, 1};
  V1<double> ekm14{ekm14_p, 1};
  V2<double> tradd_k{tradd_k_p, 1, (np_full), 1};
  V2<double> tradd_km1{tradd_km1_p, 1, (npnts), 1};
  V2<double> trae_k{trae_k_p, 1, (np_full), 1};
  V2<double> trae_km1{trae_km1_p, 1, (np_full), 1};
  V2<double> deltrad{deltrad_p, 1, (npnts), 1};
  V2<double> qdd_km1_wtrac{qdd_km1_wtrac_p, 1, (npnts), 1};
  V1<double> dthbydt_k{dthbydt_k_p, 1};
  V1<double> dthbydt_km1{dthbydt_km1_p, 1};
  V1<double> dqbydt_k{dqbydt_k_p, 1};
  V1<double> dqbydt_km1{dqbydt_km1_p, 1};
  V2<double> dtrabydt_k{dtrabydt_k_p, 1, (np_full), 1};
  V2<double> dtrabydt_km1{dtrabydt_km1_p, 1, (np_full), 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "DD_ENV_6A";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int ktra = uninit_value<int>();
  [[maybe_unused]] int i_wt = uninit_value<int>();
  [[maybe_unused]] double tempry = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = npnts;
  for (i = 1; i <= _e1; ++i) {
    if (bdd_on(i)) {
      tempry = (flx_dd_k(i) / delpk(i));
      if (bdd_start(i)) {
        dthbydt_k(i) = (dthbydt_k(i) - (tempry * deltd(i)));
        dqbydt_k(i) = (dqbydt_k(i) - (tempry * delqd(i)));
      }
      dthbydt_k(i) = (dthbydt_k(i) + (tempry * ((((((1.0 + ekm14(i))) * ((1.0 - amdetk(i)))) * ((the_km1(i) - the_k(i)))) + (amdetk(i) * ((thdd_k(i) - the_k(i))))))));
      dqbydt_k(i) = (dqbydt_k(i) + (tempry * ((((((1.0 + ekm14(i))) * ((1.0 - amdetk(i)))) * ((qe_km1(i) - qe_k(i)))) + (amdetk(i) * ((qdd_k(i) - qe_k(i))))))));
      if (b_dd_end(i)) {
        tempry = (flx_dd_km1(i) / delpkm1(i));
        dthbydt_km1(i) = (dthbydt_km1(i) + (tempry * ((thdd_km1(i) - the_km1(i)))));
        dqbydt_km1(i) = (dqbydt_km1(i) + (tempry * ((qdd_km1(i) - qe_km1(i)))));
      }
    }
  } }
  if (l_tracer) {
    { const int _e2 = ntra;
    for (ktra = 1; ktra <= _e2; ++ktra) {
      { const int _e3 = npnts;
      for (i = 1; i <= _e3; ++i) {
        if (bdd_on(i)) {
          tempry = (flx_dd_k(i) / delpk(i));
          if (bdd_start(i)) {
            dtrabydt_k(i, ktra) = (dtrabydt_k(i, ktra) - (tempry * deltrad(i, ktra)));
          }
          dtrabydt_k(i, ktra) = (dtrabydt_k(i, ktra) + (tempry * ((((((1.0 + ekm14(i))) * ((1.0 - amdetk(i)))) * ((trae_km1(i, ktra) - trae_k(i, ktra)))) + (amdetk(i) * ((tradd_k(i, ktra) - trae_k(i, ktra))))))));
          if (b_dd_end(i)) {
            tempry = (flx_dd_km1(i) / delpkm1(i));
            dtrabydt_km1(i, ktra) = (dtrabydt_km1(i, ktra) + (tempry * ((tradd_km1(i, ktra) - trae_km1(i, ktra)))));
          }
        }
      } }
    } }
  }
  if (l_wtrac_conv) {
    throw std::runtime_error("dd_env_6a: lines 251-294 not ported (not run in the BOMEX reference)");
  }
  return;
}

}  // namespace lfric::physics
