// dd_init-ddinit6a (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/dd_init-ddinit6a.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/fortran.hpp"
#include "support/farray.hpp"
#include "support/f2c_rt.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/wtrac_conv_mod.hpp"
#include "science/physics_schemes/um/satcal-5a.hpp"

namespace lfric::physics {

// dd_init_6a (dd_init-ddinit6a.f90 lines 39-232)
void dd_init_6a(int npnts, int np_full, int n_wtrac, double* th_ud_k_p, double* q_ud_k_p, double* the_k_p, double* qe_k_p, double* qse_k_p, double* pk_p, double* exk_p, double* thdd_k_p, double* qdd_k_p, double* deltd_p, double* delqd_p, lg* bdd_start_p, int k, lg* bddi_p, lg* bdd_on_p, lg l_tracer, int ntra, double* tra_ud_k_p, double* trae_k_p, double* tradd_k_p, double* deltrad_p, void* wtrac_dd_p) {
  using planet_constants_mod::c_virtual;
  using wtrac_conv_mod::l_wtrac_conv;
  V1<double> th_ud_k{th_ud_k_p, 1};
  V1<double> q_ud_k{q_ud_k_p, 1};
  V1<double> the_k{the_k_p, 1};
  V1<double> qe_k{qe_k_p, 1};
  V1<double> qse_k{qse_k_p, 1};
  V1<double> pk{pk_p, 1};
  V1<double> exk{exk_p, 1};
  V1<double> thdd_k{thdd_k_p, 1};
  V1<double> qdd_k{qdd_k_p, 1};
  V1<double> deltd{deltd_p, 1};
  V1<double> delqd{delqd_p, 1};
  V1<lg> bdd_start{bdd_start_p, 1};
  V1<lg> bddi{bddi_p, 1};
  V1<lg> bdd_on{bdd_on_p, 1};
  V2<double> tra_ud_k{tra_ud_k_p, 1, (np_full), 1};
  V2<double> trae_k{trae_k_p, 1, (np_full), 1};
  V2<double> tradd_k{tradd_k_p, 1, (np_full), 1};
  V2<double> deltrad{deltrad_p, 1, (np_full), 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "DD_INIT_6A";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int ktra = uninit_value<int>();
  [[maybe_unused]] int i_wt = uninit_value<int>();
  [[maybe_unused]] A1<double> th_mean(1, npnts);
  [[maybe_unused]] A1<double> q_mean(1, npnts);
  [[maybe_unused]] A1<double> t_mean(1, npnts);
  [[maybe_unused]] A1<double> thdds(1, npnts);
  [[maybe_unused]] A1<double> qdds(1, npnts);
  [[maybe_unused]] A1<double> buoy(1, npnts);
  [[maybe_unused]] double thdd_v = uninit_value<double>();
  [[maybe_unused]] double the_v = uninit_value<double>();
  [[maybe_unused]] double q_mean_wtrac = uninit_value<double>();
  [[maybe_unused]] double ratio_wtrac = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = npnts;
  for (i = 1; i <= _e1; ++i) {
    th_mean(i) = (((the_k(i) + th_ud_k(i))) * 0.5);
    q_mean(i) = (((qe_k(i) + q_ud_k(i))) * 0.5);
    t_mean(i) = (th_mean(i) * exk(i));
  } }
  satcal(npnts, ptr(th_mean), ptr(pk), ptr(exk), ptr(q_mean), ptr(the_k), ptr(qse_k), ptr(qdds), ptr(thdds));
  { const int _e2 = npnts;
  for (i = 1; i <= _e2; ++i) {
    if (((!bdd_on(i)) && bddi(i))) {
      thdd_v = (thdds(i) * ((1.0 + (c_virtual * qdds(i)))));
      the_v = (the_k(i) * ((1.0 + (c_virtual * qe_k(i)))));
      buoy(i) = (thdd_v - the_v);
      if ((buoy(i) < 0.5)) {
        thdd_k(i) = thdds(i);
        qdd_k(i) = qdds(i);
        bdd_start(i) = true;
        deltd(i) = (thdds(i) - the_k(i));
        delqd(i) = (qdds(i) - qe_k(i));
      }
    }
  } }
  if ((l_tracer && (k >= 4))) {
    { const int _e3 = ntra;
    for (ktra = 1; ktra <= _e3; ++ktra) {
      { const int _e4 = npnts;
      for (i = 1; i <= _e4; ++i) {
        if (((!bdd_on(i)) && bddi(i))) {
          if ((buoy(i) < 0.5)) {
            tradd_k(i, ktra) = (((trae_k(i, ktra) + tra_ud_k(i, ktra))) * 0.5);
            deltrad(i, ktra) = (tradd_k(i, ktra) - trae_k(i, ktra));
          }
        }
      } }
    } }
  }
  if (l_wtrac_conv) {
    throw std::runtime_error("dd_init_6a: lines 210-226 not ported (not run in the BOMEX reference)");
  }
  return;
}

}  // namespace lfric::physics
