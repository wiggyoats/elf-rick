// flx_init-flxini6a (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/flx_init-flxini6a.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/fortran.hpp"
#include "support/farray.hpp"
#include "support/f2c_rt.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"

namespace lfric::physics {

// flx_init_6a (flx_init-flxini6a.f90 lines 29-115)
void flx_init_6a(int npnts, int kct, int* iccb_p, int* icct_p, double* flx_p, double* flx_dd_k_p, lg* bddi_p, double* flx_strt_p) {
  V1<int> iccb{iccb_p, 1};
  V1<int> icct{icct_p, 1};
  V2<double> flx{flx_p, 1, (npnts), 1};
  V1<double> flx_dd_k{flx_dd_k_p, 1};
  V1<lg> bddi{bddi_p, 1};
  V1<double> flx_strt{flx_strt_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "FLX_INIT_6A";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int kddref = uninit_value<int>();
  [[maybe_unused]] double flxscale = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  flxscale = 0.1;
  { const int _e1 = npnts;
  for (i = 1; i <= _e1; ++i) {
    if (bddi(i)) {
      kddref = static_cast<int>((iccb(i) + (0.75 * ((icct(i) - iccb(i))))));
      if ((kddref >= (icct(i) - 1))) {
        kddref = (icct(i) - 1);
      }
      flx_strt(i) = flx(i, kddref);
      flx_dd_k(i) = (flx_strt(i) * flxscale);
    }
  } }
  return;
}

}  // namespace lfric::physics
