// flag_wet-flagw3c (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/flag_wet-flagw3c.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/fortran.hpp"
#include "support/farray.hpp"
#include "support/f2c_rt.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/cv_run_mod.hpp"

namespace lfric::physics {

// flag_wet (flag_wet-flagw3c.f90 lines 29-104)
void flag_wet(int np_field, int npnts, int nlev, double* th_p, double* exner_layer_centres_p, lg* bwater_p) {
  using cv_run_mod::tice;
  V2<double> th{th_p, 1, (np_field), 1};
  V2<double> exner_layer_centres{exner_layer_centres_p, 1, (np_field), 0};
  V2<lg> bwater{bwater_p, 1, (npnts), 2};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "FLAG_WET";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = (nlev - 1);
  for (k = 1; k <= _e1; ++k) {
    { const int _e2 = npnts;
    for (i = 1; i <= _e2; ++i) {
      bwater(i, (k + 1)) = ((0.5 * (((th(i, k) * exner_layer_centres(i, k)) + (th(i, (k + 1)) * exner_layer_centres(i, (k + 1)))))) > tice);
    } }
  } }
  return;
}

}  // namespace lfric::physics
