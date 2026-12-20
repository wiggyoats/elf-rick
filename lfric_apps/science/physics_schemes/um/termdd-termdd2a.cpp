// termdd-termdd2a (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/termdd-termdd2a.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/fortran.hpp"
#include "support/farray.hpp"
#include "support/f2c_rt.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/cv_run_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"

namespace lfric::physics {

// termdd (termdd-termdd2a.f90 lines 42-156)
void termdd(int npnts, int k, lg* bdd_start_p, double* thdd_k_p, double* qdd_k_p, double* the_k_p, double* qe_k_p, double* ppn_mix_dd_p, lg* b_dd_end_p, lg* bdd_on_p) {
  using cv_run_mod::dd_opt;
  using planet_constants_mod::c_virtual;
  V1<lg> bdd_start{bdd_start_p, 1};
  V1<double> thdd_k{thdd_k_p, 1};
  V1<double> qdd_k{qdd_k_p, 1};
  V1<double> the_k{the_k_p, 1};
  V1<double> qe_k{qe_k_p, 1};
  V1<double> ppn_mix_dd{ppn_mix_dd_p, 1};
  V1<lg> b_dd_end{b_dd_end_p, 1};
  V1<lg> bdd_on{bdd_on_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "TERMDD";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] double buoy1 = uninit_value<double>();
  [[maybe_unused]] double thdd_v = uninit_value<double>();
  [[maybe_unused]] double the_v = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if ((dd_opt == 1)) {
    { const int _e1 = npnts;
    for (i = 1; i <= _e1; ++i) {
      thdd_v = ((thdd_k(i) * ((1.0 + (c_virtual * qdd_k(i))))) / ((1.0 + ppn_mix_dd(i))));
      the_v = (the_k(i) * ((1.0 + (c_virtual * qe_k(i)))));
      buoy1 = (thdd_v - the_v);
      if ((bdd_start(i) && (buoy1 > 0.5))) {
        bdd_on(i) = false;
      } else if (((buoy1 > 0.5) || (k == 2))) {
        b_dd_end(i) = true;
      }
    } }
  } else {
    throw std::runtime_error("termdd: lines 136-150 not ported (not run in the BOMEX reference)");
  }
  return;
}

}  // namespace lfric::physics
