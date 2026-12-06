// set_rad_layer (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/set_rad_layer.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/errormessagelength_mod.hpp"

namespace lfric::physics {

// set_rad_layer (set_rad_layer.f90 lines 33-129)
void set_rad_layer(int& ierr, int n_layer, int n_viewing_level, double* viewing_level_p, int* i_rad_layer_p, double* frac_rad_layer_p, int nd_viewing_level) {
  using rad_pcf::i_err_fatal;
  using errormessagelength_mod::errormessagelength;
  Fa<double, 1> viewing_level(viewing_level_p, 1, nd_viewing_level);
  Fa<int, 1> i_rad_layer(i_rad_layer_p, 1, nd_viewing_level);
  Fa<double, 1> frac_rad_layer(frac_rad_layer_p, 1, nd_viewing_level);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "SET_RAD_LAYER";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] double tol_bdy = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  std::string cmessage(errormessagelength, ' ');
  tol_bdy = (1.6e+01 * std::numeric_limits<double>::epsilon());
  { const int _e1 = n_viewing_level;
  for (i = 1; i <= _e1; ++i) {
    if ((viewing_level(i) < 0.0e+00)) {
      cmessage = "*** Error: A viewing level is above the TOA.";
      ierr = i_err_fatal;
      throw std::runtime_error("set_rad_layer: error exit (ereport): " + ftrim(cmessage));
    }
    i_rad_layer(i) = (static_cast<int>(viewing_level(i)) + 1);
    frac_rad_layer(i) = ((1.0e+00 + viewing_level(i)) - static_cast<double>(i_rad_layer(i)));
    if ((i_rad_layer(i) > n_layer)) {
      if ((frac_rad_layer(i) < tol_bdy)) {
        i_rad_layer(i) = (i_rad_layer(i) - 1);
        frac_rad_layer(i) = 1.0e+00;
      } else {
        cmessage = "*** Error: A viewing level is below the surface.";
        ierr = i_err_fatal;
        throw std::runtime_error("set_rad_layer: error exit (ereport): " + ftrim(cmessage));
      }
    }
  } }
}

}  // namespace lfric::physics
