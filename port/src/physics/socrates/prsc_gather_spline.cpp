// prsc_gather_spline (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/prsc_gather_spline.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/spline_fit.hpp"
#include "physics/socrates/spline_evaluate.hpp"

namespace lfric::physics {

// prsc_gather_spline (prsc_gather_spline.f90 lines 31-145)
void prsc_gather_spline(int& ierr, int n_profile, int i_first_layer, int i_last_layer, double* p_eval_p, int n_opt_level_prsc, double* prsc_pressure_p, double* prsc_opt_property_p, double* opt_property_p, int nd_profile, int nd_layer, int id_1, int id_2, int nd_profile_prsc, int nd_opt_level_prsc) {
  using rad_pcf::i_err_range;
  using rad_pcf::i_normal;
  Fa<double, 2> p_eval(p_eval_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> prsc_pressure(prsc_pressure_p, 1, nd_profile_prsc, 1, nd_opt_level_prsc);
  Fa<double, 2> prsc_opt_property(prsc_opt_property_p, 1, nd_profile_prsc, 1, nd_opt_level_prsc);
  Fa<double, 2> opt_property(opt_property_p, 1, nd_profile, id_1, id_2);
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] Fal<double, 1> prsc_pressure_g; prsc_pressure_g.allocate(1, nd_opt_level_prsc);
  [[maybe_unused]] Fal<double, 1> prsc_opt_property_g; prsc_opt_property_g.allocate(1, nd_opt_level_prsc);
  [[maybe_unused]] Fal<double, 1> d2; d2.allocate(1, nd_opt_level_prsc);
  { const int _e1 = n_profile;
  for (l = 1; l <= _e1; ++l) {
    { const int _e2 = n_opt_level_prsc;
    for (i = 1; i <= _e2; ++i) {
      prsc_pressure_g(i) = prsc_pressure(l, i);
      prsc_opt_property_g(i) = prsc_opt_property(l, i);
    } }
    spline_fit(n_opt_level_prsc, prsc_pressure_g.p, prsc_opt_property_g.p, d2.p);
    { const int _e3 = i_last_layer;
    for (i = i_first_layer; i <= _e3; ++i) {
      spline_evaluate(ierr, n_opt_level_prsc, prsc_pressure_g.p, prsc_opt_property_g.p, d2.p, p_eval(l, i), opt_property(l, i));
      if ((ierr != i_normal)) {
        if ((ierr == i_err_range)) {
          opt_property(l, i) = 0.0e+00;
          ierr = i_normal;
        } else {
          return;
        }
      }
    } }
  } }
}

}  // namespace lfric::physics
