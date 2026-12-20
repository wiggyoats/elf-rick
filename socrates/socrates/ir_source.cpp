// ir_source (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/ir_source.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"

namespace lfric::physics {

// ir_source (ir_source.f90 lines 32-135)
void ir_source(int n_profile, int i_layer_first, int i_layer_last, double* source_coeff_p, double* del_planck_p, lg l_ir_source_quad, double* diff_planck_2_p, double* s_down_p, double* s_up_p, int nd_profile, int nd_layer, int nd_source_coeff) {
  using rad_pcf::ip_scf_ir_1d;
  using rad_pcf::ip_scf_ir_2d;
  Fa<double, 3> source_coeff(source_coeff_p, 1, nd_profile, 1, nd_layer, 1, nd_source_coeff);
  Fa<double, 2> del_planck(del_planck_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> diff_planck_2(diff_planck_2_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> s_down(s_down_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> s_up(s_up_p, 1, nd_profile, 1, nd_layer);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "IR_SOURCE";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if (l_ir_source_quad) {
    { const int _e1 = i_layer_last;
    for (i = i_layer_first; i <= _e1; ++i) {
      { const int _e2 = n_profile;
      for (l = 1; l <= _e2; ++l) {
        s_up(l, i) = ((source_coeff(l, i, ip_scf_ir_1d) * del_planck(l, i)) + (source_coeff(l, i, ip_scf_ir_2d) * diff_planck_2(l, i)));
        s_down(l, i) = ((-(source_coeff(l, i, ip_scf_ir_1d) * del_planck(l, i))) + (source_coeff(l, i, ip_scf_ir_2d) * diff_planck_2(l, i)));
      } }
    } }
  } else {
    { const int _e3 = i_layer_last;
    for (i = i_layer_first; i <= _e3; ++i) {
      { const int _e4 = n_profile;
      for (l = 1; l <= _e4; ++l) {
        s_up(l, i) = (source_coeff(l, i, ip_scf_ir_1d) * del_planck(l, i));
        s_down(l, i) = (-s_up(l, i));
      } }
    } }
  }
}

}  // namespace lfric::physics
